#!/usr/bin/env python3
"""Centerline (medial-axis) extraction from solid-black PNG icons.

Pipeline:  PNG -> binary mask -> Zhang-Suen thinning -> skeleton graph
           -> prune spurs -> dissolve false junctions -> RDP simplify -> SVG

Standard library only. The PNG byte-unpacking uses stdlib `zlib`; every part of
the medial-axis logic (thinning, graph tracing, simplification) is hand-written.

Usage:
    python3 centerline.py [input_dir] [output_dir]
    # defaults: ./challenge_sample  ->  ./output
"""

import os
import sys
import glob
import zlib
import struct
import math

# Tunables -------------------------------------------------------------------
LUMA_THRESHOLD = 128       # 0-255; pixels darker than this count as the shape
DEFAULT_STROKE_WIDTH = 45  # matches the reference SVGs (any similar width is fine)
RDP_EPSILON = 2.0          # max point-to-line error (px) when simplifying paths


def _ring(w):
    """8-neighbour index offsets in clockwise ring order: N,NE,E,SE,S,SW,W,NW."""
    return (-w, -w + 1, 1, w + 1, w, w - 1, -1, -w - 1)


# --------------------------------------------------------------------------- #
# 1. PNG decode (stdlib zlib only)                                             #
# --------------------------------------------------------------------------- #


def _paeth(a, b, c):
    # PNG Paeth predictor (RFC 2083 / PNG spec filter type 4).
    p = a + b - c
    pa, pb, pc = abs(p - a), abs(p - b), abs(p - c)
    if pa <= pb and pa <= pc:
        return a
    if pb <= pc:
        return b
    return c


def decode_png(path):
    """Decode an 8-bit PNG into (width, height, bytes_per_pixel, raw_pixels).

    Supports the color types these icons use (grayscale, RGB, RGBA, gray+alpha,
    palette) at bit depth 8 -- enough for the challenge, not a full PNG decoder.
    """
    with open(path, "rb") as fh:
        data = fh.read()
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError("not a PNG: %s" % path)

    width = height = bit_depth = color_type = None
    idat = bytearray()
    palette = None
    i = 8
    while i < len(data):
        (length,) = struct.unpack(">I", data[i : i + 4])
        ctype = data[i + 4 : i + 8]
        chunk = data[i + 8 : i + 8 + length]
        if ctype == b"IHDR":
            width, height, bit_depth, color_type = struct.unpack(">IIBB", chunk[:10])
        elif ctype == b"PLTE":
            palette = chunk
        elif ctype == b"IDAT":
            idat += chunk
        elif ctype == b"IEND":
            break
        i += 12 + length  # length + type + data + CRC

    if bit_depth != 8:
        raise ValueError("only bit depth 8 supported (got %d)" % bit_depth)

    channels = {0: 1, 2: 3, 3: 1, 4: 2, 6: 4}[color_type]
    bpp = channels  # bytes per pixel for the filter step (bit depth 8)
    raw = zlib.decompress(bytes(idat))

    stride = width * bpp
    out = bytearray(stride * height)
    prev = bytearray(stride)  # previous (reconstructed) scanline
    pos = 0
    for y in range(height):
        ftype = raw[pos]
        pos += 1
        line = bytearray(raw[pos : pos + stride])
        pos += stride
        # Reverse the per-scanline filter (PNG spec section 6).
        if ftype == 0:  # None
            pass
        elif ftype == 1:  # Sub: add reconstructed pixel to the left
            for x in range(bpp, stride):
                line[x] = (line[x] + line[x - bpp]) & 0xFF
        elif ftype == 2:  # Up: add pixel above
            for x in range(stride):
                line[x] = (line[x] + prev[x]) & 0xFF
        elif ftype == 3:  # Average of left and above
            for x in range(stride):
                left = line[x - bpp] if x >= bpp else 0
                line[x] = (line[x] + ((left + prev[x]) >> 1)) & 0xFF
        elif ftype == 4:  # Paeth
            for x in range(stride):
                left = line[x - bpp] if x >= bpp else 0
                ul = prev[x - bpp] if x >= bpp else 0
                line[x] = (line[x] + _paeth(left, prev[x], ul)) & 0xFF
        else:
            raise ValueError("bad PNG filter type %d" % ftype)
        out[y * stride : (y + 1) * stride] = line
        prev = line

    return width, height, bpp, out, color_type, palette


def to_mask(width, height, bpp, pixels, color_type, palette, thresh=LUMA_THRESHOLD):
    """Return a flat bytearray mask: 1 = foreground (dark/black), 0 = background.

    A border ring is forced to 0 so neighbour arithmetic in later steps never
    walks off the grid; the icons all have white margins, so nothing is lost.
    """
    mask = bytearray(width * height)
    for y in range(height):
        base = y * width * bpp
        row = y * width
        for x in range(width):
            o = base + x * bpp
            if color_type == 3:  # palette index -> RGB
                idx = pixels[o] * 3
                r, g, b = palette[idx], palette[idx + 1], palette[idx + 2]
            elif color_type in (0, 4):  # grayscale (+alpha)
                r = g = b = pixels[o]
            else:  # RGB / RGBA
                r, g, b = pixels[o], pixels[o + 1], pixels[o + 2]
            # ITU-R 601 luma; dark pixel = part of the shape.
            luma = (299 * r + 587 * g + 114 * b) // 1000
            if luma < thresh:
                mask[row + x] = 1
    # clear border
    for x in range(width):
        mask[x] = 0
        mask[(height - 1) * width + x] = 0
    for y in range(height):
        mask[y * width] = 0
        mask[y * width + width - 1] = 0
    return mask


# --------------------------------------------------------------------------- #
# 2. Zhang-Suen thinning                                                       #
# --------------------------------------------------------------------------- #
#
# Zhang-Suen (1984) is a parallel thinning algorithm: each pass marks all
# deletable boundary pixels at once, then removes them, so the skeleton erodes
# symmetrically toward the middle of the stroke. A pixel P1 is deletable when:
#   (a) it has 2..6 foreground neighbours          -> still on a boundary, not an
#                                                       isolated point or interior
#   (b) exactly one 0->1 transition around its ring -> deleting it won't break
#                                                       local connectivity
#   (c,d) corner conditions that alternate between the two sub-iterations so the
#         skeleton stays centred instead of drifting to one side.
# Iterating both sub-iterations until nothing changes leaves a 1-pixel-wide
# skeleton that preserves the shape's connectivity (its topology).


def zhang_suen(mask, w, h):
    """Thin `mask` in place to a 1-pixel skeleton; return the skeleton pixel set.

    See the algorithm note above for the deletion conditions. `p` holds the ring
    P2..P9, so p[0]=N(P2), p[2]=E(P4), p[4]=S(P6), p[6]=W(P8).
    """
    offs = _ring(w)
    fg = [i for i in range(w * h) if mask[i]]

    while True:
        removed_any = False
        for step in (0, 1):
            to_delete = []
            for idx in fg:
                if not mask[idx]:
                    continue
                p = [mask[idx + o] for o in offs]  # p[0]=P2 .. p[7]=P9
                b = p[0] + p[1] + p[2] + p[3] + p[4] + p[5] + p[6] + p[7]
                if b < 2 or b > 6:
                    continue
                # A = number of 0->1 transitions around the ring
                a = 0
                for k in range(8):
                    if p[k] == 0 and p[(k + 1) % 8] == 1:
                        a += 1
                if a != 1:
                    continue
                if step == 0:
                    # P2*P4*P6 == 0  and  P4*P6*P8 == 0
                    if p[0] and p[2] and p[4]:
                        continue
                    if p[2] and p[4] and p[6]:
                        continue
                else:
                    # P2*P4*P8 == 0  and  P2*P6*P8 == 0
                    if p[0] and p[2] and p[6]:
                        continue
                    if p[0] and p[4] and p[6]:
                        continue
                to_delete.append(idx)
            for idx in to_delete:
                mask[idx] = 0
            if to_delete:
                removed_any = True
            fg = [i for i in fg if mask[i]]
        if not removed_any:
            break
    return set(fg)


# --------------------------------------------------------------------------- #
# 3. Skeleton -> graph -> polylines                                            #
# --------------------------------------------------------------------------- #


def _neighbors(idx, skel, w):
    return [idx + o for o in _ring(w) if (idx + o) in skel]


def _crossing_number(idx, skel, w):
    """Number of 0->1 transitions around the 8-ring.

    This is the connectivity measure that matters for topology: 1 = line end,
    2 = pass-through pixel (including diagonal "staircase" steps that happen to
    have 3 raw neighbours), >=3 = real junction. Using it instead of the raw
    neighbour count stops staircases from being mistaken for junctions.
    """
    v = [1 if (idx + o) in skel else 0 for o in _ring(w)]
    return sum(1 for k in range(8) if v[k] == 0 and v[(k + 1) % 8] == 1)


def trace_skeleton(skel, w):
    """Convert a 1-pixel skeleton into a list of polylines (lists of (x, y)).

    Pixels with !=2 neighbours are nodes (endpoints or junctions). We cluster
    touching junction pixels into one node, walk the degree-2 chains between
    nodes into edges, then trace any node-less loops.
    """
    cn = {p: _crossing_number(p, skel, w) for p in skel}
    node_pixels = {p for p in skel if cn[p] != 2}  # endpoints (1) and junctions (>=3)

    # Cluster touching node pixels (junction staircases produce blobs of them).
    cluster_id = {}
    clusters = []
    for p in node_pixels:
        if p in cluster_id:
            continue
        stack = [p]
        cid = len(clusters)
        members = []
        cluster_id[p] = cid
        while stack:
            q = stack.pop()
            members.append(q)
            for n in _neighbors(q, skel, w):
                if n in node_pixels and n not in cluster_id:
                    cluster_id[n] = cid
                    stack.append(n)
        clusters.append(members)

    def xy(idx):
        return (idx % w, idx // w)

    def rep(cid):
        ms = clusters[cid]
        return (sum(m % w for m in ms) / len(ms), sum(m // w for m in ms) / len(ms))

    edges = []  # (cidA, cidB, [points])
    visited = set()  # interior pixels already consumed by a walk

    for cid, members in enumerate(clusters):
        for p in members:
            for n in _neighbors(p, skel, w):
                if n in node_pixels:
                    # direct node-to-node adjacency (record once)
                    ncid = cluster_id[n]
                    if ncid == cid:
                        continue
                    if (min(cid, ncid), max(cid, ncid), p, n) in visited:
                        continue
                    visited.add((min(cid, ncid), max(cid, ncid), n, p))
                    visited.add((min(cid, ncid), max(cid, ncid), p, n))
                    edges.append((cid, ncid, [rep(cid), xy(n), rep(ncid)]))
                    continue
                if n in visited:
                    continue
                # walk the degree-2 chain until we hit another node
                pts = [rep(cid), xy(n)]
                visited.add(n)
                prev, cur = p, n
                while True:
                    cands = [x for x in _neighbors(cur, skel, w) if x != prev]
                    node_cands = [c for c in cands if c in node_pixels]
                    if node_cands:
                        nxt = node_cands[0]
                    else:
                        cands = [c for c in cands if c not in visited]
                        if not cands:
                            edges.append((cid, None, pts))  # dangling (rare)
                            break
                        # true continuation is farthest from prev; a staircase
                        # corner sits right next to prev, so this skips it
                        cands.sort(key=lambda c: -math.dist(xy(c), xy(prev)))
                        nxt = cands[0]
                        # absorb redundant corner pixels adjacent to the chosen
                        # next so they don't spawn phantom edges later
                        for c in cands[1:]:
                            if c in _neighbors(nxt, skel, w):
                                visited.add(c)
                    if nxt in node_pixels:
                        ncid = cluster_id[nxt]
                        pts.append(rep(ncid))
                        edges.append((cid, ncid, pts))
                        break
                    pts.append(xy(nxt))
                    visited.add(nxt)
                    prev, cur = cur, nxt

    # Node-less loops: connected components of degree-2 pixels untouched above.
    loops = []
    loop_seen = set()
    for p in skel:
        if p in node_pixels or p in visited or p in loop_seen:
            continue
        pts = [xy(p)]
        loop_seen.add(p)
        prev, cur = None, p
        while True:
            nbrs = [x for x in _neighbors(cur, skel, w) if x != prev and x not in loop_seen]
            if not nbrs:
                break
            nxt = nbrs[0]
            pts.append(xy(nxt))
            loop_seen.add(nxt)
            prev, cur = cur, nxt
        pts.append(xy(p))  # close the ring
        loops.append(pts)

    return clusters, edges, loops


# --------------------------------------------------------------------------- #
# 4. Graph cleanup: prune spurs, dissolve false junctions                      #
# --------------------------------------------------------------------------- #


def _length(pts):
    return sum(math.dist(pts[i], pts[i + 1]) for i in range(len(pts) - 1))


def clean_graph(clusters, edges, min_spur):
    """Remove short barbs and merge chains through degree-2 nodes.

    Zhang-Suen leaves tiny diagonal "staircase" branches near junctions and
    splits smooth curves at spurious degree-3 pixels. Pruning leaf edges shorter
    than `min_spur` kills the barbs (real arrowhead prongs are far longer and
    survive); dissolving any node left with exactly two edges stitches the curve
    back into one continuous path.
    """
    edges = [list(e) for e in edges]

    # Repeatedly drop short leaf edges.
    changed = True
    while changed:
        changed = False
        degree = {}
        for a, b, _ in edges:
            degree[a] = degree.get(a, 0) + 1
            if b is not None:
                degree[b] = degree.get(b, 0) + 1
        keep = []
        for a, b, pts in edges:
            is_leaf = b is None or degree.get(a, 0) == 1 or degree.get(b, 0) == 1
            if is_leaf and _length(pts) < min_spur:
                changed = True
                continue
            keep.append([a, b, pts])
        edges = keep

    # Dissolve degree-2 nodes by concatenating their two edges.
    changed = True
    while changed:
        changed = False
        incident = {}
        for ei, (a, b, _) in enumerate(edges):
            incident.setdefault(a, []).append(ei)
            if b is not None and b != a:
                incident.setdefault(b, []).append(ei)
        for node, eis in incident.items():
            if len(eis) != 2 or eis[0] == eis[1]:
                continue
            e1, e2 = eis
            a1, b1, p1 = edges[e1]
            a2, b2, p2 = edges[e2]
            # orient both polylines so they meet at `node`
            if a1 == node:
                p1 = p1[::-1]
                other1 = b1
            else:
                other1 = a1
            if a2 == node:
                other2 = b2
            else:
                p2 = p2[::-1]
                other2 = a2
            merged = p1 + p2[1:]
            new_edge = [other1, other2, merged]
            edges = [e for k, e in enumerate(edges) if k not in (e1, e2)]
            edges.append(new_edge)
            changed = True
            break

    return edges


# --------------------------------------------------------------------------- #
# 5. RDP simplification                                                        #
# --------------------------------------------------------------------------- #


def _perp_dist(pt, a, b):
    if a == b:
        return math.dist(pt, a)
    (x, y), (x1, y1), (x2, y2) = pt, a, b
    dx, dy = x2 - x1, y2 - y1
    t = ((x - x1) * dx + (y - y1) * dy) / (dx * dx + dy * dy)
    t = max(0.0, min(1.0, t))
    return math.dist(pt, (x1 + t * dx, y1 + t * dy))


def rdp(points, eps):
    """Ramer-Douglas-Peucker, iterative to avoid recursion limits on long runs."""
    if len(points) < 3:
        return points[:]
    keep = [False] * len(points)
    keep[0] = keep[-1] = True
    stack = [(0, len(points) - 1)]
    while stack:
        s, e = stack.pop()
        dmax, idx = 0.0, -1
        for i in range(s + 1, e):
            d = _perp_dist(points[i], points[s], points[e])
            if d > dmax:
                dmax, idx = d, i
        if idx != -1 and dmax > eps:
            keep[idx] = True
            stack.append((s, idx))
            stack.append((idx, e))
    return [p for i, p in enumerate(points) if keep[i]]


# --------------------------------------------------------------------------- #
# 6. SVG output                                                                #
# --------------------------------------------------------------------------- #


def to_svg(polylines, closed_flags, w, h, stroke_width):
    parts = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" '
        'viewBox="0 0 %d %d">' % (w, h, w, h),
    ]
    # Presentation attributes are repeated on every <path> (rather than inherited
    # from a <g>) so each path is self-contained, matching the reference.
    style = ('fill="none" stroke="#000000" stroke-width="%g" '
             'stroke-linecap="round" stroke-linejoin="round"' % stroke_width)
    for pts, closed in zip(polylines, closed_flags):
        if len(pts) < 2:
            continue
        d = "M%.2f %.2f" % pts[0] + "".join(" L%.2f %.2f" % p for p in pts[1:])
        if closed:
            d += " Z"
        parts.append('<path d="%s" %s />' % (d, style))
    parts.append("</svg>")
    return "\n".join(parts)


# --------------------------------------------------------------------------- #
# 7. Driver                                                                    #
# --------------------------------------------------------------------------- #


def process(path, eps=RDP_EPSILON, stroke_width=DEFAULT_STROKE_WIDTH):
    w, h, bpp, pixels, color_type, palette = decode_png(path)
    mask = to_mask(w, h, bpp, pixels, color_type, palette)
    skel = zhang_suen(mask, w, h)

    clusters, edges, loops = trace_skeleton(skel, w)

    # Prune skeleton barbs shorter than ~one stroke width. Real features (e.g.
    # arrowhead prongs) are far longer; corner/junction stubs are far shorter.
    edges = clean_graph(clusters, edges, min_spur=stroke_width)

    polylines, closed = [], []
    for a, b, pts in edges:
        simp = rdp(pts, eps)
        polylines.append(simp)
        closed.append(a == b)  # self-loop edge
    for pts in loops:
        simp = rdp(pts, eps)
        if simp[0] != simp[-1]:
            simp.append(simp[0])
        polylines.append(simp)
        closed.append(True)

    diag = {
        "endpoints": sum(1 for c in clusters
                         if _crossing_number(c[0], skel, w) == 1),
        "junctions": sum(1 for c in clusters
                         if _crossing_number(c[0], skel, w) >= 3 or len(c) > 1),
        "paths": len(polylines),
        "loops": len(loops),
    }
    return to_svg(polylines, closed, w, h, stroke_width), diag


def main():
    in_dir = sys.argv[1] if len(sys.argv) > 1 else "challenge_sample"
    out_dir = sys.argv[2] if len(sys.argv) > 2 else "output"
    os.makedirs(out_dir, exist_ok=True)
    pngs = sorted(glob.glob(os.path.join(in_dir, "*.png")))
    if not pngs:
        print("no PNGs in %s" % in_dir)
        return
    for path in pngs:
        name = os.path.splitext(os.path.basename(path))[0]
        svg, diag = process(path)
        out_path = os.path.join(out_dir, name + ".svg")
        with open(out_path, "w") as fh:
            fh.write(svg)
        print("%-24s -> %s  %s" % (name + ".png", out_path, diag))


if __name__ == "__main__":
    main()
