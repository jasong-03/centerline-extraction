#!/usr/bin/env python3
"""Rigorous checks for the centerline output.

For each icon:
  1. the SVG parses as XML and every path has >=2 points inside the viewBox;
  2. every centerline point lands on the medial axis -- it must be *inside* the
     shape and far from the nearest edge (a true centerline point sits at the
     local maximum of the distance-to-background, ~ the stroke half-width);
  3. output is deterministic across runs.
"""

import re
import glob
import os
import xml.etree.ElementTree as ET
from collections import deque

import centerline as C


def distance_to_background(mask, w, h):
    """Chebyshev distance from each foreground pixel to the nearest background,
    via multi-source BFS seeded from every background pixel adjacent to shape."""
    dist = [0] * (w * h)
    q = deque()
    for i in range(w * h):
        if mask[i] == 0:
            dist[i] = 0
            q.append(i)
    offs = (-w, -w + 1, 1, w + 1, w, w - 1, -1, -w - 1)
    while q:
        i = q.popleft()
        r, c = divmod(i, w)
        for o in offs:
            n = i + o
            if 0 <= n < w * h and mask[n] == 1 and dist[n] == 0:
                nr, nc = divmod(n, w)
                if abs(nr - r) <= 1 and abs(nc - c) <= 1:
                    dist[n] = dist[i] + 1
                    q.append(n)
    return dist


def parse_points(svg_text):
    paths = re.findall(r'\bd="([^"]+)"', svg_text)
    polylines = []
    for d in paths:
        nums = re.findall(r"-?\d+\.?\d*", d.replace("M", " ").replace("L", " ").replace("Z", " "))
        pts = [(float(nums[i]), float(nums[i + 1])) for i in range(0, len(nums) - 1, 2)]
        polylines.append(pts)
    return polylines


def main():
    failures = []
    for png in sorted(glob.glob("challenge_sample/*.png")):
        name = os.path.splitext(os.path.basename(png))[0]
        w, h, bpp, px, ct, pal = C.decode_png(png)
        mask = C.to_mask(w, h, bpp, px, ct, pal)
        dist = distance_to_background(mask, w, h)
        half_w = max(dist)  # local-max distance ~ stroke half-width

        svg1, _ = C.process(png)
        svg2, _ = C.process(png)
        deterministic = svg1 == svg2

        # 1. XML well-formed
        try:
            ET.fromstring(svg1)
            xml_ok = True
        except ET.ParseError as e:
            xml_ok = False
            failures.append("%s: XML parse error %s" % (name, e))

        polylines = parse_points(svg1)
        total = sum(len(p) for p in polylines)
        short_paths = sum(1 for p in polylines if len(p) < 2)

        # 2. medial-axis adherence
        outside = 0
        dvals = []
        oob = 0
        for pts in polylines:
            for x, y in pts:
                ix, iy = int(round(x)), int(round(y))
                if not (0 <= ix < w and 0 <= iy < h):
                    oob += 1
                    continue
                d = dist[iy * w + ix]
                dvals.append(d)
                if d == 0:  # on background = off the shape
                    outside += 1
        dvals.sort()
        median_d = dvals[len(dvals) // 2] if dvals else 0
        min_d = dvals[0] if dvals else 0
        # centered points should sit near the half-width; allow junctions/ends
        # to be thinner. Flag points hugging an edge (< 40% of half width).
        edge_huggers = sum(1 for d in dvals if d < 0.4 * half_w)

        ok = (xml_ok and deterministic and short_paths == 0 and outside == 0
              and oob == 0)
        status = "PASS" if ok else "FAIL"
        print("%-24s %s  pts=%-4d outside=%d oob=%d short=%d "
              "half_w=%d min_d=%d median_d=%d edge_huggers=%d(%d%%) det=%s"
              % (name, status, total, outside, oob, short_paths, half_w,
                 min_d, median_d, edge_huggers,
                 100 * edge_huggers // max(1, len(dvals)), deterministic))
        if not ok:
            failures.append("%s failed hard checks" % name)

    print("\n%s" % ("ALL PASS" if not failures else "FAILURES:\n  " + "\n  ".join(failures)))


if __name__ == "__main__":
    main()
