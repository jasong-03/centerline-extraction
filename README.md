# Centerline (medial-axis) extraction

Turns a solid-black PNG icon into an SVG whose stroked paths trace the
**centerline** of the shape — the skeleton a person would draw with a pen —
instead of its outline.

```
python3 centerline.py [input_dir] [output_dir]
# defaults: ./challenge_sample  ->  ./output
```

No third-party libraries. The only PNG-decoding helper is the standard-library
`zlib`; every part of the medial-axis logic (binarization, thinning, graph
tracing, simplification, SVG emission) is hand-written in `centerline.py`.

## How I approached this

1. **Read the brief.** The goal is, for each PNG, an SVG whose paths follow the
   *centerline* (medial axis) of the shape, not its outline — turning a filled
   stroke back into the skeleton a person would draw with a pen.
2. **Studied both sample folders.** I looked at `challenge_sample/` (the 7 inputs
   — 1024×1024, solid black on white, 8-bit RGB) to understand the data, and at
   `challenge_sample_results/` (the reference SVGs) to learn the exact target
   format: `viewBox="0 0 1024 1024"`, stroked `<path fill="none">`,
   `stroke-width="45"`, round caps/joins, and how junctions are kept connected.
3. **Chose the method, then built it.** "Centerline of a filled shape" is the
   classic *skeletonization / medial-axis* problem. The standard, well-understood
   solution is **Zhang-Suen parallel thinning (1984)**; I re-read its deletion
   rules and implemented it — plus the graph-tracing and simplification around it
   — from scratch (no third-party code), so I can explain every line.

## Approach

The pipeline is one pass per image:

1. **Decode PNG → binary mask.** Parse the PNG chunks, `zlib.decompress` the
   IDAT stream, reverse the per-scanline filters (None/Sub/Up/Average/Paeth),
   then threshold luma: a dark pixel is part of the shape (`1`), white/background
   is `0`. The icons are all 1024×1024, 8-bit RGB.

2. **Thin to a 1-pixel skeleton — Zhang-Suen (1984).** This is a *parallel*
   thinning algorithm: each pass flags every deletable boundary pixel at once,
   then removes them, so the stroke erodes symmetrically from both sides toward
   its middle. A pixel is deletable only when all of these hold:
   - it has **2–6** foreground neighbours (it's on a boundary, not an isolated
     dot or a fully-interior pixel);
   - the 8-ring around it has **exactly one 0→1 transition** — i.e. removing it
     can't disconnect or punch a hole in the local neighbourhood;
   - a pair of **corner conditions** that *alternate* between the two
     sub-iterations, which is what keeps the skeleton centred instead of drifting
     to one side.

   Iterating until nothing changes yields a 1px-wide skeleton that preserves the
   shape's connectivity (its topology) — which is exactly what we need: the H
   stays two verticals + a crossbar joined at two T's; the ampersand keeps its
   loop and its self-crossing.

3. **Skeleton → graph.** Classify each skeleton pixel by its **crossing number**
   (the count of 0→1 transitions around its 8-ring): `1` = line end, `2` =
   pass-through, `≥3` = junction. Endpoints and junctions become graph nodes;
   the degree-2 chains between them are walked into edges (polylines).
   Node-less rings (e.g. the bowl of a hand-drawn O) are traced as closed loops.

4. **Clean the graph.** Two passes remove thinning artifacts:
   - **Prune spurs**: drop leaf branches shorter than one stroke width. Genuine
     features (arrowhead prongs) are far longer and survive; corner/junction
     stubs are far shorter and don't.
   - **Dissolve degree-2 nodes**: stitch any node left with exactly two edges
     back into one continuous path, so a curve that got nicked into fragments
     becomes a single smooth stroke again.

5. **Simplify & emit.** Ramer-Douglas-Peucker (ε≈2px, iterative) collapses each
   pixel-staircase polyline to a handful of points, then everything is written as
   stroked `<path fill="none">` elements with `stroke-width="45"`, round caps and
   round joins. Round joins are what make the separate strokes read as one shape
   where they meet at a junction.

### Why the crossing number is the key idea

The first version classified junctions by raw neighbour count and the K and the
ampersand broke: Zhang-Suen renders diagonals as "staircases" whose ordinary
pass-through pixels have **3** neighbours, so they looked like junctions. That
flooded the graph with hundreds of false junctions and the spur-pruner then
unravelled the fragmented diagonals from their tips. The crossing number fixes
this at the root: a staircase step has 3 neighbours but only **2** transitions
(two of those neighbours are adjacent to each other), so it's correctly seen as
a pass-through, not a junction. Junction counts dropped from ~100 to ~2 for the K
and the diagonals and the ampersand crossing came back intact.

## Why thinning, not the hinted perpendicular-midpoint method

The brief hints at "trace the contour → cast perpendiculars across the stroke →
connect midpoints". That works for a clean isolated stroke but breaks exactly
where this set is hard: at the ampersand's self-crossing and the 6's loop a
single contour has no well-defined "other side" to bisect, and at every
junction the perpendicular direction is ambiguous. Thinning sidesteps all of
that — it erodes the *filled region* itself, so loops, crossings and N-way
junctions fall out of one uniform process with their topology intact.

## Results

All 7 icons reproduce the reference topology. Each output path traces one edge
of the skeleton graph; paths meet at the junction points and round joins fuse
them:

| icon | output paths | topology captured |
|------|--------------|-------------------|
| letter_H | 5 | two verticals + crossbar, joined at two T-junctions |
| letter_K | 5 | stem + two diagonals at the junction |
| number_3 | 3 | two bowls + short middle-cusp branch (1 junction) |
| number_6 | 1 | bowl loop + tail, one junction |
| ampersand | 6 | top loop + self-crossing (4-way) + tail flourish |
| arrow-pointer | 1 | hollow outline → one closed centerline loop |
| arrow-turn-down-left | 3 | shaft + two arrowhead prongs at one junction |

### Verification (`test_centerline.py`)

Beyond eyeballing each render against the reference, an automated check asserts,
for all 7 icons:

- **valid output** — the SVG parses as XML, every path has ≥2 points, nothing
  falls outside the viewBox;
- **on the medial axis** — using a distance transform of the original mask
  (multi-source BFS from the background), *every* centerline point lands inside
  the shape and far from any edge. Across all icons: 0 points off-shape, worst
  point still ≥23px from an edge, and 0% of points hug an edge (<40% of the
  local half-width);
- **deterministic** — identical output across repeated runs.

All 7 pass. Run with `python3 test_centerline.py`.

## Where it diverges from the reference (and why)

- **Path structure.** The reference emits each stroke as hundreds of ~3px line
  segments plus separate junction-connector paths (`path-1000+`). I emit one
  RDP-simplified polyline per graph edge, meeting directly at the junction point,
  and let round joins fuse them. Same picture, far fewer points / smaller files,
  and the topology lives in the graph rather than in stitched fragments.

- **Smoothness.** The reference keeps the raw pixel skeleton, so its "straight"
  strokes wobble sub-pixel (the H's vertical drifts x≈176.6→177.6). Mine are
  RDP-straightened, so they're cleaner but very slightly less faithful to the
  exact pixel medial axis.

- **Free-end length.** Thinning erodes the *ends* of open strokes too, so
  centerlines can stop ~½ stroke-width short of the true tip (visible as a
  slightly shorter top hook on the 3). The reference shows the same tendency;
  where it extends a touch further, that's the gap.

- **Stroke width.** I use a constant `45` to match the reference. The true icon
  strokes are ~60–80px wide, so the centerline is intentionally thinner than the
  source — a stylistic choice the reference also makes.

## What I'd improve with more time

- **End extension**: extrapolate each open end back to the contour to undo
  thinning's end-shortening, so tips land exactly where the pen lifted.
- **Smoother curves**: either a distance-transform ridge skeleton (staircases
  much less than Zhang-Suen) or a Chaikin/Bézier fit, emitting `C`/`A` segments
  instead of polylines for compact, genuinely smooth output.
- **Junction geometry**: snap clustered near-junctions to a single computed
  intersection point for tighter joins (e.g. the arrowhead apex).
- **Per-glyph stroke width** from the distance transform (max distance to
  background ≈ half the true stroke width), instead of a constant.

## Files

- `centerline.py` — the whole pipeline (stdlib only).
- `test_centerline.py` — automated validity + medial-axis adherence checks.
- `output/*.svg` — generated centerline SVGs for the 7 sample icons.
- `challenge_sample/` — the input PNGs; `challenge_sample_results/` — the
  reference SVGs (included so the program and tests run out of the box).

## References

The core algorithms are standard, published methods — implemented from scratch
here (no third-party code), per the "build it yourself" rule:

- Zhang, T. Y. & Suen, C. Y. (1984). "A fast parallel algorithm for thinning
  digital patterns." *Communications of the ACM*, 27(3), 236–239.
- Douglas, D. & Peucker, T. (1973). "Algorithms for the reduction of the number
  of points required to represent a digitized line." *Cartographica*, 10(2).
- The crossing-number test for classifying skeleton pixels (endpoint /
  pass-through / junction) is a standard image-processing technique.
