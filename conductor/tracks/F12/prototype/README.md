# F12 prototype

Standalone programs used to find and fix the overlap in `w55_s00.obj` (a
vc_render output, not in this repo). They are reference code for F12, not
library code. They read and write OBJ files directly, assume one UV per vertex
(`vt` index == `v` index), and do all geometry in texture-pixel space.

| File | Purpose |
|---|---|
| `uvcommon.hpp` | OBJ loading, boundary loops, segment grid, crossing/flip counts, OBJ `vt` rewrite, angle-change metric |
| `uvcheck.cpp` | Injectivity checker: flipped faces + boundary self-crossings, optional SVG |
| `uvrepair.cpp` | Local repair: frozen half-plane constraints + ARAP on a k-ring patch |
| `uvrelax.cpp` | Relaxation: symmetric Dirichlet + IPC boundary barrier, flip/crossing-safe line search |
| `uvplot.cpp` | PNG rasterizer (coverage/overlap view and angle-change heatmap). Needs zlib |

## Build

```shell
EIGEN=-I/opt/homebrew/include/eigen3
c++ -std=c++17 -O2 -o uvcheck  uvcheck.cpp
c++ -std=c++17 -O2 $EIGEN -o uvrepair uvrepair.cpp
c++ -std=c++17 -O2 $EIGEN -o uvrelax  uvrelax.cpp
c++ -std=c++17 -O2 -o uvplot   uvplot.cpp -lz
```

## Run (w55_s00, texture 20514×7587 px)

```shell
O=w55_s00.obj
./uvcheck  $O
./uvrepair $O w55_s00_repaired.obj 40 0.5 10 10 20514 7587
./uvrelax  $O w55_s00_repaired.obj w55_s00_relaxed.obj 20514 7587 60 0.5 1 3000
./uvcheck  w55_s00_relaxed.obj

V="full:- crack:2050,2800,3700,3650 mid:2780,3100,2940,3260 corner:2972,2925,3092,3045"
./uvplot - $O                    plots/0_original 20514 7587 1800 ${=V}   # zsh: ${=V}
./uvplot $O w55_s00_repaired.obj plots/1_repaired 20514 7587 1800 ${=V}
./uvplot $O w55_s00_relaxed.obj  plots/2_relaxed  20514 7587 1800 ${=V}
```

## Results

Angle change is the max corner-angle change per face against the original
LSCM layout. h = mean boundary edge = 6.96 px.

| Stage | Crossings | Flipped | Faces >5° / >15° / >30° | Worst | Max move |
|---|---|---|---|---|---|
| Original | 4 | 0 | – | – | – |
| Repaired | 0 | 0 | 447 / 14 / 4 | 56.2° | 26 px |
| Relaxed | 0 | 0 | 19 / 0 / 0 | 8.6° | 27.4 px |

Relax patch: 48,126 free vertices, 96,320 faces, 655 boundary segments;
973 iterations, ~8 s (plus ~5 s OBJ I/O).

## Known issues

- The barrier (ε = 0.5h ≈ 3.5 px) opens the crack into a slit ≥1.5 px wide
  wherever the two sides came within ε, including where LSCM had them touching.
- The relax patch has a hard fixed edge, which shows as a faint seam
  (1–2°) in the angle-change heatmap.
- `uvrepair` is a heuristic: parameters (rings, margin, weight, R) were swept
  by hand for this mesh. In pixel space the old defaults left 4 flipped faces.
- Working in normalized UV space distorts shapes when the texture isn't
  square; pass the texture size as `sx sy`.
