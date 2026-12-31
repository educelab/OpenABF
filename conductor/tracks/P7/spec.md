# P7 — PackCharts wastes atlas area: shelf-wrap test and sqrt-area target width disagree on padding

## GitHub Issue
https://github.com/educelab/OpenABF/issues/104

## Summary
`PackCharts`'s default shelf-width heuristic and its shelf-wrap test account for
`padding` differently, so charts wrap to a new shelf earlier than the heuristic
intends. The layout stays valid and non-overlapping — this is not a correctness
bug — but it wastes atlas area, and at low chart counts a single premature wrap
turns a would-be square atlas into a narrow column. Introduced with F2 (#18,
PR #99).

Fix by replacing the estimated width with a search: choose the single shelf width
whose *finished*, padded atlas has the smallest longest side. An explicit
`opts.target_width` continues to override with today's semantics.

## Problem description
The target width is computed from **padded** chart areas
(`include/OpenABF/ChartPacking.hpp:336-342`):

```cpp
areaSum += (width[i] + pad) * (height[i] + pad);
targetWidth = std::sqrt(areaSum);
```

but the wrap test measures the **unpadded** right edge of the chart being placed
against a cursor that already starts at the perimeter inset `pad`
(`include/OpenABF/ChartPacking.hpp:358`):

```cpp
if (cursorX > pad and cursorX + width[i] > targetWidth) { /* wrap */ }
```

`sqrt(Σ (w+pad)(h+pad))` under-counts padding: a row of *k* charts spends *k+1*
horizontal gutters (the perimeter inset at both ends plus the interior ones), not
*k*. The estimate lands just below the width the charts actually need and the row
wraps early.

Worked for two 1 × 2 charts with `padding = 0.1`:

| step | value |
| ---- | ----- |
| `areaSum` | `2 × (1.1 × 2.1)` = 4.62 |
| `targetWidth` | `sqrt(4.62)` ≈ 2.149 |
| chart A at `cursorX = 0.1` | `0.1 + 1 = 1.1 ≤ 2.149` ✔ |
| cursor advances | `0.1 + 1 + 0.1 = 1.2` |
| chart B | `1.2 + 1 = 2.2 > 2.149` → **wrap** (by 0.05) |

Side by side the pair needs `pad + 1 + pad + 1 + pad` = 2.3 wide by
`pad + 2 + pad` = 2.2 tall (area 5.06, more than the estimated 4.62), giving an
almost exactly square atlas. Instead `examples/src/MultiChartFlatten.cpp` (two
charts ≈ 1 × 2 after bounding-box minimization, `padding = 0.1`,
`normalize = true`) reports a single stacked column:

```
Packed atlas extent: [0, 0] -> [0.27907, 1]     // 1.2 x 4.3 before normalization
```

## Why this matters
The wasted area is charged directly to the consumer as soon as the packed extent
is fit to a square texture — which is exactly what `opts.normalize` does, scaling
by `1 / max(atlasW, atlasH)`. For the two-chart example above the atlas occupies
`1.2 × 4.3 = 5.16` units inside a `4.3 × 4.3 = 18.5` square, a 28% fill; the
side-by-side layout fills `5.06 / 5.29` = 96% of its square. The effect is worst
at 2–4 charts and shrinks as chart count grows and rows fill.

## Approach — search for the best shelf width
In the default path, minimize `(max(W, H), W * H)` lexicographically over the
finished padded atlas, across all shelf layouts that keep the descending-height
chart order. The longest side comes first because it is what `normalize` divides
by and what a square texture pays for.

This has an exact, cheap solution:

1. For a given width limit, filling each shelf as far as possible gives the
   minimum height for this chart order, and widening the limit never increases
   that height.
2. "Does the layout fit in an S × S square?" is therefore monotone in S, so
   bisect on the limit to find the smallest S.
3. For the area tie-break, also bisect for the narrowest limit whose height still
   fits in S. Use it only if its area is strictly smaller; an exact tie keeps the
   wider limit, so the layout prefers fewer shelves.

Every candidate is measured with the real gutters, using the same wrap test and
arithmetic as the final layout, so no estimate/measurement mismatch remains. The
existing loop then wraps at the chosen width, whether searched or explicit.

**Superseded approach.** This spec originally compared the running atlas extent
for staying on the shelf against wrapping, chart by chart. Review of PR #110
showed that this closes early shelves while the atlas is still small: 100 unit
squares pack to 13 × 13 instead of 10 × 10, and every random set of 50 or more
charts tested came out larger than with the original heuristic.

Expected extents (`minimize_bounding_box = false`, `normalize = false`):

| charts | padding | current | after P7 |
| ------ | ------- | ------- | -------- |
| 2 × (1 × 2) | 0.1 | 1.2 × 4.3 | 2.3 × 2.2 |
| 3 × (1 × 2) | 0.1 | 2.3 × 4.3 | 3.4 × 2.2 |
| 4 × (1 × 1) | 0.5 | 3.5 × 3.5 | 3.5 × 3.5 (unchanged) |
| 6 × (1 × 1) | 0 | 2 × 3 | 3 × 2 |
| 9 × (1 × 1) | 0 | 3 × 3 | 3 × 3 (unchanged) |
| 100 × (1 × 1) | 0.1 | 10 × 13.3 | 11.1 × 11.1 |

## Acceptance Criteria
- [ ] With no `opts.target_width`, the layout minimizes the longest side, then the
      area, of the finished padded atlas over all shelf layouts that keep the
      descending-height order. The `sqrt(Σ (w+pad)(h+pad))` estimate is removed.
- [ ] A test compares the default layout with a brute-force search over every
      order-preserving shelf layout, for mixed chart sizes (n ≤ 8), with and
      without padding.
- [ ] Two 1 × 2 charts with `padding = 0.1` pack side by side to a 2.3 × 2.2
      extent (regression test for the reported case), and
      `examples/src/MultiChartFlatten.cpp` reports a near-square normalized
      extent instead of `[0, 0] -> [0.27907, 1]`.
- [ ] A test asserts the **default** layout's extents for 4, 6, 9, and 100 unit
      charts, with and without padding: 2 × 2, 3 × 2, 3 × 3, and 10 × 10 charts.
      Aspect ratio alone is not enough, since it does not detect empty space.
- [ ] Padding never causes a wrap that makes the finished atlas worse. It may
      still change the charts per shelf: four 1 × 2 charts fit best on one shelf
      at padding 0 (by tie-break) but on two at padding 0.1.
- [ ] An explicit `opts.target_width` still wraps exactly as documented today
      (both the no-wrap and wrap cases are pinned by tests), and a chart wider
      than the target is still placed alone at the start of a shelf rather than
      wrapping an empty shelf.
- [ ] All existing `ChartPacking` tests pass unmodified, including
      `PaddingSeparatesChartsInSingleRow` and `PaddingSurroundsChartsAtPerimeter`;
      `PaddingSurroundsChartsAtPerimeter` is confirmed to still span ≥ 2 shelves
      under the new layout (its comment states it exercises multiple shelves) —
      if the new layout puts its 5 charts in one row, the chart set is adjusted so
      the multi-shelf perimeter margins remain covered.
- [ ] `PackOptions::target_width` Doxygen no longer documents a `sqrt(total area)`
      default and instead describes the searched shelf width and the override's
      exact (unpadded right edge vs. `target_width`) semantics; `padding` docs
      remain accurate.
- [ ] `PackCharts`'s `@par Complexity` docs cover the width search: each pass is
      `O(n)`, and the number of passes is bounded by the scalar type's precision.
- [ ] `git clang-format` clean; single header regenerated via
      `thirdparty/amalgamate/amalgamate.py`.

## Out of Scope
- Changing the semantics of an explicit `opts.target_width` (it keeps measuring
  the unpadded right edge against the given width; only its documentation is
  clarified).
- Direction 1 from #104 (repairing the sqrt-area estimate's gutter budget) — the
  width search measures real extents, so no estimate is needed.
- Replacing shelf packing with skyline/MaxRects-style placement, or changing the
  descending-height chart ordering.
- Packing-efficiency or fill-ratio reporting in the examples or benchmarks.
- Per-chart scaling; `normalize` remains a single global uniform scale.

## Dependencies
- **F2 (#18, PR #99) must merge first** — `include/OpenABF/ChartPacking.hpp` and
  its tests land there. Work starts from `develop` after that merge, not from the
  `f2-multi-chart-packing` branch.
- The `extract_connected_components` BFS fix (#103) also rode on PR #99 —
  it shipped as F2 Phase 8 — but is otherwise independent of P7.
