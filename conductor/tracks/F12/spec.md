# F12 — Detect and repair UV overlap (injectivity check, local repair, barrier relaxation)

## GitHub Issue
[#105](https://github.com/educelab/OpenABF/issues/105)

## Summary
ABF++/LSCM can produce a layout where every triangle has positive area but
distant parts of one chart's boundary overlap. The typical case is the two
sides of a crack or narrow slit landing on top of each other. OpenABF has no
way to detect this, so the output looks fine until a texture is baked across
the overlap.

This track adds three pieces to the library:

1. a checker that reports flipped faces and boundary self-crossings
2. a local repair that pulls an overlapping region apart
3. a relaxation that restores the original triangle shapes without letting
   the layout flip or overlap again

A prototype of all three lives in [`prototype/`](./prototype/README.md).

## Motivation
Found in `w55_s00.obj`, a vc_render scroll segment with a 20514×7587 px
texture. LSCM left 4 boundary crossings along an interior crack and no flipped
faces. Users of this library flatten 2D surfaces embedded in 3D. They want to
keep the ABF++/LSCM result and its natural boundary, so a fixed-boundary
method (e.g. Tutte) or a global re-solve from scratch is not acceptable. The
fix has to be local and stay close to the LSCM shapes.

## Background
- **Overlap types.**
  - Between charts: already ruled out, because `PackCharts` places charts in
    non-overlapping boxes.
  - Flipped triangles: a local defect.
  - Boundary overlap: all triangles are positive, but the boundary crosses
    itself. This is a global defect.
- **Certificate.** For a disk-topology chart, the layout is injective if all
  face areas are positive (consistently oriented) and no two boundary
  segments cross. This follows from a degree/winding argument. The checker
  verifies exactly these two conditions.
- **Relaxation keeps a valid start valid.**
  - Symmetric Dirichlet energy blows up as a triangle's area approaches 0.
  - An IPC-style log barrier blows up as a boundary vertex approaches a
    non-adjacent boundary segment.
  - The step size is capped below the first root of each face's determinant,
    and the line search rejects any step that creates a crossing.
  - Together these mean that an overlap-free start stays overlap-free
    (Smith & Schaefer 2015; Li et al. 2020).
- **Repair is heuristic.** Getting from an overlapping layout to an
  overlap-free one has no guarantee.
  - The prototype freezes half-plane constraints at the midline between the
    two overlapping sides, measured in the original layout.
  - It then runs ARAP local/global on a k-ring patch with soft constraints,
    and adds a new plane for any vertex that still crosses.
  - It worked on w55_s00 after a hand parameter sweep.

## Acceptance Criteria
- [ ] Checker
  - [ ] Public free function reports flipped faces and boundary self-crossings
        for a flattened mesh
  - [ ] Handles multiple boundary loops (holes)
  - [ ] Runs in roughly O(n) for typical layouts (grid hash)
- [ ] Relaxation
  - [ ] Public algorithm takes an overlap-free layout plus a reference shape
        and lowers distortion
  - [ ] Never produces a flipped face or a boundary crossing
  - [ ] Restricted to a patch around a given vertex set
- [ ] Repair
  - [ ] Public algorithm turns the synthetic overlap fixtures into
        overlap-free layouts (0 crossings, 0 flips)
  - [ ] Reports failure through a status or exception rather than returning
        an overlapping layout silently
- [ ] Combined pipeline (check → repair → relax)
  - [ ] Reproduces the prototype's w55_s00 result: 0 crossings, 0 flips,
        worst angle change ≤ ~10°
  - [ ] Checked by an example program, not by a unit test (the mesh is not
        in the repo)
- [ ] Tests, docs and build
  - [ ] Tests follow strict TDD and cover correctness, edge cases and
        numerical accuracy, including a finite-difference gradient check
  - [ ] Doxygen comments on the public API
  - [ ] Citations added to `docs/citations.bib`
  - [ ] Single header regenerated
  - [ ] Only runtime dependency is Eigen

## Design Decisions (Phase 1)

### Reference shape (1.1)
Pre-repair UV shapes, stored as a light per-face record rather than a second
UV copy or mesh clone:

- `detail::distortion::ReferenceShapes<T>` holds, per face, the inverse 2×2
  edge matrix of the reference triangle and its area.
- It is captured from a mesh's current `pos`. Each triangle is laid out
  isometrically in its own plane, so the same capture works for a 2D layout
  and for 3D positions. F5 can reuse it for isometric references.
- Repair and the pipeline capture it from the input layout before moving
  anything. Relaxation takes it as an argument.
- Rejected: 3D angles and lengths (pulls the patch toward isometry while the
  rest of the chart keeps LSCM's scale, so the fix is no longer local) and
  ABF `alpha` (no scale, needs an ABF mesh type, and an untouched layout is
  not a no-op).

### API (1.2)
All entry points are templated on `MeshType` (any `HalfEdgeMesh`
specialization with `Dim >= 2`) and read and write UVs in `pos[0]`, `pos[1]`.
The mesh must be a single chart: manifold, with a boundary, consistent
winding.

- `CheckInjectivity(mesh) -> InjectivityResult` — free function, like
  `PackCharts`. The result lists flipped faces, degenerate faces, crossing
  boundary segment pairs, and inverted boundary loops, plus `is_injective()`.
- `BarrierRelaxation<T, MeshType>` — algorithm class with static `Compute`,
  instance `compute`, and `set_*`. Takes the mesh, the reference shapes, and
  seed vertex indices. The patch is the seeds grown by `rings`.
- `OverlapRepair<T, MeshType>` — same class conventions. Returns a
  `RepairResult` (success flag, iterations, remaining crossings and flips,
  moved vertex indices).
- `RepairOverlaps(mesh)` — convenience free function: check, repair, then
  relax around the vertices repair moved.
- **Failure.** Repair that cannot reach 0 crossings and 0 flips restores the
  input UVs and returns `success == false`. It does not throw, because
  failure is an expected outcome of a heuristic. Solver and mesh errors still
  throw `SolverException` / `MeshException`.
- Distances (barrier ε, repair margin and radius) are given as fractions of
  h, the mean boundary edge length of the layout.

### Header layout (1.3)
| Header | Contents |
|---|---|
| `Injectivity.hpp` | `CheckInjectivity`, `InjectivityResult` |
| `BarrierRelaxation.hpp` | `BarrierRelaxation` |
| `OverlapRepair.hpp` | `OverlapRepair`, `RepairResult`, `RepairOverlaps` |
| `detail/LayoutBoundary.hpp` | boundary loops and segments, segment grid hash, orientation and crossing predicates, k-ring patch |
| `detail/SymmetricDirichlet.hpp` | `ReferenceShapes`, symmetric Dirichlet energy and gradient, flip-free step bound |

`detail/SymmetricDirichlet.hpp` has no dependency on the boundary or barrier
code, so F5 (H-SLIM) can include it alone.

### Certificate with holes (1.4)
Positive faces plus no boundary crossings is **not** enough once the chart
has holes. A hole loop can be mapped with the same orientation as the outer
loop, so the region inside it is covered twice, with every face still
positive (a branch point at an interior vertex absorbs the extra turning).

- Degree argument: with all faces positive, the number of preimages of a
  point off the boundary equals the sum of the boundary loops' winding
  numbers around it. Injective means that sum is 0 or 1 everywhere.
- With simple, mutually non-crossing loops this holds exactly when one loop
  (the outer) is oriented with the faces and every other loop is oriented
  against them. Holes nested in each other or outside the outer loop would
  give a negative count, which positive faces already rule out.
- Added check: the signed area enclosed by each loop. Any loop beyond the
  first that is oriented with the faces is reported as an inverted loop.
- The argument is per chart. A mesh holding several components must be
  checked one chart at a time, since one chart nested inside another crosses
  no boundary.
- Crossing test: proper crossings, plus a boundary vertex lying exactly on
  another segment's interior with its two neighbours on opposite sides.
  Segments that only touch or overlap collinearly are not crossings.

## Dependencies
- Existing:
  - `HalfEdgeMesh` (boundary traversal, vertex/face adjacency)
  - `AngleBasedLSCM`/`HierarchicalLSCM` output (UVs in `pos`)
  - `DefaultEdgeTraits::alpha` (a possible reference shape)
- Related:
  - **F5 (H-SLIM).** Shares the symmetric Dirichlet energy and flip-free line
    search. Factor them so F5 can reuse them.
  - **B9 (#100).** Chart splitting is the fallback when repair fails, and it
    needs seam-vertex identity.

## Out of Scope
- Overlap between charts (`PackCharts` already prevents it).
- Global methods: SLIM/H-SLIM (F5), scaffolding (Jiang et al. 2017), and
  re-solving from Tutte.
- Splitting a chart automatically when repair fails (needs B9).
- Integrating with vc_render or other consumers, including its normalized
  anisotropic UVs. Callers pass UVs in metric space.
- The PNG plotting tool (`uvplot`). It stays a prototype-only dev aid.

## Technical Notes
- **Reference shape.** The prototype uses the LSCM layout before repair.
  Options for the library:
  - a UV snapshot taken before repair
  - corner angles plus 3D edge lengths
  - ABF `alpha`

  Decided in Phase 1: per-face shapes captured from the pre-repair layout
  (see Design Decisions).
- **Metric space.** Distances (barrier ε, repair margin) are scaled by the
  mean boundary edge length h, so they don't depend on units. The prototype
  showed that working in non-uniformly scaled UV space distorts the result.
- **Solvers.**
  - Relaxation preconditions with the cotangent Laplacian, prefactored once
    with `SimplicialLDLT`.
  - Repair solves an ARAP global step on the patch.
  - Both follow the library's `Solver` template convention where that fits.
- **Tuning left open.**
  - The barrier ε (0.5h) opens touching crack sides into a slit at least
    1.5 px wide.
  - The relax patch has a hard fixed edge, which leaves a 1–2° seam.
  - Consider a smaller ε, and a weight that fades the patch toward its edge.
- **Prototype parameters for w55_s00.**
  - Repair: rings 40, margin 0.5h, weight 10, R 10h.
  - Relax: rings 60, ε 0.5h, κ 1.

## References
- Smith & Schaefer 2015, *Bijective Parameterization with Free Boundaries*
- Li et al. 2020, *Incremental Potential Contact* (barrier form)
- Rabinovich et al. 2017, *Scalable Locally Injective Mappings*
- Liu et al. 2008, *A Local/Global Approach to Mesh Parameterization* (ARAP)
- Jiang et al. 2017, *Simplicial Complex Augmentation Framework for Bijective Maps*
