# F12 Implementation Plan

Bring the prototype in [`prototype/`](./prototype/README.md) into the library
in three layers: check, relax, repair. Relax comes before repair because it
has the guarantee and repair hands off to it. Tests come first in every phase
(strict TDD, see `conductor/workflow.md`).

## Phase 0: Prototype import
- [x] 0.1 Copy prototype sources and results into `prototype/`
- [x] 0.2 Write spec.md and plan.md
- [x] 0.3 Open a GitHub issue and link it in spec.md, metadata.json and tracks.md

## Phase 1: Design
- [x] 1.1 Choose the reference shape: pre-repair UV snapshot, 3D corner
          angles and edge lengths, or ABF `alpha`. Record the choice in spec.md
- [x] 1.2 Choose the mesh requirements and API shape. Decide whether this is
          free functions or algorithm classes with `Compute`/`compute` and
          `set_*`, which mesh types are accepted, how the patch and seed
          vertices are passed, and how repair reports failure
- [x] 1.3 Choose header layout, e.g. `UVInjectivity.hpp` plus
          `detail/Injectivity*.hpp`. Plan for F5 (H-SLIM) to reuse the
          symmetric Dirichlet code and the flip-free step bound
- [x] 1.4 Check that the certificate (positive faces and no boundary
          crossings) holds for charts with holes. If not, add the missing
          check, such as hole loops being inside the outer loop

## Phase 2: Injectivity checker
- [x] 2.1 Test fixtures in `tests/src/Utils.hpp`. Each is a flattened grid
          with its UVs set by hand:
  - a clean layout
  - one flipped face
  - a crack whose two sides overlap
  - a strip bent past 360° so its ends overlap
  - a chart with a hole
- [x] 2.2 Failing tests:
  - flip count
  - crossing count and the segment pairs involved
  - adjacent segments that share an endpoint are not counted
  - collinear or touching segments that don't cross are not counted
  - degenerate (zero-area) faces are counted separately
  - float and double
- [x] 2.3 Implement the boundary loops, segment grid hash and exact crossing
          test, and add the result to the public header
- [x] 2.4 Phase checkpoint: ctest, examples, API review

## Phase 3: Barrier relaxation
- [x] 3.1 Failing tests:
  - finite-difference check of the energy gradient, covering both the
    symmetric Dirichlet term and the barrier
  - the step bound keeps every face determinant positive
  - an already-undistorted layout stays put (no-op)
  - a disturbed layout gets closer to the reference
  - a layout whose crack sides nearly touch never gets a crossing or a flip
  - vertices outside the patch don't move
- [x] 3.2 Implement in `detail::`:
  - the symmetric Dirichlet energy and gradient against the reference shape
  - the IPC barrier over vertex–segment pairs, skipping incident segments
    and those within 2 steps along the loop
  - the cotangent-Laplacian preconditioner
  - the step bound (the smallest positive root of each face's determinant
    quadratic, and no move larger than ε/2)
  - an Armijo line search that also rejects any step creating a crossing
- [x] 3.3 Public API: settings for patch rings, ε (as a fraction of h), κ,
          and the iteration and stall limits
- [x] 3.4 Tune the two known issues, and record the chosen defaults in spec.md:
  - the slit width set by ε
  - the seam at the patch edge (try fading the patch toward its edge)
- [x] 3.5 Phase checkpoint

## Phase 4: Local repair
- [x] 4.1 Failing tests:
  - the crack and bent-strip fixtures come out with 0 crossings and 0 flips
  - an overlap-free input is returned unchanged
  - repair that can't succeed (e.g. too few rings) reports failure
- [x] 4.2 Implement the prototype's steps:
  - find exactly overlapping boundary vertices with a point-in-face test
  - freeze midline half-planes taken from the original layout
  - apply soft constraints that stay on once added
  - run ARAP local/global on the k-ring patch, clamping cot weights
  - add a new plane for any vertex that still crosses
- [x] 4.3 Express the repair settings (rings, margin, weight, R) in units of
          h, and document them
- [x] 4.4 Phase checkpoint

## Phase 5: Integration and docs
- [x] 5.1 Add a convenience function that runs check, then repair, then relax
          on the region that moved
- [x] 5.2 Add an example program, e.g. `examples/src/RepairOverlap.cpp`. It
          reads a flattened mesh with `ReadMesh`, prints check results
          before and after, and writes the repaired mesh with `WriteMesh`
- [x] 5.3 Run the example on w55_s00 and confirm it matches the prototype
          results. Record the timing in a Release build
- [x] 5.4 Add Doxygen comments, `docs/citations.bib` entries, and the new
          header to `OpenABF.hpp` and to `public_hdrs`. Then regenerate the
          single header and run clang-format
- [x] 5.5 Final checkpoint, then open a PR into `develop`
