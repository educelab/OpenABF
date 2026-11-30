# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project

OpenABF is a header-only C++17 library of angle-based flattening (mesh parameterization) algorithms. Its only runtime dependency is Eigen3 (≥3.3; CMake prefers Eigen 5 when available). Do not add other runtime dependencies to public headers.

## Build & test

```shell
# Configure with tests + examples (GoogleTest is fetched via FetchContent)
cmake -G Ninja -S . -B build -DOPENABF_BUILD_TESTS=ON -DOPENABF_BUILD_EXAMPLES=ON -DOPENABF_MULTIHEADER=ON
cmake --build build

# All tests
ctest --test-dir build --output-on-failure

# One test binary (one per tests/src/Test*.cpp, named OpenABF_<File>)
ctest --test-dir build -R OpenABF_TestParameterization --output-on-failure

# One GoogleTest case
./build/bin/OpenABF_TestParameterization --gtest_filter='HLSCM.*'
```

- `OPENABF_MULTIHEADER=ON` builds against `include/` (what you're editing). With the default `OFF`, everything compiles against `single_include/`, so your edits won't be seen until the single header is regenerated. CI builds both variants with gcc and clang.
- New test files must be added to the `tests` list in `tests/CMakeLists.txt`. Shared mesh fixtures (`ConstructPyramid`, `ConstructGrid`, …) live in `tests/src/Utils.hpp`.
- Use `-DCMAKE_BUILD_TYPE=Release` when timing anything (e.g. `openabf_example_benchmark`).

## Required before committing

1. **Regenerate the single header** after any change in `include/OpenABF/`. CI fails if `single_include/OpenABF/OpenABF.hpp` is out of sync:
   ```shell
   python3 thirdparty/amalgamate/amalgamate.py -c single_include.json -s .
   ```
   Never edit `single_include/` by hand. A new header must be `#include`d from `include/OpenABF/OpenABF.hpp` (the amalgamation entry point) and added to `public_hdrs` in the root `CMakeLists.txt`.
2. **Format** with `git clang-format develop` (or `clang-format -i` on changed files in `include/ examples/ tests/`). CI uses clang-format 18 from Ubuntu apt; newer local versions can reflow differently.
3. **Conventional Commits** (`feat:`, `fix:`, `perf:`, `refactor:`, `test:`, `docs:`, `chore:`). PRs target `develop`.

## Architecture

**`HalfEdgeMesh<T, Dim, VertexTraits, EdgeTraits, FaceTraits>`** (`HalfEdgeMesh.hpp`) is the core data structure. Algorithms attach per-element state by mixing trait structs into the mesh's Vertex/Edge/Face types, so each algorithm declares the mesh type it needs:
- `DefaultEdgeTraits` carries `alpha`, the per-corner angle. This is the hand-off point between pipeline stages.
- `ABF.hpp` defines `ABFVertexTraits`/`ABFEdgeTraits`/`ABFFaceTraits` (Lagrange multipliers, weights, cached sin/cos) and `detail::ABF::Mesh<T>`. `ABFPlusPlus<T>::Mesh` is that type, and users typically pass it to the LSCM stage as `MeshType`.
- The mesh assumes a manifold surface **with a boundary** and consistent winding.

**Pipeline:** `ABFPlusPlus::Compute(mesh)` optimizes the `alpha` angles in place → `AngleBasedLSCM::Compute(mesh[, pins])` (or `HierarchicalLSCM`, same API) builds the LSCM system from `alpha`, *not* from 3D positions, and overwrites vertex `pos` with the 2D UVs. Running LSCM without ABF first gives plain vertex-based LSCM.

**Shared LSCM internals:** `detail/LSCMSystem.hpp` (`detail::lscm::BuildSystem`, `PinMap`, pin validation) is used by both `AngleBasedLSCM` and `HierarchicalLSCM`. `HierarchicalLSCM` builds a QEM-decimated hierarchy (`detail::hlscm`), solves on the coarsest level, and warm-starts each finer level. It falls back to a single solve below `set_min_coarse_vertices` and defaults to `ConjugateGradient`, while the others default to `SparseLU`.

**API conventions:** each algorithm class has a static `Compute(mesh, ...)` plus an instance `compute(mesh)` that uses configured settings (`set_*` setters). The `Solver` template parameter accepts any Eigen sparse solver. `AngleBasedLSCM` dispatches `LeastSquaresConjugateGradient` separately from normal-equation solvers. Errors are thrown as types from `Exceptions.hpp` (`SolverException`, `MeshException`).

**Multi-chart support:** `MeshMerge.hpp` (`MergeMeshes`) and `ChartPacking.hpp` (`PackCharts`, `PackOptions`, `PackResult`) handle flattening and packing several charts into one UV atlas. `MeshIO*.hpp` provides `ReadMesh`/`WriteMesh` used by the examples and tests.

## Style

The full guide is `conductor/code_styleguides/cpp.md`. Key points not enforced by clang-format:
- `PascalCase`: types, static methods (`Compute`, `New`), and free-function *algorithms* (`ComputeMeshAngles`). `lower_snake_case`: instance methods, setters (`set_max_iterations`), and free-function *utilities*. Private members use a trailing underscore.
- Some older code still uses camelCase (tracked in issue #94). Renames keep a `[[deprecated("...; will be removed in 3.0")]]` alias for the old name.
- Algorithms are templated on the scalar type. Internals go in `detail::` namespaces. No `using namespace` in headers. Public API gets `/** ... */` Doxygen comments, and citations go in `docs/citations.bib` (`\cite key`).
- Don't break public API without a major version bump.

## Conductor

`conductor/` holds project-planning artifacts (product, tech stack, workflow, and per-feature `tracks/<ID>/{spec,plan}.md`) managed by the `conductor:*` skills. The workflow in `conductor/workflow.md` is strict TDD: write failing tests first, and new algorithms need tests for correctness, edge cases, and numerical accuracy.
