#pragma once

/** @file */

#include <array>
#include <cmath>
#include <cstddef>
#include <type_traits>
#include <vector>

#include "OpenABF/detail/LayoutBoundary.hpp"

namespace OpenABF
{

/** @brief Two boundary edges that pass through each other in a layout */
struct BoundaryCrossing {
    /** @brief End vertex indices of the first boundary edge */
    std::array<std::size_t, 2> first;
    /** @brief End vertex indices of the second boundary edge */
    std::array<std::size_t, 2> second;
};

/** @brief Result of CheckInjectivity */
struct InjectivityResult {
    /** @brief Faces wound against the majority of their chart */
    std::vector<std::size_t> flipped_faces;
    /** @brief Faces with exactly zero area, or with a coordinate that isn't finite */
    std::vector<std::size_t> degenerate_faces;
    /** @brief Pairs of boundary edges of the same chart that cross */
    std::vector<BoundaryCrossing> crossings;
    /**
     * @brief Boundary loops that are wound like an outer boundary but aren't
     * one, each identified by one of its vertices
     */
    std::vector<std::size_t> inverted_loops;
    /** @brief Number of boundary loops in the mesh */
    std::size_t num_boundary_loops{0};

    /** @brief True if the layout has none of the defects above */
    [[nodiscard]] auto is_injective() const -> bool
    {
        return flipped_faces.empty() and degenerate_faces.empty() and crossings.empty() and
               inverted_loops.empty();
    }
};

/**
 * @brief Check whether a flattened mesh overlaps itself
 *
 * Reads the layout from `pos[0]`, `pos[1]` of each vertex. A chart is free of
 * overlap exactly when:
 * - every face has the same winding,
 * - no two boundary edges cross, and
 * - one boundary loop is the outer boundary and every other loop is a hole.
 *
 * The first condition alone is not enough. Two distant parts of a chart can
 * lie on top of each other while every triangle is still the right way round,
 * and that case only shows up as a crossing of the boundary.
 *
 * Boundary edges that touch or run along each other without passing through
 * are not crossings. A boundary that passes through itself along a stretch
 * where it runs exactly along itself is not detected either. Tests use exact
 * floating-point comparisons with no tolerance. Boundary edges are found with
 * a grid hash, so the check runs in roughly linear time.
 *
 * Each connected component is its own chart, with its own winding and outer
 * boundary, and is checked on its own. Overlap between separate charts is not
 * checked, since placing charts is the job of packing.
 *
 * @throws MeshException if a face is not a triangle
 */
template <class MeshPtr>
auto CheckInjectivity(const MeshPtr& mesh) -> InjectivityResult
{
    using T = typename std::remove_reference_t<decltype(*mesh)>::type;
    namespace dl = detail::layout;

    InjectivityResult result;
    const auto layout = dl::ExtractLayout(mesh);
    const auto& uv = layout.uv;
    result.num_boundary_loops = layout.num_loops();

    // Faces, each judged against the winding of its own chart
    const auto winding = layout.chart_orientations();
    for (std::size_t f = 0; f < layout.faces.size(); ++f) {
        const auto& t = layout.faces[f];
        const auto area = winding[layout.face_chart(f)] * dl::Orient(uv[t[0]], uv[t[1]], uv[t[2]]);
        if (not std::isfinite(area) or area == T(0)) {
            result.degenerate_faces.push_back(f);
        } else if (area < T(0)) {
            result.flipped_faces.push_back(f);
        }
    }

    // Boundary crossings
    for (const auto& [i, j] : dl::FindCrossings(layout)) {
        const auto& s = layout.segments[i];
        const auto& t = layout.segments[j];
        result.crossings.push_back({{s.a, s.b}, {t.a, t.b}});
    }

    // Loops run against the faces, so an outer loop's enclosed area has the
    // opposite sign and a hole's has the same sign. Keep the largest
    // outer-wound loop of each chart and report the rest.
    std::vector<T> outerArea(layout.num_charts, T(0));
    std::vector<std::size_t> outerLoop(layout.num_charts, dl::kNone);
    for (std::size_t l = 0; l < layout.num_loops(); ++l) {
        T area{0};
        for (auto i = layout.loop_start[l]; i < layout.loop_start[l + 1]; ++i) {
            const auto& a = uv[layout.segments[i].a];
            const auto& b = uv[layout.segments[i].b];
            area += a[0] * b[1] - b[0] * a[1];
        }
        const auto chart = layout.segments[layout.loop_start[l]].chart;
        area *= -winding[chart];
        if (not(area > T(0))) {
            continue;
        }
        auto inverted = l;
        if (outerLoop[chart] == dl::kNone or area > outerArea[chart]) {
            inverted = outerLoop[chart];
            outerLoop[chart] = l;
            outerArea[chart] = area;
        }
        if (inverted != dl::kNone) {
            result.inverted_loops.push_back(layout.segments[layout.loop_start[inverted]].a);
        }
    }

    return result;
}

}  // namespace OpenABF
