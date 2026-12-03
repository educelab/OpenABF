#pragma once

/** @file */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

#include <Eigen/SparseCholesky>
#include <Eigen/SparseCore>

#include "OpenABF/BarrierRelaxation.hpp"
#include "OpenABF/Exceptions.hpp"
#include "OpenABF/HalfEdgeMesh.hpp"
#include "OpenABF/detail/LayoutBoundary.hpp"
#include "OpenABF/detail/SymmetricDirichlet.hpp"

namespace OpenABF
{

/** @brief Outcome of an OverlapRepair run */
struct RepairResult {
    /**
     * @brief True if the layout written back has no boundary crossings and
     * no flipped faces in the repaired region
     *
     * When false, the mesh holds the layout it was given.
     */
    bool success{false};
    /** @brief Number of repair iterations run */
    std::size_t iterations{0};
    /** @brief Boundary crossings left in the last layout tried */
    std::size_t crossings{0};
    /** @brief Flipped faces in the repaired region of the last layout tried */
    std::size_t flipped_faces{0};
    /** @brief Vertices whose position changed. Empty on failure. */
    std::vector<std::size_t> moved_vertices;
};

/**
 * @brief Pull apart the parts of a layout that overlap
 *
 * Flattening can leave a layout in which every triangle is the right way
 * round but two distant stretches of the boundary lie on top of each other,
 * most often the two sides of a crack. This class separates them while moving
 * as little of the layout as it can.
 *
 * The method is a heuristic:
 * - Each boundary vertex in the overlap is given a line it must stay behind:
 *   the midline between it and the stretch of boundary facing it, measured
 *   in the layout as given.
 * - An as-rigid-as-possible solve \cite liu2008local moves a patch of the
 *   mesh around those vertices so the constraints are met while the patch's
 *   triangles keep their shapes as well as they can.
 * - Constraints stay on once they have been needed, and any boundary edges
 *   that still cross are given new constraints directly.
 *
 * There is no guarantee that it finds an overlap-free layout. When it
 * doesn't, the result says so and the mesh is left as it was. Flipped faces
 * are not repaired, and ones outside the repaired region are ignored. Each
 * chart of a mesh is repaired on its own; charts lying on top of each other
 * are not overlap.
 *
 * The layout is read from and written to `pos[0]`, `pos[1]`. Follow a
 * successful repair with BarrierRelaxation to remove most of the distortion
 * the repair adds, or use RepairOverlaps() to do both.
 *
 * @tparam T Floating-point type
 * @tparam MeshType HalfEdgeMesh type. Faces must be triangles.
 * @tparam Solver Eigen sparse solver for a symmetric positive-definite system
 */
template <typename T, class MeshType = HalfEdgeMesh<T>,
          class Solver = Eigen::SimplicialLDLT<Eigen::SparseMatrix<T>>>
class OverlapRepair
{
public:
    /** @brief Mesh type alias */
    using Mesh = MeshType;
    /** @brief Reference shape type */
    using Reference = ReferenceShapes<T>;

    /**
     * @brief Set the patch size, in edges from the constrained vertices
     *
     * A vertex may move if it is fewer than `rings` edges from a constrained
     * boundary vertex. A larger patch spreads the correction over more
     * triangles.
     */
    void set_rings(std::size_t rings) { rings_ = rings; }
    /** @brief Patch size, in edges from the constrained vertices */
    [[nodiscard]] auto rings() const -> std::size_t { return rings_; }

    /**
     * @brief Set the gap to open between overlapping sides, as a fraction of
     * the mean boundary edge length of the chart it applies to
     *
     * @throws std::invalid_argument if not positive
     */
    void set_margin(T margin)
    {
        if (not(margin > T(0))) {
            throw std::invalid_argument("Margin must be positive");
        }
        margin_ = margin;
    }
    /** @brief Gap opened between overlapping sides, in mean boundary edges */
    [[nodiscard]] auto margin() const -> T { return margin_; }

    /**
     * @brief Set the strength of the constraints relative to shape
     * preservation
     *
     * Higher values separate the overlap in fewer iterations but distort the
     * triangles next to the boundary more.
     *
     * @throws std::invalid_argument if not positive
     */
    void set_weight(T weight)
    {
        if (not(weight > T(0))) {
            throw std::invalid_argument("Weight must be positive");
        }
        weight_ = weight;
    }
    /** @brief Strength of the constraints relative to shape preservation */
    [[nodiscard]] auto weight() const -> T { return weight_; }

    /**
     * @brief Set how far to look for the facing side of an overlap, as a
     * multiple of the mean boundary edge length of the chart it applies to
     *
     * Must be larger than the deepest overlap to be repaired.
     *
     * @throws std::invalid_argument if not positive
     */
    void set_search_radius(T radius)
    {
        if (not(radius > T(0))) {
            throw std::invalid_argument("Search radius must be positive");
        }
        search_radius_ = radius;
    }
    /** @brief Search distance for the facing side, in mean boundary edges */
    [[nodiscard]] auto search_radius() const -> T { return search_radius_; }

    /** @brief Set the maximum number of repair iterations */
    void set_max_iterations(std::size_t iterations) { max_iterations_ = iterations; }
    /** @brief Maximum number of repair iterations */
    [[nodiscard]] auto max_iterations() const -> std::size_t { return max_iterations_; }

    /**
     * @brief Repair the overlaps in a flattened mesh
     *
     * Triangles are kept as close as possible to their shapes in the layout
     * passed in.
     *
     * @throws MeshException if a face is not a triangle
     * @throws SolverException if a linear solve fails. The mesh is left
     * unchanged.
     */
    auto compute(const typename Mesh::Pointer& mesh) const -> RepairResult
    {
        return run(mesh, detail::distortion::CaptureReferenceShapes(mesh, true));
    }

    /**
     * @brief Repair the overlaps in a flattened mesh, preserving the given
     * triangle shapes
     *
     * @param mesh Flattened mesh
     * @param reference Shapes to preserve, one per face of `mesh`
     * @throws std::invalid_argument if `reference` doesn't match the mesh
     * @throws MeshException if a face is not a triangle
     * @throws SolverException if a linear solve fails. The mesh is left
     * unchanged.
     */
    auto compute(const typename Mesh::Pointer& mesh, const Reference& reference) const
        -> RepairResult
    {
        if (reference.faces.size() != mesh->num_faces()) {
            throw std::invalid_argument("Reference shapes do not match the mesh's faces");
        }
        return run(mesh, reference);
    }

    /**
     * @brief Repair the overlaps in a flattened mesh with default settings
     *
     * See compute() for the exceptions.
     */
    static auto Compute(const typename Mesh::Pointer& mesh) -> RepairResult
    {
        return OverlapRepair().compute(mesh);
    }

private:
    /** 2D point */
    using Point = detail::layout::Point<T>;

    /** A line a vertex must stay behind: (uv - origin) . normal >= margin / 2 */
    struct Plane {
        /** A point on the line */
        Point origin;
        /** Unit normal, pointing to the allowed side */
        Point normal;
        /** Set once the constraint has been violated; it then stays enforced */
        bool sticky{false};
    };

    /** The part of the mesh that may move, and its ARAP weights */
    struct Patch {
        /** Vertices that may move */
        std::vector<std::size_t> free;
        /** Per vertex: its position in `free`, or kNone */
        std::vector<std::size_t> free_index;
        /** Faces with a free vertex */
        std::vector<std::size_t> faces;
        /** Per patch face: cotangent weight of the edge opposite each corner */
        std::vector<std::array<T, 3>> cot;
    };

    /** a - b */
    static auto sub(const Point& a, const Point& b) -> Point { return {a[0] - b[0], a[1] - b[1]}; }
    /** Dot product */
    static auto dot(const Point& a, const Point& b) -> T { return a[0] * b[0] + a[1] * b[1]; }

    /** Closest point to p on segment ab */
    static auto closest_point(const Point& p, const Point& a, const Point& b) -> Point
    {
        const auto e = sub(b, a);
        const auto len2 = dot(e, e);
        const auto t = len2 > T(0) ? std::clamp(dot(sub(p, a), e) / len2, T(0), T(1)) : T(0);
        return {a[0] + t * e[0], a[1] + t * e[1]};
    }

    /** Reference triangle corners, mirrored to match the layout's winding */
    static auto reference_corners(const detail::distortion::FaceShape<T>& s, T sign)
        -> std::array<Point, 3>
    {
        return {Point{T(0), T(0)}, Point{s.x1, T(0)}, Point{s.x2[0], sign * s.x2[1]}};
    }

    /** Run the repair against the given reference shapes */
    auto run(const typename Mesh::Pointer& mesh, const Reference& reference) const -> RepairResult
    {
        namespace dl = detail::layout;

        RepairResult result;
        auto layout = dl::ExtractLayout(mesh);
        auto& uv = layout.uv;
        // Lengths are in units of each chart's own mean boundary edge
        const auto hs = layout.chart_boundary_edges();
        auto h = [&](std::size_t v) { return hs[layout.vertex_chart[v]]; };
        auto hits = dl::FindCrossings(layout);
        bool degenerate{false};
        for (const auto& hit : hits) {
            degenerate = degenerate or not(hs[layout.segments[hit.first].chart] > T(0));
        }
        if (hits.empty() or degenerate) {
            result.success = hits.empty();
            result.crossings = hits.size();
            return result;
        }

        const auto orig = uv;
        const auto sign = layout.chart_orientations();
        const auto adj = dl::BuildAdjacency(layout);

        auto planes = find_planes(layout, adj, hits, hs, sign);
        auto slack = [&](std::size_t v, const Plane& pl) {
            return dot(sub(uv[v], pl.origin), pl.normal) - T(0.5) * margin_ * h(v);
        };

        std::vector<std::size_t> seeds;
        std::vector<char> isSeed(uv.size(), 0);
        Patch patch;
        std::size_t lastActive{1};
        bool retried{false};
        for (; result.iterations < max_iterations_; ++result.iterations) {
            if (result.iterations > 0) {
                hits = dl::FindCrossings(layout);
            }
            if (not hits.empty() and lastActive == 0) {
                add_crossing_planes(layout, hits, planes);
            }

            // Constrained vertices and where to pull them
            std::vector<std::pair<std::size_t, Point>> targets;
            std::size_t active{0};
            bool grew{false};
            for (auto& [v, pl] : planes) {
                const auto s = slack(v, pl);
                active += s < T(0) ? 1 : 0;
                pl.sticky = pl.sticky or s < T(0);
                if (not pl.sticky) {
                    continue;
                }
                // Aim a little past the line so the vertex settles behind it
                const auto push = std::max(T(0), T(0.25) * margin_ * h(v) - s);
                targets.emplace_back(
                    v, Point{uv[v][0] + push * pl.normal[0], uv[v][1] + push * pl.normal[1]});
                if (not isSeed[v]) {
                    isSeed[v] = 1;
                    seeds.push_back(v);
                    grew = true;
                }
            }
            lastActive = active;
            if (hits.empty() and active == 0) {
                break;
            }
            if (grew) {
                patch = build_patch(layout, adj, reference, seeds);
            }
            if (patch.free.empty()) {
                // Nothing can move. Give crossing edges one chance at a constraint.
                if (targets.empty() and not hits.empty() and lastActive == 0 and not retried) {
                    retried = true;
                    continue;
                }
                ++result.iterations;
                break;
            }
            solve(layout, reference, patch, targets, sign);
        }

        hits = dl::FindCrossings(layout);
        result.crossings = hits.size();
        for (auto f : patch.faces) {
            const auto& t = layout.faces[f];
            if (sign[layout.face_chart(f)] * dl::Orient(uv[t[0]], uv[t[1]], uv[t[2]]) < T(0)) {
                ++result.flipped_faces;
            }
        }
        result.success = result.crossings == 0 and result.flipped_faces == 0;
        if (not result.success) {
            return result;
        }

        const auto tol = std::max(T(1e-6), T(100) * std::numeric_limits<T>::epsilon());
        for (auto v : patch.free) {
            if (std::hypot(uv[v][0] - orig[v][0], uv[v][1] - orig[v][1]) > tol * h(v)) {
                result.moved_vertices.push_back(v);
            } else {
                uv[v] = orig[v];
            }
        }
        dl::ApplyLayout(uv, mesh);
        return result;
    }

    /**
     * Give each boundary vertex near an overlap the midline between it and
     * the facing stretch of boundary, with its own inward normal.
     */
    auto find_planes(const detail::layout::Layout<T>& layout, const detail::layout::Adjacency& adj,
                     const std::vector<std::pair<std::size_t, std::size_t>>& hits,
                     const std::vector<T>& hs, const std::vector<T>& signs) const
        -> std::map<std::size_t, Plane>
    {
        namespace dl = detail::layout;
        const auto& uv = layout.uv;
        const auto& segs = layout.segments;
        auto radii = hs;
        for (auto& r : radii) {
            r *= search_radius_;
        }

        // Unit normal of a boundary segment, pointing into the mesh
        auto segment_normal = [&](std::size_t si) -> Point {
            const auto& s = segs[si];
            const auto e = sub(uv[s.b], uv[s.a]);
            const auto len = std::hypot(e[0], e[1]);
            if (not(len > T(0))) {
                return {T(0), T(0)};
            }
            const auto side = dl::Orient(uv[s.a], uv[s.b], uv[s.third]) > T(0) ? T(1) : T(-1);
            return {-e[1] / len * side, e[0] / len * side};
        };
        auto vertex_normal = [&](std::size_t own) -> Point {
            const auto a = segment_normal(layout.prev_segment(own));
            const auto b = segment_normal(own);
            const Point n{a[0] + b[0], a[1] + b[1]};
            const auto len = std::hypot(n[0], n[1]);
            return len > T(0) ? Point{n[0] / len, n[1] / len} : Point{T(0), T(0)};
        };

        // Closest facing segment within the search radius
        std::map<std::size_t, Plane> planes;
        const dl::ChartGrids<T> grid(uv, segs, dl::AllSegments(layout), radii);
        for (std::size_t own = 0; own < segs.size(); ++own) {
            const auto v = segs[own].a;
            const auto n = vertex_normal(own);
            auto best = radii[segs[own].chart];
            Point bestPoint{};
            bool found{false};
            grid.for_each_near(segs[own].chart, uv[v], [&](std::size_t si) {
                if (layout.loop_distance(own, si) <= 2 or
                    layout.loop_distance(own, layout.next_segment(si)) <= 2 or
                    dot(n, segment_normal(si)) > kFacing) {
                    return;
                }
                const auto q = closest_point(uv[v], uv[segs[si].a], uv[segs[si].b]);
                const auto d = std::hypot(uv[v][0] - q[0], uv[v][1] - q[1]);
                // The facing side lies across the boundary, not along it
                if (std::abs(dot(sub(q, uv[v]), n)) < kAligned * d) {
                    return;
                }
                if (d < best) {
                    best = d;
                    bestPoint = q;
                    found = true;
                }
            });
            if (found) {
                planes[v] = {
                    {T(0.5) * (uv[v][0] + bestPoint[0]), T(0.5) * (uv[v][1] + bestPoint[1])}, n};
            }
        }

        // Vertices that really overlap: inside a face they don't belong to,
        // or on an edge that crosses another
        std::vector<std::size_t> candidates;
        for (const auto& [v, pl] : planes) {
            candidates.push_back(v);
        }
        const auto rings = static_cast<std::size_t>(std::ceil(search_radius_)) + 3;
        const auto region = dl::GrowPatch(adj, candidates, rings);
        std::vector<char> faceSeen(layout.faces.size(), 0);
        std::unordered_map<std::uint64_t, std::vector<std::size_t>> faceGrid;
        // Cells are sized per chart. Charts may share a hash key, which only
        // costs a few extra candidates.
        auto key = [&](const Point& p, std::size_t chart) {
            const auto cell = T(2) * hs[chart];
            const auto x = static_cast<std::int64_t>(std::floor(p[0] / cell));
            const auto y = static_cast<std::int64_t>(std::floor(p[1] / cell));
            return std::pair{x, y};
        };
        auto hash = [](std::int64_t x, std::int64_t y, std::size_t chart) {
            const auto xy = (static_cast<std::uint64_t>(static_cast<std::uint32_t>(x)) << 32) |
                            static_cast<std::uint64_t>(static_cast<std::uint32_t>(y));
            return xy ^ (static_cast<std::uint64_t>(chart) * 0x9E3779B97F4A7C15ULL);
        };
        for (std::size_t v = 0; v < region.size(); ++v) {
            if (not region[v]) {
                continue;
            }
            for (auto i = adj.face_start[v]; i < adj.face_start[v + 1]; ++i) {
                const auto f = adj.faces[i];
                if (faceSeen[f]) {
                    continue;
                }
                faceSeen[f] = 1;
                const auto& t = layout.faces[f];
                const Point lo{std::min({uv[t[0]][0], uv[t[1]][0], uv[t[2]][0]}),
                               std::min({uv[t[0]][1], uv[t[1]][1], uv[t[2]][1]})};
                const Point hi{std::max({uv[t[0]][0], uv[t[1]][0], uv[t[2]][0]}),
                               std::max({uv[t[0]][1], uv[t[1]][1], uv[t[2]][1]})};
                const auto chart = layout.face_chart(f);
                const auto [x0, y0] = key(lo, chart);
                const auto [x1, y1] = key(hi, chart);
                for (auto x = x0; x <= x1; ++x) {
                    for (auto y = y0; y <= y1; ++y) {
                        faceGrid[hash(x, y, chart)].push_back(f);
                    }
                }
            }
        }
        std::vector<std::size_t> overlapping;
        for (const auto& [v, pl] : planes) {
            const auto chart = layout.vertex_chart[v];
            const auto [x, y] = key(uv[v], chart);
            const auto it = faceGrid.find(hash(x, y, chart));
            if (it == faceGrid.end()) {
                continue;
            }
            for (auto f : it->second) {
                const auto& t = layout.faces[f];
                if (t[0] == v or t[1] == v or t[2] == v or
                    layout.face_chart(f) != layout.vertex_chart[v]) {
                    continue;
                }
                const auto sign = signs[layout.face_chart(f)];
                if (sign * dl::Orient(uv[t[0]], uv[t[1]], uv[v]) > T(0) and
                    sign * dl::Orient(uv[t[1]], uv[t[2]], uv[v]) > T(0) and
                    sign * dl::Orient(uv[t[2]], uv[t[0]], uv[v]) > T(0)) {
                    overlapping.push_back(v);
                    break;
                }
            }
        }

        // A facing boundary on a vertex's inner side means overlap only if the
        // vertex is inside the other sheet. Otherwise it is just the far side
        // of the same piece of mesh.
        std::vector<char> isOverlapping(uv.size(), 0);
        for (auto v : overlapping) {
            isOverlapping[v] = 1;
        }
        for (auto it = planes.begin(); it != planes.end();) {
            const auto& pl = it->second;
            const auto inner = dot(sub(pl.origin, uv[it->first]), pl.normal) > T(0);
            it = inner and not isOverlapping[it->first] ? planes.erase(it) : std::next(it);
        }
        for (const auto& [i, j] : hits) {
            for (auto v : {segs[i].a, segs[i].b, segs[j].a, segs[j].b}) {
                overlapping.push_back(v);
            }
        }

        // Keep the planes of vertices a short way along the boundary from one
        std::vector<char> keep(uv.size(), 0);
        for (auto v : overlapping) {
            const auto own = layout.vertex_segment[v];
            const auto n = layout.loop_size(segs[own].loop);
            auto fwd = own;
            auto back = own;
            for (std::size_t d = 0; d <= std::min(kWindow, n / 2); ++d) {
                keep[segs[fwd].a] = keep[segs[back].a] = 1;
                fwd = layout.next_segment(fwd);
                back = layout.prev_segment(back);
            }
        }
        for (auto it = planes.begin(); it != planes.end();) {
            it = keep[it->first] ? std::next(it) : planes.erase(it);
        }
        return planes;
    }

    /**
     * For each pair of crossing edges, constrain the end vertices that are
     * on the wrong side of the other edge to that edge's outer side.
     */
    static void add_crossing_planes(const detail::layout::Layout<T>& layout,
                                    const std::vector<std::pair<std::size_t, std::size_t>>& hits,
                                    std::map<std::size_t, Plane>& planes)
    {
        namespace dl = detail::layout;
        const auto& uv = layout.uv;
        const auto& segs = layout.segments;
        for (const auto& [p, q] : hits) {
            for (const auto& [si, ti] : {std::pair{p, q}, std::pair{q, p}}) {
                const auto& t = segs[ti];
                const auto e = sub(uv[t.b], uv[t.a]);
                const auto len = std::hypot(e[0], e[1]);
                if (not(len > T(0))) {
                    continue;
                }
                const auto side = dl::Orient(uv[t.a], uv[t.b], uv[t.third]) > T(0) ? T(1) : T(-1);
                const Point outward{e[1] / len * side, -e[0] / len * side};
                for (auto v : {segs[si].a, segs[si].b}) {
                    if (dl::Orient(uv[t.a], uv[t.b], uv[v]) * side > T(0)) {
                        auto& pl = planes[v];
                        pl.origin = uv[t.a];
                        pl.normal = outward;
                    }
                }
            }
        }
    }

    /** Collect the vertices within `rings_` of the seeds and their faces */
    auto build_patch(const detail::layout::Layout<T>& layout, const detail::layout::Adjacency& adj,
                     const Reference& reference, const std::vector<std::size_t>& seeds) const
        -> Patch
    {
        namespace dl = detail::layout;
        Patch patch;
        const auto isFree = dl::GrowPatch(adj, seeds, rings_);
        patch.free_index.assign(isFree.size(), dl::kNone);
        for (std::size_t v = 0; v < isFree.size(); ++v) {
            if (isFree[v]) {
                patch.free_index[v] = patch.free.size();
                patch.free.push_back(v);
            }
        }
        std::vector<char> faceSeen(layout.faces.size(), 0);
        for (auto v : patch.free) {
            for (auto i = adj.face_start[v]; i < adj.face_start[v + 1]; ++i) {
                const auto f = adj.faces[i];
                if (faceSeen[f]) {
                    continue;
                }
                faceSeen[f] = 1;
                patch.faces.push_back(f);
                // Clamped so thin or obtuse triangles can't make the system indefinite
                const auto& shape = reference.faces[f];
                const auto x = reference_corners(shape, T(1));
                std::array<T, 3> cot{T(1), T(1), T(1)};
                for (std::size_t k = 0; shape.valid and k < 3; ++k) {
                    const auto a = sub(x[(k + 1) % 3], x[k]);
                    const auto b = sub(x[(k + 2) % 3], x[k]);
                    const auto cross = std::abs(a[0] * b[1] - a[1] * b[0]);
                    cot[k] = std::clamp(dot(a, b) / std::max(cross, std::numeric_limits<T>::min()),
                                        T(1e-3), T(1e2));
                }
                patch.cot.push_back(cot);
            }
        }
        return patch;
    }

    /**
     * Move the patch by ARAP local/global iterations, with a soft pull of
     * each constrained vertex toward its target. Updates layout.uv.
     */
    void solve(detail::layout::Layout<T>& layout, const Reference& reference, const Patch& patch,
               const std::vector<std::pair<std::size_t, Point>>& targets,
               const std::vector<T>& signs) const
    {
        namespace dl = detail::layout;
        using Matrix = Eigen::Matrix<T, Eigen::Dynamic, 2>;
        auto& uv = layout.uv;
        const auto n = static_cast<Eigen::Index>(patch.free.size());
        auto row = [&](std::size_t v) { return static_cast<Eigen::Index>(patch.free_index[v]); };
        auto is_free = [&](std::size_t v) { return patch.free_index[v] != dl::kNone; };

        // Global step matrix: cotangent Laplacian plus the constraint weights
        std::vector<Eigen::Triplet<T>> triplets;
        Matrix fixed = Matrix::Zero(n, 2);
        for (std::size_t i = 0; i < patch.faces.size(); ++i) {
            const auto& t = layout.faces[patch.faces[i]];
            for (std::size_t k = 0; k < 3; ++k) {
                const auto w = patch.cot[i][k];
                const std::array<std::size_t, 2> edge{t[(k + 1) % 3], t[(k + 2) % 3]};
                for (std::size_t side = 0; side < 2; ++side) {
                    const auto x = edge[side];
                    const auto y = edge[1 - side];
                    if (not is_free(x)) {
                        continue;
                    }
                    triplets.emplace_back(row(x), row(x), w);
                    if (is_free(y)) {
                        triplets.emplace_back(row(x), row(y), -w);
                    } else {
                        fixed(row(x), 0) += w * uv[y][0];
                        fixed(row(x), 1) += w * uv[y][1];
                    }
                }
            }
        }
        for (const auto& [v, target] : targets) {
            if (not is_free(v)) {
                continue;
            }
            triplets.emplace_back(row(v), row(v), weight_);
            fixed(row(v), 0) += weight_ * target[0];
            fixed(row(v), 1) += weight_ * target[1];
        }
        Eigen::SparseMatrix<T> A(n, n);
        A.setFromTriplets(triplets.begin(), triplets.end());
        Solver solver;
        solver.compute(A);
        if (solver.info() != Eigen::Success) {
            throw SolverException("OverlapRepair: failed to factor the patch system");
        }

        for (int inner = 0; inner < kInnerIterations; ++inner) {
            Matrix rhs = fixed;
            for (std::size_t i = 0; i < patch.faces.size(); ++i) {
                const auto f = patch.faces[i];
                const auto& t = layout.faces[f];
                const auto x = reference_corners(reference.faces[f], signs[layout.face_chart(f)]);
                // Local step: the rotation that best maps reference edges to current ones
                T s00{0}, s01{0}, s10{0}, s11{0};
                for (std::size_t k = 0; k < 3; ++k) {
                    const auto a = (k + 1) % 3;
                    const auto b = (k + 2) % 3;
                    const auto w = patch.cot[i][k];
                    const auto eu = sub(uv[t[a]], uv[t[b]]);
                    const auto ex = sub(x[a], x[b]);
                    s00 += w * eu[0] * ex[0];
                    s01 += w * eu[0] * ex[1];
                    s10 += w * eu[1] * ex[0];
                    s11 += w * eu[1] * ex[1];
                }
                const auto angle = std::atan2(s10 - s01, s00 + s11);
                const auto c = std::cos(angle);
                const auto s = std::sin(angle);
                for (std::size_t k = 0; k < 3; ++k) {
                    const auto a = (k + 1) % 3;
                    const auto b = (k + 2) % 3;
                    const auto w = patch.cot[i][k];
                    const auto ex = sub(x[a], x[b]);
                    const Point r{c * ex[0] - s * ex[1], s * ex[0] + c * ex[1]};
                    if (is_free(t[a])) {
                        rhs(row(t[a]), 0) += w * r[0];
                        rhs(row(t[a]), 1) += w * r[1];
                    }
                    if (is_free(t[b])) {
                        rhs(row(t[b]), 0) -= w * r[0];
                        rhs(row(t[b]), 1) -= w * r[1];
                    }
                }
            }
            const Matrix sol = solver.solve(rhs);
            if (solver.info() != Eigen::Success) {
                throw SolverException("OverlapRepair: failed to solve the patch system");
            }
            for (std::size_t i = 0; i < patch.free.size(); ++i) {
                const auto r = static_cast<Eigen::Index>(i);
                uv[patch.free[i]] = {sol(r, 0), sol(r, 1)};
            }
        }
    }

    /** Segment normals count as facing when their dot product is below this */
    static constexpr T kFacing = T(-0.25);
    /** Least cosine between a vertex's normal and the direction to its facing side */
    static constexpr T kAligned = T(0.5);
    /** How far along the boundary from an overlapping vertex planes are kept */
    static constexpr std::size_t kWindow = 30;
    /** Local/global iterations per repair iteration */
    static constexpr int kInnerIterations = 5;

    /** Patch size, in edges from the constrained vertices */
    std::size_t rings_{40};
    /** Gap to open, in mean boundary edges */
    T margin_{T(0.5)};
    /** Constraint weight */
    T weight_{T(10)};
    /** Search distance for the facing side, in mean boundary edges */
    T search_radius_{T(10)};
    /** Most repair iterations */
    std::size_t max_iterations_{300};
};

/** @brief Outcome of RepairOverlaps() */
template <typename T>
struct RepairOverlapsResult {
    /** @brief Outcome of the repair step */
    RepairResult repair;
    /** @brief Outcome of the relaxation step. All zero if it didn't run. */
    RelaxResult<T> relaxation;

    /** @brief True if the mesh holds an overlap-free layout */
    [[nodiscard]] auto success() const -> bool { return repair.success; }
};

/**
 * @brief Repair the overlaps in a flattened mesh, then relax the repaired
 * region back toward its original triangle shapes
 *
 * Runs OverlapRepair, and if it moved anything, BarrierRelaxation on the
 * patch around the vertices it moved, with the shapes of the layout passed in
 * as the target. A layout that already has no boundary crossings is returned
 * untouched. If the repair fails, the mesh is left as it was and relaxation
 * is skipped.
 *
 * @param mesh Flattened mesh, with the layout in `pos[0]`, `pos[1]`
 * @param repair Configured repair algorithm
 * @param relax Configured relaxation algorithm
 * @throws MeshException if a face is not a triangle
 * @throws SolverException if a linear solve fails, or if relaxation can't
 * start because a face near the repaired region is flipped. In the second
 * case the mesh holds the repaired, unrelaxed layout.
 */
template <typename T, class MeshType, class RepairSolver, class RelaxSolver>
auto RepairOverlaps(const typename MeshType::Pointer& mesh,
                    const OverlapRepair<T, MeshType, RepairSolver>& repair,
                    const BarrierRelaxation<T, MeshType, RelaxSolver>& relax)
    -> RepairOverlapsResult<T>
{
    RepairOverlapsResult<T> result;
    const auto reference = detail::distortion::CaptureReferenceShapes(mesh, true);
    result.repair = repair.compute(mesh, reference);
    if (result.repair.success and not result.repair.moved_vertices.empty()) {
        result.relaxation = relax.compute(mesh, reference, result.repair.moved_vertices);
    }
    return result;
}

/**
 * @brief Repair the overlaps in a flattened mesh with default settings, then
 * relax the repaired region
 *
 * Same as the three-argument overload with a default-constructed
 * OverlapRepair and BarrierRelaxation.
 */
template <class MeshPtr>
auto RepairOverlaps(const MeshPtr& mesh)
{
    using MeshType = typename MeshPtr::element_type;
    using T = typename MeshType::type;
    return RepairOverlaps(mesh, OverlapRepair<T, MeshType>(), BarrierRelaxation<T, MeshType>());
}

}  // namespace OpenABF
