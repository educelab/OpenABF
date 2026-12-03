#pragma once

/** @file */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include <Eigen/SparseCholesky>
#include <Eigen/SparseCore>

#include "OpenABF/Exceptions.hpp"
#include "OpenABF/HalfEdgeMesh.hpp"
#include "OpenABF/detail/LayoutBoundary.hpp"
#include "OpenABF/detail/SymmetricDirichlet.hpp"

namespace OpenABF
{

/**
 * @brief Per-face triangle shapes that a layout is relaxed toward
 *
 * @see CaptureReferenceShapes
 */
template <typename T>
using ReferenceShapes = detail::distortion::ReferenceShapes<T>;

/**
 * @brief Record the shape of every face from a mesh's current positions
 *
 * Call this on a layout before changing it to keep its triangle shapes as the
 * target for BarrierRelaxation, or on the 3D mesh before flattening to target
 * the original surface instead. Only edge lengths and angles are stored.
 */
template <class MeshPtr>
auto CaptureReferenceShapes(const MeshPtr& mesh)
{
    return detail::distortion::CaptureReferenceShapes(mesh);
}

namespace detail::relax
{

/**
 * @brief Log barrier between point p and segment ab
 *
 * With d the distance from p to the segment, the barrier is
 * -(d - eps)^2 ln(d / eps) / eps^2 for d < eps and zero beyond. It rises to
 * infinity as the point reaches the segment \cite li2020ipc.
 *
 * @param p The point
 * @param a Segment start
 * @param b Segment end
 * @param eps Distance at which the barrier switches on
 * @param grad If given, receives the gradient with respect to p, a and b
 * @param dist If given, receives d
 */
template <typename T>
auto Barrier(const std::array<T, 2>& p, const std::array<T, 2>& a, const std::array<T, 2>& b, T eps,
             std::array<std::array<T, 2>, 3>* grad = nullptr, T* dist = nullptr) -> T
{
    const std::array<T, 2> e{b[0] - a[0], b[1] - a[1]};
    const auto len2 = e[0] * e[0] + e[1] * e[1];
    T t{0};
    if (len2 > T(0)) {
        t = std::clamp(((p[0] - a[0]) * e[0] + (p[1] - a[1]) * e[1]) / len2, T(0), T(1));
    }
    const std::array<T, 2> diff{p[0] - a[0] - t * e[0], p[1] - a[1] - t * e[1]};
    const auto d = std::hypot(diff[0], diff[1]);
    if (dist) {
        *dist = d;
    }
    if (grad) {
        *grad = {};
    }
    if (d >= eps) {
        return T(0);
    }
    if (not(d > T(0))) {
        return std::numeric_limits<T>::infinity();
    }
    const auto gap = d - eps;
    const auto lg = std::log(d / eps);
    if (grad) {
        const auto slope = (-T(2) * gap * lg - gap * gap / d) / (eps * eps);
        const std::array<T, 2> g{slope * diff[0] / d, slope * diff[1] / d};
        (*grad)[0] = g;
        (*grad)[1] = {-(T(1) - t) * g[0], -(T(1) - t) * g[1]};
        (*grad)[2] = {-t * g[0], -t * g[1]};
    }
    return -gap * gap * lg / (eps * eps);
}

/**
 * @brief Distortion-plus-barrier energy over a patch of a layout
 *
 * The energy is the area-weighted symmetric Dirichlet energy of the patch
 * faces plus a barrier between every boundary vertex and the boundary
 * segments it is not next to. Only the free vertices move.
 */
template <typename T>
class Problem
{
public:
    /** Vertex positions */
    using Points = std::vector<layout::Point<T>>;
    /** One row per free vertex */
    using Gradient = Eigen::Matrix<T, Eigen::Dynamic, 2>;
    /** A boundary vertex and a boundary segment close enough to interact */
    struct Pair {
        /** Vertex index */
        std::size_t p;
        /** Segment index */
        std::size_t s;
    };

    /**
     * @param layout The layout. Must outlive the problem.
     * @param reference Target shape per face. Must outlive the problem.
     * @param isFree Per vertex, non-zero if the vertex may move
     * @param eps Barrier width per chart
     * @param kappa Barrier stiffness
     * @param stiffness Optional extra distortion weight per face
     */
    Problem(const layout::Layout<T>& layout, const ReferenceShapes<T>& reference,
            const std::vector<char>& isFree, std::vector<T> eps, T kappa,
            std::vector<T> stiffness = {})
        : layout_{layout}
        , reference_{reference}
        , eps_{std::move(eps)}
        , kappa_{kappa}
        , sign_{layout.chart_orientations()}
        , free_index_(layout.uv.size(), layout::kNone)
        , stiffness_{std::move(stiffness)}
    {
        for (std::size_t v = 0; v < isFree.size(); ++v) {
            if (isFree[v]) {
                free_index_[v] = free_.size();
                free_.push_back(v);
            }
        }
        // Faces with a free vertex, weighted by their share of their chart's
        // part of the patch
        std::vector<char> touched(layout.uv.size(), 0);
        std::vector<T> area(layout.num_charts, T(0));
        std::vector<std::size_t> count(layout.num_charts, 0);
        for (std::size_t f = 0; f < layout.faces.size(); ++f) {
            const auto& t = layout.faces[f];
            if (not(isFree[t[0]] or isFree[t[1]] or isFree[t[2]])) {
                continue;
            }
            faces_.push_back(f);
            touched[t[0]] = touched[t[1]] = touched[t[2]] = 1;
            ++count[layout.face_chart(f)];
            if (reference.faces[f].valid) {
                area[layout.face_chart(f)] += reference.faces[f].area;
            }
        }
        mean_area_.assign(layout.num_charts, T(1));
        for (std::size_t c = 0; c < layout.num_charts; ++c) {
            if (area[c] > T(0)) {
                mean_area_[c] = area[c] / T(count[c]);
            }
        }
        // Boundary segments and vertices on the patch. The rest of the
        // boundary never moves, so it is hashed once.
        std::vector<char> onPatch(layout.uv.size(), 0);
        std::vector<std::size_t> outer;
        for (std::size_t i = 0; i < layout.segments.size(); ++i) {
            const auto& s = layout.segments[i];
            if (touched[s.a] or touched[s.b]) {
                segments_.push_back(i);
                onPatch[s.a] = onPatch[s.b] = 1;
                if (isFree[s.a] or isFree[s.b]) {
                    moving_segments_.push_back(i);
                }
            } else {
                outer.push_back(i);
            }
        }
        outer_grid_ = layout::ChartGrids<T>(layout.uv, layout.segments, outer, widths(T(2)));
        for (std::size_t v = 0; v < onPatch.size(); ++v) {
            if (onPatch[v]) {
                boundary_vertices_.push_back(v);
            }
        }
    }

    /** @brief Indices of the vertices that may move */
    [[nodiscard]] auto free_vertices() const -> const std::vector<std::size_t>& { return free_; }

    /** @brief Row of a vertex in the gradient, or kNone if it is fixed */
    [[nodiscard]] auto free_index(std::size_t v) const -> std::size_t { return free_index_[v]; }

    /** @brief Indices of the faces with at least one free vertex */
    [[nodiscard]] auto faces() const -> const std::vector<std::size_t>& { return faces_; }

    /** @brief Distortion part of the last energy() call */
    [[nodiscard]] auto last_distortion_energy() const -> T { return last_distortion_; }

    /** @brief Barrier part of the last energy() call */
    [[nodiscard]] auto last_barrier_energy() const -> T { return last_barrier_; }

    /**
     * @brief Collect the vertex-segment pairs within twice the barrier width
     *
     * Skips segments at or within two steps of the vertex along its loop,
     * which are close by construction, and pairs with nothing free to move.
     * A free vertex is also paired with the fixed boundary beyond the patch.
     */
    [[nodiscard]] auto gather_pairs(const Points& uv) const -> std::vector<Pair>
    {
        std::vector<Pair> pairs;
        if (segments_.empty()) {
            return pairs;
        }
        const auto& segs = layout_.segments;
        layout::ChartGrids<T> grid(uv, segs, segments_, widths(T(2)));
        std::vector<std::size_t> near;
        for (auto p : boundary_vertices_) {
            near.clear();
            const auto chart = layout_.vertex_chart[p];
            grid.for_each_near(chart, uv[p], [&](std::size_t s) { near.push_back(s); });
            if (free_index_[p] != layout::kNone) {
                outer_grid_.for_each_near(chart, uv[p], [&](std::size_t s) { near.push_back(s); });
            }
            std::sort(near.begin(), near.end());
            near.erase(std::unique(near.begin(), near.end()), near.end());
            const auto own = layout_.vertex_segment[p];
            for (auto si : near) {
                const auto& s = segs[si];
                // The segment starting at p covers p and the vertex after it
                if (layout_.loop_distance(own, si) <= 2 or
                    layout_.loop_distance(own, layout_.next_segment(si)) <= 2) {
                    continue;
                }
                if (free_index_[p] == layout::kNone and free_index_[s.a] == layout::kNone and
                    free_index_[s.b] == layout::kNone) {
                    continue;
                }
                pairs.push_back({p, si});
            }
        }
        return pairs;
    }

    /**
     * @brief Evaluate the energy, and optionally its gradient
     *
     * @return The energy, or infinity if a patch face is flipped or a vertex
     * touches a segment
     */
    auto energy(const Points& uv, const std::vector<Pair>& pairs, Gradient* grad) const -> T
    {
        using Tri = std::array<layout::Point<T>, 3>;
        const auto inf = std::numeric_limits<T>::infinity();
        if (grad) {
            grad->setZero(static_cast<Eigen::Index>(free_.size()), 2);
        }
        auto add = [&](std::size_t v, const layout::Point<T>& g, T w) {
            const auto i = free_index_[v];
            if (i != layout::kNone) {
                (*grad)(static_cast<Eigen::Index>(i), 0) += w * g[0];
                (*grad)(static_cast<Eigen::Index>(i), 1) += w * g[1];
            }
        };
        Tri g;
        T distortion{0};
        for (auto f : faces_) {
            const auto& shape = reference_.faces[f];
            if (not shape.valid) {
                continue;
            }
            const auto& t = layout_.faces[f];
            const auto w = stiffness(f) * shape.area / mean_area_[layout_.face_chart(f)];
            const auto e =
                distortion::SymmetricDirichlet(shape, Tri{uv[t[0]], uv[t[1]], uv[t[2]]},
                                               sign_[layout_.face_chart(f)], grad ? &g : nullptr);
            if (e == inf) {
                return inf;
            }
            distortion += w * e;
            if (grad) {
                for (std::size_t k = 0; k < 3; ++k) {
                    add(t[k], g[k], w);
                }
            }
        }
        T barrier{0};
        for (const auto& pr : pairs) {
            const auto& s = layout_.segments[pr.s];
            const auto e = Barrier(uv[pr.p], uv[s.a], uv[s.b], eps_[s.chart], grad ? &g : nullptr);
            if (e == inf) {
                return inf;
            }
            if (e == T(0)) {
                continue;
            }
            barrier += kappa_ * e;
            if (grad) {
                add(pr.p, g[0], kappa_);
                add(s.a, g[1], kappa_);
                add(s.b, g[2], kappa_);
            }
        }
        last_distortion_ = distortion;
        last_barrier_ = barrier;
        return distortion + barrier;
    }

    /**
     * @brief Longest step along `dir` that is safe to try
     *
     * Stays short of flipping any patch face, and moves no vertex further
     * than half its chart's barrier width so no pair can skip past its
     * barrier.
     */
    auto max_step(const Points& uv, const Gradient& dir) const -> T
    {
        using Tri = std::array<layout::Point<T>, 3>;
        auto step = std::numeric_limits<T>::infinity();
        for (Eigen::Index i = 0; i < dir.rows(); ++i) {
            const auto len = std::hypot(dir(i, 0), dir(i, 1));
            if (len > T(0)) {
                const auto eps = eps_[layout_.vertex_chart[free_[static_cast<std::size_t>(i)]]];
                step = std::min(step, T(0.5) * eps / len);
            }
        }
        if (not std::isfinite(step)) {
            return T(0);
        }
        auto move = [&](std::size_t v) {
            const auto i = free_index_[v];
            return i == layout::kNone ? layout::Point<T>{T(0), T(0)}
                                      : layout::Point<T>{dir(static_cast<Eigen::Index>(i), 0),
                                                         dir(static_cast<Eigen::Index>(i), 1)};
        };
        for (auto f : faces_) {
            const auto& t = layout_.faces[f];
            const auto bound = distortion::FlipFreeStep(Tri{uv[t[0]], uv[t[1]], uv[t[2]]},
                                                        Tri{move(t[0]), move(t[1]), move(t[2])});
            step = std::min(step, T(0.9) * bound);
        }
        return step;
    }

    /**
     * @brief True if two boundary segments on the patch cross, or one that
     * can move crosses the fixed boundary beyond the patch. Only segments of
     * the same chart are compared.
     */
    [[nodiscard]] auto has_crossing(const Points& uv) const -> bool
    {
        const auto& segs = layout_.segments;
        if (layout::HasCrossing(uv, segs, segments_, widths(T(4)))) {
            return true;
        }
        bool found{false};
        for (auto si : moving_segments_) {
            const auto& s = segs[si];
            outer_grid_.for_each_along(s.chart, uv[s.a], uv[s.b], [&](std::size_t ti) {
                const auto& t = segs[ti];
                found = found or layout::SegmentsCross(uv[s.a], uv[s.b], uv[t.a], uv[t.b]);
            });
            if (found) {
                return true;
            }
        }
        return false;
    }

    /**
     * @brief Cotangent Laplacian of the reference shapes over the free vertices
     *
     * Used as a preconditioner, so weights are clamped to keep it positive
     * definite.
     */
    [[nodiscard]] auto laplacian() const -> Eigen::SparseMatrix<T>
    {
        using Triplet = Eigen::Triplet<T>;
        std::vector<Triplet> triplets;
        T diagonal{0};
        for (auto f : faces_) {
            const auto& shape = reference_.faces[f];
            const auto& t = layout_.faces[f];
            const std::array<layout::Point<T>, 3> x{layout::Point<T>{T(0), T(0)},
                                                    layout::Point<T>{shape.x1, T(0)}, shape.x2};
            for (std::size_t k = 0; k < 3; ++k) {
                const auto& o = x[k];
                const auto& a = x[(k + 1) % 3];
                const auto& b = x[(k + 2) % 3];
                const auto cross = std::abs(layout::Orient(o, a, b));
                const auto dot = (a[0] - o[0]) * (b[0] - o[0]) + (a[1] - o[1]) * (b[1] - o[1]);
                const auto cot =
                    shape.valid ? std::clamp(dot / std::max(cross, kTiny), T(1e-3), T(1e2)) : T(1);
                // Matches the energy's weighting, so charts of different size
                // are each preconditioned at their own scale
                const auto w = stiffness(f) * cot / mean_area_[layout_.face_chart(f)];
                const std::array<std::size_t, 2> edge{t[(k + 1) % 3], t[(k + 2) % 3]};
                for (std::size_t side = 0; side < 2; ++side) {
                    const auto i = free_index_[edge[side]];
                    const auto j = free_index_[edge[1 - side]];
                    if (i == layout::kNone) {
                        continue;
                    }
                    triplets.emplace_back(i, i, w);
                    diagonal += w;
                    if (j != layout::kNone) {
                        triplets.emplace_back(i, j, -w);
                    }
                }
            }
        }
        // A chart with nothing fixed makes the Laplacian singular; nudge it
        if (not free_.empty()) {
            const auto shift = T(1e-6) * diagonal / T(free_.size());
            for (std::size_t i = 0; i < free_.size(); ++i) {
                triplets.emplace_back(i, i, shift);
            }
        }
        const auto n = static_cast<Eigen::Index>(free_.size());
        Eigen::SparseMatrix<T> L(n, n);
        L.setFromTriplets(triplets.begin(), triplets.end());
        return L;
    }

private:
    /** Floor for a denominator */
    static constexpr T kTiny = std::numeric_limits<T>::min();

    /** Each chart's barrier width times `factor` */
    [[nodiscard]] auto widths(T factor) const -> std::vector<T>
    {
        auto out = eps_;
        for (auto& w : out) {
            w *= factor;
        }
        return out;
    }

    /** Extra distortion weight of a face */
    [[nodiscard]] auto stiffness(std::size_t f) const -> T
    {
        return stiffness_.empty() ? T(1) : stiffness_[f];
    }

    /** The layout's topology and boundary */
    const layout::Layout<T>& layout_;
    /** Target shape per face */
    const ReferenceShapes<T>& reference_;
    /** Barrier width per chart */
    std::vector<T> eps_;
    /** Barrier stiffness */
    T kappa_;
    /** Winding of each chart */
    std::vector<T> sign_;
    /** Per chart: mean reference area of its patch faces */
    std::vector<T> mean_area_;
    /** Vertices that may move */
    std::vector<std::size_t> free_;
    /** Per vertex: its position in free_, or kNone */
    std::vector<std::size_t> free_index_;
    /** Faces with a free vertex */
    std::vector<std::size_t> faces_;
    /** Boundary segments touching those faces */
    std::vector<std::size_t> segments_;
    /** Those of them with a free end vertex */
    std::vector<std::size_t> moving_segments_;
    /** The boundary segments away from the patch, which never move */
    layout::ChartGrids<T> outer_grid_;
    /** End vertices of those segments */
    std::vector<std::size_t> boundary_vertices_;
    /** Optional extra distortion weight per face */
    std::vector<T> stiffness_;
    /** Distortion part of the last energy() call */
    mutable T last_distortion_{0};
    /** Barrier part of the last energy() call */
    mutable T last_barrier_{0};
};

}  // namespace detail::relax

/** @brief Outcome of a BarrierRelaxation run */
template <typename T>
struct RelaxResult {
    /** @brief Number of descent steps taken */
    std::size_t iterations{0};
    /** @brief Energy of the layout passed in */
    T initial_energy{0};
    /** @brief Energy of the layout written back */
    T final_energy{0};
};

/**
 * @brief Relax a layout toward reference triangle shapes without letting it
 * flip or overlap
 *
 * Lowers the symmetric Dirichlet distortion \cite smith2015bijective of a
 * flattened mesh against a set of reference shapes. Two things keep the
 * layout valid while it moves:
 * - the distortion energy grows without bound as a triangle collapses, and
 * - a log barrier \cite li2020ipc pushes a boundary vertex away from any
 *   other part of the boundary it comes near.
 *
 * Every step is also limited so that no triangle can flip, and is rejected if
 * it would make the boundary cross itself. A layout that starts free of
 * overlap therefore stays free of overlap, however far the reference shapes
 * would otherwise pull it.
 *
 * The layout is read from and written to `pos[0]`, `pos[1]`. Work can be
 * limited to a patch: the seed vertices and everything fewer than `rings`
 * edges away from them. Vertices outside the patch do not move.
 *
 * Each chart of a mesh is relaxed on its own. Charts may wind either way and
 * may lie on top of each other.
 *
 * The usual use is after OverlapRepair, with the shapes of the layout from
 * before the repair as the reference. The repair pushes an overlapping region
 * apart at the cost of some distortion, and relaxing gives most of it back.
 *
 * @tparam T Floating-point type
 * @tparam MeshType HalfEdgeMesh type. Faces must be triangles.
 * @tparam Solver Eigen sparse solver used to factor the preconditioner, a
 * symmetric positive-definite cotangent Laplacian
 */
template <typename T, class MeshType = HalfEdgeMesh<T>,
          class Solver = Eigen::SimplicialLDLT<Eigen::SparseMatrix<T>>>
class BarrierRelaxation
{
public:
    /** @brief Mesh type alias */
    using Mesh = MeshType;
    /** @brief Reference shape type */
    using Reference = ReferenceShapes<T>;
    /** @brief Result type */
    using Result = RelaxResult<T>;

    /**
     * @brief Set the patch size, in edges from the seed vertices
     *
     * A vertex is free to move if it is fewer than `rings` edges from a seed.
     * Larger patches spread the remaining distortion more thinly but take
     * longer. The default is 60.
     */
    void set_rings(std::size_t rings) { rings_ = rings; }
    /** @brief Patch size, in edges from the seed vertices */
    [[nodiscard]] auto rings() const -> std::size_t { return rings_; }

    /**
     * @brief Set the distance at which the boundary starts to repel itself,
     * as a fraction of the mean boundary edge length of the chart it applies to
     *
     * Parts of the boundary closer than this are pushed apart, so a crack
     * whose sides nearly touch ends up open by somewhat more than half this
     * width. Smaller values leave a thinner slit but take more steps. The
     * default is 0.25.
     *
     * @throws std::invalid_argument if not positive
     */
    void set_barrier_width(T width)
    {
        if (not(width > T(0))) {
            throw std::invalid_argument("Barrier width must be positive");
        }
        barrier_width_ = width;
    }
    /** @brief Barrier width, as a fraction of the mean boundary edge length */
    [[nodiscard]] auto barrier_width() const -> T { return barrier_width_; }

    /**
     * @brief Set the weight of the barrier relative to the distortion energy
     *
     * @throws std::invalid_argument if not positive
     */
    void set_barrier_stiffness(T stiffness)
    {
        if (not(stiffness > T(0))) {
            throw std::invalid_argument("Barrier stiffness must be positive");
        }
        barrier_stiffness_ = stiffness;
    }
    /** @brief Weight of the barrier relative to the distortion energy */
    [[nodiscard]] auto barrier_stiffness() const -> T { return barrier_stiffness_; }

    /**
     * @brief Set how strongly the patch stiffens toward its edge
     *
     * A face's distortion weight is multiplied by (1 - t)^-fade, where t runs
     * from 0 at the seeds to 1 at the edge of the patch. With 0 every face
     * weighs the same, and the distortion left over ends abruptly at the
     * patch edge, which can show as a faint seam. Higher values move it
     * toward the middle of the patch so it tapers off before the edge. The
     * default is 1. Has no effect when the whole layout is relaxed.
     *
     * @throws std::invalid_argument if negative
     */
    void set_edge_fade(T fade)
    {
        if (not(fade >= T(0))) {
            throw std::invalid_argument("Edge fade must not be negative");
        }
        edge_fade_ = fade;
    }
    /** @brief Exponent of the stiffening toward the patch edge */
    [[nodiscard]] auto edge_fade() const -> T { return edge_fade_; }

    /** @brief Set the maximum number of descent steps */
    void set_max_iterations(std::size_t iterations) { max_iterations_ = iterations; }
    /** @brief Maximum number of descent steps */
    [[nodiscard]] auto max_iterations() const -> std::size_t { return max_iterations_; }

    /**
     * @brief Set the stall limit
     *
     * The run stops after this many steps in a row that each lower the energy
     * by less than the tolerance.
     */
    void set_stall_iterations(std::size_t iterations) { stall_iterations_ = iterations; }
    /** @brief Number of consecutive low-progress steps that ends the run */
    [[nodiscard]] auto stall_iterations() const -> std::size_t { return stall_iterations_; }

    /** @brief Set the relative energy decrease below which a step counts as stalled */
    void set_tolerance(T tolerance) { tolerance_ = tolerance; }
    /** @brief Relative energy decrease below which a step counts as stalled */
    [[nodiscard]] auto tolerance() const -> T { return tolerance_; }

    /**
     * @brief Relax the whole layout
     *
     * @param mesh Flattened mesh, free of flips and boundary crossings
     * @param reference Target shapes, one per face of `mesh`
     * @throws std::invalid_argument if `reference` doesn't match the mesh
     * @throws SolverException if the layout already flips, overlaps or has a
     * boundary vertex touching another part of the boundary, or if the
     * preconditioner can't be factored. The mesh is left unchanged.
     */
    auto compute(const typename Mesh::Pointer& mesh, const Reference& reference) const -> Result
    {
        return run(mesh, reference, nullptr);
    }

    /**
     * @brief Relax the patch around a set of seed vertices
     *
     * @param mesh Flattened mesh. The patch must be free of flips and
     * boundary crossings.
     * @param reference Target shapes, one per face of `mesh`
     * @param seeds Vertex indices at the centre of the patch
     * @throws std::invalid_argument if `reference` doesn't match the mesh or
     * a seed is not a vertex index
     * @throws SolverException if the patch already flips, overlaps or has a
     * boundary vertex touching another part of the boundary, or if the
     * preconditioner can't be factored. The mesh is left unchanged.
     */
    auto compute(const typename Mesh::Pointer& mesh, const Reference& reference,
                 const std::vector<std::size_t>& seeds) const -> Result
    {
        return run(mesh, reference, &seeds);
    }

    /**
     * @brief Relax the whole layout with default settings
     *
     * See compute() for the arguments and exceptions.
     */
    static auto Compute(const typename Mesh::Pointer& mesh, const Reference& reference) -> Result
    {
        return BarrierRelaxation().compute(mesh, reference);
    }

    /**
     * @brief Relax the patch around a set of seed vertices with default
     * settings
     *
     * See compute() for the arguments and exceptions.
     */
    static auto Compute(const typename Mesh::Pointer& mesh, const Reference& reference,
                        const std::vector<std::size_t>& seeds) -> Result
    {
        return BarrierRelaxation().compute(mesh, reference, seeds);
    }

private:
    /** Relax the patch around `seeds`, or the whole layout if null */
    auto run(const typename Mesh::Pointer& mesh, const Reference& reference,
             const std::vector<std::size_t>* seeds) const -> Result
    {
        namespace dl = detail::layout;
        using Problem = detail::relax::Problem<T>;
        using Gradient = typename Problem::Gradient;

        if (reference.faces.size() != mesh->num_faces()) {
            throw std::invalid_argument("Reference shapes do not match the mesh's faces");
        }
        const auto layout = dl::ExtractLayout(mesh);
        std::vector<char> isFree(layout.uv.size(), 1);
        std::vector<T> stiffness;
        if (seeds) {
            const auto dist = dl::PatchDistance(dl::BuildAdjacency(layout), *seeds, rings_);
            for (std::size_t v = 0; v < dist.size(); ++v) {
                isFree[v] = dist[v] != dl::kNone ? 1 : 0;
            }
            if (edge_fade_ > T(0) and rings_ > 0) {
                // A face is as far out as its farthest vertex
                stiffness.assign(layout.faces.size(), T(1));
                for (std::size_t f = 0; f < layout.faces.size(); ++f) {
                    std::size_t far{0};
                    for (auto v : layout.faces[f]) {
                        far = std::max(far, std::min(dist[v], rings_));
                    }
                    const auto t = std::min(T(far) / T(rings_), T(1) - T(0.5) / T(rings_));
                    stiffness[f] = std::pow(T(1) - t, -edge_fade_);
                }
            }
        }
        // Each chart's barrier is sized by its own boundary edges. A chart
        // with no length to its boundary is left alone.
        auto eps = layout.chart_boundary_edges();
        for (auto& e : eps) {
            e *= barrier_width_;
        }
        for (std::size_t v = 0; v < isFree.size(); ++v) {
            isFree[v] = isFree[v] and eps[layout.vertex_chart[v]] > T(0) ? 1 : 0;
        }
        const Problem problem(layout, reference, isFree, std::move(eps), barrier_stiffness_,
                              std::move(stiffness));
        const auto& free = problem.free_vertices();
        Result result;
        if (free.empty()) {
            return result;
        }

        auto uv = layout.uv;
        auto pairs = problem.gather_pairs(uv);
        Gradient grad;
        auto energy = problem.energy(uv, pairs, &grad);
        if (not std::isfinite(energy) or problem.has_crossing(uv)) {
            throw SolverException(
                "BarrierRelaxation: layout must be free of flipped faces, "
                "boundary crossings and boundary contact");
        }
        result.initial_energy = result.final_energy = energy;

        Solver solver;
        solver.compute(problem.laplacian());
        if (solver.info() != Eigen::Success) {
            throw SolverException("BarrierRelaxation: failed to factor the preconditioner");
        }

        auto trial = uv;
        T lastStep{1};
        std::size_t stalled{0};
        for (; result.iterations < max_iterations_; ++result.iterations) {
            if (result.iterations > 0) {
                pairs = problem.gather_pairs(uv);
                energy = problem.energy(uv, pairs, &grad);
            }
            const Gradient dir = -solver.solve(grad);
            const auto slope = (grad.array() * dir.array()).sum();
            if (not(slope < -kMinSlope)) {
                break;
            }
            // Backtrack until the energy drops enough and nothing crosses
            auto step = std::min(problem.max_step(uv, dir), T(2) * lastStep);
            T trialEnergy{0};
            bool accepted{false};
            for (int i = 0; i < kMaxBacktracks and step > T(0); ++i, step *= T(0.5)) {
                for (std::size_t k = 0; k < free.size(); ++k) {
                    const auto row = static_cast<Eigen::Index>(k);
                    trial[free[k]] = {uv[free[k]][0] + step * dir(row, 0),
                                      uv[free[k]][1] + step * dir(row, 1)};
                }
                trialEnergy = problem.energy(trial, pairs, nullptr);
                if (trialEnergy <= energy + kArmijo * step * slope and
                    not problem.has_crossing(trial)) {
                    accepted = true;
                    break;
                }
            }
            if (not accepted) {
                break;
            }
            lastStep = step;
            const auto drop = energy - trialEnergy;
            uv.swap(trial);
            result.final_energy = trialEnergy;
            stalled = drop < tolerance_ * std::max(energy, T(1)) ? stalled + 1 : 0;
            if (stalled >= stall_iterations_) {
                ++result.iterations;
                break;
            }
        }

        dl::ApplyLayout(uv, mesh);
        return result;
    }

    /** Directional derivative above which the layout counts as converged */
    static constexpr T kMinSlope = T(1e-12);
    /** Sufficient-decrease constant of the line search */
    static constexpr T kArmijo = T(1e-4);
    /** Most step halvings per line search */
    static constexpr int kMaxBacktracks = 40;

    /** Patch size, in edges from the seeds */
    std::size_t rings_{60};
    /** Barrier width, in mean boundary edges */
    T barrier_width_{T(0.25)};
    /** Barrier weight */
    T barrier_stiffness_{T(1)};
    /** Exponent of the stiffening toward the patch edge */
    T edge_fade_{T(1)};
    /** Most descent steps */
    std::size_t max_iterations_{3000};
    /** Consecutive low-progress steps that end the run */
    std::size_t stall_iterations_{20};
    /** Relative energy decrease that counts as progress */
    T tolerance_{T(1e-7)};
};

}  // namespace OpenABF
