#pragma once

/** @file */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

#include "OpenABF/Exceptions.hpp"

namespace OpenABF::detail::layout
{

/** @brief 2D point */
template <typename T>
using Point = std::array<T, 2>;

/** @brief Marks a missing index */
inline constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();

/** @brief Twice the signed area of triangle (a, b, c); positive when counter-clockwise */
template <typename T>
auto Orient(const Point<T>& a, const Point<T>& b, const Point<T>& c) -> T
{
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
}

/** @brief True if a and b are non-zero and have opposite signs */
template <typename T>
auto opposite_signs(T a, T b) -> bool
{
    return (a > T(0) and b < T(0)) or (a < T(0) and b > T(0));
}

/** @brief True if segments ab and cd cross at a point interior to both */
template <typename T>
auto SegmentsCross(const Point<T>& a, const Point<T>& b, const Point<T>& c, const Point<T>& d)
    -> bool
{
    return opposite_signs(Orient(a, b, c), Orient(a, b, d)) and
           opposite_signs(Orient(c, d, a), Orient(c, d, b));
}

/** @brief One boundary edge of a layout */
struct Segment {
    /** Boundary loop the segment belongs to */
    std::size_t loop{0};
    /** Position of the segment in its loop */
    std::size_t idx{0};
    /** Start vertex, in boundary traversal order */
    std::size_t a{0};
    /** End vertex */
    std::size_t b{0};
    /** Third vertex of the face on this edge */
    std::size_t third{0};
    /** Chart the segment belongs to */
    std::size_t chart{0};
};

/**
 * @brief Flat copy of a triangle mesh's UVs, faces and boundary
 *
 * Boundary loops follow the mesh's boundary half-edges, which run against the
 * winding of the adjacent faces. Each connected component is a chart, and
 * charts are independent: nothing here compares one chart against another.
 */
template <typename T>
struct Layout {
    /** UV position per vertex */
    std::vector<Point<T>> uv;
    /** Vertex indices per face */
    std::vector<std::array<std::size_t, 3>> faces;
    /** Boundary segments, grouped by loop */
    std::vector<Segment> segments;
    /** Index of each loop's first segment, plus a final end marker */
    std::vector<std::size_t> loop_start;
    /** Per vertex: the segment that starts there, or kNone if interior */
    std::vector<std::size_t> vertex_segment;
    /** Chart index per vertex */
    std::vector<std::size_t> vertex_chart;
    /** Number of charts */
    std::size_t num_charts{0};
    /** Length scale per chart: its mean boundary segment length when extracted */
    std::vector<T> chart_scale;
    /** Winding per chart when extracted: +1 counter-clockwise, -1 clockwise */
    std::vector<T> chart_sign;

    /** @brief Number of boundary loops */
    [[nodiscard]] auto num_loops() const -> std::size_t
    {
        return loop_start.empty() ? 0 : loop_start.size() - 1;
    }

    /** @brief Number of segments in a loop */
    [[nodiscard]] auto loop_size(std::size_t loop) const -> std::size_t
    {
        return loop_start[loop + 1] - loop_start[loop];
    }

    /** @brief Index of the segment before `seg` in its loop */
    [[nodiscard]] auto prev_segment(std::size_t seg) const -> std::size_t
    {
        const auto& s = segments[seg];
        return seg == loop_start[s.loop] ? loop_start[s.loop + 1] - 1 : seg - 1;
    }

    /** @brief Index of the segment after `seg` in its loop */
    [[nodiscard]] auto next_segment(std::size_t seg) const -> std::size_t
    {
        const auto& s = segments[seg];
        return seg + 1 == loop_start[s.loop + 1] ? loop_start[s.loop] : seg + 1;
    }

    /** @brief Steps along the loop between two segments, or kNone across loops */
    [[nodiscard]] auto loop_distance(std::size_t segA, std::size_t segB) const -> std::size_t
    {
        const auto& s = segments[segA];
        const auto& t = segments[segB];
        if (s.loop != t.loop) {
            return kNone;
        }
        const auto n = loop_size(s.loop);
        const auto d = s.idx > t.idx ? s.idx - t.idx : t.idx - s.idx;
        return std::min(d, n - d);
    }

    /**
     * @brief Mean boundary segment length of each chart
     *
     * This is a chart's length scale, so charts of different resolution are
     * each measured in their own units.
     */
    [[nodiscard]] auto chart_boundary_edges() const -> std::vector<T>
    {
        std::vector<T> len(num_charts, T(0));
        std::vector<std::size_t> count(num_charts, 0);
        for (const auto& s : segments) {
            len[s.chart] += std::hypot(uv[s.b][0] - uv[s.a][0], uv[s.b][1] - uv[s.a][1]);
            ++count[s.chart];
        }
        for (std::size_t c = 0; c < num_charts; ++c) {
            len[c] = count[c] > 0 ? len[c] / static_cast<T>(count[c]) : T(0);
        }
        return len;
    }

    /** @brief Length scale of a vertex's chart */
    [[nodiscard]] auto scale(std::size_t vertex) const -> T
    {
        return chart_scale[vertex_chart[vertex]];
    }

    /** @brief Winding of a face's chart */
    [[nodiscard]] auto sign(std::size_t face) const -> T { return chart_sign[face_chart(face)]; }

    /**
     * @brief True if segment `seg` is at or within two steps along the loop
     * of the vertex that starts segment `own`
     */
    [[nodiscard]] auto near_along_loop(std::size_t own, std::size_t seg) const -> bool
    {
        // A segment covers its start vertex and the one after it
        return loop_distance(own, seg) <= 2 or loop_distance(own, next_segment(seg)) <= 2;
    }

    /** @brief Chart a face belongs to */
    [[nodiscard]] auto face_chart(std::size_t face) const -> std::size_t
    {
        return vertex_chart[faces[face][0]];
    }

    /**
     * @brief Per chart: +1 if its faces are mostly counter-clockwise,
     * otherwise -1
     */
    [[nodiscard]] auto chart_orientations() const -> std::vector<T>
    {
        std::vector<T> area(num_charts, T(0));
        for (std::size_t f = 0; f < faces.size(); ++f) {
            const auto& t = faces[f];
            const auto a = Orient(uv[t[0]], uv[t[1]], uv[t[2]]);
            if (std::isfinite(a)) {
                area[face_chart(f)] += a;
            }
        }
        for (auto& a : area) {
            a = a >= T(0) ? T(1) : T(-1);
        }
        return area;
    }
};

/**
 * @brief Copy a mesh's UVs (`pos[0]`, `pos[1]`), faces and boundary loops
 *
 * @throws MeshException if a face is not a triangle
 */
template <class MeshPtr>
auto ExtractLayout(const MeshPtr& mesh)
{
    using T = typename std::remove_reference_t<decltype(*mesh)>::type;
    Layout<T> out;
    out.uv.reserve(mesh->num_vertices());
    for (const auto& v : mesh->vertices()) {
        out.uv.push_back({v->pos[0], v->pos[1]});
    }
    out.faces.reserve(mesh->num_faces());
    for (const auto& f : mesh->faces()) {
        std::array<std::size_t, 3> tri{};
        std::size_t n{0};
        for (const auto& e : *f) {
            if (n < 3) {
                tri[n] = e->vertex->idx;
            }
            ++n;
        }
        if (n != 3) {
            throw MeshException("Layout faces must be triangles");
        }
        out.faces.push_back(tri);
    }
    // Connected components become charts
    std::vector<std::size_t> parent(out.uv.size());
    std::iota(parent.begin(), parent.end(), std::size_t{0});
    auto find = [&](std::size_t v) {
        while (parent[v] != v) {
            parent[v] = parent[parent[v]];
            v = parent[v];
        }
        return v;
    };
    for (const auto& t : out.faces) {
        parent[find(t[1])] = find(t[0]);
        parent[find(t[2])] = find(t[0]);
    }
    out.vertex_chart.assign(out.uv.size(), kNone);
    for (std::size_t v = 0; v < out.uv.size(); ++v) {
        const auto root = find(v);
        if (out.vertex_chart[root] == kNone) {
            out.vertex_chart[root] = out.num_charts++;
        }
        out.vertex_chart[v] = out.vertex_chart[root];
    }
    out.vertex_segment.assign(out.uv.size(), kNone);
    out.loop_start.push_back(0);
    const auto loops = mesh->boundaries();
    for (std::size_t l = 0; l < loops.size(); ++l) {
        for (std::size_t i = 0; i < loops[l].size(); ++i) {
            const auto& e = loops[l][i];
            Segment s;
            s.loop = l;
            s.idx = i;
            s.a = e->vertex->idx;
            s.b = e->next->vertex->idx;
            s.third = e->pair->prev->vertex->idx;
            s.chart = out.vertex_chart[s.a];
            out.vertex_segment[s.a] = out.segments.size();
            out.segments.push_back(s);
        }
        out.loop_start.push_back(out.segments.size());
    }
    out.chart_scale = out.chart_boundary_edges();
    out.chart_sign = out.chart_orientations();
    return out;
}

/** @brief Write a layout's UVs back to a mesh's `pos[0]`, `pos[1]` */
template <class MeshPtr, typename T>
void ApplyLayout(const std::vector<Point<T>>& uv, const MeshPtr& mesh)
{
    for (const auto& v : mesh->vertices()) {
        v->pos[0] = uv[v->idx][0];
        v->pos[1] = uv[v->idx][1];
    }
}

/**
 * @brief Uniform grid hash over line segments
 *
 * A segment is stored in every cell it passes through, so two segments that
 * intersect always share a cell, and a segment within one cell width of a
 * point is found in the 3x3 block of cells around that point.
 */
template <typename T>
class SegmentGrid
{
public:
    /** @brief An empty grid */
    SegmentGrid() = default;

    /**
     * @brief Build the grid over a subset of a layout's segments
     *
     * @param uv Vertex positions
     * @param segments All boundary segments
     * @param ids Indices into `segments` to store
     * @param cell Cell width
     */
    SegmentGrid(const std::vector<Point<T>>& uv, const std::vector<Segment>& segments,
                const std::vector<std::size_t>& ids, T cell)
        : cell_{cell}
    {
        T maxAbs{0};
        for (auto id : ids) {
            for (auto v : {segments[id].a, segments[id].b}) {
                min_[0] = std::min(min_[0], uv[v][0]);
                min_[1] = std::min(min_[1], uv[v][1]);
                maxAbs = std::max({maxAbs, std::abs(uv[v][0]), std::abs(uv[v][1])});
            }
        }
        if (not(cell_ > T(0))) {
            cell_ = T(1);
        }
        // Slack so rounding at a cell border can't separate two segments
        pad_ = T(1e-3) * cell_ + T(8) * std::numeric_limits<T>::epsilon() * maxAbs;
        for (auto id : ids) {
            insert(id, uv[segments[id].a], uv[segments[id].b]);
        }
    }

    /** @brief Call fn(i, j) for segment pairs sharing a cell. Pairs may repeat. */
    template <class Fn>
    void for_each_pair(Fn&& fn) const
    {
        for (const auto& [key, ids] : cells_) {
            for (std::size_t i = 0; i < ids.size(); ++i) {
                for (std::size_t j = i + 1; j < ids.size(); ++j) {
                    fn(ids[i], ids[j]);
                }
            }
        }
    }

    /**
     * @brief Call fn(i) for segments in the 3x3 block of cells around p
     *
     * Segments may repeat.
     */
    template <class Fn>
    void for_each_near(const Point<T>& p, Fn&& fn) const
    {
        if (cells_.empty()) {
            return;
        }
        const auto cx = cell_of(p[0], 0);
        const auto cy = cell_of(p[1], 1);
        for (auto x = cx - 1; x <= cx + 1; ++x) {
            for (auto y = cy - 1; y <= cy + 1; ++y) {
                const auto it = cells_.find(key(x, y));
                if (it == cells_.end()) {
                    continue;
                }
                for (auto id : it->second) {
                    fn(id);
                }
            }
        }
    }

    /**
     * @brief Call fn(i) for segments sharing a cell with segment ab
     *
     * Finds every stored segment that intersects ab. Segments may repeat.
     */
    template <class Fn>
    void for_each_along(const Point<T>& a, const Point<T>& b, Fn&& fn) const
    {
        if (cells_.empty()) {
            return;
        }
        for_each_cell(a, b, [&](std::uint64_t k) {
            const auto it = cells_.find(k);
            if (it == cells_.end()) {
                return;
            }
            for (auto id : it->second) {
                fn(id);
            }
        });
    }

private:
    /** Cell coordinate of x along an axis. Not-a-number goes to cell 0. */
    [[nodiscard]] auto cell_of(T x, int axis) const -> std::int64_t
    {
        const auto c = std::floor((x - min_[axis]) / cell_);
        return std::isfinite(c) ? static_cast<std::int64_t>(c) : 0;
    }

    /** Hash key of a cell */
    static auto key(std::int64_t x, std::int64_t y) -> std::uint64_t
    {
        return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(x)) << 32) |
               static_cast<std::uint64_t>(static_cast<std::uint32_t>(y));
    }

    /** Call fn(key) for the cells segment ab passes through, one column at a time */
    template <class Fn>
    void for_each_cell(const Point<T>& a, const Point<T>& b, Fn&& fn) const
    {
        const auto cx0 = cell_of(std::min(a[0], b[0]), 0);
        const auto cx1 = cell_of(std::max(a[0], b[0]), 0);
        for (auto cx = cx0; cx <= cx1; ++cx) {
            auto ya = a[1];
            auto yb = b[1];
            if (cx0 != cx1) {
                const auto lo = min_[0] + static_cast<T>(cx) * cell_;
                const auto dx = b[0] - a[0];
                const auto t0 = std::clamp((lo - a[0]) / dx, T(0), T(1));
                const auto t1 = std::clamp((lo + cell_ - a[0]) / dx, T(0), T(1));
                ya = a[1] + t0 * (b[1] - a[1]);
                yb = a[1] + t1 * (b[1] - a[1]);
            }
            const auto cy0 = cell_of(std::min(ya, yb) - pad_, 1);
            const auto cy1 = cell_of(std::max(ya, yb) + pad_, 1);
            for (auto cy = cy0; cy <= cy1; ++cy) {
                fn(key(cx, cy));
            }
        }
    }

    /** Store a segment in the cells it passes through */
    void insert(std::size_t id, const Point<T>& a, const Point<T>& b)
    {
        for_each_cell(a, b, [&](std::uint64_t k) { cells_[k].push_back(id); });
    }

    /** Lower corner of the stored segments */
    Point<T> min_{std::numeric_limits<T>::max(), std::numeric_limits<T>::max()};
    /** Cell width */
    T cell_{1};
    /** Slack added when deciding which cells a segment touches */
    T pad_{0};
    /** Segment indices per occupied cell */
    std::unordered_map<std::uint64_t, std::vector<std::size_t>> cells_;
};

/**
 * @brief One SegmentGrid per chart, each with a cell width in units of its
 * chart's scale
 */
template <typename T>
class ChartGrids
{
public:
    /** @brief No grids */
    ChartGrids() = default;

    /**
     * @brief Hash a subset of a layout's segments
     *
     * @param layout The layout
     * @param uv Vertex positions, which may differ from the layout's own
     * @param ids Indices into `layout.segments` to store
     * @param factor Cell width, as a multiple of each chart's scale
     */
    ChartGrids(const Layout<T>& layout, const std::vector<Point<T>>& uv,
               const std::vector<std::size_t>& ids, T factor)
    {
        std::vector<std::vector<std::size_t>> byChart(layout.num_charts);
        for (auto id : ids) {
            byChart[layout.segments[id].chart].push_back(id);
        }
        build(layout, uv, byChart, factor);
    }

    /** @brief Hash every segment of a layout */
    ChartGrids(const Layout<T>& layout, const std::vector<Point<T>>& uv, T factor)
    {
        std::vector<std::vector<std::size_t>> byChart(layout.num_charts);
        for (std::size_t id = 0; id < layout.segments.size(); ++id) {
            byChart[layout.segments[id].chart].push_back(id);
        }
        build(layout, uv, byChart, factor);
    }

    /** @brief Call fn(i, j) for same-chart segment pairs sharing a cell */
    template <class Fn>
    void for_each_pair(Fn&& fn) const
    {
        for (const auto& g : grids_) {
            g.for_each_pair(fn);
        }
    }

    /** @brief SegmentGrid::for_each_near on one chart's grid */
    template <class Fn>
    void for_each_near(std::size_t chart, const Point<T>& p, Fn&& fn) const
    {
        grids_[chart].for_each_near(p, fn);
    }

    /** @brief SegmentGrid::for_each_along on one chart's grid */
    template <class Fn>
    void for_each_along(std::size_t chart, const Point<T>& a, const Point<T>& b, Fn&& fn) const
    {
        grids_[chart].for_each_along(a, b, fn);
    }

private:
    /** Build each chart's grid from its segment ids */
    void build(const Layout<T>& layout, const std::vector<Point<T>>& uv,
               const std::vector<std::vector<std::size_t>>& byChart, T factor)
    {
        grids_.resize(layout.num_charts);
        for (std::size_t c = 0; c < layout.num_charts; ++c) {
            if (not byChart[c].empty()) {
                grids_[c] =
                    SegmentGrid<T>(uv, layout.segments, byChart[c], factor * layout.chart_scale[c]);
            }
        }
    }

    /** One grid per chart */
    std::vector<SegmentGrid<T>> grids_;
};

/**
 * @brief True if any two of the given boundary segments properly cross
 *
 * Only segments of the same chart are compared, and only crossings interior
 * to both segments are detected, which is enough when the caller keeps the
 * boundary from touching itself.
 *
 * @param factor Grid cell width, as a multiple of each chart's scale
 */
template <typename T>
auto HasCrossing(const Layout<T>& layout, const std::vector<Point<T>>& uv,
                 const std::vector<std::size_t>& ids, T factor) -> bool
{
    const auto& segments = layout.segments;
    ChartGrids<T> grid(layout, uv, ids, factor);
    bool found{false};
    grid.for_each_pair([&](std::size_t i, std::size_t j) {
        const auto& s = segments[i];
        const auto& t = segments[j];
        found = found or SegmentsCross(uv[s.a], uv[s.b], uv[t.a], uv[t.b]);
    });
    return found;
}

/**
 * @brief True if direction b lies strictly inside the counter-clockwise
 * sector from direction a1 to direction a2
 */
template <typename T>
auto in_sector(const Point<T>& a1, const Point<T>& a2, const Point<T>& b) -> bool
{
    const Point<T> o{T(0), T(0)};
    const auto turn = Orient(o, a1, a2);
    if (turn > T(0)) {
        return Orient(o, a1, b) > T(0) and Orient(o, b, a2) > T(0);
    }
    if (turn < T(0)) {
        return not(Orient(o, a2, b) >= T(0) and Orient(o, b, a1) >= T(0));
    }
    return Orient(o, a1, b) > T(0);
}

/**
 * @brief True if a path through `p` along directions b1, b2 passes from one
 * side to the other of a path through `p` along directions a1, a2
 *
 * Returns false when it can't tell: a zero-length direction, or one path
 * leaving along the other.
 */
template <typename T>
auto PathsCrossAtPoint(const Point<T>& a1, const Point<T>& a2, const Point<T>& b1,
                       const Point<T>& b2) -> bool
{
    const Point<T> o{T(0), T(0)};
    auto dot = [](const Point<T>& u, const Point<T>& v) { return u[0] * v[0] + u[1] * v[1]; };
    auto same_ray = [&](const Point<T>& u, const Point<T>& v) {
        return Orient(o, u, v) == T(0) and dot(u, v) > T(0);
    };
    for (const auto& d : {a1, a2, b1, b2}) {
        if (d[0] == T(0) and d[1] == T(0)) {
            return false;
        }
    }
    if (same_ray(a1, a2) or same_ray(a1, b1) or same_ray(a1, b2) or same_ray(a2, b1) or
        same_ray(a2, b2)) {
        return false;
    }
    return in_sector(a1, a2, b1) != in_sector(a1, a2, b2);
}

/**
 * @brief Find every pair of boundary segments where a chart's boundary
 * passes through itself
 *
 * Reports crossings interior to both segments, and crossings that happen
 * exactly at a vertex: a vertex lying on another segment, or on another
 * vertex, with its two neighbours on opposite sides of the other path.
 * Segments that touch or overlap without passing through are not reported.
 *
 * @return Pairs of indices into `layout.segments`, each pair listed once
 */
template <typename T>
auto FindCrossings(const Layout<T>& layout) -> std::vector<std::pair<std::size_t, std::size_t>>
{
    const auto& uv = layout.uv;
    const auto& segs = layout.segments;
    auto dir = [&](std::size_t from, std::size_t to) {
        return Point<T>{uv[to][0] - uv[from][0], uv[to][1] - uv[from][1]};
    };
    // Is p on segment t, excluding t's end vertex?
    auto on_segment = [&](const Point<T>& p, const Segment& t) {
        const auto& a = uv[t.a];
        const auto& b = uv[t.b];
        return Orient(a, b, p) == T(0) and p != b and p[0] >= std::min(a[0], b[0]) and
               p[0] <= std::max(a[0], b[0]) and p[1] >= std::min(a[1], b[1]) and
               p[1] <= std::max(a[1], b[1]);
    };
    // Does the boundary through vertex s.a cross segment t at that vertex?
    auto crosses_at_start = [&](std::size_t si, std::size_t ti) {
        const auto& s = segs[si];
        const auto& t = segs[ti];
        if (not on_segment(uv[s.a], t)) {
            return false;
        }
        const auto sPrev = segs[layout.prev_segment(si)].a;
        // At t's own start vertex the other path is t's two loop neighbours
        const auto tPrev = uv[s.a] == uv[t.a] ? segs[layout.prev_segment(ti)].a : t.a;
        return PathsCrossAtPoint(dir(s.a, sPrev), dir(s.a, s.b), dir(s.a, tPrev), dir(s.a, t.b));
    };

    std::vector<std::pair<std::size_t, std::size_t>> hits;
    ChartGrids<T> grid(layout, uv, T(2));
    grid.for_each_pair([&](std::size_t i, std::size_t j) {
        const auto& s = segs[i];
        const auto& t = segs[j];
        if (s.a == t.a or s.a == t.b or s.b == t.a or s.b == t.b) {
            return;
        }
        bool hit = SegmentsCross(uv[s.a], uv[s.b], uv[t.a], uv[t.b]);
        if (not hit and uv[s.a] == uv[t.a]) {
            hit = crosses_at_start(i, j);
        } else if (not hit) {
            hit = crosses_at_start(i, j) or crosses_at_start(j, i);
        }
        if (hit) {
            hits.emplace_back(std::min(i, j), std::max(i, j));
        }
    });
    std::sort(hits.begin(), hits.end());
    hits.erase(std::unique(hits.begin(), hits.end()), hits.end());
    return hits;
}

/** @brief Vertex-to-vertex and vertex-to-face adjacency in compressed rows */
struct Adjacency {
    /** Row offsets into `neighbors`, one per vertex plus an end marker */
    std::vector<std::size_t> neighbor_start;
    /** Neighbouring vertices. A neighbour can appear more than once. */
    std::vector<std::size_t> neighbors;
    /** Row offsets into `faces`, one per vertex plus an end marker */
    std::vector<std::size_t> face_start;
    /** Faces around each vertex */
    std::vector<std::size_t> faces;
};

/** @brief Build the vertex adjacency of a layout */
template <typename T>
auto BuildAdjacency(const Layout<T>& layout) -> Adjacency
{
    const auto nv = layout.uv.size();
    Adjacency adj;
    adj.neighbor_start.assign(nv + 1, 0);
    adj.face_start.assign(nv + 1, 0);
    for (const auto& t : layout.faces) {
        for (auto v : t) {
            adj.neighbor_start[v + 1] += 2;
            adj.face_start[v + 1] += 1;
        }
    }
    for (std::size_t v = 0; v < nv; ++v) {
        adj.neighbor_start[v + 1] += adj.neighbor_start[v];
        adj.face_start[v + 1] += adj.face_start[v];
    }
    adj.neighbors.resize(adj.neighbor_start[nv]);
    adj.faces.resize(adj.face_start[nv]);
    auto nextNeighbor = adj.neighbor_start;
    auto nextFace = adj.face_start;
    for (std::size_t f = 0; f < layout.faces.size(); ++f) {
        const auto& t = layout.faces[f];
        for (std::size_t k = 0; k < 3; ++k) {
            adj.neighbors[nextNeighbor[t[k]]++] = t[(k + 1) % 3];
            adj.neighbors[nextNeighbor[t[k]]++] = t[(k + 2) % 3];
            adj.faces[nextFace[t[k]]++] = f;
        }
    }
    return adj;
}

/**
 * @brief Edge distance from each vertex to its nearest seed
 *
 * Only vertices fewer than `rings` edges from a seed get a distance. The
 * rest are kNone.
 *
 * @throws std::invalid_argument if a seed is not a vertex index
 */
inline auto PatchDistance(const Adjacency& adj, const std::vector<std::size_t>& seeds,
                          std::size_t rings) -> std::vector<std::size_t>
{
    const auto nv = adj.neighbor_start.size() - 1;
    std::vector<std::size_t> dist(nv, kNone);
    std::vector<std::size_t> queue;
    for (auto s : seeds) {
        if (s >= nv) {
            throw std::invalid_argument("Seed vertex index out of range");
        }
        if (dist[s] == kNone) {
            dist[s] = 0;
            queue.push_back(s);
        }
    }
    for (std::size_t head = 0; head < queue.size(); ++head) {
        const auto v = queue[head];
        if (dist[v] + 1 >= rings) {
            continue;
        }
        for (auto i = adj.neighbor_start[v]; i < adj.neighbor_start[v + 1]; ++i) {
            const auto w = adj.neighbors[i];
            if (dist[w] == kNone) {
                dist[w] = dist[v] + 1;
                queue.push_back(w);
            }
        }
    }
    if (rings == 0) {
        dist.assign(nv, kNone);
    }
    return dist;
}

/**
 * @brief Flag the vertices fewer than `rings` edges away from a seed
 *
 * With rings == 1 only the seeds are flagged.
 *
 * @throws std::invalid_argument if a seed is not a vertex index
 */
inline auto GrowPatch(const Adjacency& adj, const std::vector<std::size_t>& seeds,
                      std::size_t rings) -> std::vector<char>
{
    const auto dist = PatchDistance(adj, seeds, rings);
    std::vector<char> inPatch(dist.size(), 0);
    for (std::size_t v = 0; v < dist.size(); ++v) {
        inPatch[v] = dist[v] != kNone ? 1 : 0;
    }
    return inPatch;
}

/** @copydoc GrowPatch(const Adjacency&, const std::vector<std::size_t>&, std::size_t) */
template <typename T>
auto GrowPatch(const Layout<T>& layout, const std::vector<std::size_t>& seeds, std::size_t rings)
    -> std::vector<char>
{
    return GrowPatch(BuildAdjacency(layout), seeds, rings);
}

}  // namespace OpenABF::detail::layout
