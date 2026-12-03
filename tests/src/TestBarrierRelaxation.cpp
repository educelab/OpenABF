#include <array>
#include <cmath>
#include <limits>
#include <random>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "OpenABF/OpenABF.hpp"
#include "Utils.hpp"

using namespace OpenABF::tests;
using OpenABF::BarrierRelaxation;
using OpenABF::CaptureReferenceShapes;
using OpenABF::CheckInjectivity;

namespace dd = OpenABF::detail::distortion;
namespace dl = OpenABF::detail::layout;
namespace dr = OpenABF::detail::relax;

namespace
{
using Mesh = OpenABF::HalfEdgeMesh<double>;
using MeshF = OpenABF::HalfEdgeMesh<float>;
using Point = std::array<double, 2>;
using Triangle = std::array<Point, 3>;

/** Reference shape of a single 3D triangle */
auto ShapeOf(const std::array<std::array<double, 3>, 3>& p) -> dd::FaceShape<double>
{
    auto mesh = Mesh::New();
    for (const auto& v : p) {
        mesh->insert_vertex(v[0], v[1], v[2]);
    }
    mesh->insert_faces({{0, 1, 2}});
    return CaptureReferenceShapes(mesh).faces[0];
}

auto SignedArea2(const Triangle& t) -> double { return dl::Orient(t[0], t[1], t[2]); }

template <class MeshPtr>
auto Positions(const MeshPtr& mesh)
{
    using T = typename std::remove_reference_t<decltype(*mesh)>::type;
    std::vector<std::array<T, 2>> out;
    for (const auto& v : mesh->vertices()) {
        out.push_back({v->pos[0], v->pos[1]});
    }
    return out;
}

template <class A, class B>
auto MaxDistance(const A& a, const B& b) -> double
{
    double d{0};
    for (std::size_t i = 0; i < a.size(); ++i) {
        d = std::max(
            d, std::hypot(double(a[i][0]) - double(b[i][0]), double(a[i][1]) - double(b[i][1])));
    }
    return d;
}

/** Vertex indices of both lips of a ConstructCrackedGrid crack */
auto LipVertices(std::size_t rows, std::size_t cols, std::size_t crackRow, std::size_t crackLen)
    -> std::vector<std::size_t>
{
    std::vector<std::size_t> out;
    for (std::size_t c = 0; c < crackLen; ++c) {
        out.push_back(crackRow * cols + c);
        out.push_back(rows * cols + c);
    }
    return out;
}
}  // namespace

TEST(SymmetricDirichlet, ZeroAtReferenceAndUnderRotation)
{
    const auto shape = ShapeOf({{{0, 0, 0}, {2, 0, 1}, {0.5, 1.5, -0.5}}});
    ASSERT_TRUE(shape.valid);
    // The reference triangle laid flat, then rotated and translated
    const Triangle flat{Point{0, 0}, Point{shape.x1, 0}, Point{shape.x2[0], shape.x2[1]}};
    EXPECT_NEAR(dd::SymmetricDirichlet(shape, flat, 1.0), 0.0, 1e-12);
    const double c = std::cos(0.7), s = std::sin(0.7);
    Triangle moved;
    for (int i = 0; i < 3; ++i) {
        moved[i] = {c * flat[i][0] - s * flat[i][1] + 3, s * flat[i][0] + c * flat[i][1] - 1};
    }
    EXPECT_NEAR(dd::SymmetricDirichlet(shape, moved, 1.0), 0.0, 1e-12);
}

TEST(SymmetricDirichlet, PositiveWhenDistortedInfiniteWhenFlipped)
{
    const auto shape = ShapeOf({{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}});
    const Triangle stretched{Point{0, 0}, Point{2, 0}, Point{0, 1}};
    EXPECT_GT(dd::SymmetricDirichlet(shape, stretched, 1.0), 0.1);
    const Triangle flipped{Point{0, 0}, Point{0, 1}, Point{1, 0}};
    EXPECT_TRUE(std::isinf(dd::SymmetricDirichlet(shape, flipped, 1.0)));
    // A clockwise layout is the valid one when the layout's orientation is -1
    EXPECT_NEAR(dd::SymmetricDirichlet(shape, flipped, -1.0), 0.0, 1e-12);
    EXPECT_TRUE(std::isinf(dd::SymmetricDirichlet(shape, stretched, -1.0)));
}

TEST(SymmetricDirichlet, DegenerateReferenceIsInvalid)
{
    // The mesh rejects degenerate faces on insertion, so collapse one after
    auto mesh = Mesh::New();
    mesh->insert_vertices({{0., 0., 0.}, {1., 1., 1.}, {0., 1., 0.}});
    mesh->insert_faces({{0, 1, 2}});
    EXPECT_TRUE(CaptureReferenceShapes(mesh).faces[0].valid);
    mesh->vertex(2)->pos = {3., 3., 3.};
    EXPECT_FALSE(CaptureReferenceShapes(mesh).faces[0].valid);
    mesh->vertex(2)->pos = {0., 0., 0.};
    EXPECT_FALSE(CaptureReferenceShapes(mesh).faces[0].valid);
}

TEST(SymmetricDirichlet, GradientMatchesFiniteDifference)
{
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> jitter(-0.3, 0.3);
    for (int trial = 0; trial < 50; ++trial) {
        const auto shape = ShapeOf({{{jitter(rng), jitter(rng), jitter(rng)},
                                     {1 + jitter(rng), jitter(rng), jitter(rng)},
                                     {jitter(rng), 1 + jitter(rng), jitter(rng)}}});
        // Both layout orientations
        const double sign = trial % 2 == 0 ? 1.0 : -1.0;
        Triangle p{Point{jitter(rng), jitter(rng)}, Point{1.2 + jitter(rng), jitter(rng)},
                   Point{jitter(rng), sign * (0.9 + jitter(rng))}};
        Triangle grad;
        const auto e = dd::SymmetricDirichlet(shape, p, sign, &grad);
        ASSERT_TRUE(std::isfinite(e));
        const double h = 1e-6;
        for (int v = 0; v < 3; ++v) {
            for (int k = 0; k < 2; ++k) {
                auto plus = p, minus = p;
                plus[v][k] += h;
                minus[v][k] -= h;
                const auto fd = (dd::SymmetricDirichlet(shape, plus, sign) -
                                 dd::SymmetricDirichlet(shape, minus, sign)) /
                                (2 * h);
                EXPECT_NEAR(grad[v][k], fd, 1e-5 * (1 + std::abs(fd)));
            }
        }
    }
}

// Below the bound the triangle keeps its orientation; just past it, it doesn't
TEST(SymmetricDirichlet, FlipFreeStepIsFirstZeroOfArea)
{
    std::mt19937 rng(11);
    std::uniform_real_distribution<double> jitter(-0.3, 0.3), move(-2, 2);
    int finite{0};
    for (int trial = 0; trial < 500; ++trial) {
        const Triangle p{Point{jitter(rng), jitter(rng)}, Point{1 + jitter(rng), jitter(rng)},
                         Point{jitter(rng), 1 + jitter(rng)}};
        const Triangle d{Point{move(rng), move(rng)}, Point{move(rng), move(rng)},
                         Point{move(rng), move(rng)}};
        auto at = [&](double t) {
            Triangle q;
            for (int i = 0; i < 3; ++i) {
                q[i] = {p[i][0] + t * d[i][0], p[i][1] + t * d[i][1]};
            }
            return SignedArea2(q);
        };
        ASSERT_GT(at(0), 0);
        const auto bound = dd::FlipFreeStep(p, d);
        ASSERT_GT(bound, 0);
        const auto limit = std::isfinite(bound) ? bound : 100.0;
        for (int i = 0; i < 200; ++i) {
            EXPECT_GT(at(limit * 0.999 * i / 199.0), 0);
        }
        if (std::isfinite(bound)) {
            ++finite;
            EXPECT_LE(at(bound * 1.001), 0);
        }
    }
    EXPECT_GT(finite, 100);
}

TEST(SymmetricDirichlet, FlipFreeStepHandlesClockwiseAndStatic)
{
    const Triangle cw{Point{0, 0}, Point{0, 1}, Point{1, 0}};
    const Triangle still{Point{0, 0}, Point{0, 0}, Point{0, 0}};
    EXPECT_TRUE(std::isinf(dd::FlipFreeStep(cw, still)));
    // Vertex 0 heads straight for the opposite edge, 1/sqrt(2) away
    const Triangle toward{Point{1, 1}, Point{0, 0}, Point{0, 0}};
    EXPECT_NEAR(dd::FlipFreeStep(cw, toward), 0.5, 1e-12);
}

TEST(Barrier, ZeroOutsideWidthGrowsTowardContact)
{
    const Point a{0, 0}, b{2, 0};
    const double eps = 0.5;
    EXPECT_EQ(dr::Barrier(Point{1, 0.5}, a, b, eps), 0.0);
    EXPECT_EQ(dr::Barrier(Point{1, 3.0}, a, b, eps), 0.0);
    const auto far = dr::Barrier(Point{1, 0.4}, a, b, eps);
    const auto near = dr::Barrier(Point{1, 0.01}, a, b, eps);
    const auto nearer = dr::Barrier(Point{1, 0.0001}, a, b, eps);
    EXPECT_GT(far, 0.0);
    EXPECT_GT(near, far);
    EXPECT_GT(nearer, near);
    EXPECT_TRUE(std::isinf(dr::Barrier(Point{1, 0}, a, b, eps)));
    // Past an end of the segment the distance is to the end point
    EXPECT_EQ(dr::Barrier(Point{2.5, 0}, a, b, eps), 0.0);
    EXPECT_GT(dr::Barrier(Point{2.3, 0.1}, a, b, eps), 0.0);
}

TEST(Barrier, GradientMatchesFiniteDifference)
{
    const double eps = 0.5;
    // Closest point inside the segment, at its start, and at its end
    const std::vector<Triangle> cases{
        {Point{0.9, 0.2}, Point{0, 0}, Point{2, 0.3}},
        {Point{-0.2, 0.15}, Point{0, 0}, Point{2, 0.3}},
        {Point{2.2, 0.1}, Point{0, 0}, Point{2, 0.3}},
        {Point{0.4, -0.05}, Point{0, 0}, Point{1, 1}},
    };
    for (const auto& x : cases) {
        Triangle grad;
        const auto e = dr::Barrier(x[0], x[1], x[2], eps, &grad);
        ASSERT_GT(e, 0.0);
        const double h = 1e-7;
        for (int v = 0; v < 3; ++v) {
            for (int k = 0; k < 2; ++k) {
                auto plus = x, minus = x;
                plus[v][k] += h;
                minus[v][k] -= h;
                const auto fd = (dr::Barrier(plus[0], plus[1], plus[2], eps) -
                                 dr::Barrier(minus[0], minus[1], minus[2], eps)) /
                                (2 * h);
                EXPECT_NEAR(grad[v][k], fd, 1e-5 * (1 + std::abs(fd)));
            }
        }
    }
}

// The assembled energy over a patch: distortion and barrier terms together,
// with only the free vertices carrying a gradient
TEST(BarrierRelaxation, PatchEnergyGradientMatchesFiniteDifference)
{
    const std::size_t rows{8}, cols{8}, crackRow{4}, crackLen{6};
    auto mesh = ConstructCrackedGrid<Mesh>(rows, cols, crackRow, crackLen);
    const auto reference = CaptureReferenceShapes(mesh);
    SetCrackGap(mesh, rows, cols, crackRow, std::vector<double>(crackLen, 0.1));
    std::mt19937 rng(3);
    std::uniform_real_distribution<double> jitter(-0.03, 0.03);
    for (const auto& v : mesh->vertices()) {
        v->pos[0] += jitter(rng);
        v->pos[1] += jitter(rng);
    }

    auto layout = dl::ExtractLayout(mesh);
    const auto lips = LipVertices(rows, cols, crackRow, crackLen);
    const auto isFree = dl::GrowPatch(layout, lips, 2);
    const double eps = 0.5 * layout.chart_boundary_edges()[0];
    dr::Problem<double> problem(layout, reference, isFree, {eps}, 1.0);
    ASSERT_GT(problem.free_vertices().size(), lips.size());
    ASSERT_LT(problem.free_vertices().size(), layout.uv.size());

    auto uv = layout.uv;
    const auto pairs = problem.gather_pairs(uv);
    Eigen::Matrix<double, Eigen::Dynamic, 2> grad;
    const auto e = problem.energy(uv, pairs, &grad);
    ASSERT_TRUE(std::isfinite(e));
    ASSERT_GT(problem.last_barrier_energy(), 0.0);
    ASSERT_GT(problem.last_distortion_energy(), 0.0);
    ASSERT_EQ(static_cast<std::size_t>(grad.rows()), problem.free_vertices().size());

    const double h = 1e-6;
    for (std::size_t i = 0; i < problem.free_vertices().size(); ++i) {
        const auto v = problem.free_vertices()[i];
        for (int k = 0; k < 2; ++k) {
            const auto x = uv[v][k];
            uv[v][k] = x + h;
            const auto ePlus = problem.energy(uv, pairs, nullptr);
            uv[v][k] = x - h;
            const auto eMinus = problem.energy(uv, pairs, nullptr);
            uv[v][k] = x;
            const auto fd = (ePlus - eMinus) / (2 * h);
            EXPECT_NEAR(grad(i, k), fd, 1e-4 * (1 + std::abs(fd)));
        }
    }
}

TEST(BarrierRelaxation, UndistortedLayoutStaysPut)
{
    auto mesh = ConstructGrid<Mesh>(6, 6);
    const auto before = Positions(mesh);
    const auto reference = CaptureReferenceShapes(mesh);
    const auto result = BarrierRelaxation<double>::Compute(mesh, reference);
    EXPECT_LT(MaxDistance(before, Positions(mesh)), 1e-9);
    EXPECT_NEAR(result.final_energy, 0.0, 1e-12);
}

TEST(BarrierRelaxation, DisturbedLayoutReturnsToReference)
{
    const std::size_t cols{9};
    auto mesh = ConstructGrid<Mesh>(9, cols);
    const auto clean = Positions(mesh);
    const auto reference = CaptureReferenceShapes(mesh);
    const std::vector<std::size_t> seeds{4 * cols + 4, 4 * cols + 5, 5 * cols + 4};
    mesh->vertex(seeds[0])->pos[0] += 0.3;
    mesh->vertex(seeds[1])->pos[1] -= 0.25;
    mesh->vertex(seeds[2])->pos[0] -= 0.2;
    mesh->vertex(seeds[2])->pos[1] += 0.2;
    ASSERT_GT(MaxDistance(clean, Positions(mesh)), 0.25);

    BarrierRelaxation<double> relax;
    relax.set_rings(3);
    const auto result = relax.compute(mesh, reference, seeds);
    EXPECT_GT(result.iterations, 0u);
    EXPECT_LT(result.final_energy, 1e-3 * result.initial_energy);
    EXPECT_LT(MaxDistance(clean, Positions(mesh)), 1e-2);
    EXPECT_TRUE(CheckInjectivity(mesh).is_injective());
}

TEST(BarrierRelaxation, WorksInSinglePrecision)
{
    const std::size_t cols{9};
    auto mesh = ConstructGrid<MeshF>(9, cols);
    const auto clean = Positions(mesh);
    const auto reference = CaptureReferenceShapes(mesh);
    const std::vector<std::size_t> seeds{4 * cols + 4};
    mesh->vertex(seeds[0])->pos[0] += 0.3f;
    BarrierRelaxation<float> relax;
    relax.set_rings(3);
    const auto result = relax.compute(mesh, reference, seeds);
    EXPECT_LT(result.final_energy, 0.05f * result.initial_energy);
    EXPECT_LT(MaxDistance(clean, Positions(mesh)), 0.05);
}

// Only vertices fewer than `rings` steps from a seed may move
TEST(BarrierRelaxation, VerticesOutsidePatchDoNotMove)
{
    const std::size_t cols{12};
    auto mesh = ConstructGrid<Mesh>(12, cols);
    const auto reference = CaptureReferenceShapes(mesh);
    const std::size_t seed = 5 * cols + 5;
    // Disturb the seed and a far-away vertex that the patch must not fix
    mesh->vertex(seed)->pos[0] += 0.3;
    mesh->vertex(10 * cols + 10)->pos[0] += 0.2;
    const auto before = Positions(mesh);

    BarrierRelaxation<double> relax;
    relax.set_rings(2);
    relax.compute(mesh, reference, {seed});
    const auto after = Positions(mesh);
    std::size_t moved{0};
    for (std::size_t r = 0; r < 12; ++r) {
        for (std::size_t c = 0; c < cols; ++c) {
            const auto v = r * cols + c;
            const auto rowDist = r > 5 ? r - 5 : 5 - r;
            const auto colDist = c > 5 ? c - 5 : 5 - c;
            if (after[v] != before[v]) {
                ++moved;
                // Ring distance is at least the Chebyshev distance on this grid
                EXPECT_LT(std::max(rowDist, colDist), 2u) << "vertex " << v;
            }
        }
    }
    EXPECT_GT(moved, 0u);
}

// The reference is the overlapped layout, so the distortion term pulls the
// lips back through each other. The barrier and line search must hold them.
TEST(BarrierRelaxation, CrackNeverCrossesOrFlips)
{
    const std::size_t rows{10}, cols{10}, crackRow{5}, crackLen{7};
    const std::vector<double> overlapped{0.2, 0.2, -0.25, -0.25, -0.25, 0.2, 0.2};
    auto mesh = ConstructCrackedGrid<Mesh>(rows, cols, crackRow, crackLen);
    SetCrackGap(mesh, rows, cols, crackRow, overlapped);
    ASSERT_FALSE(CheckInjectivity(mesh).is_injective());
    const auto reference = CaptureReferenceShapes(mesh);
    const auto lips = LipVertices(rows, cols, crackRow, crackLen);

    for (std::size_t iters : {1, 2, 5, 20, 500}) {
        auto m = mesh->clone();
        SetCrackGap(m, rows, cols, crackRow, std::vector<double>(crackLen, 0.08));
        ASSERT_TRUE(CheckInjectivity(m).is_injective());
        BarrierRelaxation<double> relax;
        relax.set_rings(4);
        relax.set_max_iterations(iters);
        const auto result = relax.compute(m, reference, lips);
        const auto check = CheckInjectivity(m);
        EXPECT_TRUE(check.is_injective())
            << iters << " iterations: " << check.crossings.size() << " crossings, "
            << check.flipped_faces.size() << " flips";
        EXPECT_LE(result.final_energy, result.initial_energy);
        EXPECT_LE(result.iterations, iters);
    }
}

// Only the lower lip is in the patch. The reference pulls it up through the
// upper lip, which is fixed boundary the patch never touches.
TEST(BarrierRelaxation, PatchDoesNotCrossBoundaryOutsideIt)
{
    const std::size_t rows{10}, cols{10}, crackRow{5}, crackLen{7};
    auto mesh = ConstructCrackedGrid<Mesh>(rows, cols, crackRow, crackLen);
    SetCrackGap(mesh, rows, cols, crackRow,
                std::vector<double>{0.2, 0.2, -0.25, -0.25, -0.25, 0.2, 0.2});
    const auto reference = CaptureReferenceShapes(mesh);
    SetCrackGap(mesh, rows, cols, crackRow, std::vector<double>(crackLen, 0.08));
    ASSERT_TRUE(CheckInjectivity(mesh).is_injective());
    const auto before = Positions(mesh);

    const std::vector<std::size_t> seeds{crackRow * cols + 2, crackRow * cols + 3,
                                         crackRow * cols + 4};
    BarrierRelaxation<double> relax;
    relax.set_rings(1);
    relax.compute(mesh, reference, seeds);
    EXPECT_TRUE(CheckInjectivity(mesh).is_injective());
    const auto after = Positions(mesh);
    for (std::size_t c = 0; c < crackLen; ++c) {
        EXPECT_EQ(after[rows * cols + c], before[rows * cols + c]) << "upper lip column " << c;
        EXPECT_LT(after[crackRow * cols + c][1], after[rows * cols + c][1]) << "column " << c;
    }
}

// Charts are relaxed independently: one may lie on another, wind the other
// way and have a very different resolution
TEST(BarrierRelaxation, ChartsDoNotInteract)
{
    for (const auto& [mirror, scale] : {std::pair{false, 1.0}, std::pair{true, 1.0},
                                        std::pair{false, 100.0}, std::pair{true, 0.01}}) {
        auto mesh = ConstructGrid<Mesh>(6, 6);
        const auto first = AppendGrid(mesh, 5, 0.f, 0.f, mirror);
        for (auto v = first; v < mesh->num_vertices(); ++v) {
            mesh->vertex(v)->pos[0] = 0.5 + scale * mesh->vertex(v)->pos[0];
            mesh->vertex(v)->pos[1] = 0.5 + scale * mesh->vertex(v)->pos[1];
        }
        const auto reference = CaptureReferenceShapes(mesh);
        const auto rest = Positions(mesh);
        mesh->vertex(14)->pos[0] += 0.3;
        mesh->vertex(first + 12)->pos[1] += 0.3 * scale;
        const auto result = BarrierRelaxation<double>::Compute(mesh, reference);
        EXPECT_LT(result.final_energy, result.initial_energy);
        const auto after = Positions(mesh);
        for (std::size_t v = 0; v < after.size(); ++v) {
            const auto unit = v < first ? 1.0 : scale;
            EXPECT_LT(std::hypot(after[v][0] - rest[v][0], after[v][1] - rest[v][1]), 0.05 * unit)
                << "vertex " << v << " at scale " << scale;
        }
    }
}

// A chart that lies wholly inside the patch has nothing holding it in place.
// It must not drift while another chart in the same patch is anchored.
TEST(BarrierRelaxation, LooseChartInsidePatchDoesNotDrift)
{
    const std::size_t n{12};
    auto mesh = Mesh::New();
    for (std::size_t r = 0; r < n; ++r) {
        for (std::size_t c = 0; c < n; ++c) {
            mesh->insert_vertex(double(c), double(r), 0.0);
        }
    }
    const auto tri = mesh->num_vertices();
    mesh->insert_vertices({{20., 0., 0.}, {21., 0., 0.}, {20., 1., 0.}});
    std::vector<std::vector<std::size_t>> faces;
    for (std::size_t r = 0; r + 1 < n; ++r) {
        for (std::size_t c = 0; c + 1 < n; ++c) {
            const auto v0 = r * n + c, v1 = v0 + 1, v2 = v0 + n, v3 = v2 + 1;
            faces.push_back({v0, v2, v1});
            faces.push_back({v1, v2, v3});
        }
    }
    faces.push_back({tri, tri + 2, tri + 1});
    mesh->insert_faces(faces);
    const auto reference = CaptureReferenceShapes(mesh);
    mesh->vertex(5 * n + 5)->pos[0] += 0.3;
    mesh->vertex(tri + 1)->pos[0] += 0.3;
    auto centroid = [&]() {
        std::array<double, 2> c{0, 0};
        for (std::size_t i = 0; i < 3; ++i) {
            c[0] += mesh->vertex(tri + i)->pos[0] / 3;
            c[1] += mesh->vertex(tri + i)->pos[1] / 3;
        }
        return c;
    };
    const auto before = centroid();

    BarrierRelaxation<double> relax;
    relax.set_rings(3);
    const auto result = relax.compute(mesh, reference, {5 * n + 5, tri + 1});
    EXPECT_LT(result.final_energy, 1e-3 * result.initial_energy);
    const auto after = centroid();
    EXPECT_NEAR(after[0], before[0], 1e-6);
    EXPECT_NEAR(after[1], before[1], 1e-6);
}

// With nothing fixed in the way the leftover distortion spreads evenly and
// stops dead at the patch edge. The fade moves it away from the edge.
TEST(BarrierRelaxation, EdgeFadeMovesDistortionAwayFromPatchEdge)
{
    const std::size_t rows{20}, cols{20}, crackRow{10}, crackLen{8}, rings{6};
    auto mesh = ConstructCrackedGrid<Mesh>(rows, cols, crackRow, crackLen);
    SetCrackGap(mesh, rows, cols, crackRow,
                std::vector<double>{0.2, 0.2, -0.3, -0.3, -0.3, -0.3, 0.2, 0.2});
    const auto reference = CaptureReferenceShapes(mesh);
    SetCrackGap(mesh, rows, cols, crackRow, std::vector<double>(crackLen, 0.1));
    const auto lips = LipVertices(rows, cols, crackRow, crackLen);
    const auto layout = dl::ExtractLayout(mesh);
    const auto inPatch = dl::GrowPatch(layout, lips, rings);
    const auto sign = layout.chart_orientations()[0];

    // Distortion of the faces that straddle the patch edge, and of the rest
    auto run = [&](double fade) {
        auto m = mesh->clone();
        BarrierRelaxation<double> relax;
        relax.set_rings(rings);
        relax.set_edge_fade(fade);
        relax.compute(m, reference, lips);
        EXPECT_TRUE(CheckInjectivity(m).is_injective());
        const auto uv = Positions(m);
        double edge{0}, inside{0};
        for (std::size_t f = 0; f < layout.faces.size(); ++f) {
            const auto& t = layout.faces[f];
            const auto free = inPatch[t[0]] + inPatch[t[1]] + inPatch[t[2]];
            if (free == 0) {
                continue;
            }
            const auto e = dd::SymmetricDirichlet(reference.faces[f],
                                                  Triangle{uv[t[0]], uv[t[1]], uv[t[2]]}, sign);
            (free < 3 ? edge : inside) += e;
        }
        return std::pair{edge, inside};
    };
    const auto [plainEdge, plainInside] = run(0.0);
    const auto [fadedEdge, fadedInside] = run(2.0);
    ASSERT_GT(plainEdge, 0.0);
    EXPECT_LT(fadedEdge, 0.25 * plainEdge);
    EXPECT_GT(fadedInside, plainInside);
}

TEST(BarrierRelaxation, RejectsOverlappingStart)
{
    const std::size_t rows{8}, cols{8}, crackRow{4}, crackLen{6};
    auto mesh = ConstructCrackedGrid<Mesh>(rows, cols, crackRow, crackLen);
    const auto reference = CaptureReferenceShapes(mesh);
    SetCrackGap(mesh, rows, cols, crackRow,
                std::vector<double>{0.25, 0.25, -0.25, -0.25, 0.25, 0.25});
    const auto before = Positions(mesh);
    EXPECT_THROW(BarrierRelaxation<double>::Compute(mesh, reference), OpenABF::SolverException);
    EXPECT_EQ(Positions(mesh), before);
}

TEST(BarrierRelaxation, RejectsFlippedStart)
{
    auto mesh = ConstructGrid<Mesh>(5, 5);
    const auto reference = CaptureReferenceShapes(mesh);
    mesh->vertex(0)->pos[0] = 0.75;
    mesh->vertex(0)->pos[1] = 0.75;
    EXPECT_THROW(BarrierRelaxation<double>::Compute(mesh, reference), OpenABF::SolverException);
}

TEST(BarrierRelaxation, RejectsBadArguments)
{
    auto mesh = ConstructGrid<Mesh>(5, 5);
    const auto reference = CaptureReferenceShapes(mesh);
    const auto other = CaptureReferenceShapes(ConstructGrid<Mesh>(4, 4));
    BarrierRelaxation<double> relax;
    EXPECT_THROW(relax.compute(mesh, other), std::invalid_argument);
    EXPECT_THROW(relax.compute(mesh, reference, {1000}), std::invalid_argument);
    EXPECT_THROW(relax.set_barrier_width(0.0), std::invalid_argument);
    EXPECT_THROW(relax.set_barrier_stiffness(-1.0), std::invalid_argument);
    EXPECT_THROW(relax.set_edge_fade(-1.0), std::invalid_argument);
}

TEST(BarrierRelaxation, NoSeedsIsNoOp)
{
    auto mesh = ConstructGrid<Mesh>(5, 5);
    const auto reference = CaptureReferenceShapes(mesh);
    mesh->vertex(12)->pos[0] += 0.2;
    const auto before = Positions(mesh);
    const auto result =
        BarrierRelaxation<double>().compute(mesh, reference, std::vector<std::size_t>{});
    EXPECT_EQ(result.iterations, 0u);
    EXPECT_EQ(Positions(mesh), before);
}
