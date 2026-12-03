#include <array>
#include <cmath>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "OpenABF/OpenABF.hpp"
#include "Utils.hpp"

using namespace OpenABF::tests;
using OpenABF::BarrierRelaxation;
using OpenABF::CaptureReferenceShapes;
using OpenABF::CheckInjectivity;
using OpenABF::OverlapRepair;
using OpenABF::RepairOverlaps;

namespace
{
using Mesh = OpenABF::HalfEdgeMesh<double>;
using MeshF = OpenABF::HalfEdgeMesh<float>;

const std::size_t kRows{10}, kCols{10}, kCrackRow{5}, kCrackLen{7};

/** A cracked grid whose lips overlap along the middle of the crack */
template <class MeshType>
auto OverlappingCrack() -> typename MeshType::Pointer
{
    using T = typename MeshType::type;
    auto mesh = ConstructCrackedGrid<MeshType>(kRows, kCols, kCrackRow, kCrackLen);
    SetCrackGap(mesh, kRows, kCols, kCrackRow,
                std::vector<T>{T(0.2), T(0.2), T(-0.25), T(-0.25), T(-0.25), T(0.2), T(0.2)});
    return mesh;
}

/**
 * The overlapping crack with a second chart lying across it. `scale` sets the
 * second chart's resolution relative to the crack's.
 */
auto OverlappingCrackWith(bool mirror, double scale = 1.0) -> Mesh::Pointer
{
    auto mesh = OverlappingCrack<Mesh>();
    const auto first = AppendGrid(mesh, 4, 0.f, 0.f, mirror);
    for (auto v = first; v < mesh->num_vertices(); ++v) {
        mesh->vertex(v)->pos[0] = 2.5 + scale * mesh->vertex(v)->pos[0];
        mesh->vertex(v)->pos[1] = 3.5 + scale * mesh->vertex(v)->pos[1];
    }
    return mesh;
}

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

/** Largest change of any corner angle between two layouts, in degrees */
template <class A, class MeshPtr>
auto MaxAngleChange(const A& before, const MeshPtr& mesh) -> double
{
    auto angle = [](const auto& o, const auto& a, const auto& b) {
        const double ux = a[0] - o[0], uy = a[1] - o[1], vx = b[0] - o[0], vy = b[1] - o[1];
        return std::atan2(std::abs(ux * vy - uy * vx), ux * vx + uy * vy);
    };
    const auto after = Positions(mesh);
    double worst{0};
    for (const auto& f : mesh->faces()) {
        std::array<std::size_t, 3> t{};
        std::size_t n{0};
        for (const auto& e : *f) {
            t[n++] = e->vertex->idx;
        }
        for (std::size_t k = 0; k < 3; ++k) {
            const auto o = t[k], a = t[(k + 1) % 3], b = t[(k + 2) % 3];
            worst = std::max(worst, std::abs(angle(after[o], after[a], after[b]) -
                                             angle(before[o], before[a], before[b])));
        }
    }
    return worst * 180.0 / 3.14159265358979323846;
}
}  // namespace

TEST(OverlapRepair, CrackOverlapIsRepaired)
{
    auto mesh = OverlappingCrack<Mesh>();
    const auto before = CheckInjectivity(mesh);
    ASSERT_EQ(before.crossings.size(), 2u);
    ASSERT_TRUE(before.flipped_faces.empty());

    const auto result = OverlapRepair<double>::Compute(mesh);
    EXPECT_TRUE(result.success);
    EXPECT_GT(result.iterations, 0u);
    EXPECT_EQ(result.crossings, 0u);
    EXPECT_EQ(result.flipped_faces, 0u);
    EXPECT_FALSE(result.moved_vertices.empty());

    const auto after = CheckInjectivity(mesh);
    EXPECT_TRUE(after.crossings.empty());
    EXPECT_TRUE(after.flipped_faces.empty());
    EXPECT_TRUE(after.is_injective());
}

TEST(OverlapRepair, CrackOverlapIsRepairedInSinglePrecision)
{
    auto mesh = OverlappingCrack<MeshF>();
    const auto result = OverlapRepair<float>::Compute(mesh);
    EXPECT_TRUE(result.success);
    EXPECT_TRUE(CheckInjectivity(mesh).is_injective());
}

// The same layout mirrored, so its faces wind the other way
TEST(OverlapRepair, CrackOverlapIsRepairedWhenMirrored)
{
    auto mesh = OverlappingCrack<Mesh>();
    for (const auto& v : mesh->vertices()) {
        v->pos[0] = -v->pos[0];
    }
    ASSERT_FALSE(CheckInjectivity(mesh).is_injective());
    EXPECT_TRUE(OverlapRepair<double>::Compute(mesh).success);
    EXPECT_TRUE(CheckInjectivity(mesh).is_injective());
}

TEST(OverlapRepair, BentStripOverlapIsRepaired)
{
    auto mesh = ConstructBentStrip<Mesh, double>(4, 24, 375.0, 6.0);
    const auto before = CheckInjectivity(mesh);
    ASSERT_FALSE(before.crossings.empty());
    ASSERT_TRUE(before.flipped_faces.empty());

    const auto result = OverlapRepair<double>::Compute(mesh);
    EXPECT_TRUE(result.success);
    const auto after = CheckInjectivity(mesh);
    EXPECT_TRUE(after.crossings.empty());
    EXPECT_TRUE(after.flipped_faces.empty());
}

// Only moved vertices are reported, and everything else is untouched
TEST(OverlapRepair, ReportsExactlyTheMovedVertices)
{
    auto mesh = OverlappingCrack<Mesh>();
    const auto before = Positions(mesh);
    OverlapRepair<double> repair;
    repair.set_rings(3);
    const auto result = repair.compute(mesh);
    ASSERT_TRUE(result.success);
    const auto after = Positions(mesh);
    std::vector<char> reported(before.size(), 0);
    for (auto v : result.moved_vertices) {
        reported[v] = 1;
    }
    std::size_t unmoved{0};
    for (std::size_t v = 0; v < before.size(); ++v) {
        if (not reported[v]) {
            EXPECT_EQ(after[v], before[v]) << "vertex " << v;
            ++unmoved;
        }
    }
    EXPECT_GT(unmoved, 0u);
}

TEST(OverlapRepair, OverlapFreeInputIsUnchanged)
{
    for (const auto& mesh : {ConstructGrid<Mesh>(6, 6), ConstructGridWithHole<Mesh>(5, 5, 2, 2),
                             ConstructBentStrip<Mesh, double>(3, 12, 330.0, 3.0)}) {
        const auto before = Positions(mesh);
        const auto result = OverlapRepair<double>::Compute(mesh);
        EXPECT_TRUE(result.success);
        EXPECT_EQ(result.iterations, 0u);
        EXPECT_TRUE(result.moved_vertices.empty());
        EXPECT_EQ(Positions(mesh), before);
    }
}

// Charts lying on top of each other are not overlap to repair
TEST(OverlapRepair, OverlapBetweenChartsIsIgnored)
{
    auto mesh = ConstructGrid<Mesh>(6, 6);
    AppendGrid(mesh, 4, 0.5f, 0.5f);
    const auto before = Positions(mesh);
    const auto result = OverlapRepair<double>::Compute(mesh);
    EXPECT_TRUE(result.success);
    EXPECT_EQ(result.iterations, 0u);
    EXPECT_EQ(Positions(mesh), before);
}

// A chart lying across the overlap isn't moved and doesn't change the repair,
// whatever its resolution
TEST(OverlapRepair, RepairLeavesOtherChartsAlone)
{
    auto alone = OverlappingCrack<Mesh>();
    ASSERT_TRUE(OverlapRepair<double>::Compute(alone).success);
    const auto expected = Positions(alone);

    for (const auto& [mirror, scale] : {std::pair{false, 1.0}, std::pair{true, 1.0},
                                        std::pair{false, 100.0}, std::pair{true, 0.01}}) {
        auto mesh = OverlappingCrackWith(mirror, scale);
        const auto first = alone->num_vertices();
        const auto before = Positions(mesh);
        const auto result = OverlapRepair<double>::Compute(mesh);
        EXPECT_TRUE(result.success);
        const auto after = Positions(mesh);
        for (std::size_t v = 0; v < first; ++v) {
            EXPECT_NEAR(after[v][0], expected[v][0], 1e-9);
            EXPECT_NEAR(after[v][1], expected[v][1], 1e-9);
        }
        for (std::size_t v = first; v < after.size(); ++v) {
            EXPECT_EQ(after[v], before[v]);
        }
        EXPECT_TRUE(CheckInjectivity(mesh).is_injective());
        EXPECT_TRUE(RepairOverlaps(OverlappingCrackWith(mirror, scale)).success());
    }
}

// Distances are measured in each chart's own edge lengths, so a much finer
// chart is repaired the same way as it would be at any other size
TEST(OverlapRepair, FineChartBesideCoarseChartIsRepairedAtItsOwnScale)
{
    auto alone = OverlappingCrack<Mesh>();
    ASSERT_TRUE(RepairOverlaps(alone).success());
    const auto expected = Positions(alone);

    const double scale{0.01};
    auto mesh = OverlappingCrack<Mesh>();
    for (const auto& v : mesh->vertices()) {
        v->pos[0] *= scale;
        v->pos[1] *= scale;
    }
    AppendGrid(mesh, 6, 20.f, 0.f);
    ASSERT_FALSE(CheckInjectivity(mesh).is_injective());
    EXPECT_TRUE(RepairOverlaps(mesh).success());
    EXPECT_TRUE(CheckInjectivity(mesh).is_injective());
    const auto after = Positions(mesh);
    for (std::size_t v = 0; v < expected.size(); ++v) {
        EXPECT_NEAR(after[v][0] / scale, expected[v][0], 1e-3);
        EXPECT_NEAR(after[v][1] / scale, expected[v][1], 1e-3);
    }
}

// A flipped face away from the overlap is not this algorithm's business
TEST(OverlapRepair, FlipOutsidePatchDoesNotBlockRepair)
{
    auto mesh = OverlappingCrack<Mesh>();
    mesh->vertex(0)->pos[0] = 0.75;
    mesh->vertex(0)->pos[1] = 0.75;
    ASSERT_EQ(CheckInjectivity(mesh).flipped_faces.size(), 1u);
    OverlapRepair<double> repair;
    repair.set_rings(3);
    const auto result = repair.compute(mesh);
    EXPECT_TRUE(result.success);
    const auto after = CheckInjectivity(mesh);
    EXPECT_TRUE(after.crossings.empty());
    EXPECT_EQ(after.flipped_faces, std::vector<std::size_t>{0});
}

// With no vertex free to move the repair cannot succeed. It must say so and
// hand back the layout it was given.
TEST(OverlapRepair, FailureIsReportedAndInputRestored)
{
    auto mesh = OverlappingCrack<Mesh>();
    const auto before = Positions(mesh);
    OverlapRepair<double> repair;
    repair.set_rings(0);
    repair.set_max_iterations(10);
    const auto result = repair.compute(mesh);
    EXPECT_FALSE(result.success);
    EXPECT_EQ(result.crossings, 2u);
    EXPECT_TRUE(result.moved_vertices.empty());
    EXPECT_EQ(Positions(mesh), before);
}

TEST(OverlapRepair, RunningOutOfIterationsIsFailure)
{
    auto mesh = OverlappingCrack<Mesh>();
    const auto before = Positions(mesh);
    OverlapRepair<double> repair;
    repair.set_max_iterations(0);
    const auto result = repair.compute(mesh);
    EXPECT_FALSE(result.success);
    EXPECT_EQ(Positions(mesh), before);
}

TEST(OverlapRepair, RejectsBadSettings)
{
    OverlapRepair<double> repair;
    EXPECT_THROW(repair.set_margin(0.0), std::invalid_argument);
    EXPECT_THROW(repair.set_weight(0.0), std::invalid_argument);
    EXPECT_THROW(repair.set_search_radius(-1.0), std::invalid_argument);
}

// Repair alone leaves the patch distorted; relaxing afterwards gives most of
// the original shapes back and keeps the layout overlap-free
TEST(RepairOverlaps, RepairsThenRelaxes)
{
    auto repaired = OverlappingCrack<Mesh>();
    const auto before = Positions(repaired);
    ASSERT_TRUE(OverlapRepair<double>::Compute(repaired).success);
    const auto repairOnly = MaxAngleChange(before, repaired);

    auto mesh = OverlappingCrack<Mesh>();
    const auto result = RepairOverlaps(mesh);
    EXPECT_TRUE(result.success());
    EXPECT_TRUE(result.repair.success);
    EXPECT_GT(result.relaxation.iterations, 0u);
    EXPECT_LT(result.relaxation.final_energy, result.relaxation.initial_energy);
    EXPECT_TRUE(CheckInjectivity(mesh).is_injective());
    EXPECT_LT(MaxAngleChange(before, mesh), repairOnly);
}

// The layout is pos[0], pos[1]. Whatever is left in pos[2] must not change
// the shapes the repair and relaxation aim for.
TEST(RepairOverlaps, IgnoresThirdCoordinate)
{
    auto flat = OverlappingCrack<Mesh>();
    auto mesh = OverlappingCrack<Mesh>();
    for (const auto& v : mesh->vertices()) {
        v->pos[2] = 3.0 * std::sin(0.9 * v->pos[0]) * std::cos(0.7 * v->pos[1]);
    }
    ASSERT_TRUE(RepairOverlaps(flat).success());
    ASSERT_TRUE(RepairOverlaps(mesh).success());
    EXPECT_EQ(Positions(mesh), Positions(flat));

    flat = OverlappingCrack<Mesh>();
    mesh = OverlappingCrack<Mesh>();
    for (const auto& v : mesh->vertices()) {
        v->pos[2] = 3.0 * std::sin(0.9 * v->pos[0]) * std::cos(0.7 * v->pos[1]);
    }
    ASSERT_TRUE(OverlapRepair<double>::Compute(flat).success);
    ASSERT_TRUE(OverlapRepair<double>::Compute(mesh).success);
    EXPECT_EQ(Positions(mesh), Positions(flat));
}

TEST(RepairOverlaps, AcceptsConfiguredAlgorithms)
{
    auto mesh = OverlappingCrack<Mesh>();
    OverlapRepair<double> repair;
    repair.set_rings(4);
    BarrierRelaxation<double> relax;
    relax.set_rings(3);
    relax.set_max_iterations(50);
    const auto result = RepairOverlaps(mesh, repair, relax);
    EXPECT_TRUE(result.success());
    EXPECT_LE(result.relaxation.iterations, 50u);
    EXPECT_TRUE(CheckInjectivity(mesh).is_injective());
}

TEST(RepairOverlaps, OverlapFreeInputIsUnchanged)
{
    auto mesh = ConstructGrid<Mesh>(6, 6);
    const auto before = Positions(mesh);
    const auto result = RepairOverlaps(mesh);
    EXPECT_TRUE(result.success());
    EXPECT_EQ(result.repair.iterations, 0u);
    EXPECT_EQ(result.relaxation.iterations, 0u);
    EXPECT_EQ(Positions(mesh), before);
}

TEST(RepairOverlaps, FailureRestoresInputAndSkipsRelaxation)
{
    auto mesh = OverlappingCrack<Mesh>();
    const auto before = Positions(mesh);
    OverlapRepair<double> repair;
    repair.set_rings(0);
    repair.set_max_iterations(10);
    const auto result = RepairOverlaps(mesh, repair, BarrierRelaxation<double>());
    EXPECT_FALSE(result.success());
    EXPECT_EQ(result.relaxation.iterations, 0u);
    EXPECT_EQ(Positions(mesh), before);
}

TEST(RepairOverlaps, BentStrip)
{
    auto mesh = ConstructBentStrip<Mesh, double>(4, 24, 375.0, 6.0);
    const auto result = RepairOverlaps(mesh);
    EXPECT_TRUE(result.success());
    EXPECT_TRUE(CheckInjectivity(mesh).is_injective());
}
