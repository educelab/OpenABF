#include <array>
#include <cmath>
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
