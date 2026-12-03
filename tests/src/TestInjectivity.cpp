#include <algorithm>
#include <array>
#include <limits>
#include <set>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "OpenABF/OpenABF.hpp"
#include "Utils.hpp"

using namespace OpenABF::tests;
using OpenABF::CheckInjectivity;

namespace
{

template <typename T>
class Injectivity : public ::testing::Test
{
public:
    using Mesh = OpenABF::HalfEdgeMesh<T>;
};
using ScalarTypes = ::testing::Types<float, double>;
TYPED_TEST_SUITE(Injectivity, ScalarTypes);

using Segment = std::array<std::size_t, 2>;
using SegmentPair = std::pair<Segment, Segment>;

/** Order-independent form of a pair of segments */
auto Normalize(Segment a, Segment b) -> SegmentPair
{
    std::sort(a.begin(), a.end());
    std::sort(b.begin(), b.end());
    return a < b ? SegmentPair{a, b} : SegmentPair{b, a};
}

template <class Result>
auto CrossingSet(const Result& result) -> std::set<SegmentPair>
{
    std::set<SegmentPair> out;
    for (const auto& c : result.crossings) {
        out.insert(Normalize(c.first, c.second));
    }
    return out;
}

/** All properly crossing boundary segment pairs, by testing every pair */
template <class MeshPtr>
auto BruteForceCrossings(const MeshPtr& mesh) -> std::set<SegmentPair>
{
    using T = typename std::remove_reference_t<decltype(*mesh)>::type;
    std::vector<Segment> segs;
    for (const auto& loop : mesh->boundaries()) {
        for (const auto& e : loop) {
            segs.push_back({e->vertex->idx, e->next->vertex->idx});
        }
    }
    auto orient = [&](std::size_t a, std::size_t b, std::size_t c) -> T {
        const auto& pa = mesh->vertex(a)->pos;
        const auto& pb = mesh->vertex(b)->pos;
        const auto& pc = mesh->vertex(c)->pos;
        return (pb[0] - pa[0]) * (pc[1] - pa[1]) - (pb[1] - pa[1]) * (pc[0] - pa[0]);
    };
    auto opposite = [](T a, T b) { return (a > 0 and b < 0) or (a < 0 and b > 0); };
    std::set<SegmentPair> out;
    for (std::size_t i = 0; i < segs.size(); ++i) {
        for (std::size_t j = i + 1; j < segs.size(); ++j) {
            const auto& s = segs[i];
            const auto& t = segs[j];
            if (opposite(orient(s[0], s[1], t[0]), orient(s[0], s[1], t[1])) and
                opposite(orient(t[0], t[1], s[0]), orient(t[0], t[1], s[1]))) {
                out.insert(Normalize(s, t));
            }
        }
    }
    return out;
}

template <class MeshPtr, typename T>
void SetUV(const MeshPtr& mesh, std::size_t idx, T u, T v)
{
    mesh->vertex(idx)->pos[0] = u;
    mesh->vertex(idx)->pos[1] = v;
}

}  // namespace

TYPED_TEST(Injectivity, CleanGridIsInjective)
{
    auto mesh = ConstructGrid<typename TestFixture::Mesh>(5, 5);
    auto result = CheckInjectivity(mesh);
    EXPECT_TRUE(result.flipped_faces.empty());
    EXPECT_TRUE(result.degenerate_faces.empty());
    EXPECT_TRUE(result.crossings.empty());
    EXPECT_TRUE(result.inverted_loops.empty());
    EXPECT_EQ(result.num_boundary_loops, 1u);
    EXPECT_TRUE(result.is_injective());
}

TYPED_TEST(Injectivity, EmptyMeshIsInjective)
{
    auto mesh = TestFixture::Mesh::New();
    auto result = CheckInjectivity(mesh);
    EXPECT_EQ(result.num_boundary_loops, 0u);
    EXPECT_TRUE(result.is_injective());
}

// Vertex 0 is a corner used only by face 0. Pushing it across the opposite
// edge flips that one face and creates no boundary crossing.
TYPED_TEST(Injectivity, OneFlippedFace)
{
    using T = TypeParam;
    auto mesh = ConstructGrid<typename TestFixture::Mesh>(5, 5);
    SetUV(mesh, 0, T(0.75), T(0.75));
    auto result = CheckInjectivity(mesh);
    EXPECT_EQ(result.flipped_faces, std::vector<std::size_t>{0});
    EXPECT_TRUE(result.degenerate_faces.empty());
    EXPECT_TRUE(result.crossings.empty());
    EXPECT_FALSE(result.is_injective());
}

// Flips are judged against the majority orientation, whichever it is
TYPED_TEST(Injectivity, FlipsFollowMajorityOrientation)
{
    using T = TypeParam;
    auto mesh = ConstructGrid<typename TestFixture::Mesh>(5, 5);
    SetUV(mesh, 0, T(0.75), T(0.75));
    for (const auto& v : mesh->vertices()) {
        v->pos[0] = -v->pos[0];
    }
    auto result = CheckInjectivity(mesh);
    EXPECT_EQ(result.flipped_faces, std::vector<std::size_t>{0});
}

TYPED_TEST(Injectivity, DegenerateFaceCountedSeparately)
{
    using T = TypeParam;
    auto mesh = ConstructGrid<typename TestFixture::Mesh>(5, 5);
    SetUV(mesh, 0, T(1), T(0));  // onto vertex 1
    auto result = CheckInjectivity(mesh);
    EXPECT_TRUE(result.flipped_faces.empty());
    EXPECT_EQ(result.degenerate_faces, std::vector<std::size_t>{0});
    EXPECT_TRUE(result.crossings.empty());
    EXPECT_FALSE(result.is_injective());
}

// A face with a coordinate that isn't a number has no winding to judge
TYPED_TEST(Injectivity, NonFiniteFaceIsNotInjective)
{
    using T = TypeParam;
    for (const auto bad :
         {std::numeric_limits<T>::quiet_NaN(), std::numeric_limits<T>::infinity()}) {
        auto mesh = ConstructGrid<typename TestFixture::Mesh>(5, 5);
        SetUV(mesh, 0, bad, T(0));
        auto result = CheckInjectivity(mesh);
        EXPECT_EQ(result.degenerate_faces, std::vector<std::size_t>{0});
        EXPECT_TRUE(result.flipped_faces.empty());
        EXPECT_FALSE(result.is_injective());
    }
}

// Each chart has its own winding, so a mirrored chart is not a flipped one
TYPED_TEST(Injectivity, ChartsAreJudgedAgainstTheirOwnWinding)
{
    using T = TypeParam;
    using Mesh = typename TestFixture::Mesh;
    const std::size_t n{4};
    auto mesh = Mesh::New();
    for (std::size_t chart = 0; chart < 2; ++chart) {
        for (std::size_t r = 0; r < n; ++r) {
            for (std::size_t c = 0; c < n; ++c) {
                // The second chart is mirrored and set well clear of the first
                const auto x = chart == 0 ? T(c) : T(10) - T(c);
                mesh->insert_vertex(x, T(r), T(0));
            }
        }
    }
    std::vector<std::vector<std::size_t>> faces;
    for (std::size_t chart = 0; chart < 2; ++chart) {
        for (std::size_t r = 0; r + 1 < n; ++r) {
            for (std::size_t c = 0; c + 1 < n; ++c) {
                const auto v0 = chart * n * n + r * n + c, v1 = v0 + 1, v2 = v0 + n, v3 = v2 + 1;
                faces.push_back({v0, v2, v1});
                faces.push_back({v1, v2, v3});
            }
        }
    }
    mesh->insert_faces(faces);
    auto result = CheckInjectivity(mesh);
    EXPECT_TRUE(result.flipped_faces.empty());
    EXPECT_TRUE(result.inverted_loops.empty());
    EXPECT_TRUE(result.is_injective());

    // Corner vertex of the mirrored chart, used only by its first face
    const auto firstFace = 2 * (n - 1) * (n - 1);
    SetUV(mesh, n * n, T(9.25), T(0.75));
    result = CheckInjectivity(mesh);
    EXPECT_EQ(result.flipped_faces, std::vector<std::size_t>{firstFace});
}

// Where charts sit relative to each other is up to packing, not this check
TYPED_TEST(Injectivity, OverlapBetweenChartsIsNotReported)
{
    using Mesh = typename TestFixture::Mesh;
    for (const bool mirror : {false, true}) {
        auto mesh = ConstructGrid<Mesh>(4, 4);
        AppendGrid(mesh, 4, 0.5f, 0.5f, mirror);
        const auto result = CheckInjectivity(mesh);
        EXPECT_TRUE(result.crossings.empty());
        EXPECT_TRUE(result.is_injective());
    }
}

// The lips swap sides between columns 1-2 and swap back between 3-4
TYPED_TEST(Injectivity, CrackOverlapCrossings)
{
    using T = TypeParam;
    const std::size_t rows{8}, cols{8}, crackRow{4};
    auto mesh = ConstructCrackedGrid<typename TestFixture::Mesh>(rows, cols, crackRow, 6);
    SetCrackGap(mesh, rows, cols, crackRow,
                std::vector<T>{T(0.25), T(0.25), T(-0.25), T(-0.25), T(0.25), T(0.25)});
    auto result = CheckInjectivity(mesh);
    EXPECT_TRUE(result.flipped_faces.empty());
    EXPECT_EQ(result.num_boundary_loops, 1u);
    EXPECT_FALSE(result.is_injective());

    const auto lower = crackRow * cols;
    const auto upper = rows * cols;
    const std::set<SegmentPair> expected{
        Normalize({lower + 1, lower + 2}, {upper + 1, upper + 2}),
        Normalize({lower + 3, lower + 4}, {upper + 3, upper + 4}),
    };
    EXPECT_EQ(result.crossings.size(), 2u);
    EXPECT_EQ(CrossingSet(result), expected);
    EXPECT_EQ(CrossingSet(result), BruteForceCrossings(mesh));
}

TYPED_TEST(Injectivity, OpenCrackIsInjective)
{
    using T = TypeParam;
    const std::size_t rows{8}, cols{8}, crackRow{4};
    auto mesh = ConstructCrackedGrid<typename TestFixture::Mesh>(rows, cols, crackRow, 6);
    SetCrackGap(mesh, rows, cols, crackRow, std::vector<T>(6, T(0.25)));
    EXPECT_TRUE(CheckInjectivity(mesh).is_injective());
}

// A closed crack has coincident vertices and collinear overlapping segments,
// but the lips never pass through each other
TYPED_TEST(Injectivity, TouchingLipsAreNotCrossings)
{
    auto mesh = ConstructCrackedGrid<typename TestFixture::Mesh>(8, 8, 4, 6);
    auto result = CheckInjectivity(mesh);
    EXPECT_TRUE(result.crossings.empty());
    EXPECT_TRUE(result.is_injective());
}

// A lip vertex lands exactly on the other lip and then retreats
TYPED_TEST(Injectivity, VertexTouchingSegmentIsNotCrossing)
{
    using T = TypeParam;
    const std::size_t rows{8}, cols{8}, crackRow{4};
    auto mesh = ConstructCrackedGrid<typename TestFixture::Mesh>(rows, cols, crackRow, 6);
    SetCrackGap(mesh, rows, cols, crackRow, std::vector<T>(6, T(0.25)));
    SetUV(mesh, crackRow * cols + 2, T(2.5), T(4.25));
    auto result = CheckInjectivity(mesh);
    EXPECT_TRUE(result.crossings.empty());
}

// A lip vertex lands exactly on the other lip and the lip carries on through.
// It comes back with an ordinary crossing between columns 3 and 4.
TYPED_TEST(Injectivity, VertexPassingThroughSegmentIsCrossing)
{
    using T = TypeParam;
    const std::size_t rows{8}, cols{8}, crackRow{4};
    auto mesh = ConstructCrackedGrid<typename TestFixture::Mesh>(rows, cols, crackRow, 6);
    SetCrackGap(mesh, rows, cols, crackRow, std::vector<T>(6, T(0.25)));
    SetUV(mesh, crackRow * cols + 2, T(2.5), T(4.25));
    SetUV(mesh, crackRow * cols + 3, T(3), T(4.5));
    auto result = CheckInjectivity(mesh);
    EXPECT_EQ(result.crossings.size(), 2u);
    EXPECT_EQ(BruteForceCrossings(mesh).size(), 1u);
    EXPECT_FALSE(result.is_injective());
}

// The lips swap at the mouth and swap back at column 3, both times exactly
// at a pair of coincident vertices
TYPED_TEST(Injectivity, LipsCrossingAtCoincidentVertices)
{
    using T = TypeParam;
    const std::size_t rows{8}, cols{8}, crackRow{4};
    auto mesh = ConstructCrackedGrid<typename TestFixture::Mesh>(rows, cols, crackRow, 6);
    SetCrackGap(mesh, rows, cols, crackRow,
                std::vector<T>{T(0), T(-0.25), T(-0.25), T(0), T(0.25), T(0.25)});
    auto result = CheckInjectivity(mesh);
    EXPECT_TRUE(BruteForceCrossings(mesh).empty());
    EXPECT_EQ(result.crossings.size(), 2u);
    EXPECT_FALSE(result.is_injective());
}

TYPED_TEST(Injectivity, BentStripEndsOverlap)
{
    using T = TypeParam;
    auto mesh = ConstructBentStrip<typename TestFixture::Mesh, T>(3, 12, T(390), T(3));
    auto result = CheckInjectivity(mesh);
    EXPECT_TRUE(result.flipped_faces.empty());
    EXPECT_FALSE(result.crossings.empty());
    EXPECT_EQ(CrossingSet(result), BruteForceCrossings(mesh));
    EXPECT_FALSE(result.is_injective());
}

TYPED_TEST(Injectivity, BentStripShortOfFullTurnIsInjective)
{
    using T = TypeParam;
    auto mesh = ConstructBentStrip<typename TestFixture::Mesh, T>(3, 12, T(330), T(3));
    EXPECT_TRUE(CheckInjectivity(mesh).is_injective());
}

TYPED_TEST(Injectivity, HoleIsInjective)
{
    auto mesh = ConstructGridWithHole<typename TestFixture::Mesh>(5, 5, 2, 2);
    auto result = CheckInjectivity(mesh);
    EXPECT_EQ(result.num_boundary_loops, 2u);
    EXPECT_TRUE(result.inverted_loops.empty());
    EXPECT_TRUE(result.is_injective());
}

// An outer boundary vertex pushed into the hole crosses the hole's loop
TYPED_TEST(Injectivity, CrossingBetweenLoops)
{
    using T = TypeParam;
    auto mesh = ConstructGridWithHole<typename TestFixture::Mesh>(4, 4, 1, 1);
    SetUV(mesh, 1, T(1.25), T(1.5));
    auto result = CheckInjectivity(mesh);
    EXPECT_EQ(result.crossings.size(), 2u);
    EXPECT_EQ(CrossingSet(result), BruteForceCrossings(mesh));
}

// Mirroring the hole's corners reverses the direction of its loop
TYPED_TEST(Injectivity, InvertedHoleLoop)
{
    const std::size_t cols{5};
    auto mesh = ConstructGridWithHole<typename TestFixture::Mesh>(5, cols, 2, 2);
    std::swap(mesh->vertex(2 * cols + 2)->pos, mesh->vertex(2 * cols + 3)->pos);
    std::swap(mesh->vertex(3 * cols + 2)->pos, mesh->vertex(3 * cols + 3)->pos);
    auto result = CheckInjectivity(mesh);
    ASSERT_EQ(result.inverted_loops.size(), 1u);
    const std::set<std::size_t> hole{2 * cols + 2, 2 * cols + 3, 3 * cols + 2, 3 * cols + 3};
    EXPECT_EQ(hole.count(result.inverted_loops[0]), 1u);
    EXPECT_FALSE(result.is_injective());
}

// The grid hash must agree with the all-pairs test on a larger layout
TYPED_TEST(Injectivity, LargeBentStripMatchesBruteForce)
{
    using T = TypeParam;
    auto mesh = ConstructBentStrip<typename TestFixture::Mesh, T>(6, 101, T(377), T(20));
    auto result = CheckInjectivity(mesh);
    EXPECT_FALSE(result.crossings.empty());
    EXPECT_EQ(CrossingSet(result), BruteForceCrossings(mesh));
}
