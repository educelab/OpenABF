#pragma once

#include "OpenABF/OpenABF.hpp"

namespace OpenABF::tests
{
/** Construct a triangular pyramid with an open bottom */
template <typename MeshType>
auto ConstructPyramid() -> typename MeshType::Pointer
{
    auto mesh = MeshType::New();
    mesh->insert_vertex(0, 0, 0);
    mesh->insert_vertex(2, 0, 0);
    mesh->insert_vertex(1, std::sqrt(3), 0);
    mesh->insert_vertex(1, std::sqrt(3) / 3, std::sqrt(6) * 2 / 3);

    mesh->insert_faces({{1, 3, 0}, {3, 2, 0}, {3, 1, 2}});
    return mesh;
}

/**
 * Construct a flat rectangular grid mesh, triangulated by splitting each quad
 * along its diagonal.  A (rows x cols) vertex grid produces (rows-1)*(cols-1)*2
 * triangles.  Interior vertex count = (rows-2)*(cols-2).
 *
 * Example: ConstructGrid<MeshType>(4, 4) → 16 vertices, 18 faces, 4 interior vertices.
 */
template <typename MeshType>
auto ConstructGrid(std::size_t rows, std::size_t cols) -> typename MeshType::Pointer
{
    auto mesh = MeshType::New();
    for (std::size_t r = 0; r < rows; ++r) {
        for (std::size_t c = 0; c < cols; ++c) {
            mesh->insert_vertex(static_cast<float>(c), static_cast<float>(r), 0.f);
        }
    }
    for (std::size_t r = 0; r < rows - 1; ++r) {
        for (std::size_t c = 0; c < cols - 1; ++c) {
            auto v0 = r * cols + c;
            auto v1 = r * cols + c + 1;
            auto v2 = (r + 1) * cols + c;
            auto v3 = (r + 1) * cols + c + 1;
            mesh->insert_faces({{v0, v2, v1}, {v1, v2, v3}});
        }
    }
    return mesh;
}
/**
 * Construct a UV hemisphere (half-sphere open at the equator).
 *
 * Vertex 0 is the north pole. The last ring of vertices forms the equatorial
 * boundary. Produces rings * sectors + 1 vertices and
 * 2 * (rings - 1) * sectors + sectors faces.
 *
 * Example: ConstructHemisphere(12, 24) → 289 vertices, 552 faces.
 */
template <class MeshType, typename T = float>
auto ConstructHemisphere(std::size_t rings, std::size_t sectors) -> typename MeshType::Pointer
{
    auto mesh = MeshType::New();

    // North pole (vertex 0)
    mesh->insert_vertex(T(0), T(0), T(1));

    // Latitude rings from near-pole to equator
    for (std::size_t r = 1; r <= rings; ++r) {
        T phi = PI<T> / T(2) * T(r) / T(rings);  // 0 at pole, π/2 at equator
        T sinPhi = std::sin(phi);
        T cosPhi = std::cos(phi);
        for (std::size_t s = 0; s < sectors; ++s) {
            T theta = T(2) * PI<T> * T(s) / T(sectors);
            mesh->insert_vertex(sinPhi * std::cos(theta), sinPhi * std::sin(theta), cosPhi);
        }
    }

    // Faces: polar cap (triangles from pole to first ring)
    std::vector<std::vector<std::size_t>> allFaces;
    for (std::size_t s = 0; s < sectors; ++s) {
        std::size_t next = (s + 1) % sectors;
        allFaces.push_back({0, 1 + s, 1 + next});
    }

    // Faces: quad strips between consecutive rings
    for (std::size_t r = 0; r < rings - 1; ++r) {
        std::size_t base0 = 1 + r * sectors;
        std::size_t base1 = 1 + (r + 1) * sectors;
        for (std::size_t s = 0; s < sectors; ++s) {
            std::size_t next = (s + 1) % sectors;
            allFaces.push_back({base0 + s, base1 + s, base0 + next});
            allFaces.push_back({base0 + next, base1 + s, base1 + next});
        }
    }

    mesh->insert_faces(allFaces);
    return mesh;
}

/**
 * Construct a wavy surface: a grid with z-displacement
 *   z = 0.3 * sin(2π x / (cols-1)) * cos(2π y / (rows-1))
 *
 * Same connectivity as ConstructGrid but with spatially varying curvature.
 *
 * Example: ConstructWavySurface(20, 20) → 400 vertices, 722 faces.
 */
template <class MeshType, typename T = float>
auto ConstructWavySurface(std::size_t rows, std::size_t cols) -> typename MeshType::Pointer
{
    auto mesh = MeshType::New();

    for (std::size_t r = 0; r < rows; ++r) {
        for (std::size_t c = 0; c < cols; ++c) {
            T x = T(c);
            T y = T(r);
            T z = T(0.3) * std::sin(T(2) * PI<T> * x / T(cols - 1)) *
                  std::cos(T(2) * PI<T> * y / T(rows - 1));
            mesh->insert_vertex(x, y, z);
        }
    }

    std::vector<std::vector<std::size_t>> faces;
    for (std::size_t r = 0; r < rows - 1; ++r) {
        for (std::size_t c = 0; c < cols - 1; ++c) {
            auto v0 = r * cols + c;
            auto v1 = r * cols + c + 1;
            auto v2 = (r + 1) * cols + c;
            auto v3 = (r + 1) * cols + c + 1;
            faces.push_back({v0, v2, v1});
            faces.push_back({v1, v2, v3});
        }
    }
    mesh->insert_faces(faces);

    return mesh;
}

/**
 * Construct a flat grid with a crack along row `crackRow`, running from the
 * left boundary to a tip at column `crackLen`.
 *
 * Crack vertices in columns [0, crackLen) are duplicated. The originals form
 * the lower lip (used by the faces below the crack). The duplicates form the
 * upper lip and have index rows * cols + c.
 */
template <typename MeshType>
auto ConstructCrackedGrid(std::size_t rows, std::size_t cols, std::size_t crackRow,
                          std::size_t crackLen) -> typename MeshType::Pointer
{
    auto mesh = MeshType::New();
    for (std::size_t r = 0; r < rows; ++r) {
        for (std::size_t c = 0; c < cols; ++c) {
            mesh->insert_vertex(static_cast<float>(c), static_cast<float>(r), 0.f);
        }
    }
    for (std::size_t c = 0; c < crackLen; ++c) {
        mesh->insert_vertex(static_cast<float>(c), static_cast<float>(crackRow), 0.f);
    }
    // Faces above the crack take the upper-lip copy of a bottom-row vertex
    auto bottom = [&](std::size_t r, std::size_t c) {
        return (r == crackRow and c < crackLen) ? rows * cols + c : r * cols + c;
    };
    std::vector<std::vector<std::size_t>> faces;
    for (std::size_t r = 0; r < rows - 1; ++r) {
        for (std::size_t c = 0; c < cols - 1; ++c) {
            auto v0 = bottom(r, c);
            auto v1 = bottom(r, c + 1);
            auto v2 = (r + 1) * cols + c;
            auto v3 = (r + 1) * cols + c + 1;
            faces.push_back({v0, v2, v1});
            faces.push_back({v1, v2, v3});
        }
    }
    mesh->insert_faces(faces);
    return mesh;
}

/**
 * Set the opening of a ConstructCrackedGrid crack. `gaps[c]` is the
 * half-width at column c: the lower lip moves to y = crackRow - gaps[c] and
 * the upper lip to y = crackRow + gaps[c]. A negative gap makes the lips
 * overlap.
 */
template <typename MeshPtr, typename T>
void SetCrackGap(const MeshPtr& mesh, std::size_t rows, std::size_t cols, std::size_t crackRow,
                 const std::vector<T>& gaps)
{
    using S = typename std::remove_reference_t<decltype(*mesh)>::type;
    for (std::size_t c = 0; c < gaps.size(); ++c) {
        mesh->vertex(crackRow * cols + c)->pos[1] = static_cast<S>(crackRow) - S(gaps[c]);
        mesh->vertex(rows * cols + c)->pos[1] = static_cast<S>(crackRow) + S(gaps[c]);
    }
}

/**
 * Construct a flat grid bent into an annular sector that sweeps
 * `sweepDegrees`. Rows run radially from `innerRadius` in unit steps and
 * columns run around the arc. A sweep past 360 makes the two ends overlap
 * without flipping any face.
 */
template <class MeshType, typename T = float>
auto ConstructBentStrip(std::size_t rows, std::size_t cols, T sweepDegrees, T innerRadius) ->
    typename MeshType::Pointer
{
    auto mesh = ConstructGrid<MeshType>(rows, cols);
    for (std::size_t r = 0; r < rows; ++r) {
        for (std::size_t c = 0; c < cols; ++c) {
            T radius = innerRadius + T(r);
            T theta = to_radians<T>(sweepDegrees) * T(c) / T(cols - 1);
            auto& pos = mesh->vertex(r * cols + c)->pos;
            pos[0] = radius * std::cos(theta);
            pos[1] = radius * std::sin(theta);
        }
    }
    return mesh;
}

/**
 * Construct a flat grid with one quad removed, leaving a square hole whose
 * lower-left corner is the vertex at (holeRow, holeCol).
 */
template <typename MeshType>
auto ConstructGridWithHole(std::size_t rows, std::size_t cols, std::size_t holeRow,
                           std::size_t holeCol) -> typename MeshType::Pointer
{
    auto mesh = MeshType::New();
    for (std::size_t r = 0; r < rows; ++r) {
        for (std::size_t c = 0; c < cols; ++c) {
            mesh->insert_vertex(static_cast<float>(c), static_cast<float>(r), 0.f);
        }
    }
    std::vector<std::vector<std::size_t>> faces;
    for (std::size_t r = 0; r < rows - 1; ++r) {
        for (std::size_t c = 0; c < cols - 1; ++c) {
            if (r == holeRow and c == holeCol) {
                continue;
            }
            auto v0 = r * cols + c;
            auto v1 = r * cols + c + 1;
            auto v2 = (r + 1) * cols + c;
            auto v3 = (r + 1) * cols + c + 1;
            faces.push_back({v0, v2, v1});
            faces.push_back({v1, v2, v3});
        }
    }
    mesh->insert_faces(faces);
    return mesh;
}

/**
 * Add an n x n unit grid to a mesh as a separate chart with its corner at
 * (x0, y0). A mirrored grid winds the other way.
 *
 * @return Index of the grid's first vertex
 */
template <class MeshPtr>
auto AppendGrid(const MeshPtr& mesh, std::size_t n, float x0, float y0, bool mirror = false)
    -> std::size_t
{
    const auto first = mesh->num_vertices();
    for (std::size_t r = 0; r < n; ++r) {
        for (std::size_t c = 0; c < n; ++c) {
            const auto x = mirror ? static_cast<float>(n - 1 - c) : static_cast<float>(c);
            mesh->insert_vertex(x0 + x, y0 + static_cast<float>(r), 0.f);
        }
    }
    std::vector<std::vector<std::size_t>> faces;
    for (std::size_t r = 0; r + 1 < n; ++r) {
        for (std::size_t c = 0; c + 1 < n; ++c) {
            const auto v0 = first + r * n + c, v1 = v0 + 1, v2 = v0 + n, v3 = v2 + 1;
            faces.push_back({v0, v2, v1});
            faces.push_back({v1, v2, v3});
        }
    }
    mesh->insert_faces(faces);
    return first;
}

/** UV position (`pos[0]`, `pos[1]`) of every vertex */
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

}  // namespace OpenABF::tests
