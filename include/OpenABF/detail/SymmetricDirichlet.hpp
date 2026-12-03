#pragma once

/** @file */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <type_traits>
#include <vector>

#include "OpenABF/Math.hpp"

namespace OpenABF::detail::distortion
{

/**
 * @brief The shape of one triangle, laid flat in its own plane
 *
 * Vertex 0 sits at the origin, vertex 1 at (x1, 0) and vertex 2 at x2, with
 * x2[1] > 0. A map from this shape to a triangle in a layout has a constant
 * 2x2 Jacobian, which is what the distortion energies are written in.
 */
template <typename T>
struct FaceShape {
    /** Distance from vertex 0 to vertex 1 */
    T x1{0};
    /** Position of vertex 2 */
    std::array<T, 2> x2{T(0), T(0)};
    /** Row-major inverse of the edge matrix [x1, x2[0]; 0, x2[1]] */
    std::array<T, 4> inv{T(0), T(0), T(0), T(0)};
    /** Triangle area */
    T area{0};
    /** False if the triangle is too thin to define a Jacobian */
    bool valid{false};
};

/** @brief Per-face reference shapes for a mesh, in face index order */
template <typename T>
struct ReferenceShapes {
    /** One shape per mesh face */
    std::vector<FaceShape<T>> faces;
};

/**
 * @brief Record the shape of every face from the mesh's current positions
 *
 * Uses all position components, so it captures a flat layout and a 3D surface
 * equally. Only edge lengths and angles are kept.
 *
 * @param layoutOnly If true, use only `pos[0]`, `pos[1]`: the shapes of the
 * layout, whatever the remaining components hold
 */
template <class MeshPtr>
auto CaptureReferenceShapes(const MeshPtr& mesh, bool layoutOnly = false)
{
    using T = typename std::remove_reference_t<decltype(*mesh)>::type;
    auto inner = [&](const auto& a, const auto& b) -> T {
        return layoutOnly ? a[0] * b[0] + a[1] * b[1] : dot(a, b);
    };
    ReferenceShapes<T> out;
    out.faces.reserve(mesh->num_faces());
    for (const auto& f : mesh->faces()) {
        const auto& e0 = f->head;
        const auto& p0 = e0->vertex->pos;
        const auto e1 = e0->next->vertex->pos - p0;
        const auto e2 = e0->next->next->vertex->pos - p0;
        const auto l1sq = inner(e1, e1);
        const auto l2sq = inner(e2, e2);
        FaceShape<T> s;
        s.x1 = std::sqrt(l1sq);
        if (s.x1 > T(0)) {
            s.x2[0] = inner(e1, e2) / s.x1;
            s.x2[1] = std::sqrt(std::max(T(0), l2sq - s.x2[0] * s.x2[0]));
        }
        s.area = s.x1 * s.x2[1] / T(2);
        const auto tol = T(64) * std::numeric_limits<T>::epsilon() * (l1sq + l2sq);
        s.valid = s.x1 * s.x2[1] > tol;
        if (s.valid) {
            s.inv = {T(1) / s.x1, -s.x2[0] / (s.x1 * s.x2[1]), T(0), T(1) / s.x2[1]};
        }
        out.faces.push_back(s);
    }
    return out;
}

/**
 * @brief Symmetric Dirichlet energy of one triangle against its reference
 *
 * With J the Jacobian of the map from the reference shape to triangle `p`,
 * this is |J|^2 + |J^-1|^2 - 4. It is zero when the triangle is congruent to
 * the reference and grows without bound as the triangle collapses
 * \cite smith2015bijective.
 *
 * @param ref Reference shape. Must be valid.
 * @param p Triangle vertex positions in the layout
 * @param sign Winding of the layout: +1 counter-clockwise, -1 clockwise
 * @param grad If given, receives the gradient with respect to each vertex
 * @return The energy, or infinity if the triangle is wound against `sign`
 * or has no area
 */
template <typename T>
auto SymmetricDirichlet(const FaceShape<T>& ref, const std::array<std::array<T, 2>, 3>& p, T sign,
                        std::array<std::array<T, 2>, 3>* grad = nullptr) -> T
{
    const auto u00 = p[1][0] - p[0][0];
    const auto u01 = p[2][0] - p[0][0];
    const auto u10 = p[1][1] - p[0][1];
    const auto u11 = p[2][1] - p[0][1];
    const auto& x = ref.inv;
    const auto a = u00 * x[0] + u01 * x[2];
    const auto b = u00 * x[1] + u01 * x[3];
    const auto c = u10 * x[0] + u11 * x[2];
    const auto d = u10 * x[1] + u11 * x[3];
    const auto det = a * d - b * c;
    if (not(sign * det > T(0))) {
        return std::numeric_limits<T>::infinity();
    }
    const auto fro = a * a + b * b + c * c + d * d;
    const auto invDet2 = T(1) / (det * det);
    if (grad) {
        // dE/dJ, then chain through J = U * inv
        const auto k1 = T(2) * (T(1) + invDet2);
        const auto k2 = T(2) * fro * invDet2 / det;
        const auto g0 = k1 * a - k2 * d;
        const auto g1 = k1 * b + k2 * c;
        const auto g2 = k1 * c + k2 * b;
        const auto g3 = k1 * d - k2 * a;
        (*grad)[1] = {g0 * x[0] + g1 * x[1], g2 * x[0] + g3 * x[1]};
        (*grad)[2] = {g0 * x[2] + g1 * x[3], g2 * x[2] + g3 * x[3]};
        (*grad)[0] = {-(*grad)[1][0] - (*grad)[2][0], -(*grad)[1][1] - (*grad)[2][1]};
    }
    return fro * (T(1) + invDet2) - T(4);
}

/**
 * @brief Largest step along `d` before triangle `p` loses its area
 *
 * The signed area of the triangle p + t * d is a quadratic in t. This returns
 * its smallest positive root, or infinity if the area never reaches zero. Any
 * step shorter than the result keeps the triangle's winding
 * \cite smith2015bijective.
 */
template <typename T>
auto FlipFreeStep(const std::array<std::array<T, 2>, 3>& p,
                  const std::array<std::array<T, 2>, 3>& d) -> T
{
    const auto e1x = p[1][0] - p[0][0];
    const auto e1y = p[1][1] - p[0][1];
    const auto e2x = p[2][0] - p[0][0];
    const auto e2y = p[2][1] - p[0][1];
    const auto f1x = d[1][0] - d[0][0];
    const auto f1y = d[1][1] - d[0][1];
    const auto f2x = d[2][0] - d[0][0];
    const auto f2y = d[2][1] - d[0][1];
    const auto qa = f1x * f2y - f1y * f2x;
    const auto qb = e1x * f2y + f1x * e2y - e1y * f2x - f1y * e2x;
    const auto qc = e1x * e2y - e1y * e2x;

    auto best = std::numeric_limits<T>::infinity();
    auto consider = [&](T t) {
        if (t > T(0) and t < best) {
            best = t;
        }
    };
    if (qa == T(0)) {
        if (qb != T(0)) {
            consider(-qc / qb);
        }
        return best;
    }
    const auto disc = qb * qb - T(4) * qa * qc;
    if (disc >= T(0)) {
        // Numerically stable form of the quadratic roots
        const auto q = -(qb + std::copysign(std::sqrt(disc), qb)) / T(2);
        consider(q / qa);
        if (q != T(0)) {
            consider(qc / q);
        }
    }
    return best;
}

}  // namespace OpenABF::detail::distortion
