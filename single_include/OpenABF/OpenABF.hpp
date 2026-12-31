/*
OpenABF
https://gitlab.com/educelab/OpenABF

Copyright 2025 EduceLab

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

   http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
*/
#pragma once

// clang-format off
// #include "OpenABF/Exceptions.hpp"


#include <stdexcept>
#include <string>

namespace OpenABF
{

/** @brief Solver exception */
class SolverException : public std::runtime_error
{
public:
    /** @brief Constructor with message */
    explicit SolverException(const char* msg) : std::runtime_error(msg) {}
    /** @brief Constructor with message */
    explicit SolverException(const std::string& msg) : std::runtime_error(msg) {}
};

/** @brief Solver exception */
class MeshException : public std::runtime_error
{
public:
    /** @brief Constructor with message */
    explicit MeshException(const char* msg) : std::runtime_error(msg) {}
    /** @brief Constructor with message */
    explicit MeshException(const std::string& msg) : std::runtime_error(msg) {}
};

}  // namespace OpenABF
// #include "OpenABF/Math.hpp"


#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace OpenABF
{

/** @brief Pi, templated for floating-point type */
template <class T>
constexpr T PI = T(3.1415926535897932385L);

/** @brief Inf, templated for floating-point type */
template <class T>
constexpr T INF = std::numeric_limits<T>::infinity();

/** @brief Vector dot product (inner product) */
template <typename T1, typename T2>
auto dot(const T1& a, const T2& b)
{
    using Ret = decltype(*std::begin(a));
    return std::inner_product(std::begin(a), std::end(a), std::begin(b), Ret(0));
}
/** @brief Vector cross product */
template <typename T1, typename T2>
auto cross(const T1& a, const T2& b) -> T1
{
    T1 c;
    c[0] = a[1] * b[2] - a[2] * b[1];
    c[1] = a[2] * b[0] - a[0] * b[2];
    c[2] = a[0] * b[1] - a[1] * b[0];
    return c;
}

/** @brief Norm type enumeration */
enum class Norm {
    L1,  /**< \f$L_1\f$ norm */
    L2,  /**< \f$L_2\f$ norm */
    LInf /**< \f$L_{Inf}\f$ norm */
};

/** @brief Compute vector norm */
template <class Vector>
auto norm(const Vector& v, Norm norm = Norm::L2)
{
    using Ret = decltype(*std::begin(v));
    switch (norm) {
        case Norm::L1: {
            return std::accumulate(std::begin(v), std::end(v), Ret(0),
                                   [](auto a, auto b) { return a + std::abs(b); });
        }
        case Norm::L2: {
            auto sum = std::accumulate(std::begin(v), std::end(v), Ret(0),
                                       [](auto a, auto b) { return a + (b * b); });
            return std::sqrt(sum);
        }
        case Norm::LInf: {
            return std::abs(*std::max_element(std::begin(v), std::end(v), [](auto a, auto b) {
                return std::abs(a) < std::abs(b);
            }));
        }
    }
    throw std::invalid_argument("Invalid norm option");
}

/** @brief Normalize a vector (i.e. compute a unit vector) */
template <class Vector>
auto normalize(Vector v)
{
    return v / norm(v, Norm::L2);
}

/** @brief Compute the interior angle between two vectors */
template <class Vector1, class Vector2>
auto interior_angle(const Vector1& a, const Vector2& b)
{
    return std::acos(dot(a, b) / (norm(a, Norm::L2) * norm(b, Norm::L2)));
}

/** @brief Convert degrees to radians */
template <typename T = float, typename T2,
          std::enable_if_t<std::is_floating_point_v<T>, bool> = true>
constexpr auto to_radians(T2 deg) -> T
{
    return deg * PI<T> / T(180);
}

/** @brief Convert radians to degrees */
template <typename T = float, typename T2,
          std::enable_if_t<std::is_floating_point_v<T>, bool> = true>
constexpr auto to_degrees(T2 rad) -> T
{
    return rad * T(180) / PI<T>;
}

}  // namespace OpenABF
// #include "OpenABF/Vec.hpp"


#include <array>
#include <iostream>

// #include "OpenABF/Math.hpp"


namespace OpenABF
{
/**
 * @brief N-dimensional vector class
 *
 * Essentially a wrapper around std::array that makes it more convenient for
 * vector math purposes.
 *
 * @tparam T Element type
 * @tparam Dims Number of elements
 */
template <typename T, std::size_t Dims, std::enable_if_t<std::is_arithmetic<T>::value, bool> = true>
class Vec
{
    /** Underlying element storage */
    using Container = std::array<T, Dims>;

public:
    /** @brief Number of dimensions (elements) in the vector */
    static constexpr std::size_t Dimensions = Dims;

    /** Element type */
    using value_type = T;
    /** Vector size type */
    using size_type = typename Container::size_type;
    /** Difference type */
    using difference_type = typename Container::difference_type;
    /** Reference type */
    using reference = value_type&;
    /** Const reference type */
    using const_reference = const value_type&;
    /** Pointer type */
    using pointer = value_type*;
    /** Const pointer type */
    using const_pointer = const value_type*;
    /** Iterator type */
    using iterator = typename Container::iterator;
    /** Const iterator type */
    using const_iterator = typename Container::const_iterator;
    /** Reverse iterator type */
    using reverse_iterator = typename Container::reverse_iterator;
    /** Const reverse iterator type */
    using const_reverse_iterator = typename Container::const_reverse_iterator;

    /** @brief Default constructor */
    Vec() { val_.fill(0); }

    /**
     * @brief Construct with element values
     *
     * The number of arguments provided must match Dims.
     */
    template <typename... Args>
    explicit Vec(Args... args)
    {
        static_assert(sizeof...(args) == Dims, "Incorrect number of arguments");
        std::size_t i{0};
        ((val_[i++] = args), ...);
    }

    /** @brief Copy constructor */
    template <typename Vector>
    explicit Vec(const Vector& vec)
    {
        std::copy(std::begin(vec), std::end(vec), val_.begin());
    }

    /** @brief Bounds-checked element access */
    constexpr reference at(size_type pos) { return val_.at(pos); }
    /** @brief Bounds-checked element access */
    constexpr const_reference at(size_type pos) const { return val_.at(pos); }
    /** @brief Element access */
    constexpr reference operator[](size_type i) { return val_[i]; }
    /** @brief Element access */
    constexpr const_reference operator[](size_type i) const { return val_[i]; }

    /** @brief First element */
    constexpr reference front() { return val_.front(); }
    /** @brief First element */
    constexpr const_reference front() const { return val_.front(); }
    /** @brief Last element */
    constexpr reference back() { return val_.back(); }
    /** @brief Last element */
    constexpr const_reference back() const { return val_.back(); }

    /** @brief Get a pointer to the first element of the raw data */
    constexpr pointer data() { return val_.data(); }
    /** @brief Get a pointer to the first element of the raw data */
    constexpr const_pointer data() const { return val_.data(); }

    /** @brief Get an iterator to the first element of the vector */
    constexpr iterator begin() noexcept { return val_.begin(); }
    /** @brief Get an iterator to the first element of the vector */
    constexpr const_iterator begin() const noexcept { return val_.begin(); }
    /** @brief Get an iterator to the first element of the vector */
    constexpr const_iterator cbegin() const noexcept { return val_.cbegin(); }

    /** @brief Get an iterator to one past the last element in the vector */
    constexpr iterator end() noexcept { return val_.end(); }
    /** @brief Get an iterator to one past the last element in the vector */
    constexpr const_iterator end() const noexcept { return val_.end(); }
    /** @brief Get an iterator to one past the last element in the vector */
    constexpr const_iterator cend() const noexcept { return val_.cend(); }

    /** @brief Get an iterator to the first element of the reverse vector */
    constexpr reverse_iterator rbegin() noexcept { return val_.rbegin(); }
    /** @brief Get an iterator to the first element of the reverse vector */
    constexpr const_reverse_iterator rbegin() const noexcept { return val_.rbegin(); }
    /** @brief Get an iterator to the first element of the reverse vector */
    constexpr const_reverse_iterator crbegin() const noexcept { return val_.crbegin(); }

    /**
     * @brief Get an iterator to one past the last element in the reverse vector
     */
    constexpr reverse_iterator rend() noexcept { return val_.rend(); }
    /**
     * @brief Get an iterator to one past the last element in the reverse vector
     */
    constexpr const_reverse_iterator rend() const noexcept { return val_.rend(); }
    /**
     * @brief Get an iterator to one past the last element in the reverse vector
     */
    constexpr const_reverse_iterator crend() const noexcept { return val_.crend(); }

    /** @brief Return whether the vector is empty (uninitialized) */
    constexpr bool empty() const noexcept { return val_.empty(); }
    /** @brief Return the number of elements in the vector */
    constexpr size_type size() const noexcept { return val_.size(); }

    /** @brief Fill the vector with a value */
    constexpr void fill(const T& value) { val_.fill(value); }
    /** @brief Swap this vector with another vector */
    constexpr void swap(Vec& other) noexcept { val_.swap(other.val_); }

    /** @brief Equality comparison operator */
    bool operator==(const Vec& rhs) const { return val_ == rhs.val_; }
    /** @brief Inequality comparison operator */
    bool operator!=(const Vec& rhs) const { return val_ != rhs.val_; }

    /** @brief Assignment operator */
    template <class Vector>
    Vec& operator=(const Vector& b)
    {
        std::size_t idx{0};
        for (auto& v : val_) {
            v = b[idx++];
        }
        return *this;
    }

    /** @brief Assignment operator for std::initializer_list */
    template <typename T2>
    Vec& operator=(const std::initializer_list<T2>& b)
    {
        auto it = b.begin();
        for (auto& v : val_) {
            v = *it;
            it++;
        }
        return *this;
    }

    /** @brief Addition assignment operator */
    template <class Vector>
    Vec& operator+=(const Vector& b)
    {
        std::size_t idx{0};
        for (auto& v : val_) {
            v += b[idx++];
        }
        return *this;
    }

    /** @brief Addition operator */
    template <class Vector>
    friend Vec operator+(Vec lhs, const Vector& rhs)
    {
        lhs += rhs;
        return lhs;
    }

    /** @brief Subtraction assignment operator */
    template <class Vector>
    Vec& operator-=(const Vector& b)
    {
        std::size_t idx{0};
        for (auto& v : val_) {
            v -= b[idx++];
        }
        return *this;
    }

    /** @brief Subtraction operator */
    template <class Vector>
    friend Vec operator-(Vec lhs, const Vector& rhs)
    {
        lhs -= rhs;
        return lhs;
    }

    /** @brief Multiplication assignment operator */
    template <typename T2, std::enable_if_t<std::is_arithmetic<T2>::value, bool> = true>
    Vec& operator*=(const T2& b)
    {
        for (auto& v : val_) {
            v *= b;
        }
        return *this;
    }

    /** @brief Multiplication operator */
    template <typename T2, std::enable_if_t<std::is_arithmetic<T2>::value, bool> = true>
    friend Vec operator*(Vec lhs, const T2& rhs)
    {
        lhs *= rhs;
        return lhs;
    }

    /** @brief Division assignment operator */
    template <typename T2, std::enable_if_t<std::is_arithmetic<T2>::value, bool> = true>
    Vec& operator/=(const T2& b)
    {
        for (auto& v : val_) {
            v /= b;
        }
        return *this;
    }

    /** @brief Division operator */
    template <typename T2, std::enable_if_t<std::is_arithmetic<T2>::value, bool> = true>
    friend Vec operator/(Vec lhs, const T2& rhs)
    {
        lhs /= rhs;
        return lhs;
    }

    /** @brief Compute the vector dot product (i.e. inner product) */
    template <class Vector>
    T dot(const Vector& v)
    {
        return OpenABF::dot(val_, v);
    }

    /** @brief Compute the vector cross product */
    template <class Vector, std::size_t D = Dims>
    std::enable_if_t<D == 3, Vec> cross(const Vector& v)
    {
        return OpenABF::cross(*this, v);
    }

    /** @brief Compute the vector magnitude */
    T magnitude() const { return OpenABF::norm(*this, Norm::L2); }

    /** @brief Return the unit vector of this vector */
    Vec unit() const { return OpenABF::normalize(*this); }

private:
    /** Values */
    Container val_{};
};

/** @brief 3D, 32-bit float vector */
using Vec3f = Vec<float, 3>;
/** @brief 3D, 64-bit float vector */
using Vec3d = Vec<double, 3>;

/** Debug: Print a vector to a std::ostream */
template <typename T, std::size_t Dims>
std::ostream& operator<<(std::ostream& os, const Vec<T, Dims>& vec)
{
    os << "[";
    std::size_t i{0};
    for (const auto& v : vec) {
        if (i++ > 0) {
            os << ", ";
        }
        os << v;
    }
    os << "]";
    return os;
}

}  // namespace OpenABF


// #include "OpenABF/HalfEdgeMesh.hpp"


#include <algorithm>
#include <array>
#include <iterator>
#include <map>
#include <memory>
#include <optional>
#include <queue>
#include <sstream>
#include <unordered_map>
#include <unordered_set>
#include <vector>

// #include "OpenABF/Exceptions.hpp"

// #include "OpenABF/Vec.hpp"


namespace OpenABF
{

namespace traits
{
/** @brief Default HalfEdgeMesh vertex traits */
template <typename T>
struct DefaultVertexTraits {
};

/** @brief Default HalfEdgeMesh edge traits */
template <typename T>
struct DefaultEdgeTraits {
    /** Edge internal angle */
    T alpha{0};
};

/** @brief Default HalfEdgeMesh face traits */
template <typename T>
struct DefaultFaceTraits {
};
}  // namespace traits

namespace detail
{
/** Debug: Print a vector of elements to a string */
template <typename T>
auto vec_to_string(const T& v) -> std::string
{
    std::ostringstream ss;
    ss << '[';
    for (std::size_t i = 0; i < std::size(v); ++i) {
        if (i != 0)
            ss << ", ";
        ss << std::begin(v)[i];
    }
    ss << ']';
    return ss.str();
}

/**
 * Returns a copy of @p v with every element matching @p p removed. Naming
 * matches std::remove_if (predicate selects elements to drop), NOT the
 * conventional `filter` semantic where the predicate selects what to keep.
 */
template <class ForwardContainer, class UnaryPred>
auto remove_if(ForwardContainer v, UnaryPred p)
{
    auto end = std::remove_if(std::begin(v), std::end(v), p);
    v.erase(end, std::end(v));
    return v;
}

/**
 * @brief Lightweight non-owning range adapter holding begin/end iterators
 *
 * Supports range-based for loops, empty(), and front(). Used as the return
 * type for lazy mesh iteration methods.
 */
template <typename Iter>
struct Range {
    /** First iterator in the range. */
    Iter first_;
    /** One-past-last iterator in the range. */
    Iter last_;
    /** Range begin iterator. */
    auto begin() const -> Iter { return first_; }
    /** Range end iterator. */
    auto end() const -> Iter { return last_; }
    /** True if the range is empty. */
    auto empty() const -> bool { return first_ == last_; }
    /** First element of the range. */
    auto front() const -> decltype(*first_) { return *first_; }
};

/**
 * @brief Input iterator that skips elements not matching a predicate
 *
 * Wraps a base iterator and advances automatically past elements for which
 * pred(*it) is false.
 */
template <typename Iter, typename Pred>
class FilteringIterator
{
public:
    /** Difference type. */
    using difference_type = std::ptrdiff_t;
    /** Value type. */
    using value_type = typename std::iterator_traits<Iter>::value_type;
    /** Pointer type. */
    using pointer = typename std::iterator_traits<Iter>::pointer;
    /** Reference type. */
    using reference = typename std::iterator_traits<Iter>::reference;
    /** Iterator category. */
    using iterator_category = std::input_iterator_tag;

    /** Default constructor. */
    FilteringIterator() = default;
    /** Construct over `[current, end)` filtering by `pred`. */
    FilteringIterator(Iter current, Iter end, Pred pred) : current_{current}, end_{end}, pred_{pred}
    {
        advance_to_next();
    }

    /** Dereference. */
    auto operator*() const -> reference { return *current_; }
    /** Member access. */
    auto operator->() const -> pointer { return &*current_; }

    /** Pre-increment; skips elements failing `pred`. */
    auto operator++() -> FilteringIterator&
    {
        ++current_;
        advance_to_next();
        return *this;
    }

    /** Equality. */
    auto operator==(const FilteringIterator& other) const -> bool
    {
        return current_ == other.current_;
    }
    /** Inequality. */
    auto operator!=(const FilteringIterator& other) const -> bool { return !(*this == other); }

private:
    /** Advance `current_` past elements failing `pred_`. */
    void advance_to_next()
    {
        while (current_ != end_ && !pred_(*current_)) {
            ++current_;
        }
    }

    /** Underlying iterator position. */
    Iter current_{};
    /** Underlying end iterator. */
    Iter end_{};
    /** Predicate selecting which elements to visit. */
    Pred pred_{};
};
}  // namespace detail

/**
 * @brief Compute the internal angles of a face
 *
 * Updates the current angle (DefaultEdgeTraits::alpha) with the internal angles
 * derived from the face's vertex positions. Useful if you want to reset a face
 * after being processed by ABF or ABFPlusPlus.
 *
 * @tparam FacePtr A Face-type pointer implementing DefaultEdgeTraits
 * @throws MeshException If interior angle is NaN or Inf
 */
template <class FacePtr>
void ComputeFaceAngles(FacePtr& face)
{
    for (auto& e : *face) {
        auto ab = e->next->vertex->pos - e->vertex->pos;
        auto ac = e->next->next->vertex->pos - e->vertex->pos;
        e->alpha = interior_angle(ab, ac);
        if (std::isnan(e->alpha) or std::isinf(e->alpha)) {
            auto msg = "Interior angle for edge " + std::to_string(e->idx) + " is nan/inf";
            throw MeshException(msg);
        }
    }
}

/**
 * @brief Compute the internal angles for all faces in a mesh
 *
 * Runs ComputeFaceAngles on all faces in the mesh. Useful if you want to reset
 * a mesh after running through ABF or ABFPlusPlus.
 *
 * @tparam MeshPtr A Mesh-type pointer with faces implementing DefaultEdgeTraits
 */
template <class MeshPtr>
void ComputeMeshAngles(MeshPtr& mesh)
{
    for (auto& f : mesh->faces()) {
        ComputeFaceAngles(f);
    }
}

/** @brief Determines if mesh is open or closed */
template <class MeshPtr>
auto HasBoundary(const MeshPtr& mesh) -> bool
{
    for (const auto& v : mesh->vertices()) {
        if (v->is_boundary()) {
            return true;
        }
    }
    return false;
}

/**
 * @brief Check if a mesh has unreferenced vertices
 *
 * @note This only checks if the vertex is associated with at least one edge.
 * A face is not currently guaranteed.
 */
template <class MeshPtr>
auto HasUnreferencedVertices(const MeshPtr& mesh) -> bool
{
    for (const auto& v : mesh->vertices()) {
        if (v->edges.empty()) {
            return true;
        }
    }
    return false;
}

/**
 * @brief Get a list of unreferenced vertices
 *
 * @note This only checks if the vertex is associated with at least one edge.
 * A face is not currently guaranteed.
 */
template <class MeshPtr>
auto UnreferencedVertices(const MeshPtr& mesh) -> std::vector<std::size_t>
{
    std::vector<std::size_t> indices;
    for (const auto& v : mesh->vertices()) {
        if (v->edges.empty()) {
            indices.emplace_back(v->idx);
        }
    }
    return indices;
}

/** @brief Check if mesh is manifold */
template <class MeshPtr>
auto IsManifold(const MeshPtr& mesh) -> bool
{
    // insert_faces won't allow non-manifold edges, but vertices may still be
    // non-manifold if update_boundary was never called, so check those here
    for (const auto& v : mesh->vertices()) {
        if (not v->is_manifold()) {
            return false;
        }
    }
    return true;
}

/**
 * @brief Find an edge path between two vertices
 *
 * Uses Dijkstra's algorithm to find the shortest path between two vertices.
 * Distance is measured using the edge lengths of the mesh. The returned mesh
 * is not guaranteed to be the _only_ shortest path (there may be many which
 * have the same length), but only the first discovered.
 *
 * If the returned list is empty, the endpoints are the same or a path between
 * the two endpoints does not exist (i.e. the mesh has multiple connected
 * components).
 *
 * @returns std::vector<EdgePtr>
 */
template <class MeshPtr>
auto FindEdgePath(const MeshPtr& mesh, std::size_t from, std::size_t to)
{
    using Mesh = std::remove_reference_t<decltype(*mesh)>;
    using Value = typename Mesh::type;
    using EdgePtr = typename Mesh::EdgePtr;

    // End points are the same
    if (from == to) {
        return std::vector<EdgePtr>{};
    }

    struct Node {
        using Ptr = std::shared_ptr<Node>;
        std::size_t idx{0};
        Value dist{INF<Value>};
        Ptr prev{nullptr};
        EdgePtr fromEdge{nullptr};
    };

    // Build a list of all nodes
    std::vector<typename Node::Ptr> nodes;
    nodes.reserve(mesh->num_vertices());
    for (std::size_t i = 0; i < mesh->num_vertices(); ++i) {
        auto n = std::make_shared<Node>();
        n->idx = i;
        if (i == from) {
            n->dist = 0;
        }
        nodes.push_back(n);
    }

    // Build a queue
    struct Compare {
        auto operator()(const typename Node::Ptr& p, const typename Node::Ptr& q) const -> bool
        {
            return p->dist > q->dist;
        }
    };
    using Queue = std::priority_queue<typename Node::Ptr, std::vector<typename Node::Ptr>, Compare>;
    Queue queue;
    queue.push(nodes[from]);

    typename Node::Ptr end{nullptr};
    while (not queue.empty()) {
        auto p = queue.top();
        queue.pop();
        if (p->idx == to) {
            end = p;
            break;
        }

        for (const auto& e : mesh->outgoing_edges(p->idx)) {
            const auto next = e->pair->vertex->idx;
            const auto d = p->dist + e->magnitude();

            if (d < nodes[next]->dist) {
                nodes[next]->dist = d;
                nodes[next]->prev = p;
                nodes[next]->fromEdge = e;
                queue.push(nodes[next]);
            }
        }
    }

    // Error: haven't found a path
    if (end == nullptr) {
        return std::vector<EdgePtr>{};
    }

    // Build edge path
    std::vector<EdgePtr> path;
    auto node = end;
    while (node->prev) {
        path.emplace_back(node->fromEdge);
        node = node->prev;
    }
    std::reverse(path.begin(), path.end());
    return path;
}

/**
 * @brief Half-edge mesh class
 *
 * A half-edge mesh represents each edge as two oppositely oriented half-edges.
 * There is one half-edge for each face containing the original edge. For
 * example, if two faces share the edge **AB**, this will result in two
 * half-edges, **AB** and **BA**. If an edge **BC** lies on the mesh border
 * (i.e. it is only included in a single face), there will one be a single
 * half-edge created. This data structure makes it possible to easily traverse
 * the edges and faces adjacent to a vertex (the "wheel"), as well as to
 * traverse the edges of each face.
 *
 * For more information, see Chapter 12.1 in "Fundamentals of Computer
 * Graphics, Fourth edition", Marschner and Shirley (2015)
 * \cite marschner2015fundamentals.
 *
 * @tparam T Floating-point type for coordinates
 * @tparam Dim Dimensionality of vertex coordinates
 * @tparam VertexTraits Additional traits for vertices
 * @tparam EdgeTraits Additional traits for edges
 * @tparam FaceTraits Additional traits for face
 */
template <typename T, std::size_t Dim = 3, typename VertexTraits = traits::DefaultVertexTraits<T>,
          typename EdgeTraits = traits::DefaultEdgeTraits<T>,
          typename FaceTraits = traits::DefaultFaceTraits<T>>
class HalfEdgeMesh
{
public:
    /** Fundamental element type (e.g. float, double) */
    using type = T;

    /** Pointer type */
    using Pointer = std::shared_ptr<HalfEdgeMesh>;

    /** Vertex position type */
    using PositionType = Vec<T, Dim>;

    struct Vertex;
    struct Edge;
    struct Face;

    /** @brief Vertex pointer type */
    using VertPtr = std::shared_ptr<Vertex>;
    /** @brief Edge pointer type */
    using EdgePtr = std::shared_ptr<Edge>;
    /** @brief Edge pointer type */
    using FacePtr = std::shared_ptr<Face>;

private:
    /**
     * @brief Iterator for the edges of a face
     *
     * @tparam Const If true, is a const iterator
     */
    template <bool Const = false>
    class FaceIterator
    {
    public:
        /** Difference type */
        using difference_type = std::size_t;
        /** Value type */
        using value_type = EdgePtr;
        /** Pointer type */
        using pointer = std::conditional_t<Const, value_type const*, value_type*>;
        /** Reference type */
        using reference = std::conditional_t<Const, value_type const&, value_type&>;
        /** Iterator category */
        using iterator_category = std::input_iterator_tag;

        /** Default constructor == End iterator */
        FaceIterator() = default;
        /** Construct from head of triangle and current edge */
        explicit FaceIterator(const EdgePtr& head, const EdgePtr& current)
            : head_{head}, current_{current}
        {
        }

        /** Dereference operator */
        template <bool Const_ = Const>
        std::enable_if_t<Const_, reference> operator*() const
        {
            return current_;
        }

        /** Dereference operator */
        template <bool Const_ = Const>
        std::enable_if_t<not Const_, reference> operator*()
        {
            return current_;
        }

        /** Equality operator */
        auto operator==(const FaceIterator& other) const -> bool
        {
            return current_ == other.current_;
        }
        /** Inequality operator */
        auto operator!=(const FaceIterator& other) const -> bool { return !(*this == other); }
        /** Increment operator */
        auto operator++() -> FaceIterator&
        {
            // Already at end
            if (current_ == nullptr) {
                return *this;
            }

            // Get the next edge
            current_ = current_->next;
            // If back at head, done iterating
            if (current_ == head_) {
                current_ = nullptr;
            }
            return *this;
        }

    private:
        /** Pointer to beginning of face */
        EdgePtr head_;
        /** Current edge pointer */
        EdgePtr current_;
    };

    /**
     * @brief Iterator for the edges of a vertex's wheel
     *
     * Walks the half-edge linked-list around a vertex (`edge->pair->next`),
     * yielding only non-boundary edges. Multi-pass safe: constructing a new
     * WheelIterator from the same vertex edge always starts at the beginning.
     *
     * @tparam Const If true, is a const iterator
     */
    template <bool Const = false>
    class WheelIterator
    {
    public:
        /** Difference type */
        using difference_type = std::ptrdiff_t;
        /** Value type */
        using value_type = EdgePtr;
        /** Pointer type */
        using pointer = std::conditional_t<Const, value_type const*, value_type*>;
        /** Reference type */
        using reference = std::conditional_t<Const, value_type const&, value_type&>;
        /** Iterator category */
        using iterator_category = std::input_iterator_tag;

        /** Default constructor == End iterator (current_ == nullptr) */
        WheelIterator() = default;
        /** Construct from the vertex's stored edge */
        explicit WheelIterator(const EdgePtr& head) : head_{head}, current_{head}
        {
            advance_to_non_boundary();
        }

        /** Dereference (const overload) */
        template <bool C = Const>
        auto operator*() const -> std::enable_if_t<C, reference>
        {
            return current_;
        }
        /** Dereference (non-const overload) */
        template <bool C = Const>
        auto operator*() -> std::enable_if_t<!C, reference>
        {
            return current_;
        }

        /** Equality */
        auto operator==(const WheelIterator& other) const -> bool
        {
            return current_ == other.current_;
        }
        /** Inequality */
        auto operator!=(const WheelIterator& other) const -> bool { return !(*this == other); }

        /** Increment */
        auto operator++() -> WheelIterator&
        {
            if (!current_) {
                return *this;
            }
            current_ = current_->pair->next;
            if (current_ == head_) {
                current_ = nullptr;
                return *this;
            }
            advance_to_non_boundary();
            return *this;
        }

    private:
        /** Advance `current_` past boundary edges, wrapping to `nullptr` at end. */
        void advance_to_non_boundary()
        {
            while (current_ && current_->is_boundary()) {
                current_ = current_->pair->next;
                if (current_ == head_) {
                    current_ = nullptr;
                    break;
                }
            }
        }

        /** First edge in the wheel (used to detect wrap-around). */
        EdgePtr head_{};
        /** Current edge in the wheel; `nullptr` at end. */
        EdgePtr current_{};
    };

    /**
     * @brief Iterator that lazily flattens all face edges across all faces
     *
     * Provides a single flat sequence over all face (non-boundary) edges in
     * the mesh without allocating a vector. Internally advances through
     * `faces_` and uses `FaceIterator` within each face.
     *
     * @tparam Const If true, is a const iterator
     */
    template <bool Const = false>
    class EdgesIterator
    {
    public:
        /** Difference type */
        using difference_type = std::ptrdiff_t;
        /** Value type */
        using value_type = EdgePtr;
        /** Pointer type */
        using pointer = std::conditional_t<Const, value_type const*, value_type*>;
        /** Reference type */
        using reference = std::conditional_t<Const, value_type const&, value_type&>;
        /** Iterator category */
        using iterator_category = std::input_iterator_tag;

        /** Underlying face-vector iterator type */
        using FaceVecIter = typename std::vector<FacePtr>::const_iterator;

        /** Construct at position (begin or end depending on faceIt == faceEnd) */
        EdgesIterator(FaceVecIter faceIt, FaceVecIter faceEnd) : faceIt_{faceIt}, faceEnd_{faceEnd}
        {
            if (faceIt_ != faceEnd_) {
                edgeIt_ = FaceIterator<true>{(*faceIt_)->head, (*faceIt_)->head};
                advance_if_face_exhausted();
            }
        }

        /** Dereference (const overload) */
        template <bool C = Const>
        auto operator*() const -> std::enable_if_t<C, reference>
        {
            return *edgeIt_;
        }
        /** Dereference (non-const overload) */
        template <bool C = Const>
        auto operator*() -> std::enable_if_t<!C, reference>
        {
            return *edgeIt_;
        }

        /** Equality */
        auto operator==(const EdgesIterator& other) const -> bool
        {
            // Both exhausted (at end)
            if (faceIt_ == faceEnd_ && other.faceIt_ == other.faceEnd_) {
                return true;
            }
            if (faceIt_ != other.faceIt_) {
                return false;
            }
            return edgeIt_ == other.edgeIt_;
        }
        /** Inequality */
        auto operator!=(const EdgesIterator& other) const -> bool { return !(*this == other); }

        /** Increment */
        auto operator++() -> EdgesIterator&
        {
            ++edgeIt_;
            advance_if_face_exhausted();
            return *this;
        }

    private:
        /** Advance `faceIt_` until a face with remaining edges is found, or the end is reached. */
        void advance_if_face_exhausted()
        {
            while (edgeIt_ == FaceIterator<true>() && faceIt_ != faceEnd_) {
                ++faceIt_;
                if (faceIt_ != faceEnd_) {
                    edgeIt_ = FaceIterator<true>{(*faceIt_)->head, (*faceIt_)->head};
                }
            }
        }

        /** Current position in the face vector. */
        FaceVecIter faceIt_{};
        /** End of the face vector. */
        FaceVecIter faceEnd_{};
        /** Edge iterator within the current face. */
        FaceIterator<true> edgeIt_{};
    };

public:
    /** @brief %Vertex type */
    struct Vertex : VertexTraits {
        /** @brief Default constructor */
        Vertex() = default;

        /** @brief Construct from position values */
        template <typename... Args>
        explicit Vertex(Args... args) : pos{args...}
        {
        }

        /** @brief Copy-construct inherited traits */
        Vertex(const Vertex& rhs) : VertexTraits(rhs), pos{rhs.pos} {}

        /** @brief Construct a new Vertex pointer */
        template <typename... Args>
        static auto New(Args&&... args) -> VertPtr
        {
            return std::make_shared<Vertex>(std::forward<Args>(args)...);
        }

        /**
         * @brief Get the edges of a vertex's wheel
         *
         * @throws MeshException If vertex is a boundary vertex.
         */
        auto wheel() const
        {
            using Iter = WheelIterator<true>;
            return detail::Range<Iter>{Iter{edge}, Iter{}};
        }

        /** @brief Unit vertex normal */
        auto normal() const -> Vec<T, Dim>
        {
            Vec<T, Dim> n{0, 0, 0};
            for (const auto& e : wheel()) {
                n += e->face->normal();
            }
            return normalize(n);
        }

        /** @brief Returns if vertex is on mesh boundary */
        [[nodiscard]] auto is_boundary() const -> bool
        {
            auto e = edge;
            do {
                if (e->is_boundary() or e->pair->is_boundary()) {
                    return true;
                }
                e = e->pair->next;
            } while (e != edge);
            return false;
        }

        /** @brief Returns if vertex is interior to mesh */
        [[nodiscard]] auto is_interior() const -> bool { return not is_boundary(); }

        /** @brief Returns if vertex is unreferenced */
        [[nodiscard]] auto is_unreferenced() const -> bool { return edge == nullptr; }

        /** @brief Returns if vertex is manifold */
        [[nodiscard]] auto is_manifold() const -> bool
        {
            std::size_t boundaryCnt{0};
            auto out = mesh->outgoing_edges(idx);
            for (const auto& e : out) {
                if (e->is_boundary() or e->pair->is_boundary()) {
                    boundaryCnt++;
                }
            }
            return boundaryCnt == 0 or boundaryCnt == 2;
        }

        /** @brief Insertion index */
        std::size_t idx{0};
        /** @brief Vertex position */
        Vec<T, Dim> pos;
        /**
         * @brief Pointer to _an_ Edge with this vertex as its head
         *
         * @note There may be many such vertices.
         */
        EdgePtr edge;
        /** @brief Mesh to which this vertex belongs */
        HalfEdgeMesh* mesh{nullptr};
    };

    /** @brief %Edge type */
    struct Edge : EdgeTraits {
        Edge() = default;

        /** @brief Copy-construct inherited traits */
        Edge(const Edge& rhs) : EdgeTraits(rhs) {}

        /** @brief Construct a new Edge pointer */
        template <typename... Args>
        static auto New(Args&&... args) -> EdgePtr
        {
            return std::make_shared<Edge>(std::forward<Args>(args)...);
        }

        /** @brief Returns if edge is on mesh boundary */
        [[nodiscard]] auto is_boundary() const -> bool { return face == nullptr; }

        /** @brief Edge length */
        auto magnitude() const -> T { return (pair->vertex->pos - vertex->pos).magnitude(); }

        /** @brief This edge's adjacent half-edge */
        EdgePtr pair;
        /**
         * @brief The next edge in this edge's face
         *
         * If the edge is not assigned to a face, the next edge along the
         * boundary.
         */
        EdgePtr next;
        /**
         * @brief The previous edge in this edge's face
         *
         * If the edge is not assigned to a face, the previous edge along the
         * boundary.
         */
        EdgePtr prev;
        /** @brief The edge's vertex */
        VertPtr vertex;
        /** @brief The face containing this edge */
        FacePtr face;
        /** @brief Insertion index among all edges (including boundary) */
        std::size_t idx{0};
        /** @brief Insertion index among all face edges (excluding boundary) */
        std::optional<std::size_t> idxI;
        /** @brief Mesh to which this edge belongs */
        HalfEdgeMesh* mesh{nullptr};
    };

    /** @brief %Face type */
    struct Face : FaceTraits {
        /** Default constructor */
        Face() = default;

        /** @brief Copy-construct inherited traits */
        Face(const Face& rhs) : FaceTraits(rhs) {}

        /** @brief Construct a new Face pointer */
        template <typename... Args>
        static auto New(Args&&... args) -> FacePtr
        {
            return std::make_shared<Face>(std::forward<Args>(args)...);
        }

        /** Face edge iterator type */
        using iterator = FaceIterator<>;
        /** Face edge const iterator type */
        using const_iterator = FaceIterator<true>;
        /** @brief Returns an iterator over the edges of the face */
        iterator begin() { return iterator{head, head}; }
        /** @brief Returns the end iterator */
        iterator end() { return iterator(); }
        /** @brief Returns a const iterator over the edges of the face */
        const_iterator cbegin() const { return const_iterator{head, head}; }
        /** @brief Returns the const end iterator */
        const_iterator cend() const { return const_iterator(); }
        /** @brief Returns an iterable range over the edges of the face */
        auto edges() const
        {
            using Iter = const_iterator;
            return detail::Range<Iter>{Iter{head, head}, Iter{}};
        }

        /** @brief Area of the face */
        auto area() const -> T
        {
            // Get the edge lengths
            std::array<T, 3> l{head->magnitude(), head->next->magnitude(), head->prev->magnitude()};

            // Sort the side lengths so that a >= b >= c
            std::sort(l.begin(), l.end(), std::greater<T>());

            // Calculate the area
            const auto& a = l[0];
            const auto& b = l[1];
            const auto& c = l[2];
            auto p = (a + (b + c)) * (c - (a - b)) * (c + (a - b)) * (a + (b - c));
            return 0.25 * std::sqrt(p);
        }

        /** @brief Face barycenter (center-of-mass) */
        auto barycenter() const -> Vec<T, Dim>
        {
            return (head->vertex->pos + head->next->vertex->pos + head->prev->vertex->pos) / T(3);
        }

        /** @brief Unit face normal */
        auto normal() const -> Vec<T, Dim>
        {
            // Get the edge vectors
            auto e0 = head->prev->vertex->pos - head->vertex->pos;
            auto e1 = head->next->vertex->pos - head->vertex->pos;

            // Take the cross-product
            return normalize(e1.cross(e0));
        }

        /** @brief First edge in the face */
        EdgePtr head;
        /** @brief The next face in the mesh */
        FacePtr next;
        /** @brief Insertion index */
        std::size_t idx{0};
        /** @brief Mesh to which this vertex belongs */
        HalfEdgeMesh* mesh{nullptr};
    };

private:
    /** List of vertices */
    std::vector<VertPtr> verts_;
    /** List of faces */
    std::vector<FacePtr> faces_;
    /** List of all edges, indexed by the vertex's insertion index */
    std::multimap<std::size_t, EdgePtr> edges_;
    /** Number of all edges which border a face */
    std::size_t numFaceEdges_{0};

public:
    /** @brief Default constructor */
    HalfEdgeMesh() = default;

    /** @brief Destructor deallocating all element pointers */
    ~HalfEdgeMesh()
    {
        // Remove smart pointers from all items
        for (auto& v : verts_) {
            v->edge = nullptr;
        }
        for (auto& e : edges_) {
            e.second->pair = nullptr;
            e.second->next = nullptr;
            e.second->prev = nullptr;
            e.second->vertex = nullptr;
            e.second->face = nullptr;
        }
        for (auto& f : faces_) {
            f->head = nullptr;
            f->next = nullptr;
        }
        verts_.clear();
        edges_.clear();
        faces_.clear();
    }

    /** @brief Construct a new HalfEdgeMesh pointer */
    template <typename... Args>
    static Pointer New(Args... args)
    {
        return std::make_shared<HalfEdgeMesh>(std::forward<Args>(args)...);
    }

    /**
     * @brief Clone this mesh
     *
     * Returns a new mesh with the same structure as this mesh but not sharing
     * vertex, face, or edge elements.
     */
    auto clone() const -> Pointer
    {
        auto ret = HalfEdgeMesh::New();
        ret->verts_.reserve(verts_.size());
        ret->faces_.reserve(faces_.size());

        // Insert vertices
        for (const auto& v : verts_) {
            auto i = ret->insert_vertex(*v);
            ret->verts_[i]->edge = nullptr;
        }

        // Insert faces and edges
        for (const auto& f : faces_) {
            ret->clone_face_(f);
        }
        ret->update_boundary();
        return ret;
    }

    /**
     * @brief Insert a new vertex
     *
     * Accepts all arguments supported by the Vertex constructor.
     */
    template <typename... Args>
    auto insert_vertex(Args... args) -> std::size_t
    {
        auto vert = Vertex::New(std::forward<Args>(args)...);
        vert->mesh = this;
        vert->idx = verts_.size();
        verts_.push_back(vert);
        return vert->idx;
    }

    /**
     * @brief Insert new vertices from a list of Vertex-like objects
     *
     * A convenience function which adds multiple vertices to the mesh.
     */
    template <class VectorOfVectors>
    auto insert_vertices(const VectorOfVectors& v) -> std::vector<std::size_t>
    {
        std::vector<std::size_t> idxs;
        for (const auto& f : v) {
            idxs.emplace_back(insert_vertex(f));
        }
        return idxs;
    }

    /**
     * @brief Insert new vertices from a brace-enclosed initializer list
     *
     * Convenience overload of insert_vertices() accepting nested
     * `std::initializer_list` syntax, e.g. `{{0,0,0}, {1,0,0}, {0,1,0}}`.
     */
    template <typename ValType>
    auto insert_vertices(std::initializer_list<std::initializer_list<ValType>> v)
        -> std::vector<std::size_t>
    {
        auto it = std::begin(v);
        std::vector<std::size_t> idxs;
        for (std::size_t i = 0; i < std::size(v); ++i) {
            idxs.emplace_back(insert_vertex(it[i]));
        }
        return idxs;
    }

    /**
     * @brief Insert a face from an ordered list of Vertex indices
     *
     * Accepts an iterable supporting range-based for loops.
     *
     * @note This function does **not** update the mesh boundary connections.
     * Call update_boundary() after all faces have been inserted, or use
     * insert_faces() to insert faces and update the boundary in one step.
     *
     * @param vector List of vertex indices
     * @throws std::out_of_range If one of the vertex indices is out of bounds.
     * @throws MeshException (1) If one of provided edges is already paired.
     * This indicates that the mesh is not 2-manifold. (2) If an edge has
     * zero length. This means the face has zero area. (3) If an edge's interior
     * angle is NaN or Inf.
     */
    template <class Vector>
    auto insert_face(Vector&& vector) -> std::size_t
    {
        return insert_face_(std::forward<Vector>(vector));
    }

    /**
     * @brief Insert a new face from an ordered list of Vertex indices
     *
     * Accepts vertex indices as individual variadic arguments.
     *
     * @note This function does **not** update the mesh boundary connections.
     * Call update_boundary() after all faces have been inserted, or use
     * insert_faces() to insert faces and update the boundary in one step.
     *
     * @throws std::out_of_range If one of the vertex indices is out of bounds.
     * @throws MeshException If one of provided edges is already paired. This
     * indicates that the mesh is not 2-manifold.
     */
    template <typename... Args>
    auto insert_face(Args... args) -> std::size_t
    {
        static_assert(sizeof...(args) >= 3, "Faces require >= 3 indices");
        using Tuple = std::tuple<Args...>;
        using ElemT = std::tuple_element_t<0, Tuple>;
        return insert_face_(std::initializer_list<ElemT>{args...});
    }

    /**
     * @brief Insert new faces from a list of lists of Vertex indices
     *
     * A convenience function which adds multiple faces to the mesh (using
     * insert_face()) and updates the mesh boundary (using update_boundary())
     * when complete.
     */
    template <class VectorOfVectors>
    auto insert_faces(const VectorOfVectors& v) -> std::vector<std::size_t>
    {
        std::vector<std::size_t> idxs;
        for (const auto& f : v) {
            idxs.emplace_back(insert_face_(f));
        }

        update_boundary();
        return idxs;
    }

    /**
     * @copydoc insert_faces()
     */
    template <typename IdxType>
    auto insert_faces(std::initializer_list<std::initializer_list<IdxType>> v)
    {
        const auto it = std::begin(v);
        std::vector<std::size_t> idxs;
        for (std::size_t i = 0; i < std::size(v); ++i) {
            idxs.emplace_back(insert_face(it[i]));
        }
        update_boundary();
        return idxs;
    }

    /**
     * @brief Update the mesh boundary connections
     *
     * Because the mesh boundary may become temporarily non-traversable while
     * the mesh is being constructed, the mesh boundary connections should only
     * be updated after all faces have been added to the mesh. Call this
     * function after inserting faces with insert_face() or use insert_faces()
     * to construct the mesh and update the boundary in one step.
     */
    void update_boundary()
    {
        for (const auto& [_, edge] : edges_) {
            if (edge->is_boundary()) {
                // Get incoming boundary edges to the start point
                auto inBoundary =
                    detail::remove_if(incoming_edges(edge->vertex->idx),
                                      [](const auto& e) { return not e->is_boundary(); });
                if (inBoundary.size() == 0 or inBoundary.size() > 1) {
                    const std::array<std::size_t, 2> idx{edge->vertex->idx,
                                                         edge->pair->vertex->idx};
                    throw MeshException("Cannot update mesh boundary along edge " +
                                        detail::vec_to_string(idx) +
                                        " due to non-manifold surface and/or inconsistent "
                                        "winding order");
                }

                // Get outgoing boundary edges to the end point
                auto outBoundary =
                    detail::remove_if(outgoing_edges(edge->pair->vertex->idx),
                                      [](const auto& e) { return not e->is_boundary(); });
                if (outBoundary.size() == 0 or outBoundary.size() > 1) {
                    const std::array<std::size_t, 2> idx{edge->vertex->idx,
                                                         edge->pair->vertex->idx};
                    throw MeshException("Cannot update mesh boundary along edge " +
                                        detail::vec_to_string(idx) +
                                        " due to non-manifold surface and/or inconsistent "
                                        "winding order");
                }

                edge->prev = inBoundary[0];
                inBoundary[0]->next = edge;
                edge->next = outBoundary[0];
                outBoundary[0]->prev = edge;
            }
        }
    }

    /** @brief Get the list of vertices in insertion order */
    auto vertices() const -> const std::vector<VertPtr>& { return verts_; }

    /** @brief Get a vertex by index */
    auto vertex(std::size_t idx) const -> VertPtr { return verts_.at(idx); }

    /** @brief Get a lazy range over all face edges in insertion order */
    auto edges() const
    {
        using Iter = EdgesIterator<true>;
        return detail::Range<Iter>{Iter{faces_.cbegin(), faces_.cend()},
                                   Iter{faces_.cend(), faces_.cend()}};
    }

    /** @brief Find an existing edge with the provided end points */
    auto edge(std::size_t start, std::size_t end) -> EdgePtr
    {
        // Get edges with this start index
        const auto range = edges_.equal_range(start);

        // Loop over potential edges
        for (auto it = range.first; it != range.second; ++it) {
            const auto& e = it->second;
            if (e->pair->vertex->idx == end) {
                return e;
            }
        }
        return nullptr;
    }

    /**
     * @brief Get a boundary edge
     *
     * Returns the first boundary edge in the list of edges
     */
    auto boundary_edge() const -> EdgePtr
    {
        // Find a boundary edge
        for (const auto& e : edges_) {
            if (e.second->is_boundary()) {
                return e.second;
            }
        }
        return nullptr;
    }

    /**
     * @brief Build a list of all boundary edges
     *
     * Returns a list of lists of edges which lie on one of this mesh's
     * boundaries. One edge list is returned for each unique boundary. Meshes
     * with a single connected component may still have multiple boundaries
     * (i.e. if the mesh has holes).
     */
    auto boundaries() const -> std::vector<std::vector<EdgePtr>>
    {
        using Boundary = std::vector<EdgePtr>;
        Boundary boundary;
        std::vector<Boundary> boundaries;
        std::unordered_set<std::size_t> visited;
        for (const auto& e : edges_) {
            const auto edge = e.second;
            // Skip is not a boundary edge or already visited
            if (not edge->is_boundary() or visited.count(edge->idx) > 0) {
                continue;
            }

            // Create a new boundary
            boundary.clear();
            visited.insert(edge->idx);
            boundary.emplace_back(edge);
            auto test = edge->next;
            do {
                visited.insert(test->idx);
                boundary.emplace_back(test);
                test = test->next;
            } while (test != edge);
            boundaries.emplace_back(boundary);
        }
        return boundaries;
    }

    /** @brief Get the list of faces in insertion order */
    auto faces() const -> const std::vector<FacePtr>& { return faces_; }

    /** @brief Get a face by index */
    auto face(std::size_t idx) const -> FacePtr { return faces_.at(idx); }

    /**
     * @brief Get the number of connected components
     *
     * A connected component is a set of continuous, adjacent faces. If you
     * want to get the list of connected components, use connected_components().
     *
     * @see connected_components()
     */
    [[nodiscard]] auto num_connected_components() const -> std::size_t
    {
        std::size_t cnt{0};
        std::vector visited(num_faces(), false);
        std::queue<FacePtr> queue;
        // Iterate over the faces
        for (const auto& f : faces_) {
            // Skip faces we've visited
            if (visited[f->idx]) {
                continue;
            }

            // Start a new connected component. Mark faces visited as they are
            // enqueued (not when dequeued) so each face is enqueued and
            // expanded exactly once; otherwise a face is re-enqueued once per
            // incident interior edge and the traversal blows up on large meshes.
            visited[f->idx] = true;
            queue.push(f);
            while (not queue.empty()) {
                // Get the top of the queue
                auto p = queue.front();
                queue.pop();
                // Add the neighbor faces to the queue
                for (const auto& e : *p) {
                    if (not e->pair->is_boundary()) {
                        auto n = e->pair->face;
                        if (not visited[n->idx]) {
                            visited[n->idx] = true;
                            queue.push(n);
                        }
                    }
                }
            }
            // Finished this component
            ++cnt;
        }
        return cnt;
    }

    /** @brief Get a list of connected components */
    auto connected_components() const -> std::vector<std::vector<FacePtr>>
    {
        // Tracking structures
        std::vector<std::vector<FacePtr>> components;
        std::vector visited(num_faces(), false);
        std::vector<FacePtr> current;
        std::queue<FacePtr> queue;

        // Iterate over the faces
        for (const auto& f : faces_) {
            // Skip faces we've visited
            if (visited[f->idx]) {
                continue;
            }

            // Start a new connected component. Mark faces visited as they are
            // enqueued (not when dequeued) so each face is enqueued and
            // expanded exactly once; otherwise a face is re-enqueued once per
            // incident interior edge and the traversal blows up on large meshes.
            current.clear();
            visited[f->idx] = true;
            queue.push(f);
            while (not queue.empty()) {
                // Get the top of the queue
                auto p = queue.front();
                queue.pop();
                // Add to this connected component
                current.emplace_back(p);
                // Add the neighbor faces to the queue
                for (const auto& e : *p) {
                    if (not e->pair->is_boundary()) {
                        auto n = e->pair->face;
                        if (not visited[n->idx]) {
                            visited[n->idx] = true;
                            queue.push(n);
                        }
                    }
                }
            }
            // Add this component to the list
            components.emplace_back(current);
        }
        return components;
    }

    /**
     * @brief One element of `extract_connected_components()`'s output.
     *
     * Holds an extracted sub-mesh and the two index maps callers need to
     * relate sub-mesh elements back to the source mesh. The mapping is 1-to-1
     * in both directions for a manifold input — every source vertex/face is
     * in exactly one component.
     */
    struct ExtractedComponent {
        /** Deep copy of the connected component as an independent mesh. */
        Pointer mesh;
        /** `vertex_map[sub_idx] == original_idx`. */
        std::vector<std::size_t> vertex_map;
        /** `face_map[sub_idx] == original_idx`. */
        std::vector<std::size_t> face_map;
    };

    /**
     * @brief Extract each connected component of this mesh into its own
     * independent mesh.
     *
     * Returns one `ExtractedComponent` per connected component. The extracted
     * meshes are deep copies that preserve VertexTraits, EdgeTraits, and
     * FaceTraits via the relevant copy constructors. Vertex and face indices
     * in the extracted meshes are re-densified to `0..N-1`; the `vertex_map`
     * and `face_map` let callers scatter/gather per-vertex and per-face data
     * between the sub-mesh and the source.
     *
     * A single-component mesh produces a vector of length 1 whose extracted
     * mesh is equivalent to `clone()` and whose maps are both the identity.
     */
    auto extract_connected_components() -> std::vector<ExtractedComponent>
    {
        std::vector<ExtractedComponent> result;
        for (const auto& component : connected_components()) {
            ExtractedComponent out;
            out.mesh = HalfEdgeMesh::New();
            std::unordered_map<std::size_t, std::size_t> remap;
            out.face_map.reserve(component.size());

            // Insert vertices first so the sub-mesh has the targets that
            // clone_face_ will look up via verts_.at(...). Copy ctor here
            // preserves VertexTraits.
            for (const auto& face : component) {
                for (const auto& edge : *face) {
                    const auto& v = edge->vertex;
                    if (remap.find(v->idx) == remap.end()) {
                        const auto newIdx = out.mesh->insert_vertex(*v);
                        out.mesh->verts_[newIdx]->edge = nullptr;
                        remap.emplace(v->idx, newIdx);
                        out.vertex_map.push_back(v->idx);
                    }
                }
            }

            // Clone each face into the sub-mesh, remapping source vertex
            // indices to the sub-mesh's densified indices. clone_face_
            // preserves FaceTraits and EdgeTraits. Face indices in the sub-
            // mesh come out densified in insertion order, so the loop's idx
            // matches the sub-face idx and we can record face_map alongside.
            const auto remapFn = [&remap](std::size_t i) { return remap.at(i); };
            for (const auto& face : component) {
                out.mesh->clone_face_(face, remapFn);
                out.face_map.push_back(face->idx);
            }
            out.mesh->update_boundary();

            result.push_back(std::move(out));
        }
        return result;
    }

    /** @brief Get the list of interior vertices in insertion order */
    auto vertices_interior() const
    {
        auto pred = [](const VertPtr& v) { return not v->is_boundary(); };
        using BaseIter = typename std::vector<VertPtr>::const_iterator;
        using Iter = detail::FilteringIterator<BaseIter, decltype(pred)>;
        return detail::Range<Iter>{Iter{verts_.cbegin(), verts_.cend(), pred},
                                   Iter{verts_.cend(), verts_.cend(), pred}};
    }

    /** @brief Get a lazy range over boundary vertices in insertion order */
    auto vertices_boundary() const
    {
        auto pred = [](const VertPtr& v) { return v->is_boundary(); };
        using BaseIter = typename std::vector<VertPtr>::const_iterator;
        using Iter = detail::FilteringIterator<BaseIter, decltype(pred)>;
        return detail::Range<Iter>{Iter{verts_.cbegin(), verts_.cend(), pred},
                                   Iter{verts_.cend(), verts_.cend(), pred}};
    }

    /** @brief Get the number of vertices */
    [[nodiscard]] auto num_vertices() const -> std::size_t { return verts_.size(); }

    /** @brief Get the number of interior vertices */
    [[nodiscard]] auto num_vertices_interior() const -> std::size_t
    {
        return std::accumulate(verts_.begin(), verts_.end(), std::size_t{0}, [](auto a, auto b) {
            return a + static_cast<std::size_t>(not b->is_boundary());
        });
    }

    /** @brief Get the number of edges */
    [[nodiscard]] auto num_edges() const -> std::size_t
    {
        std::size_t ret = 0;
        for (const auto& [_, e] : edges_) {
            if (not e->is_boundary()) {
                ++ret;
            }
        }
        return ret;
    }

    /** @brief Get the number of faces */
    [[nodiscard]] auto num_faces() const -> std::size_t { return faces_.size(); }

    /**
     * @brief Split an edge in order to introduce a new boundary
     *
     * Disconnects a single, paired half-edge (i.e. a single edge between two
     * connected triangles) into two, unpaired half-edges, creating a
     * "hole" in the mesh's connectivity graph. Useful when you want to
     * introduce a boundary, or tear, into a mesh to improve parameterization.
     *
     * @note If the given edge intersects with an existing boundary, one
     * or both of your endpoint vertices will be duplicated. Be sure to take
     * this into account when converting the parameterized mesh to your
     * (per-wedge) UV map.
     *
     * @see split_path()
     */
    void split_edge(const EdgePtr& edge)
    {
        // Get forward and backward edge
        auto oldFwd = edge;
        auto oldBwd = oldFwd->pair;

        // Don't split boundary edge pairs
        if (oldFwd->is_boundary() and oldBwd->is_boundary()) {
            return;
        }

        // Get initial vertices
        auto oldStart = oldFwd->vertex;
        auto oldEnd = oldBwd->vertex;
        auto startOnBoundary = oldStart->is_boundary();
        auto endOnBoundary = oldEnd->is_boundary();

        // Get the new starting vertex for this edge. detail::remove_if keeps
        // only boundary half-edges (predicate selects what to drop). A
        // manifold boundary vertex has exactly one boundary half-edge in each
        // direction; more than one means a non-manifold split endpoint.
        VertPtr newStart;
        EdgePtr startIn, startOut;
        if (startOnBoundary) {
            auto newIdx = insert_vertex(oldStart->pos);
            newStart = verts_.at(newIdx);

            auto in = detail::remove_if(incoming_edges(oldStart->idx),
                                        [](auto e) { return not e->is_boundary(); });
            auto out = detail::remove_if(outgoing_edges(oldStart->idx),
                                         [](auto e) { return not e->is_boundary(); });
            if (in.size() != 1 or out.size() != 1) {
                throw MeshException("Non-manifold boundary vertex at split endpoint");
            }
            startIn = in[0];
            startOut = out[0];
        } else {
            newStart = oldStart;
        }

        // Get the new ending vertex for this edge
        VertPtr newEnd;
        EdgePtr endIn, endOut;
        if (endOnBoundary) {
            auto newIdx = insert_vertex(oldEnd->pos);
            newEnd = verts_.at(newIdx);

            auto in = detail::remove_if(incoming_edges(oldEnd->idx),
                                        [](auto e) { return not e->is_boundary(); });
            auto out = detail::remove_if(outgoing_edges(oldEnd->idx),
                                         [](auto e) { return not e->is_boundary(); });
            if (in.size() != 1 or out.size() != 1) {
                throw MeshException("Non-manifold boundary vertex at split endpoint");
            }
            endIn = in[0];
            endOut = out[0];
        } else {
            newEnd = oldEnd;
        }

        // Create new edge pair
        auto newFwd = Edge::New();
        auto newBwd = Edge::New();
        newFwd->pair = newBwd;
        newBwd->pair = newFwd;
        newFwd->mesh = newBwd->mesh = this;

        // Assign vertices and add to mesh
        newFwd->vertex = newStart;
        newFwd->idx = edges_.size();
        edges_.emplace(newStart->idx, newFwd);
        newBwd->vertex = newEnd;
        newBwd->idx = edges_.size();
        edges_.emplace(newEnd->idx, newBwd);

        // Update vertices with edge if required
        if (not newStart->edge) {
            newStart->edge = newFwd;
        }
        if (not newEnd->edge) {
            newEnd->edge = newBwd;
        }

        // New forward takes old forward's face edge idx
        std::swap(newFwd->idxI, oldFwd->idxI);

        // Move old forward's face to new forward
        std::swap(newFwd->face, oldFwd->face);
        std::swap(newFwd->next, oldFwd->next);
        std::swap(newFwd->prev, oldFwd->prev);
        std::swap(newFwd->alpha, oldFwd->alpha);
        if (newFwd->face->head == oldFwd) {
            newFwd->face->head = newFwd;
        }

        // Re-link neighbors of newFwd in the inherited face.
        //
        // newFwd->next (second half-edge of the face) needs to originate at
        // newEnd, which it does unconditionally below — a no-op when
        // endOnBoundary is false (newEnd == oldEnd).
        //
        // The neighboring half-edge across newFwd->prev (newFwd->prev->pair)
        // also originates at newStart in the boundary branch, but it is
        // ALWAYS covered downstream: it is either startOut itself (when the
        // existing boundary at oldStart sits across newFwd->prev — the
        // SimpleSplit case) and updated by the `startOut->vertex = newStart`
        // assignment, or it is a non-boundary edge in newStart's fan and
        // updated by the wheel loop below.
        newFwd->next->prev = newFwd;
        newFwd->prev->next = newFwd;
        rekey_edge_to_vertex_(newFwd->next, newEnd);

        // Update new boundary edges' next/prev. The rekey_* calls move
        // half-edges between edges_ multimap buckets so that
        // outgoing_edges(idx) / Vertex::is_manifold() remain consistent.
        if (startOnBoundary) {
            rekey_edge_to_vertex_(startOut, newStart);
            newBwd->next = startOut;
            startOut->prev = newBwd;
            oldFwd->prev = startIn;
            startIn->next = oldFwd;
            for (auto e : newStart->wheel()) {
                rekey_edge_to_vertex_(e, newStart);
            }
        } else {
            newBwd->next = oldFwd;
            oldFwd->prev = newBwd;
        }
        if (endOnBoundary) {
            newBwd->prev = endIn;
            endIn->next = newBwd;
            oldFwd->next = endOut;
            endOut->prev = oldFwd;
            for (auto e : newEnd->wheel()) {
                rekey_edge_to_vertex_(e, newEnd);
            }
        } else {
            newBwd->prev = oldFwd;
            oldFwd->next = newBwd;
        }
    }

    /**
     * @brief Split a list of edges (path) to form a new boundary
     *
     * @note This function was designed to split a list of continuous edges
     * forming a path on the surface of the mesh. Providing otherwise can lead
     * to undefined behavior.
     *
     * @see split_edge()
     */
    void split_path(const std::vector<EdgePtr>& path)
    {
        // Split edges
        for (const auto& e : path) {
            split_edge(e);
        }
    }

    /**
     * @copybrief split_path
     *
     * This overload accepts a list of vertex indices forming a continuous path.
     *
     * @copydetails split_path
     */
    void split_path(const std::vector<std::size_t>& path)
    {
        // Convert index path to edge path
        std::vector<EdgePtr> edgePath;
        for (std::size_t i = 0; i < path.size() - 1; ++i) {
            auto e = this->edge(path[i], path[i + 1]);
            if (not e) {
                throw MeshException("Could not find edge");
            }
            edgePath.emplace_back(e);
        }

        split_path(edgePath);
    }

    /** @brief Get a list of outgoing edges from a specific vertex (by index) */
    auto outgoing_edges(const std::size_t idx) -> std::vector<EdgePtr>
    {
        const auto range = edges_.equal_range(idx);
        std::vector<EdgePtr> ret;
        ret.reserve(std::distance(range.first, range.second));
        std::transform(range.first, range.second, std::back_inserter(ret),
                       [](auto it) { return it.second; });
        return ret;
    }

    /** @brief Get a list of incoming edges to a specific vertex (by index) */
    auto incoming_edges(const std::size_t idx) -> std::vector<EdgePtr>
    {
        auto outEdges = outgoing_edges(idx);
        std::vector<EdgePtr> ret;
        ret.reserve(outEdges.size());
        std::transform(outEdges.begin(), outEdges.end(), std::back_inserter(ret),
                       [](auto e) { return e->pair; });
        return ret;
    }

private:
    /**
     * Move @p e from its current edges_ bucket to the bucket keyed by
     * @p newVert, and update e->vertex.
     *
     * edges_ is a multimap keyed by half-edge origin vertex index. Any code
     * that reassigns a half-edge's origin (e.g. split_edge duplicating a
     * vertex and moving a fan of half-edges to the new vertex) must call
     * this to keep the multimap consistent, otherwise outgoing_edges() /
     * incoming_edges() / Vertex::is_manifold() return stale results.
     */
    void rekey_edge_to_vertex_(const EdgePtr& e, const VertPtr& newVert)
    {
        if (e->vertex == newVert) {
            return;
        }
        const auto range = edges_.equal_range(e->vertex->idx);
        for (auto it = range.first; it != range.second; ++it) {
            if (it->second == e) {
                edges_.erase(it);
                break;
            }
        }
        edges_.emplace(newVert->idx, e);
        e->vertex = newVert;
    }

    /**
     * Face insertion implementation
     *
     * @param vector Iterable of vertex indices
     * @param face Pre-existing Face (only used when cloning)
     */
    template <class Vector>
    auto insert_face_(const Vector& vector, FacePtr face = nullptr) -> std::size_t
    {
        // Make a new face structure
        if (not face) {
            face = Face::New();
        }
        face->mesh = this;

        // Create a list of vertex pairs
        using IDType = std::size_t;
        using IDPair = std::pair<std::size_t, IDType>;
        std::vector<IDPair> endPts;
        for (std::size_t i = 0; i < std::size(vector); ++i) {
            auto nextIdx = i == std::size(vector) - 1 ? 0 : i + 1;
            endPts.emplace_back(std::begin(vector)[i], std::begin(vector)[nextIdx]);
        }

        // Create a new edge for every edge pair
        bool reverse{false};
        std::vector<EdgePtr> edges;
        for (const auto& [startIdx, endIdx] : endPts) {
            // See if this edge already exists
            auto thisEdge = this->edge(startIdx, endIdx);

            // If this edge doesn't exist, make it and its pair
            if (not thisEdge) {
                thisEdge = Edge::New();
                auto pair = Edge::New();
                thisEdge->pair = pair;
                pair->pair = thisEdge;
                thisEdge->mesh = pair->mesh = this;

                thisEdge->idx = edges_.size();
                edges_.emplace(startIdx, thisEdge);
                pair->idx = edges_.size();
                edges_.emplace(endIdx, pair);

                thisEdge->vertex = verts_.at(startIdx);
                if (not thisEdge->vertex->edge) {
                    thisEdge->vertex->edge = thisEdge;
                }

                pair->vertex = verts_.at(endIdx);
                if (not pair->vertex->edge) {
                    pair->vertex->edge = pair;
                }
            }

            // Reverse winding order
            if (reverse) {
                thisEdge = thisEdge->pair;
            }

            // If this edge has a face, try reversing the winding order
            if (thisEdge->face) {
                auto pair = thisEdge->pair;
                // Winding order error if already reversed
                // TODO: Theoretically could recursively flip winding order for
                //       adjacent faces which violate the order
                if (reverse) {
                    const auto msg =
                        "Winding order cannot be fixed for face"
                        "with vids=" +
                        detail::vec_to_string(vector);
                    throw MeshException(msg);
                }
                // Non-manifold error if the pair is already assigned
                if (pair->face) {
                    const auto msg =
                        "Attempted to add non-manifold face along "
                        "edge with vids=" +
                        detail::vec_to_string(vector);
                    throw MeshException(msg);
                }
                reverse = true;
                thisEdge = pair;

                // If reversing, update existing visited edges with the pair
                for (auto& e : edges) {
                    pair = e->pair;
                    // If pair already has a face, then manifold error
                    if (pair->face) {
                        const auto msg =
                            "Attempted to add non-manifold face "
                            "along edge with vids=[" +
                            std::to_string(startIdx) + ", " + std::to_string(endIdx) + "]";
                        throw MeshException(msg);
                    }
                    e = pair;
                }
            }
            thisEdge->face = face;

            // Set the head edge for this face
            if (not face->head) {
                face->head = thisEdge;
            }

            // Store the edges for next/prev later
            edges.push_back(thisEdge);
        }

        // Update next/previous
        for (std::size_t i = 0; i < edges.size(); ++i) {
            auto edge = edges[i];
            const auto prevIdx = i == 0 ? edges.size() - 1 : i - 1;
            const auto nextIdx = i == edges.size() - 1 ? 0 : i + 1;
            edge->next = reverse ? edges[prevIdx] : edges[nextIdx];
            edge->prev = reverse ? edges[nextIdx] : edges[prevIdx];
            if (not edge->idxI) {
                edge->idxI = numFaceEdges_;
                ++numFaceEdges_;
            }
        }

        // Sanity check: edge lengths
        for (const auto& e : *face) {
            if (norm(e->next->vertex->pos - e->vertex->pos) == 0.0) {
                auto msg = "Zero-length edge (" + std::to_string(e->vertex->idx) + ", " +
                           std::to_string(e->next->vertex->idx) + ")";
                throw MeshException(msg);
            }
        }

        // Compute angles for edges in face
        ComputeFaceAngles(face);

        // Give this face an idx and link the previous face with this one
        face->idx = faces_.size();
        if (not faces_.empty()) {
            faces_.back()->next = face;
        }
        faces_.emplace_back(face);
        return face->idx;
    }

    /**
     * Extra steps which need to be run before insert_face_ when cloning a face
     * from an existing mesh. Preserves FaceTraits (via `Face::New(*face)`) and
     * EdgeTraits (via `Edge::New(*e)`) by exploiting the trait-only copy
     * constructors.
     *
     * @param face Existing face from the mesh being cloned (may belong to a
     *     different mesh than `this`).
     * @param remap Callable mapping source-mesh vertex idx -> this-mesh
     *     vertex idx. The default identity remap is used by `clone()` where
     *     the two meshes share vertex indexing; `extract_connected_components`
     *     passes a real remap when sub-meshes have re-densified indices.
     */
    template <typename RemapFn>
    auto clone_face_(const FacePtr& face, RemapFn remap)
    {
        // Copy the existing face
        auto f = Face::New(*face);

        // Pre-make all edges
        std::vector<std::size_t> idxs;
        for (const auto& e : *face) {
            auto startIdx = remap(e->vertex->idx);
            auto endIdx = remap(e->pair->vertex->idx);
            idxs.emplace_back(startIdx);

            // Make sure we haven't created this edge and pair already
            auto outEdge = this->edge(startIdx, endIdx);

            // Copy all inherited properties
            if (not outEdge) {
                outEdge = Edge::New(*e);
                auto inEdge = Edge::New(*e->pair);

                outEdge->pair = inEdge;
                inEdge->pair = outEdge;
                outEdge->mesh = inEdge->mesh = this;

                outEdge->idx = edges_.size();
                edges_.emplace(startIdx, outEdge);
                inEdge->idx = edges_.size();
                edges_.emplace(endIdx, inEdge);

                outEdge->vertex = verts_.at(startIdx);
                if (not outEdge->vertex->edge) {
                    outEdge->vertex->edge = outEdge;
                }

                inEdge->vertex = verts_.at(endIdx);
                if (not inEdge->vertex->edge) {
                    inEdge->vertex->edge = inEdge;
                }
            }
        }

        // Create the face
        return insert_face_(idxs, f);
    }

    /** Identity-remap overload (source and target share vertex indexing). */
    auto clone_face_(const FacePtr& face)
    {
        return clone_face_(face, [](std::size_t i) { return i; });
    }
};
}  // namespace OpenABF

// #include "OpenABF/ABF.hpp"


#include <cassert>
#include <cmath>
#include <limits>
#include <vector>

#include <Eigen/SparseLU>

// #include "OpenABF/Exceptions.hpp"

// #include "OpenABF/HalfEdgeMesh.hpp"

// #include "OpenABF/Math.hpp"


namespace OpenABF
{

namespace traits
{
/** @brief ABF and ABFPlusPlus vertex traits */
template <typename T>
struct ABFVertexTraits : DefaultVertexTraits<T> {
    /** Lagrange Multiplier: Planarity constraint */
    T lambda_plan{0};
    /** Lagrange Multiplier: Reconstruction constraint */
    T lambda_len{1};
};

/** @brief ABF and ABFPlusPlus edge traits */
template <typename T>
struct ABFEdgeTraits : DefaultEdgeTraits<T> {
    /** 3D angle */
    T beta{0};
    /** Optimal (i.e. target) angle */
    T phi{0};
    /** Angle weight */
    T weight{0};
    /** Sin of alpha, because it's used a lot */
    T alpha_sin{0};
    /** Cos of alpha, because it's used a lot */
    T alpha_cos{0};
};

/** @brief ABF and ABFPlusPlus face traits */
template <typename T>
struct ABFFaceTraits : DefaultFaceTraits<T> {
    /** Lagrange Multiplier: Triangle validity constraint */
    T lambda_tri{0};
};
}  // namespace traits

/** @brief %ABF and ABF++ implementation details */
namespace detail::ABF
{

/** @brief A HalfEdgeMesh with the %ABF traits */
template <typename T>
using Mesh = HalfEdgeMesh<T, 3, traits::ABFVertexTraits<T>, traits::ABFEdgeTraits<T>,
                          traits::ABFFaceTraits<T>>;

/** @brief Initialize the %ABF angles and weights from the edge alpha values */
template <typename T, class MeshPtr>
void InitializeAnglesAndWeights(MeshPtr& m)
{
    // Initialize and bound angle properties
    static constexpr auto MinAngle = PI<T> / T(180);
    static constexpr auto MaxAngle = PI<T> - MinAngle;
    for (auto& e : m->edges()) {
        e->alpha = e->beta = e->phi = std::min(std::max(e->alpha, MinAngle), MaxAngle);
        e->alpha_sin = std::sin(e->alpha);
        e->alpha_cos = std::cos(e->alpha);
        e->weight = T(1) / (e->phi * e->phi);
    }

    // Update weights for interior vertices
    for (auto& v : m->vertices_interior()) {
        auto wheel = v->wheel();
        auto angle_sum = std::accumulate(wheel.begin(), wheel.end(), T(0),
                                         [](auto a, auto b) { return a + b->beta; });
        for (auto& e : wheel) {
            e->phi *= 2 * PI<T> / angle_sum;
            e->weight = T(1) / (e->phi * e->phi);
        }
    }
}

/** @brief Compute ∇CTri w.r.t LambdaTri == CTri */
template <typename T, class FacePtr, std::enable_if_t<std::is_floating_point_v<T>, bool> = true>
auto TriGrad(const FacePtr& f) -> T
{
    T g = -PI<T>;
    for (const auto& e : *f) {
        g += e->alpha;
    }
    return g;
}

/** @brief Compute ∇CPlan w.r.t LambdaPlan == CPlan */
template <typename T, class VertPtr, std::enable_if_t<std::is_floating_point_v<T>, bool> = true>
auto PlanGrad(const VertPtr& v) -> T
{
    T g = -2 * PI<T>;
    for (const auto& e : v->wheel()) {
        g += e->alpha;
    }
    return g;
}

/** @brief Compute ∇CLen w.r.t LambdaLen == CLen */
template <typename T, class VertPtr, std::enable_if_t<std::is_floating_point_v<T>, bool> = true>
auto LenGrad(const VertPtr& vertex) -> T
{
    T p1{1};
    T p2{1};
    for (const auto& e : vertex->wheel()) {
        p1 *= e->next->alpha_sin;
        p2 *= e->next->next->alpha_sin;
    }
    return p1 - p2;
}

/** @brief Compute ∇CLen w.r.t edge->alpha */
template <typename T, class VertPtr, class EdgePtr,
          std::enable_if_t<std::is_floating_point_v<T>, bool> = true>
auto LenGrad(const VertPtr& vertex, const EdgePtr& edge) -> T
{
    T p1{1};
    T p2{1};
    for (const auto& a : vertex->wheel()) {
        auto b = a->next;
        if (b == edge) {
            p1 *= b->alpha_cos;
            p2 = T(0);
        } else {
            p1 *= b->alpha_sin;
        }

        auto c = a->next->next;
        if (c == edge) {
            p1 = T(0);
            p2 *= c->alpha_cos;
        } else {
            p2 *= c->alpha_sin;
        }
    }
    return p1 - p2;
}

/** @brief Compute ∇F w.r.t an edge's alpha */
template <typename T, class EdgePtr, std::enable_if_t<std::is_floating_point_v<T>, bool> = true>
auto AlphaGrad(const EdgePtr& edge) -> T
{
    // δE/δα
    auto g = (edge->alpha - edge->phi) * edge->weight;
    // δCTri/δα
    g += edge->face->lambda_tri;
    for (const auto& e : *edge->face) {
        // Skip boundary vertices
        if (e->vertex->is_boundary()) {
            continue;
        }
        if (e == edge) {
            // δCPlan/δα
            g += e->vertex->lambda_plan;
        } else {
            // δCLen/δα
            auto d = LenGrad<T>(e->vertex, edge);
            d *= e->vertex->lambda_len;
            g += d;
        }
    }
    return g;
}

/** @brief Compute ∇F w.r.t all parameters */
template <typename T, class MeshPtr, std::enable_if_t<std::is_floating_point_v<T>, bool> = true>
auto Gradient(const MeshPtr& mesh) -> T
{
    T g{0};
    for (const auto& f : mesh->faces()) {
        // AlphaGrad for all edges
        for (const auto& e : *f) {
            auto gAlpha = AlphaGrad<T>(e);
            g += gAlpha * gAlpha;
        }
        // TriGrad for all faces
        auto gTri = TriGrad<T>(f);
        g += gTri * gTri;
    }

    // PlanGrad and LenGrad for all interior vertices
    for (const auto& v : mesh->vertices_interior()) {
        auto gPlan = PlanGrad<T>(v);
        g += gPlan * gPlan;

        auto gLen = LenGrad<T>(v);
        g += gLen * gLen;
    }
    return g;
}
}  // namespace detail::ABF

/**
 * @brief Compute parameterized interior angles using Angle-based flattening
 *
 * Iteratively computes a new set of interior angles which minimize the total
 * angular error of the parameterized mesh. This follows the standard
 * angled-based flattening formulation, which directly solves for the objective
 * functions and constraints. ABFPlusPlus is generally preferred as it
 * dramatically simplifies the size of the solved problem without introducing
 * more error.
 *
 * This class **does not** compute a parameterized mesh. Rather, it calculates
 * the optimal interior angles for such a mesh. To convert this information
 * into a full parameterization, pass the processed HalfEdgeMesh to
 * AngleBasedLSCM.
 *
 * Implements "Parameterization of faceted surfaces for meshing using
 * angle-based flattening" by Sheffer and de Sturler (2001)
 * \cite sheffer2001abf.
 *
 * @tparam T Floating-point type
 * @tparam MeshType HalfEdgeMesh type which implements the ABF traits
 * @tparam Solver A solver implementing the
 * [Eigen Sparse solver
 * concept](https://eigen.tuxfamily.org/dox-devel/group__TopicSparseSystems.html)
 * and templated on Eigen::SparseMatrix<T>
 */
template <typename T, class MeshType = detail::ABF::Mesh<T>,
          class Solver = Eigen::SparseLU<Eigen::SparseMatrix<T>, Eigen::COLAMDOrdering<int>>,
          std::enable_if_t<std::is_floating_point_v<T>, bool> = true>
class ABF
{
public:
    /** @brief Mesh type alias */
    using Mesh = MeshType;

    /** @brief Set the maximum number of iterations */
    void set_max_iterations(const std::size_t it) { max_iters_ = it; }

    /** @brief Set the gradient convergence threshold */
    void set_gradient_threshold(T t) { grad_threshold_ = t; }

    /** @deprecated Use `set_max_iterations`; will be removed in 3.0. */
    [[deprecated("Use set_max_iterations; will be removed in 3.0")]] void setMaxIterations(
        const std::size_t it)
    {
        set_max_iterations(it);
    }

    /** @deprecated Use `set_gradient_threshold`; will be removed in 3.0. */
    [[deprecated("Use set_gradient_threshold; will be removed in 3.0")]] void setGradientThreshold(
        T t)
    {
        set_gradient_threshold(t);
    }

    /**
     * @brief Get the mesh gradient
     *
     * **Note:** Result is only valid after running compute().
     */
    [[nodiscard]] auto gradient() const -> T { return grad_; }

    /**
     * @brief Get the number of iterations of the last computation
     *
     * **Note:** Result is only valid after running compute().
     */
    [[nodiscard]] auto iterations() const -> std::size_t { return iters_; }

    /** @copydoc ABF::Compute */
    void compute(typename Mesh::Pointer& mesh)
    {
        Compute(mesh, iters_, grad_, max_iters_, grad_threshold_);
    }

    /**
     * @brief Compute parameterized interior angles
     *
     * @throws SolverException If matrix cannot be decomposed or if solver fails
     * to find a solution.
     * @throws MeshException If mesh gradient cannot be calculated.
     */
    static void Compute(typename Mesh::Pointer& mesh, std::size_t& iters, T& gradient,
                        const std::size_t maxIters = 10, T gradThreshold = T(0.001))
    {
        using namespace detail::ABF;

        // Initialize angles and weights
        InitializeAnglesAndWeights<T>(mesh);

        // while ||∇F(x)|| > ε
        gradient = Gradient<T>(mesh);
        if (std::isnan(gradient) or std::isinf(gradient)) {
            throw MeshException("Mesh gradient cannot be computed");
        }
        auto gradDelta = INF<T>;
        iters = 0;

        // vertex idx -> interior vertex idx lookup (pre-built once, O(1) access)
        auto vCnt = mesh->num_vertices();
        std::vector<std::size_t> vIdx2vIntIdx(vCnt, std::numeric_limits<std::size_t>::max());
        {
            std::size_t newIdx{0};
            for (const auto& v : mesh->vertices_interior()) {
                vIdx2vIntIdx[v->idx] = newIdx++;
            }
        }

        // Typedefs
        using Triplet = Eigen::Triplet<T>;
        using SparseMatrix = Eigen::SparseMatrix<T>;
        using DenseVector = Eigen::Matrix<T, Eigen::Dynamic, 1>;

        // Helpful parameters
        auto vIntCnt = mesh->num_vertices_interior();
        auto edgeCnt = mesh->num_edges();
        auto faceCnt = mesh->num_faces();

        std::vector<Triplet> triplets;
        auto Asize = edgeCnt + faceCnt + 2 * vIntCnt;
        SparseMatrix b(Asize, 1);
        SparseMatrix A(Asize, Asize);
        DenseVector delta(Asize, 1);

        while (gradient > gradThreshold and gradDelta > gradThreshold and iters < maxIters) {
            if (std::isnan(gradient) or std::isinf(gradient)) {
                throw MeshException("Mesh gradient cannot be computed");
            }

            //// RHS ////
            // b1 = -alpha gradient
            triplets.clear();
            std::size_t idx{0};
            for (const auto& e : mesh->edges()) {
                triplets.emplace_back(idx, 0, -AlphaGrad<T>(e));
                ++idx;
            }

            // b2 = -lambda gradient
            // lambda tri
            for (const auto& f : mesh->faces()) {
                triplets.emplace_back(idx, 0, -TriGrad<T>(f));
                ++idx;
            }
            // lambda plan and lambda len
            for (const auto& v : mesh->vertices_interior()) {
                triplets.emplace_back(idx, 0, -PlanGrad<T>(v));
                triplets.emplace_back(vIntCnt + idx, 0, -LenGrad<T>(v));
                ++idx;
            }
            b.setFromTriplets(triplets.begin(), triplets.end());

            ///// LHS /////
            // Lambda = diag(2/w)
            // v.weight == 1/w, so Lambda is diag(2*weight)
            // We only need Lambda Inverse, so this is 1 / 2*weight
            triplets.clear();
            idx = 0;
            for (const auto& e : mesh->edges()) {
                triplets.emplace_back(idx, idx, 2 * e->weight);
                ++idx;
            }

            // J
            // Jacobian of the CTri constraints
            for (idx = 0; idx < faceCnt; idx++) {
                auto row = idx + edgeCnt;
                auto col = 3 * idx;
                triplets.emplace_back(row, col, 1);
                triplets.emplace_back(row, col + 1, 1);
                triplets.emplace_back(row, col + 2, 1);

                // Jt
                triplets.emplace_back(col, row, 1);
                triplets.emplace_back(col + 1, row, 1);
                triplets.emplace_back(col + 2, row, 1);
            }
            for (const auto& v : mesh->vertices_interior()) {
                auto row = idx + edgeCnt;
                for (const auto& e0 : v->wheel()) {
                    // Jacobian of the CPlan constraint
                    triplets.emplace_back(row, e0->idxI.value(), 1);
                    triplets.emplace_back(e0->idxI.value(), row, 1);

                    // Jacobian of the CLen constraint
                    auto e1 = e0->next;
                    auto e2 = e1->next;
                    auto d1 = LenGrad<T>(v, e1);
                    auto d2 = LenGrad<T>(v, e2);
                    triplets.emplace_back(vIntCnt + row, e1->idxI.value(), d1);
                    triplets.emplace_back(vIntCnt + row, e2->idxI.value(), d2);
                    triplets.emplace_back(e1->idxI.value(), vIntCnt + row, d1);
                    triplets.emplace_back(e2->idxI.value(), vIntCnt + row, d2);
                }
                ++idx;
            }
            A.setFromTriplets(triplets.begin(), triplets.end());

            A.makeCompressed();
            Solver solver;
            solver.compute(A);
            if (solver.info() != Eigen::ComputationInfo::Success) {
                throw SolverException("ABF: Failed to solve A");
            }
            delta = solver.solve(b);
            if (solver.info() != Eigen::ComputationInfo::Success) {
                throw SolverException("ABF: Failed to solve b");
            }

            // alpha += delta_alpha
            // Update sin and cos
            idx = 0;
            for (auto& e : mesh->edges()) {
                e->alpha += delta(idx++, 0);
                e->alpha = std::min(std::max(e->alpha, T(0)), PI<T>);
                e->alpha_sin = std::sin(e->alpha);
                e->alpha_cos = std::cos(e->alpha);
            }

            // lambda += delta_lambda
            for (auto& f : mesh->faces()) {
                f->lambda_tri += delta(idx++, 0);
            }
            auto base = edgeCnt + faceCnt;
            for (auto& v : mesh->vertices_interior()) {
                auto intIdx = vIdx2vIntIdx[v->idx];
                assert(intIdx != std::numeric_limits<std::size_t>::max());
                v->lambda_plan += delta(base + intIdx, 0);
                v->lambda_len += delta(base + vIntCnt + intIdx, 0);
            }

            // Recalculate gradient for next iteration
            auto newGrad = detail::ABF::Gradient<T>(mesh);
            gradDelta = std::abs(newGrad - gradient);
            gradient = newGrad;
            iters++;
        }
    }

    /** @copydoc ABF::Compute */
    static void Compute(typename Mesh::Pointer& mesh)
    {
        std::size_t iters{0};
        T grad{0};
        Compute(mesh, iters, grad);
    }

protected:
    /** Gradient */
    T grad_{0};
    /** Number of executed iterations */
    std::size_t iters_{0};
    /** Max iterations */
    std::size_t max_iters_{10};
    /** Gradient convergence threshold */
    T grad_threshold_{0.001};
};

}  // namespace OpenABF
// #include "OpenABF/ABFPlusPlus.hpp"


#include <cassert>
#include <cmath>
#include <limits>
#include <vector>

#include <Eigen/SparseLU>

// #include "OpenABF/ABF.hpp"

// #include "OpenABF/Exceptions.hpp"

// #include "OpenABF/HalfEdgeMesh.hpp"

// #include "OpenABF/Math.hpp"


namespace OpenABF
{

/**
 * @brief Compute parameterized interior angles using ABF++
 *
 * Iteratively computes a new set of interior angles which minimize the total
 * angular error of the parameterized mesh. This follows the ABF++ formulation,
 * which solves a 5x smaller system of equations than standard ABF at the
 * expense of more iterations.
 *
 * This class **does not** compute a parameterized mesh. Rather, it calculates
 * the optimal interior angles for such a mesh. To convert this information
 * into a full parameterization, pass the processed HalfEdgeMesh to
 * AngleBasedLSCM.
 *
 * Implements "ABF++: Fast and Robust Angle Based Flattening" by Sheffer
 * _et al._ (2005) \cite sheffer2005abf++.
 *
 * @tparam T Floating-point type
 * @tparam MeshType HalfEdgeMesh type which implements the ABF traits
 * @tparam Solver A solver implementing the
 * [Eigen Sparse solver
 * concept](https://eigen.tuxfamily.org/dox-devel/group__TopicSparseSystems.html)
 * and templated on Eigen::SparseMatrix<T>
 */
template <typename T, class MeshType = detail::ABF::Mesh<T>,
          class Solver = Eigen::SparseLU<Eigen::SparseMatrix<T>, Eigen::COLAMDOrdering<int>>,
          std::enable_if_t<std::is_floating_point_v<T>, bool> = true>
class ABFPlusPlus
{
public:
    /** @brief Mesh type alias */
    using Mesh = MeshType;

    /** @brief Set the maximum number of iterations */
    void set_max_iterations(std::size_t it) { max_iters_ = it; }

    /** @brief Set the gradient convergence threshold */
    void set_gradient_threshold(T t) { grad_threshold_ = t; }

    /** @deprecated Use `set_max_iterations`; will be removed in 3.0. */
    [[deprecated("Use set_max_iterations; will be removed in 3.0")]] void setMaxIterations(
        std::size_t it)
    {
        set_max_iterations(it);
    }

    /** @deprecated Use `set_gradient_threshold`; will be removed in 3.0. */
    [[deprecated("Use set_gradient_threshold; will be removed in 3.0")]] void setGradientThreshold(
        T t)
    {
        set_gradient_threshold(t);
    }

    /**
     * @brief Get the mesh gradient
     *
     * **Note:** Result is only valid after running compute().
     */
    [[nodiscard]] auto gradient() const -> T { return grad_; }

    /**
     * @brief Get the number of iterations of the last computation
     *
     * **Note:** Result is only valid after running compute().
     */
    [[nodiscard]] auto iterations() const -> std::size_t { return iters_; }

    /** @copydoc ABFPlusPlus::Compute */
    void compute(typename Mesh::Pointer& mesh)
    {
        Compute(mesh, iters_, grad_, max_iters_, grad_threshold_);
    }

    /**
     * @brief Compute parameterized interior angles
     *
     * @throws SolverException If matrix cannot be decomposed or if solver fails
     * to find a solution.
     * @throws MeshException If mesh gradient cannot be calculated.
     */
    static void Compute(typename Mesh::Pointer& mesh, std::size_t& iters, T& gradient,
                        const std::size_t maxIters = 10, T gradThreshold = T(0.001))
    {
        using namespace detail::ABF;

        // Initialize angles and weights
        InitializeAnglesAndWeights<T>(mesh);

        // while ||∇F(x)|| > ε
        gradient = Gradient<T>(mesh);
        if (std::isnan(gradient) or std::isinf(gradient)) {
            throw MeshException("Mesh gradient cannot be computed");
        }
        auto gradDelta = INF<T>;
        iters = 0;

        // vertex idx -> interior vertex idx lookup (pre-built once, O(1) access)
        std::vector<std::size_t> vIdx2vIntIdx(mesh->num_vertices(),
                                              std::numeric_limits<std::size_t>::max());
        {
            std::size_t newIdx{0};
            for (const auto& v : mesh->vertices_interior()) {
                vIdx2vIntIdx[v->idx] = newIdx++;
            }
        }

        // Typedefs
        using Triplet = Eigen::Triplet<T>;
        using SparseMatrix = Eigen::SparseMatrix<T>;
        using DenseVector = Eigen::Matrix<T, Eigen::Dynamic, 1>;

        // Helpful parameters
        auto vIntCnt = mesh->num_vertices_interior();
        auto edgeCnt = mesh->num_edges();
        auto faceCnt = mesh->num_faces();

        std::vector<Triplet> triplets;
        SparseMatrix b1(edgeCnt, 1);
        SparseMatrix b2(faceCnt + 2 * vIntCnt, 1);
        SparseMatrix J(faceCnt + 2 * vIntCnt, 3 * faceCnt);
        SparseMatrix LambdaInv(edgeCnt, edgeCnt);
        SparseMatrix LambdaStarInv(faceCnt, faceCnt);
        SparseMatrix A(2 * vIntCnt, 2 * vIntCnt);
        SparseMatrix b(2 * vIntCnt, 1);
        DenseVector deltaLambda(faceCnt + 2 * vIntCnt, 1);
        DenseVector deltaAlpha(edgeCnt, 1);

        while (gradient > gradThreshold and gradDelta > gradThreshold and iters < maxIters) {
            if (std::isnan(gradient) or std::isinf(gradient)) {
                throw MeshException("Mesh gradient cannot be computed");
            }

            // b1 = -alpha gradient
            triplets.clear();
            std::size_t idx{0};
            for (const auto& e : mesh->edges()) {
                triplets.emplace_back(idx, 0, -AlphaGrad<T>(e));
                ++idx;
            }
            b1.setFromTriplets(triplets.begin(), triplets.end());

            // b2 = -lambda gradient
            triplets.clear();
            idx = 0;
            // lambda tri
            for (const auto& f : mesh->faces()) {
                triplets.emplace_back(idx, 0, -TriGrad<T>(f));
                idx++;
            }
            // lambda plan and lambda len
            for (const auto& v : mesh->vertices_interior()) {
                triplets.emplace_back(idx, 0, -PlanGrad<T>(v));
                triplets.emplace_back(vIntCnt + idx, 0, -LenGrad<T>(v));
                idx++;
            }
            b2.setFromTriplets(triplets.begin(), triplets.end());

            // Compute J1 + J2
            triplets.clear();
            idx = 0;
            // Jacobian of the CTri constraints
            for (; idx < faceCnt; idx++) {
                triplets.emplace_back(idx, 3 * idx, 1);
                triplets.emplace_back(idx, 3 * idx + 1, 1);
                triplets.emplace_back(idx, 3 * idx + 2, 1);
            }
            for (const auto& v : mesh->vertices_interior()) {
                for (const auto& e0 : v->wheel()) {
                    // Jacobian of the CPlan constraint
                    triplets.emplace_back(idx, e0->idxI.value(), 1);

                    // Jacobian of the CLen constraint
                    auto e1 = e0->next;
                    auto e2 = e1->next;
                    auto d1 = LenGrad<T>(v, e1);
                    auto d2 = LenGrad<T>(v, e2);
                    triplets.emplace_back(vIntCnt + idx, e1->idxI.value(), d1);
                    triplets.emplace_back(vIntCnt + idx, e2->idxI.value(), d2);
                }
                ++idx;
            }
            J.setFromTriplets(triplets.begin(), triplets.end());

            // Lambda = diag(2/w)
            // v.weight == 1/w, so LambdaInv is diag(2*weight)
            // We only need Lambda Inverse, so this is 1 / 2*weight
            triplets.clear();
            idx = 0;
            for (const auto& e : mesh->edges()) {
                triplets.emplace_back(idx, idx, T(1) / (2 * e->weight));
                ++idx;
            }
            LambdaInv.setFromTriplets(triplets.begin(), triplets.end());

            // solve Eq. 16
            auto bstar = J * LambdaInv * b1 - b2;
            auto JLiJt = J * LambdaInv * J.transpose();

            LambdaStarInv = JLiJt.block(0, 0, faceCnt, faceCnt);
            for (int k = 0; k < LambdaStarInv.outerSize(); ++k) {
                for (typename SparseMatrix::InnerIterator it(LambdaStarInv, k); it; ++it) {
                    it.valueRef() = T(1) / it.value();
                }
            }
            auto Jstar = JLiJt.block(faceCnt, 0, 2 * vIntCnt, faceCnt);
            auto JstarT = JLiJt.block(0, faceCnt, faceCnt, 2 * vIntCnt);
            auto Jstar2 = JLiJt.block(faceCnt, faceCnt, 2 * vIntCnt, 2 * vIntCnt);
            auto bstar1 = bstar.block(0, 0, faceCnt, 1);
            auto bstar2 = bstar.block(faceCnt, 0, 2 * vIntCnt, 1);

            // (J* Lam*^-1 J*^t - J**) delta_lambda_2 = J* Lam*^-1 b*_1 - b*_2
            A = Jstar * LambdaStarInv * JstarT - Jstar2;
            b = Jstar * LambdaStarInv * bstar1 - bstar2;
            A.makeCompressed();
            Solver solver;
            solver.compute(A);
            if (solver.info() != Eigen::ComputationInfo::Success) {
                throw SolverException("ABF++: Failed to solve A");
            }
            auto deltaLambda2 = solver.solve(b);
            if (solver.info() != Eigen::ComputationInfo::Success) {
                throw SolverException("ABF++: Failed to solve b");
            }

            // Compute Eq. 17 -> delta_lambda_1
            auto deltaLambda1 = LambdaStarInv * (bstar1 - JstarT * deltaLambda2);

            // Construct deltaLambda
            deltaLambda.topRows(faceCnt) = deltaLambda1;
            deltaLambda.bottomRows(2 * vIntCnt) = deltaLambda2;

            // Compute Eq. 10 -> delta_alpha
            deltaAlpha = LambdaInv * (b1 - J.transpose() * deltaLambda);

            // lambda += delta_lambda
            for (auto& f : mesh->faces()) {
                f->lambda_tri += deltaLambda(f->idx, 0);
            }
            for (auto& v : mesh->vertices_interior()) {
                auto intIdx = vIdx2vIntIdx[v->idx];
                assert(intIdx != std::numeric_limits<std::size_t>::max());
                v->lambda_plan += deltaLambda(faceCnt + intIdx, 0);
                v->lambda_len += deltaLambda(faceCnt + vIntCnt + intIdx, 0);
            }

            // alpha += delta_alpha
            // Update sin and cos
            idx = 0;
            for (auto& e : mesh->edges()) {
                e->alpha += deltaAlpha(idx++, 0);
                e->alpha = std::min(std::max(e->alpha, T(0)), PI<T>);
                e->alpha_sin = std::sin(e->alpha);
                e->alpha_cos = std::cos(e->alpha);
            }

            // Recalculate gradient for next iteration
            auto newGrad = Gradient<T>(mesh);
            gradDelta = std::abs(newGrad - gradient);
            gradient = newGrad;
            iters++;
        }
    }

    /** @brief Compute parameterized interior angles */
    static void Compute(typename Mesh::Pointer& mesh)
    {
        std::size_t iters{0};
        T grad{0};
        Compute(mesh, iters, grad);
    }

private:
    /** Gradient */
    T grad_{0};
    /** Number of executed iterations */
    std::size_t iters_{0};
    /** Max iterations */
    std::size_t max_iters_{10};
    /** Gradient convergence threshold */
    T grad_threshold_{0.001};
};

}  // namespace OpenABF
// #include "OpenABF/AngleBasedLSCM.hpp"


#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <optional>
#include <type_traits>
#include <unordered_set>
#include <utility>

#include <Eigen/IterativeLinearSolvers>
#include <Eigen/SparseLU>

// #include "OpenABF/Exceptions.hpp"

// #include "OpenABF/HalfEdgeMesh.hpp"

// #include "OpenABF/Math.hpp"

// #include "OpenABF/Vec.hpp"

// #include "OpenABF/detail/LSCMSystem.hpp"


#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <Eigen/SparseCore>

// #include "OpenABF/Exceptions.hpp"

// #include "OpenABF/Math.hpp"

// #include "OpenABF/Vec.hpp"


namespace OpenABF::detail::lscm
{

/**
 * @brief Per-pin entry: (mesh vertex index, target UV).
 *
 * Shared by `AngleBasedLSCM::PinMap` and `HierarchicalLSCM::PinMap`.
 */
template <typename T>
using PinMap = std::vector<std::pair<std::size_t, OpenABF::Vec<T, 2>>>;

/**
 * @brief Validate a user-supplied PinMap against `mesh`.
 *
 * Throws `std::invalid_argument` if the PinMap has fewer than two pins, a
 * duplicate vertex index, or an out-of-range vertex index. Shared by
 * `AngleBasedLSCM` and `HierarchicalLSCM` so behavior matches at the public
 * boundary.
 */
template <typename T, class MeshType>
void ValidatePins(const typename MeshType::Pointer& mesh, const PinMap<T>& pins)
{
    if (pins.size() < 2) {
        throw std::invalid_argument("LSCM: PinMap requires at least 2 pins");
    }
    const auto numVerts = mesh->num_vertices();
    std::unordered_set<std::size_t> seen;
    seen.reserve(pins.size());
    for (const auto& [vIdx, uv] : pins) {
        if (vIdx >= numVerts) {
            throw std::invalid_argument("LSCM: PinMap vertex index out of range");
        }
        if (!seen.insert(vIdx).second) {
            throw std::invalid_argument("LSCM: PinMap has duplicate vertex index");
        }
    }
}

/**
 * @brief Build a 2-entry PinMap from explicit vertex indices using the LSCM
 * axis-snap convention.
 *
 * pin0 lands at `{0, 0}`; pin1 lands at signed distance `|p1 - p0|` on
 * whichever world-axis the `(p1 - p0)` vector has the largest magnitude.
 * Used by the auto-pin path and by the deprecated 2-pin shims.
 *
 * Throws `std::invalid_argument` if `p0Idx == p1Idx` (the resulting
 * zero-length axis-snap would divide by zero and produce NaN UVs) or if
 * either index is out of range.
 */
template <typename T, class MeshType>
auto AutoPlacePair(const typename MeshType::Pointer& mesh, std::size_t p0Idx, std::size_t p1Idx)
    -> PinMap<T>
{
    const auto numVerts = mesh->num_vertices();
    if (p0Idx >= numVerts || p1Idx >= numVerts) {
        throw std::invalid_argument("LSCM: pin vertex index out of range");
    }
    if (p0Idx == p1Idx) {
        throw std::invalid_argument("LSCM: pin pair must be two distinct vertices");
    }
    auto p0 = mesh->vertex(p0Idx);
    auto p1 = mesh->vertex(p1Idx);
    auto pinVec = p1->pos - p0->pos;
    auto dist = norm(pinVec);
    pinVec /= dist;
    auto maxElem = std::max_element(pinVec.begin(), pinVec.end());
    auto maxAxis = std::distance(pinVec.begin(), maxElem);
    dist = std::copysign(dist, *maxElem);
    Vec<T, 2> uv0{T(0), T(0)};
    Vec<T, 2> uv1 = (maxAxis == 0) ? Vec<T, 2>{dist, T(0)} : Vec<T, 2>{T(0), dist};
    return PinMap<T>{{p0Idx, uv0}, {p1Idx, uv1}};
}

/**
 * @brief Auto-select two boundary pins and place them via the LSCM
 * axis-snap convention.
 *
 * Picks the first boundary vertex returned by `mesh->vertices_boundary()` as
 * pin0 and walks the boundary to find an adjacent boundary vertex as pin1.
 * UVs follow the axis-snap convention applied by `AutoPlacePair`.
 *
 * @throws MeshException if the mesh has no boundary vertices, or if no
 *         boundary-adjacent neighbor is found for the first boundary vertex.
 */
template <typename T, class MeshType>
auto AutoSelectPins(const typename MeshType::Pointer& mesh) -> PinMap<T>
{
    auto boundary = mesh->vertices_boundary();
    if (boundary.empty()) {
        throw MeshException("LSCM: mesh has no boundary vertices");
    }
    auto p0 = boundary.front();
    auto e = p0->edge;
    do {
        if (e->pair->is_boundary()) {
            break;
        }
        e = e->pair->next;
    } while (e != p0->edge);
    if (e == p0->edge && !e->pair->is_boundary()) {
        throw MeshException("LSCM: pinned vertex not on boundary");
    }
    auto p1 = e->next->vertex;
    return AutoPlacePair<T, MeshType>(mesh, p0->idx, p1->idx);
}

/**
 * @brief Outputs of `BuildSystem`: the LSCM least-squares system for a mesh
 *        with N pinned vertices (N ≥ 2).
 *
 * Layout: `A` is `(2·numFaces) × (2·numFree)`, `b` is `(2·numFaces) × 1`,
 * `freeIdxTable` maps `vertex->idx` to a row-pair index in `A`/`x` (so a free
 * vertex `v` occupies rows `2*freeIdxTable[v->idx]` and
 * `2*freeIdxTable[v->idx]+1`).
 */
template <typename T>
struct SystemParts {
    /** Coefficient matrix of the LSCM least-squares system. Shape `(2·numFaces) × (2·numFree)`. */
    Eigen::SparseMatrix<T> A;
    /** Right-hand side vector. Shape `(2·numFaces) × 1`. Contains the pin contributions. */
    Eigen::SparseMatrix<T> b;
    /** Maps mesh vertex `idx` to a row-pair slot in `A`/`x`. Excludes pin vertices. */
    std::unordered_map<std::size_t, std::size_t> freeIdxTable;
};

/**
 * @brief Build the LSCM sparse system for a mesh with N pinned vertices.
 *
 * Pure with respect to the mesh — only reads `alpha` and connectivity. Pin
 * UVs are taken verbatim from the PinMap into `bFixed`; the mesh's vertex
 * positions are NOT mutated. Callers that need pin UVs reflected on the mesh
 * (e.g., `AngleBasedLSCM::ComputeImpl`'s output writeback) must do that
 * themselves.
 *
 * The function does NOT auto-place pins — UVs are taken verbatim from the
 * PinMap. Callers that want the LSCM axis-snap convention (origin +
 * dominant-axis placement for an auto-selected pair) compute those UVs
 * themselves via `AutoPlacePair` before calling this helper.
 *
 * Assembly follows Lévy et al. 2002 Eq. 10 using the per-edge `alpha` angles
 * already stored on the mesh.
 */
template <typename T, class MeshType>
auto BuildSystem(const typename MeshType::Pointer& mesh, const PinMap<T>& pins) -> SystemParts<T>
{
    using Triplet = Eigen::Triplet<T>;
    using SparseMatrix = Eigen::SparseMatrix<T>;

    const auto numFaces = mesh->num_faces();
    const auto numVerts = mesh->num_vertices();
    const auto numFixed = pins.size();
    const auto numFree = numVerts - numFixed;

    // Pin index → slot (0-based position within the PinMap).
    std::unordered_map<std::size_t, std::size_t> pinSlot;
    pinSlot.reserve(numFixed);
    for (std::size_t s = 0; s < numFixed; ++s) {
        pinSlot.emplace(pins[s].first, s);
    }

    // Populate bFixed from PinMap UVs (verbatim).
    std::vector<Triplet> tripletsB;
    tripletsB.reserve(2 * numFixed);
    for (std::size_t s = 0; s < numFixed; ++s) {
        const auto& uv = pins[s].second;
        tripletsB.emplace_back(2 * s, 0, uv[0]);
        tripletsB.emplace_back(2 * s + 1, 0, uv[1]);
    }
    SparseMatrix bFixed(2 * numFixed, 1);
    bFixed.setFromTriplets(tripletsB.begin(), tripletsB.end());

    // Permutation for free vertices: maps mesh vertex idx → row-pair slot in A.
    std::unordered_map<std::size_t, std::size_t> freeIdxTable;
    freeIdxTable.reserve(numFree);
    for (const auto& v : mesh->vertices()) {
        if (pinSlot.count(v->idx)) {
            continue;
        }
        auto newIdx = freeIdxTable.size();
        freeIdxTable[v->idx] = newIdx;
    }

    // Setup variables matrix. Only solving for free vertices, so pins go in
    // a special matrix.
    std::vector<Triplet> tripletsA;
    tripletsB.clear();

    // Per-vertex contribution helper (Lévy et al. 2002, Eq. 10).
    // Each vertex contributes a 2×2 conformal block [c, -s; s, c] at its
    // column. Pin vertices go into tripletsB at columns 2*slot and 2*slot+1;
    // free vertices into tripletsA.
    auto addContrib = [&](std::size_t row, const auto& e, T c, T s) {
        auto it = pinSlot.find(e->vertex->idx);
        if (it != pinSlot.end()) {
            auto col = 2 * it->second;
            tripletsB.emplace_back(row, col, c);
            tripletsB.emplace_back(row, col + 1, -s);
            tripletsB.emplace_back(row + 1, col, s);
            tripletsB.emplace_back(row + 1, col + 1, c);
        } else {
            auto freeIdx = freeIdxTable.at(e->vertex->idx);
            tripletsA.emplace_back(row, 2 * freeIdx, c);
            tripletsA.emplace_back(row, 2 * freeIdx + 1, -s);
            tripletsA.emplace_back(row + 1, 2 * freeIdx, s);
            tripletsA.emplace_back(row + 1, 2 * freeIdx + 1, c);
        }
    };

    for (const auto& f : mesh->faces()) {
        auto e0 = f->head;
        auto e1 = e0->next;
        auto e2 = e1->next;
        auto sin0 = std::sin(e0->alpha);
        auto sin1 = std::sin(e1->alpha);
        auto sin2 = std::sin(e2->alpha);

        // Find the max sin idx and rotate the edge order so last angle is largest.
        std::array<T, 3> sins{sin0, sin1, sin2};
        auto sinMaxElem = std::max_element(sins.begin(), sins.end());
        auto sinMaxIdx = std::distance(sins.begin(), sinMaxElem);

        if (sinMaxIdx == 0) {
            auto temp = e0;
            e0 = e1;
            e1 = e2;
            e2 = temp;
            sin0 = sins[1];
            sin1 = sins[2];
            sin2 = sins[0];
        } else if (sinMaxIdx == 1) {
            auto temp = e2;
            e2 = e1;
            e1 = e0;
            e0 = temp;
            sin0 = sins[2];
            sin1 = sins[0];
            sin2 = sins[1];
        }

        auto ratio = (sin2 == T(0)) ? T(1) : sin1 / sin2;
        auto cosine = std::cos(e0->alpha) * ratio;
        auto sine = sin0 * ratio;

        auto row = 2 * f->idx;
        addContrib(row, e0, cosine - T(1), sine);
        addContrib(row, e1, -cosine, -sine);
        addContrib(row, e2, T(1), T(0));
    }

    SparseMatrix A(2 * numFaces, 2 * numFree);
    A.setFromTriplets(tripletsA.begin(), tripletsA.end());

    SparseMatrix bFree(2 * numFaces, 2 * numFixed);
    bFree.setFromTriplets(tripletsB.begin(), tripletsB.end());

    SparseMatrix b = bFree * bFixed * T(-1);

    return SystemParts<T>{std::move(A), std::move(b), std::move(freeIdxTable)};
}

}  // namespace OpenABF::detail::lscm


namespace OpenABF
{

namespace detail
{
/** Check if type is an instance of a template type: False */
template <class T, template <class...> class U>
constexpr bool is_instance_of_v = std::false_type{};

/** Check if type is an instance of a template type: True */
template <template <class...> class U, class... Vs>
constexpr bool is_instance_of_v<U<Vs...>, U> = std::true_type{};

/** Solve least squares using A'Ab  */
template <
    class SparseMatrix, class DenseMatrix, class Solver,
    std::enable_if_t<!is_instance_of_v<Solver, Eigen::LeastSquaresConjugateGradient>, bool> = false>
auto SolveLeastSquares(SparseMatrix A, SparseMatrix b) -> DenseMatrix
{
    // Setup AtA and solver
    SparseMatrix AtA = A.transpose() * A;
    AtA.makeCompressed();
    Solver solver;
    solver.compute(AtA);
    if (solver.info() != Eigen::ComputationInfo::Success) {
        throw SolverException("AB-LSCM: Failed to solve AtA");
    }

    // Setup Atb
    SparseMatrix Atb = A.transpose() * b;

    // Solve AtAx = AtAb
    DenseMatrix x = solver.solve(Atb);

    return x;
}

/** Solve least squares with LeastSquaresConjugateGradient */
template <
    class SparseMatrix, class DenseMatrix, class Solver,
    std::enable_if_t<is_instance_of_v<Solver, Eigen::LeastSquaresConjugateGradient>, bool> = true>
auto SolveLeastSquares(SparseMatrix A, SparseMatrix b) -> DenseMatrix
{
    // Solve
    Solver solver(A);
    DenseMatrix x = solver.solve(b);
    if (solver.info() != Eigen::ComputationInfo::Success) {
        throw SolverException("AB-LSCM: Failed to solve for b");
    }

    return x;
}

}  // namespace detail

/**
 * @brief Compute parameterized mesh using Angle-based LSCM
 *
 * Computes a least-squares conformal parameterization of a mesh. Unlike the
 * original LSCM algorithm, this class ignores the 3D vertex positions and
 * instead uses the angle associated with the mesh's edge trait
 * (MeshType::EdgeTraits::alpha) to calculate the initial per-triangle edge
 * lengths. Without previously modifying the angles of the provided mesh, this
 * class produces the same result as a vertex-based LSCM implementation.
 * However, by first processing the mesh with a parameterized angle optimizer,
 * such as ABFPlusPlus, the parameterization can be improved, sometimes
 * significantly.
 *
 * Implements the angle-based variant of "Least squares conformal maps for
 * automatic texture atlas generation" by Lévy _et al._ (2002)
 * \cite levy2002lscm.
 *
 * @tparam T Floating-point type
 * @tparam MeshType HalfEdgeMesh type which implements the default mesh traits
 * @tparam Solver A solver implementing the
 * [Eigen Sparse solver
 * concept](https://eigen.tuxfamily.org/dox-devel/group__TopicSparseSystems.html)
 * and templated on Eigen::SparseMatrix<T>. The default SparseLU is robust and
 * the fastest option we have benchmarked on the LSCM normal equations across
 * 50k–200k-face meshes (see `examples/src/BenchmarkFlattening.cpp`); for very
 * large meshes where SparseLU exhausts memory, switch to an iterative solver
 * via this template parameter.
 *
 * For iterative solving, prefer
 * `Eigen::ConjugateGradient<Eigen::SparseMatrix<T>, Eigen::Lower|Eigen::Upper>`
 * over the default `Lower`-only variant: the `Lower|Upper` template argument
 * enables Eigen's full-matrix SpMV code path, which is faster and — when
 * compiled with OpenMP — multi-threaded. Using only `Lower` (the Eigen
 * default) routes through `selfadjointView<Lower>`, which is a different
 * internal code path that is never OpenMP-parallelized regardless of
 * `Eigen::setNbThreads()`.
 *
 * `IncompleteCholesky` is also available as a preconditioner via
 * `Eigen::ConjugateGradient<..., Eigen::IncompleteCholesky<T>>`, but in our
 * benchmarks the per-iteration overhead of applying IC on the LSCM normal
 * equations dwarfs the iteration-count savings it provides over the default
 * `DiagonalPreconditioner` (Jacobi), and both are much slower than SparseLU
 * at the mesh sizes we target. Use IC only if you have profiled it favorably
 * against Diagonal for your specific mesh class.
 */
template <typename T, class MeshType = HalfEdgeMesh<T>,
          class Solver = Eigen::SparseLU<Eigen::SparseMatrix<T>, Eigen::COLAMDOrdering<int>>,
          std::enable_if_t<std::is_floating_point_v<T>, bool> = true>
class AngleBasedLSCM
{
public:
    /** @brief Mesh type alias */
    using Mesh = MeshType;

    /**
     * @brief Per-pin entry: (mesh vertex index, target UV).
     *
     * A `PinMap` of size N ≥ 2 specifies an explicit LSCM pin set; each pinned
     * vertex's final UV equals its entry in the map.
     */
    using PinMap = detail::lscm::PinMap<T>;

    /**
     * @brief Set the explicit pin set used by `compute()`
     *
     * The PinMap must contain at least two unique, in-range vertex indices;
     * `compute()` rejects malformed inputs at solve time.
     */
    void set_pins(PinMap pins)
    {
        pins_ = std::move(pins);
        legacy_pin_indices_.reset();
    }

    /**
     * @brief Deprecated: set a pin pair by index using the LSCM axis-snap
     * convention at compute time.
     *
     * @deprecated Prefer `set_pins(PinMap)`. This overload will be removed in
     * version 3.0.
     */
    [[deprecated("Use set_pins(PinMap); will be removed in 3.0")]] void setPinnedVertices(
        std::size_t pin0Idx, std::size_t pin1Idx)
    {
        legacy_pin_indices_ = {pin0Idx, pin1Idx};
        pins_.reset();
    }

    /** @copydoc AngleBasedLSCM::Compute() */
    void compute(typename Mesh::Pointer& mesh) const
    {
        if (pins_) {
            Compute(mesh, *pins_);
        } else if (legacy_pin_indices_) {
            ComputeImpl(mesh, detail::lscm::AutoPlacePair<T, Mesh>(mesh, legacy_pin_indices_->first,
                                                                   legacy_pin_indices_->second));
        } else {
            Compute(mesh);
        }
    }

    /**
     * @brief Compute the parameterized mesh using automatic pin selection
     *
     * Selects the first boundary vertex and its boundary-edge neighbor as
     * pinned vertices, placing pin0 at the UV origin and pin1 at distance
     * `|p1 - p0|` along the dominant world-axis of `(p1 - p0)`.
     *
     * @throws MeshException If pin selection fails (no boundary vertices).
     * @throws SolverException If matrix cannot be decomposed or if solver fails
     * to find a solution.
     */
    static void Compute(typename Mesh::Pointer& mesh)
    {
        ComputeImpl(mesh, detail::lscm::AutoSelectPins<T, Mesh>(mesh));
    }

    /**
     * @brief Compute the parameterized mesh with caller-specified pin UVs
     *
     * @param mesh Triangle mesh whose vertex positions will be overwritten with
     * computed 2D UV coordinates (z component set to 0).
     * @param pins Sequence of (vertex index, target UV) pairs. Must contain at
     * least two unique, in-range vertex indices. Each pinned vertex's final UV
     * equals the supplied target verbatim.
     * @throws std::invalid_argument If `pins` has fewer than two entries, a
     * duplicate index, or an out-of-range index.
     * @throws SolverException If matrix cannot be decomposed or if solver fails
     * to find a solution.
     */
    static void Compute(typename Mesh::Pointer& mesh, const PinMap& pins)
    {
        detail::lscm::ValidatePins<T, Mesh>(mesh, pins);
        ComputeImpl(mesh, pins);
    }

    /**
     * @brief Deprecated: compute with an explicit pin pair by index.
     *
     * Builds a 2-entry PinMap using the LSCM axis-snap convention (pin0 at the
     * UV origin, pin1 on the dominant world-axis of `(p1 - p0)`) and
     * dispatches to the PinMap path.
     *
     * @deprecated Prefer `Compute(mesh, PinMap)`. This overload will be
     * removed in version 3.0.
     */
    [[deprecated("Use Compute(mesh, PinMap); will be removed in 3.0")]] static void Compute(
        typename Mesh::Pointer& mesh, std::size_t pin0Idx, std::size_t pin1Idx)
    {
        ComputeImpl(mesh, detail::lscm::AutoPlacePair<T, Mesh>(mesh, pin0Idx, pin1Idx));
    }

private:
    /** Optional explicit pin set configured via `set_pins()`. */
    std::optional<PinMap> pins_;
    /** Deprecated: legacy two-pin index pair set via `setPinnedVertices`. */
    std::optional<std::pair<std::size_t, std::size_t>> legacy_pin_indices_;

    /**
     * @brief Core solver: build the LSCM system from the PinMap, solve for free
     * vertices, and write UVs back to the mesh.
     */
    static void ComputeImpl(typename Mesh::Pointer& mesh, const PinMap& pins)
    {
        using SparseMatrix = Eigen::SparseMatrix<T>;
        using DenseMatrix = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>;

        // LSCM system assembly (shared with HierarchicalLSCM). BuildSystem
        // does not mutate the mesh; pin UVs are written below.
        auto parts = detail::lscm::BuildSystem<T, Mesh>(mesh, pins);

        // Solve for x
        auto x = detail::SolveLeastSquares<SparseMatrix, DenseMatrix, Solver>(parts.A, parts.b);

        // Write pin UVs onto the mesh from the PinMap.
        std::unordered_set<std::size_t> pinIdx;
        pinIdx.reserve(pins.size());
        for (const auto& [vIdx, uv] : pins) {
            auto v = mesh->vertex(vIdx);
            v->pos = {uv[0], uv[1], T(0)};
            pinIdx.insert(vIdx);
        }
        // Write solved UVs onto each free vertex.
        for (const auto& v : mesh->vertices()) {
            if (pinIdx.count(v->idx)) {
                continue;
            }
            auto newIdx = 2 * parts.freeIdxTable.at(v->idx);
            v->pos[0] = x(newIdx, 0);
            v->pos[1] = x(newIdx + 1, 0);
            v->pos[2] = T(0);
        }
    }
};

}  // namespace OpenABF

// #include "OpenABF/HierarchicalLSCM.hpp"


#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <optional>
#include <queue>
#include <stdexcept>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <Eigen/IterativeLinearSolvers>
#include <Eigen/SparseCore>

// #include "OpenABF/AngleBasedLSCM.hpp"

// #include "OpenABF/Exceptions.hpp"

// #include "OpenABF/HalfEdgeMesh.hpp"

// #include "OpenABF/Math.hpp"


namespace OpenABF
{

namespace detail
{
/**
 * @brief Implementation details for HierarchicalLSCM
 */
namespace hlscm
{

/**
 * @brief Symmetric 4×4 quadric matrix for QEM error metric (Garland-Heckbert)
 */
template <typename T>
struct Quadric {
    /** Upper triangle stored row-major: a00 a01 a02 a03 a11 a12 a13 a22 a23 a33 */
    std::array<T, 10> q{};

    Quadric() = default;

    /** Construct from plane equation ax + by + cz + d = 0 */
    Quadric(T a, T b, T c, T d)
        : q{a * a, a * b, a * c, a * d, b * b, b * c, b * d, c * c, c * d, d * d}
    {
    }

    /** In-place accumulation of another quadric */
    auto operator+=(const Quadric& o) -> Quadric&
    {
        for (std::size_t i = 0; i < 10; ++i) {
            q[i] += o.q[i];
        }
        return *this;
    }

    /** Quadric addition */
    friend auto operator+(Quadric a, const Quadric& b) -> Quadric { return a += b; }

    /** Evaluate quadric error at point (x, y, z) */
    auto evaluate(T x, T y, T z) const -> T
    {
        // v^T Q v where Q is the symmetric 4x4 matrix, v = (x, y, z, 1)
        return q[0] * x * x + T(2) * q[1] * x * y + T(2) * q[2] * x * z + T(2) * q[3] * x +
               q[4] * y * y + T(2) * q[5] * y * z + T(2) * q[6] * y + q[7] * z * z +
               T(2) * q[8] * z + q[9];
    }
};

/**
 * @brief Record of a single half-edge collapse for prolongation
 */
template <typename T>
struct CollapseRecord {
    /** Index of the removed vertex (in the original/fine mesh) */
    std::size_t v_removed;
    /** Index of the kept vertex (in the original/fine mesh) */
    std::size_t v_kept;
    /** Post-collapse triangle containing v_removed (original vertex indices) */
    std::array<std::size_t, 3> containing_tri;
    /** Barycentric coordinates of v_removed in containing_tri */
    std::array<T, 3> bary;
};

/**
 * @brief A level in the mesh hierarchy
 */
template <typename T>
struct HierarchyLevel {
    /** Vertex positions (indexed by level-local index) */
    std::vector<Vec<T, 3>> positions;
    /** Face connectivity (each face is 3 level-local indices) */
    std::vector<std::array<std::size_t, 3>> faces;
    /** Map from level-local vertex index to original (finest) vertex index */
    std::vector<std::size_t> local_to_original;
    /** Map from original vertex index to level-local index. Sized to the
     *  finest-mesh vertex count; vertices not present at this level hold
     *  `std::nullopt`.
     */
    std::vector<std::optional<std::size_t>> original_to_local;
};

/**
 * @brief Lightweight flat-array mesh for decimation
 *
 * Copies vertex positions and face connectivity from a HalfEdgeMesh into
 * flat vectors, builds adjacency structures, and supports half-edge collapse.
 */
template <typename T>
class DecimationMesh
{
public:
    /** Build from a HalfEdgeMesh */
    template <class MeshPtr>
    void build(const MeshPtr& mesh, const std::vector<std::size_t>& pinIndices)
    {
        auto nv = mesh->num_vertices();
        auto nf = mesh->num_faces();

        positions_.resize(nv);
        alive_.assign(nv, true);
        is_boundary_.assign(nv, false);
        is_pinned_.assign(nv, false);
        quadrics_.resize(nv);

        for (auto idx : pinIndices) {
            is_pinned_[idx] = true;
        }

        for (const auto& v : mesh->vertices()) {
            positions_[v->idx] = v->pos;
            is_boundary_[v->idx] = v->is_boundary();
        }

        faces_.reserve(nf);
        face_alive_.reserve(nf);
        vert_faces_.resize(nv);

        for (const auto& f : mesh->faces()) {
            auto e0 = f->head;
            auto e1 = e0->next;
            auto e2 = e1->next;
            std::array<std::size_t, 3> tri{e0->vertex->idx, e1->vertex->idx, e2->vertex->idx};
            auto fi = faces_.size();
            faces_.push_back(tri);
            face_alive_.push_back(true);
            vert_faces_[tri[0]].push_back(fi);
            vert_faces_[tri[1]].push_back(fi);
            vert_faces_[tri[2]].push_back(fi);
        }

        num_alive_verts_ = nv;
        num_alive_faces_ = nf;

        compute_quadrics_();
        build_edges_();
    }

    /** Get number of alive vertices */
    [[nodiscard]] auto num_alive_verts() const -> std::size_t { return num_alive_verts_; }

    /** Get number of alive faces */
    [[nodiscard]] auto num_alive_faces() const -> std::size_t { return num_alive_faces_; }

    /**
     * @brief Try to collapse edge (vRemove → vKeep), returning a collapse record
     *
     * Returns nullopt if the collapse is invalid.
     *
     * @param outKeepNbrs  Optional out-vector. On a successful collapse it is
     *                     overwritten with vKeep's post-collapse neighbor
     *                     vertex indices (sorted, unique). Passing a caller-
     *                     owned vector here lets the PQ-update path reuse the
     *                     allocation across collapses instead of letting
     *                     `vertex_neighbors()` allocate a fresh vector each
     *                     time.
     */
    auto try_collapse(std::size_t vRemove, std::size_t vKeep,
                      std::vector<std::size_t>* outKeepNbrs = nullptr)
        -> std::optional<CollapseRecord<T>>
    {
        if (!alive_[vRemove] || !alive_[vKeep]) {
            return std::nullopt;
        }
        if (is_pinned_[vRemove]) {
            return std::nullopt;
        }

        // Find shared faces (will be removed) and vRemove-only faces (will be updated)
        // Reuse scratch storage
        auto& sharedFaces = scratch_shared_;
        auto& removeFaces = scratch_remove_;
        sharedFaces.clear();
        removeFaces.clear();

        for (auto fi : vert_faces_[vRemove]) {
            if (!face_alive_[fi])
                continue;
            bool hasKeep = false;
            for (auto vi : faces_[fi]) {
                if (vi == vKeep) {
                    hasKeep = true;
                    break;
                }
            }
            if (hasKeep)
                sharedFaces.push_back(fi);
            else
                removeFaces.push_back(fi);
        }

        // Interior edges have 2 shared faces; boundary edges have 1.
        if (sharedFaces.empty() || sharedFaces.size() > 2)
            return std::nullopt;

        // Reject collapse of two boundary vertices via an interior edge:
        // vKeep would inherit two disconnected boundary fans → non-manifold.
        if (is_boundary_[vRemove] && is_boundary_[vKeep] && sharedFaces.size() == 2) {
            return std::nullopt;
        }

        // Link condition: collect sorted unique neighbors of vRemove and vKeep
        auto fillSortedNeighbors = [&](std::size_t v, std::vector<std::size_t>& out) {
            out.clear();
            for (auto fi : vert_faces_[v]) {
                if (!face_alive_[fi])
                    continue;
                for (auto vi : faces_[fi]) {
                    if (vi != v)
                        out.push_back(vi);
                }
            }
            std::sort(out.begin(), out.end());
            out.erase(std::unique(out.begin(), out.end()), out.end());
        };

        fillSortedNeighbors(vRemove, scratch_nbrs_a_);
        fillSortedNeighbors(vKeep, scratch_nbrs_b_);

        // Shared neighbors (excluding vKeep/vRemove from each other's sets)
        scratch_shared_nbrs_.clear();
        for (auto v : scratch_nbrs_a_) {
            if (v != vKeep &&
                std::binary_search(scratch_nbrs_b_.begin(), scratch_nbrs_b_.end(), v)) {
                scratch_shared_nbrs_.push_back(v);
            }
        }
        // scratch_shared_nbrs_ is already sorted since scratch_nbrs_a_ is sorted

        // Expected shared: opposite vertices of the shared faces (at most 2 entries)
        std::array<std::size_t, 2> expectedShared{};
        std::size_t numExpected = 0;
        for (auto fi : sharedFaces) {
            for (auto vi : faces_[fi]) {
                if (vi != vRemove && vi != vKeep)
                    expectedShared[numExpected++] = vi;
            }
        }
        if (numExpected > 1 && expectedShared[0] > expectedShared[1])
            std::swap(expectedShared[0], expectedShared[1]);

        if (scratch_shared_nbrs_.size() != numExpected)
            return std::nullopt;
        for (std::size_t i = 0; i < numExpected; ++i) {
            if (scratch_shared_nbrs_[i] != expectedShared[i])
                return std::nullopt;
        }

        // Minimum angle threshold (radians) — reject collapses that would
        // create triangles with any angle below this.  Paper uses ~10°.
        constexpr T minAngle = PI<T> / T(18);  // 10°

        // Validate all faces that will exist around vKeep after collapse:
        // removeFaces (with vRemove→vKeep substitution) must not flip or
        // degenerate, and ALL surviving faces incident to vKeep must
        // maintain a minimum angle above the threshold.
        //
        // Collect the full set of post-collapse faces incident to vKeep.
        auto& postFaces = scratch_post_faces_;
        postFaces.clear();
        // Existing vKeep faces (excluding shared faces which will be removed)
        auto isInShared = [&](std::size_t fi) {
            return std::find(sharedFaces.begin(), sharedFaces.end(), fi) != sharedFaces.end();
        };
        for (auto fi : vert_faces_[vKeep]) {
            if (!face_alive_[fi] || isInShared(fi)) {
                continue;
            }
            postFaces.push_back(faces_[fi]);
        }
        // removeFaces with vRemove→vKeep substitution
        for (auto fi : removeFaces) {
            std::array<std::size_t, 3> newTri = faces_[fi];
            for (auto& vi : newTri) {
                if (vi == vRemove) {
                    vi = vKeep;
                }
            }
            // Reject if substitution creates a degenerate face
            if (newTri[0] == newTri[1] || newTri[1] == newTri[2] || newTri[0] == newTri[2]) {
                return std::nullopt;
            }
            postFaces.push_back(newTri);

            // Also check for normal flip on the modified faces
            auto& op0 = positions_[faces_[fi][0]];
            auto& op1 = positions_[faces_[fi][1]];
            auto& op2 = positions_[faces_[fi][2]];
            auto oldNormal = cross(op1 - op0, op2 - op0);
            auto newNormal = cross(positions_[newTri[1]] - positions_[newTri[0]],
                                   positions_[newTri[2]] - positions_[newTri[0]]);
            if (dot(oldNormal, newNormal) < T(0)) {
                return std::nullopt;
            }
        }

        // Check all post-collapse faces for minimum angle
        for (auto& tri : postFaces) {
            auto& p0 = positions_[tri[0]];
            auto& p1 = positions_[tri[1]];
            auto& p2 = positions_[tri[2]];
            auto e01 = p1 - p0;
            auto e02 = p2 - p0;
            auto e12 = p2 - p1;
            auto l01 = norm(e01);
            auto l02 = norm(e02);
            auto l12 = norm(e12);
            if (l01 == T(0) || l02 == T(0) || l12 == T(0)) {
                return std::nullopt;
            }
            // Clamp acos argument to [-1,1] for numerical safety
            auto clampedAngle = [](T cosVal) -> T {
                return std::acos(std::max(T(-1), std::min(T(1), cosVal)));
            };
            T a0 = clampedAngle(dot(e01, e02) / (l01 * l02));
            T a1 = clampedAngle(dot(p0 - p1, e12) / (l01 * l12));
            T a2 = PI<T> - a0 - a1;
            if (a0 < minAngle || a1 < minAngle || a2 < minAngle) {
                return std::nullopt;
            }
        }

        // Build collapse record with barycentric coordinates
        // After collapse, face (vRemove, vA, vB) becomes (vKeep, vA, vB).
        // Store bary coords of v_removed's position in the post-collapse triangle.
        CollapseRecord<T> record;
        record.v_removed = vRemove;
        record.v_kept = vKeep;

        if (!removeFaces.empty()) {
            // Use the first surviving face; its post-collapse vertices are
            // (vKeep, vA, vB) where vA and vB are the non-vRemove vertices.
            auto fi = removeFaces[0];
            std::array<std::size_t, 3> postTri;
            postTri[0] = vKeep;
            std::size_t slot = 1;
            for (auto vi : faces_[fi]) {
                if (vi != vRemove) {
                    postTri[slot++] = vi;
                }
            }
            record.containing_tri = postTri;
            record.bary = computeBarycentric_(positions_[postTri[0]], positions_[postTri[1]],
                                              positions_[postTri[2]], positions_[vRemove]);
        } else {
            // Edge case: all faces are shared — vertex collapses directly onto vKeep
            record.containing_tri = {vKeep, vKeep, vKeep};
            record.bary = {T(1), T(0), T(0)};
        }

        // Execute collapse
        // Kill shared faces
        for (auto fi : sharedFaces) {
            face_alive_[fi] = false;
            num_alive_faces_--;
        }

        // Update removeFaces: replace vRemove with vKeep
        for (auto fi : removeFaces) {
            for (auto& vi : faces_[fi]) {
                if (vi == vRemove) {
                    vi = vKeep;
                }
            }
            vert_faces_[vKeep].push_back(fi);
        }

        // Mark vRemove as dead
        alive_[vRemove] = false;
        num_alive_verts_--;

        // Propagate boundary status: if vRemove was on the boundary,
        // vKeep inherits it (it now sits on the mesh boundary).
        if (is_boundary_[vRemove]) {
            is_boundary_[vKeep] = true;
        }

        // Merge quadrics
        quadrics_[vKeep] += quadrics_[vRemove];

        // Compact dead face indices from vKeep's adjacency list
        auto& vkFaces = vert_faces_[vKeep];
        vkFaces.erase(std::remove_if(vkFaces.begin(), vkFaces.end(),
                                     [this](std::size_t fi) { return !face_alive_[fi]; }),
                      vkFaces.end());

        // Fill caller-owned post-collapse neighbor vector (reusing its
        // allocation across calls). Equivalent to vertex_neighbors(vKeep) but
        // without an additional heap allocation.
        if (outKeepNbrs != nullptr) {
            outKeepNbrs->clear();
            for (auto fi : vkFaces) {
                for (auto vi : faces_[fi]) {
                    if (vi != vKeep && alive_[vi]) {
                        outKeepNbrs->push_back(vi);
                    }
                }
            }
            std::sort(outKeepNbrs->begin(), outKeepNbrs->end());
            outKeepNbrs->erase(std::unique(outKeepNbrs->begin(), outKeepNbrs->end()),
                               outKeepNbrs->end());
        }

        return record;
    }

    /** Compute collapse cost for edge (v0 → v1): Q_merged evaluated at v1 */
    [[nodiscard]] auto collapse_cost(std::size_t v0, std::size_t v1) const -> T
    {
        auto Q = quadrics_[v0] + quadrics_[v1];
        auto& p = positions_[v1];
        return Q.evaluate(p[0], p[1], p[2]);
    }

    /** Check if a vertex is alive */
    [[nodiscard]] auto is_alive(std::size_t v) const -> bool { return alive_[v]; }

    /** Check if a vertex is collapsible (not pinned, alive) */
    [[nodiscard]] auto is_collapsible(std::size_t v) const -> bool
    {
        return alive_[v] && !is_pinned_[v];
    }

    /** Get alive neighbour vertices of `v` (sorted, deduped).
     *
     *  Production code path uses `try_collapse`'s `outKeepNbrs` out-param to
     *  avoid this method's per-call allocation; this overload is retained
     *  only as the oracle for the `HLSCMInternal.TryCollapse_*` tests.
     */
    [[nodiscard]] auto vertex_neighbors(std::size_t v) const -> std::vector<std::size_t>
    {
        std::vector<std::size_t> nbrs;
        for (auto fi : vert_faces_[v]) {
            if (!face_alive_[fi])
                continue;
            for (auto vi : faces_[fi]) {
                if (vi != v && alive_[vi])
                    nbrs.push_back(vi);
            }
        }
        std::sort(nbrs.begin(), nbrs.end());
        nbrs.erase(std::unique(nbrs.begin(), nbrs.end()), nbrs.end());
        return nbrs;
    }

    /** Take a snapshot of surviving vertices and faces for a hierarchy level */
    [[nodiscard]] auto snapshot() const -> HierarchyLevel<T>
    {
        HierarchyLevel<T> level;
        level.original_to_local.assign(alive_.size(), std::nullopt);

        // Build mapping from original indices to level-local indices
        std::size_t localIdx = 0;
        for (std::size_t i = 0; i < alive_.size(); ++i) {
            if (alive_[i]) {
                level.original_to_local[i] = localIdx;
                level.local_to_original.push_back(i);
                level.positions.push_back(positions_[i]);
                localIdx++;
            }
        }

        // Remap faces. Every alive face references only alive vertices, so
        // the unwrap is always safe here.
        for (std::size_t fi = 0; fi < faces_.size(); ++fi) {
            if (!face_alive_[fi]) {
                continue;
            }
            std::array<std::size_t, 3> localTri;
            for (int j = 0; j < 3; ++j) {
                localTri[j] = *level.original_to_local[faces_[fi][j]];
            }
            level.faces.push_back(localTri);
        }

        return level;
    }

    /** Rebuild the edge list from alive faces and return it */
    auto rebuild_and_get_edges() -> const std::vector<std::pair<std::size_t, std::size_t>>&
    {
        build_edges_();
        return edges_;
    }

private:
    /** Recompute per-vertex QEM quadrics from the live faces (Garland-Heckbert). */
    void compute_quadrics_()
    {
        for (auto& q : quadrics_) {
            q = Quadric<T>();
        }

        for (std::size_t fi = 0; fi < faces_.size(); ++fi) {
            if (!face_alive_[fi]) {
                continue;
            }
            auto& tri = faces_[fi];
            auto& p0 = positions_[tri[0]];
            auto& p1 = positions_[tri[1]];
            auto& p2 = positions_[tri[2]];

            // Face plane: normal = (p1-p0) x (p2-p0), normalized
            auto e1 = p1 - p0;
            auto e2 = p2 - p0;
            auto n = cross(e1, e2);
            auto len = norm(n);
            if (len < std::numeric_limits<T>::epsilon()) {
                continue;
            }
            n /= len;

            T a = n[0], b = n[1], c = n[2];
            T d = -(a * p0[0] + b * p0[1] + c * p0[2]);

            Quadric<T> faceQ(a, b, c, d);
            quadrics_[tri[0]] += faceQ;
            quadrics_[tri[1]] += faceQ;
            quadrics_[tri[2]] += faceQ;
        }
    }

    /** Rebuild the unique-edge list from the live faces. */
    void build_edges_()
    {
        edges_.clear();
        std::unordered_set<std::uint64_t> seen;
        auto edgeKey = [this](std::size_t a, std::size_t b) -> std::uint64_t {
            auto n = static_cast<std::uint64_t>(positions_.size());
            return static_cast<std::uint64_t>(std::min(a, b)) * n +
                   static_cast<std::uint64_t>(std::max(a, b));
        };

        for (std::size_t fi = 0; fi < faces_.size(); ++fi) {
            if (!face_alive_[fi]) {
                continue;
            }
            auto& tri = faces_[fi];
            for (int j = 0; j < 3; ++j) {
                auto a = tri[j];
                auto b = tri[(j + 1) % 3];
                auto key = edgeKey(a, b);
                if (seen.insert(key).second) {
                    edges_.emplace_back(std::min(a, b), std::max(a, b));
                }
            }
        }
    }

    /** Compute barycentric coordinates of point p in triangle (a, b, c) */
    static auto computeBarycentric_(const Vec<T, 3>& a, const Vec<T, 3>& b, const Vec<T, 3>& c,
                                    const Vec<T, 3>& p) -> std::array<T, 3>
    {
        auto v0 = b - a;
        auto v1 = c - a;
        auto v2 = p - a;

        T d00 = dot(v0, v0);
        T d01 = dot(v0, v1);
        T d11 = dot(v1, v1);
        T d20 = dot(v2, v0);
        T d21 = dot(v2, v1);

        T denom = d00 * d11 - d01 * d01;
        if (std::abs(denom) < std::numeric_limits<T>::epsilon()) {
            return {T(1), T(0), T(0)};
        }

        T v = (d11 * d20 - d01 * d21) / denom;
        T w = (d00 * d21 - d01 * d20) / denom;

        // Clamp to avoid extreme extrapolation from far-away collapses
        v = std::max(T(-0.5), std::min(T(1.5), v));
        w = std::max(T(-0.5), std::min(T(1.5), w));
        T u = T(1) - v - w;

        return {u, v, w};
    }

    /** Per-vertex 3D positions, indexed by original vertex index. */
    std::vector<Vec<T, 3>> positions_;
    /** Per-vertex alive flag; collapses set entries to false. */
    std::vector<bool> alive_;
    /** Per-vertex boundary flag, copied from the source mesh. */
    std::vector<bool> is_boundary_;
    /** Per-vertex pinned flag; pinned vertices cannot be removed by collapse. */
    std::vector<bool> is_pinned_;
    /** Per-vertex QEM quadrics accumulated from incident face planes. */
    std::vector<Quadric<T>> quadrics_;
    /** Face connectivity: each face is three vertex indices into `positions_`. */
    std::vector<std::array<std::size_t, 3>> faces_;
    /** Per-face alive flag; collapses retire faces by setting entries to false. */
    std::vector<bool> face_alive_;
    /** Per-vertex incident face list. */
    std::vector<std::vector<std::size_t>> vert_faces_;
    /** Count of alive vertices (kept current across collapses). */
    std::size_t num_alive_verts_{0};
    /** Count of alive faces (kept current across collapses). */
    std::size_t num_alive_faces_{0};
    /** Unique-edge list, rebuilt on demand by `build_edges_()`. */
    std::vector<std::pair<std::size_t, std::size_t>> edges_;

    /** Scratch buffer: neighbor indices shared between two endpoints. */
    std::vector<std::size_t> scratch_shared_;
    /** Scratch buffer: faces to retire on a collapse. */
    std::vector<std::size_t> scratch_remove_;
    /** Scratch buffer: post-collapse face rewrites. */
    std::vector<std::array<std::size_t, 3>> scratch_post_faces_;
    /** Scratch buffer: neighbor list of one endpoint. */
    std::vector<std::size_t> scratch_nbrs_a_;
    /** Scratch buffer: neighbor list of the other endpoint. */
    std::vector<std::size_t> scratch_nbrs_b_;
    /** Scratch buffer: deduplicated union of `scratch_nbrs_a_` and `scratch_nbrs_b_`. */
    std::vector<std::size_t> scratch_shared_nbrs_;
};

/**
 * @brief Build a mesh hierarchy by greedy QEM decimation
 *
 * Returns a vector of HierarchyLevel from finest to coarsest, plus
 * the collapse records needed for prolongation (ordered from finest to coarsest).
 */
template <typename T, class MeshPtr>
auto BuildHierarchy(const MeshPtr& mesh, const std::vector<std::size_t>& pinIndices,
                    std::size_t levelRatio, std::size_t minCoarseVerts)
    -> std::pair<std::vector<HierarchyLevel<T>>, std::vector<std::vector<CollapseRecord<T>>>>
{
    DecimationMesh<T> dmesh;
    dmesh.build(mesh, pinIndices);

    // Finest level snapshot
    std::vector<HierarchyLevel<T>> levels;
    levels.push_back(dmesh.snapshot());

    std::vector<std::vector<CollapseRecord<T>>> collapsesByLevel;

    auto targetVerts = dmesh.num_alive_verts();
    if (targetVerts <= minCoarseVerts) {
        // Mesh is already small enough — single level
        return {levels, collapsesByLevel};
    }

    // Reused across collapses to avoid per-collapse heap allocation; populated
    // by try_collapse with vKeep's post-collapse neighbors.
    std::vector<std::size_t> nbrs;

    while (targetVerts > minCoarseVerts) {
        auto nextTarget = std::max(targetVerts / levelRatio, minCoarseVerts);
        std::vector<CollapseRecord<T>> levelCollapses;

        // Build priority queue of edge collapses
        using CostEdge = std::pair<T, std::pair<std::size_t, std::size_t>>;
        std::priority_queue<CostEdge, std::vector<CostEdge>, std::greater<CostEdge>> pq;

        const auto& edges = dmesh.rebuild_and_get_edges();
        for (auto& [a, b] : edges) {
            // Try collapsing the collapsible vertex towards the other
            if (dmesh.is_collapsible(a)) {
                pq.push({dmesh.collapse_cost(a, b), {a, b}});
            }
            if (dmesh.is_collapsible(b)) {
                pq.push({dmesh.collapse_cost(b, a), {b, a}});
            }
        }

        while (dmesh.num_alive_verts() > nextTarget && !pq.empty()) {
            auto [cost, edge] = pq.top();
            pq.pop();

            auto [vRemove, vKeep] = edge;
            // Skip stale entries whose endpoints have already been collapsed
            if (!dmesh.is_alive(vRemove) || !dmesh.is_alive(vKeep)) {
                continue;
            }
            auto record = dmesh.try_collapse(vRemove, vKeep, &nbrs);
            if (!record) {
                continue;
            }

            levelCollapses.push_back(*record);

            // Add new edges involving vKeep to the priority queue using the
            // post-collapse neighbor list populated by try_collapse.
            for (auto nb : nbrs) {
                if (dmesh.is_collapsible(nb)) {
                    pq.push({dmesh.collapse_cost(nb, vKeep), {nb, vKeep}});
                }
                if (dmesh.is_collapsible(vKeep)) {
                    pq.push({dmesh.collapse_cost(vKeep, nb), {vKeep, nb}});
                }
            }
        }

        if (levelCollapses.empty()) {
            break;  // No more valid collapses possible
        }

        collapsesByLevel.push_back(std::move(levelCollapses));
        levels.push_back(dmesh.snapshot());
        targetVerts = dmesh.num_alive_verts();
    }

    return {levels, collapsesByLevel};
}

/**
 * @brief Build a HalfEdgeMesh from a hierarchy level
 */
template <typename T>
auto BuildLevelMesh(const HierarchyLevel<T>& level) -> typename HalfEdgeMesh<T>::Pointer
{
    auto mesh = HalfEdgeMesh<T>::New();

    for (const auto& pos : level.positions) {
        mesh->insert_vertex(pos[0], pos[1], pos[2]);
    }

    // level.faces is already `vector<array<size_t,3>>`; insert_faces is generic
    // over containers-of-iterables so we can pass it directly instead of
    // copying every face into a `vector<vector<size_t>>` (one heap allocation
    // per face).
    mesh->insert_faces(level.faces);

    return mesh;
}

/** UV vector indexed by original (finest-level) vertex idx. Slots for
 *  vertices not yet solved/prolongated hold `std::nullopt`. */
template <typename T>
using UVVector = std::vector<std::optional<Vec<T, 2>>>;

/**
 * @brief Prolongate UV coordinates from a coarser level to a finer level
 *
 * Surviving vertices keep their existing UVs; vertices that were removed by
 * a collapse get UVs via barycentric interpolation in their containing
 * post-collapse triangle.
 *
 * @param uvs UV coordinates indexed by original vertex index. Unset slots are
 *            `std::nullopt`. Mutated in place: every vertex removed in
 *            `collapses` is filled in. Returned by move.
 * @param collapses Collapse records for this level transition.
 */
template <typename T>
auto ProlongateUVs(UVVector<T> uvs, const std::vector<CollapseRecord<T>>& collapses) -> UVVector<T>
{
    // Undo collapses in reverse order — the last collapse applied is the first
    // we need to undo to recover the next-finer level's UVs. All three
    // containing-tri vertices are guaranteed to have UVs by the time we
    // dereference them: they survived the collapse we're undoing.
    for (auto it = collapses.rbegin(); it != collapses.rend(); ++it) {
        auto& rec = *it;
        auto& tri = rec.containing_tri;

        uvs[rec.v_removed] =
            *uvs[tri[0]] * rec.bary[0] + *uvs[tri[1]] * rec.bary[1] + *uvs[tri[2]] * rec.bary[2];
    }

    return uvs;
}

/**
 * @brief Solve the LSCM system at one hierarchy level
 *
 * Builds the Lévy et al. Eq. 10 LSCM system on the given level mesh with the
 * given pin vertices. If an initial guess is provided, uses solveWithGuess.
 *
 * @param origVertCount Original (finest-level) vertex count; sizes the output
 *                      UV vector so it can be indexed by original vertex idx.
 * @return UV coordinates indexed by original vertex index. Slots for vertices
 *         not present at this level remain `std::nullopt`.
 */
template <typename T, class SolverType>
auto SolveLSCMLevel(const typename HalfEdgeMesh<T>::Pointer& levelMesh,
                    const detail::hlscm::HierarchyLevel<T>& level,
                    const detail::lscm::PinMap<T>& origPins, std::size_t origVertCount,
                    const UVVector<T>* initialGuess) -> UVVector<T>
{
    using SparseMatrix = Eigen::SparseMatrix<T>;
    using DenseMatrix = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>;
    using Mesh = HalfEdgeMesh<T>;

    auto numVerts = levelMesh->num_vertices();
    auto numFixed = origPins.size();
    auto numFree = numVerts - numFixed;

    // Map each original pin idx to its level-local idx. Pins are guaranteed
    // to survive every decimation level (DecimationMesh::try_collapse rejects
    // collapses of pinned vertices), so this unwrap is expected to succeed.
    // Throw a meaningful exception rather than std::bad_optional_access if a
    // future refactor ever breaks the invariant.
    detail::lscm::PinMap<T> localPins;
    localPins.reserve(numFixed);
    std::unordered_set<std::size_t> localPinIdx;
    localPinIdx.reserve(numFixed);
    for (const auto& [origIdx, uv] : origPins) {
        const auto& localOpt = level.original_to_local[origIdx];
        if (!localOpt.has_value()) {
            throw SolverException(
                "HLSCM: pinned vertex was removed during decimation (invariant violated)");
        }
        auto localIdx = *localOpt;
        localPins.emplace_back(localIdx, uv);
        localPinIdx.insert(localIdx);
    }

    // Pin placement + LSCM system assembly (shared with AngleBasedLSCM)
    auto parts = detail::lscm::BuildSystem<T, Mesh>(levelMesh, localPins);
    auto& A = parts.A;
    auto& b = parts.b;
    auto& freeIdxTable = parts.freeIdxTable;

    // Build initial guess vector from prolongated UVs.
    // `initialGuess` is indexed by original vertex idx; nullopt entries are
    // vertices not yet solved at any coarser level.
    bool warmed = initialGuess != nullptr;
    auto buildInitialGuess = [&]() -> DenseMatrix {
        DenseMatrix x0 = DenseMatrix::Zero(2 * numFree, 1);
        for (const auto& v : levelMesh->vertices()) {
            if (localPinIdx.count(v->idx)) {
                continue;
            }
            auto freeIdx = freeIdxTable.at(v->idx);
            auto origIdx = level.local_to_original[v->idx];
            if (const auto& guess = (*initialGuess)[origIdx]) {
                x0(2 * freeIdx, 0) = (*guess)[0];
                x0(2 * freeIdx + 1, 0) = (*guess)[1];
            }
        }
        return x0;
    };

    // Convergence tolerance for iterative solvers.  Eigen defaults to
    // machine epsilon (~2e-16 for double) which is far tighter than
    // needed for UV parameterization and prevents the warm-start from
    // reducing iteration count.  1e-8 gives ~8 digits of relative
    // residual precision — more than sufficient for texturing.
    constexpr T kTolerance = T(1e-8);

    // Solve
    DenseMatrix x;
    if constexpr (detail::is_instance_of_v<SolverType, Eigen::LeastSquaresConjugateGradient>) {
        // LSCG operates on the rectangular system A directly (avoids squaring the condition number)
        SolverType solver(A);
        solver.setTolerance(kTolerance);
        DenseMatrix bDense = DenseMatrix(b);
        if (warmed) {
            x = solver.solveWithGuess(bDense, buildInitialGuess());
        } else {
            x = solver.solve(bDense);
        }
        if (solver.info() == Eigen::ComputationInfo::NumericalIssue ||
            solver.info() == Eigen::ComputationInfo::InvalidInput ||
            solver.info() == Eigen::ComputationInfo::NoConvergence) {
            throw SolverException("HLSCM: LSCG solve failed at hierarchy level");
        }
    } else if constexpr (std::is_base_of_v<Eigen::IterativeSolverBase<SolverType>, SolverType>) {
        // CG and other iterative solvers on the square SPD system AtA.
        SparseMatrix AtA = A.transpose() * A;
        AtA.makeCompressed();
        DenseMatrix Atb = DenseMatrix(A.transpose() * b);
        SolverType solver(AtA);
        solver.setTolerance(kTolerance);
        if (warmed) {
            x = solver.solveWithGuess(Atb, buildInitialGuess());
        } else {
            x = solver.solve(Atb);
        }
        if (solver.info() == Eigen::ComputationInfo::NumericalIssue ||
            solver.info() == Eigen::ComputationInfo::InvalidInput ||
            solver.info() == Eigen::ComputationInfo::NoConvergence) {
            throw SolverException("HLSCM: iterative solve failed at hierarchy level");
        }
    } else {
        // Direct solver: decompose AtA and solve. No warm-start benefit.
        SparseMatrix AtA = A.transpose() * A;
        AtA.makeCompressed();
        DenseMatrix Atb = DenseMatrix(A.transpose() * b);
        SolverType solver;
        solver.compute(AtA);
        if (solver.info() != Eigen::ComputationInfo::Success) {
            throw SolverException("HLSCM: solver decomposition failed");
        }
        x = solver.solve(Atb);
    }

    // Build output UV vector indexed by original vertex idx. Vertices not
    // present at this level remain nullopt; they will be filled in by
    // prolongation when undoing collapses at finer levels.
    UVVector<T> uvs(origVertCount);
    for (const auto& [origIdx, uv] : origPins) {
        uvs[origIdx] = uv;
    }
    for (const auto& v : levelMesh->vertices()) {
        if (localPinIdx.count(v->idx)) {
            continue;
        }
        auto freeIdx = 2 * freeIdxTable.at(v->idx);
        auto origIdx = level.local_to_original[v->idx];
        uvs[origIdx] = Vec<T, 2>(x(freeIdx, 0), x(freeIdx + 1, 0));
    }
    return uvs;
}

}  // namespace hlscm
}  // namespace detail

/**
 * @brief Compute parameterized mesh using Hierarchical LSCM
 *
 * Implements the HLSCM algorithm from Ray & Lévy, "Hierarchical Least Squares
 * Conformal Map" (2003) \cite ray2003hlscm. Uses cascadic multigrid to
 * accelerate LSCM
 * convergence: the mesh is decimated into a hierarchy, LSCM is solved on the
 * coarsest level, and the solution is prolongated and refined at each finer
 * level using conjugate gradient with the prolongated UVs as initial guess.
 *
 * For small meshes the hierarchy has a single level and HLSCM degrades
 * gracefully to a standard LSCM solve.
 *
 * @tparam T Floating-point type
 * @tparam MeshType HalfEdgeMesh type which implements the default mesh traits
 * @tparam Solver An Eigen iterative or direct solver. Iterative solvers
 *         (ConjugateGradient, LeastSquaresConjugateGradient) support warm-
 *         starting from the coarser-level solution; direct solvers ignore the
 *         initial guess. Defaults to
 *         `ConjugateGradient<SparseMatrix<T>, Lower|Upper>`, which solves the
 *         normal equations (AᵀA x = Aᵀb) of the overdetermined LSCM system.
 *         The `Lower|Upper` flag enables OpenMP-parallelized SpMV on the
 *         symmetric AᵀA matrix, giving the best multi-thread performance.
 *         LeastSquaresConjugateGradient is a valid alternative; it operates
 *         on the same normal equations internally but without the OpenMP
 *         benefit.
 *
 * @note **Solver default differs from AngleBasedLSCM.** AngleBasedLSCM
 *       defaults to SparseLU (a direct solver); HierarchicalLSCM defaults
 *       to ConjugateGradient so it can warm-start from the coarser-level
 *       solution. Using a direct solver via the `Solver` template parameter
 *       is valid but disables warm-starting — the initial guess is ignored.
 *
 * @note **Single-level fallback.** When the mesh is too small to decimate
 *       (all vertices are boundary, or minCoarseVertices is already reached),
 *       HLSCM falls back to a standard LSCM solve using *this class's*
 *       `Solver` template parameter, not AngleBasedLSCM's default (SparseLU).
 *       The result is numerically equivalent but may differ in convergence
 *       behavior from a plain AngleBasedLSCM call.
 */
template <typename T, class MeshType = HalfEdgeMesh<T>,
          class Solver =
              Eigen::ConjugateGradient<Eigen::SparseMatrix<T>, Eigen::Lower | Eigen::Upper>,
          std::enable_if_t<std::is_floating_point_v<T>, bool> = true>
class HierarchicalLSCM
{
public:
    /** @brief Mesh type alias */
    using Mesh = MeshType;

    /**
     * @brief Per-pin entry: (mesh vertex index, target UV).
     *
     * A PinMap of size N ≥ 2 specifies an explicit LSCM pin set. Each pin
     * survives every decimation level — `DecimationMesh::try_collapse` rejects
     * any collapse that would remove a pinned vertex.
     */
    using PinMap = detail::lscm::PinMap<T>;

    /**
     * @brief Set the explicit pin set used by `compute()`
     */
    void set_pins(PinMap pins)
    {
        pins_ = std::move(pins);
        legacy_pin_indices_.reset();
    }

    /**
     * @brief Deprecated: set a pin pair by index using the LSCM axis-snap
     * convention at compute time.
     *
     * @deprecated Prefer `set_pins(PinMap)`. This overload will be removed in
     * version 3.0.
     */
    [[deprecated("Use set_pins(PinMap); will be removed in 3.0")]] void setPinnedVertices(
        std::size_t pin0Idx, std::size_t pin1Idx)
    {
        legacy_pin_indices_ = {pin0Idx, pin1Idx};
        pins_.reset();
    }

    /** @brief Set the vertex ratio between consecutive hierarchy levels (default: 10) */
    void set_level_ratio(std::size_t ratio)
    {
        if (ratio < 2) {
            throw std::invalid_argument("HierarchicalLSCM: level_ratio must be >= 2");
        }
        level_ratio_ = ratio;
    }

    /** @brief Set the minimum vertex count at the coarsest level (default: 100) */
    void set_min_coarse_vertices(std::size_t count)
    {
        if (count < 3) {
            throw std::invalid_argument("HierarchicalLSCM: min_coarse_vertices must be >= 3");
        }
        min_coarse_vertices_ = count;
    }

    /** @deprecated Use `set_level_ratio`; will be removed in 3.0. */
    [[deprecated("Use set_level_ratio; will be removed in 3.0")]] void setLevelRatio(
        std::size_t ratio)
    {
        set_level_ratio(ratio);
    }

    /** @deprecated Use `set_min_coarse_vertices`; will be removed in 3.0. */
    [[deprecated("Use set_min_coarse_vertices; will be removed in 3.0")]] void setMinCoarseVertices(
        std::size_t count)
    {
        set_min_coarse_vertices(count);
    }

    /**
     * @brief Compute parameterization using instance configuration
     *
     * If `set_pins()` was called, uses the supplied PinMap. Otherwise, if the
     * deprecated `setPinnedVertices()` was called, builds a PinMap from those
     * indices via the LSCM axis-snap convention. Otherwise auto-selects two
     * boundary vertices using the same logic as `Compute(mesh)`.
     *
     * @throws MeshException if pin selection fails (no boundary vertices)
     * @throws SolverException if any hierarchy level fails to solve
     */
    void compute(typename Mesh::Pointer& mesh) const
    {
        PinMap pins;
        if (pins_) {
            pins = *pins_;
            detail::lscm::ValidatePins<T, Mesh>(mesh, pins);
        } else if (legacy_pin_indices_) {
            pins = detail::lscm::AutoPlacePair<T, Mesh>(mesh, legacy_pin_indices_->first,
                                                        legacy_pin_indices_->second);
        } else {
            pins = detail::lscm::AutoSelectPins<T, Mesh>(mesh);
        }
        ComputeImpl(mesh, pins, level_ratio_, min_coarse_vertices_);
    }

    /**
     * @brief Compute with automatic pin selection
     *
     * Selects pins identically to AngleBasedLSCM::Compute() — first boundary
     * vertex and its boundary-edge neighbor, placed via LSCM axis-snap.
     *
     * @throws MeshException if the mesh has no boundary vertices (pin selection
     *         fails) or the mesh is otherwise invalid
     * @throws SolverException if any hierarchy level fails to solve
     */
    static void Compute(typename Mesh::Pointer& mesh)
    {
        ComputeImpl(mesh, detail::lscm::AutoSelectPins<T, Mesh>(mesh));
    }

    /**
     * @brief Compute with caller-specified pin UVs
     *
     * @throws std::invalid_argument If `pins` has fewer than two entries, a
     * duplicate index, or an out-of-range index.
     * @throws SolverException If any hierarchy level fails to solve.
     */
    static void Compute(typename Mesh::Pointer& mesh, const PinMap& pins)
    {
        detail::lscm::ValidatePins<T, Mesh>(mesh, pins);
        ComputeImpl(mesh, pins);
    }

    /**
     * @brief Compute with caller-specified pin UVs and hierarchy tuning
     *
     * Static counterpart to configuring `set_level_ratio()` and
     * `set_min_coarse_vertices()` on an instance.
     *
     * @param levelRatio Target vertex ratio between consecutive hierarchy
     *        levels. Must be >= 2.
     * @param minCoarseVerts Minimum vertex count at the coarsest level. Must
     *        be >= 3.
     *
     * @throws std::invalid_argument If `pins` is invalid (see PinMap overload),
     *         or if `levelRatio < 2`, or if `minCoarseVerts < 3`.
     * @throws SolverException If any hierarchy level fails to solve.
     *
     * @note An auto-pin counterpart `Compute(mesh, levelRatio, minCoarseVerts)`
     *       is not provided because its signature would collide with the
     *       deprecated `Compute(mesh, pin0Idx, pin1Idx)` overload. It will be
     *       added when that overload is removed in 3.0; until then, use the
     *       instance API for auto-pin selection with custom tuning.
     */
    static void Compute(typename Mesh::Pointer& mesh, const PinMap& pins, std::size_t levelRatio,
                        std::size_t minCoarseVerts)
    {
        // Validate in argument-declaration order so a bad-pins-and-bad-tuning
        // call reports the pin error first, matching the existing
        // Compute(mesh, PinMap) overload's behavior.
        detail::lscm::ValidatePins<T, Mesh>(mesh, pins);
        if (levelRatio < 2) {
            throw std::invalid_argument("HierarchicalLSCM: level_ratio must be >= 2");
        }
        if (minCoarseVerts < 3) {
            throw std::invalid_argument("HierarchicalLSCM: min_coarse_vertices must be >= 3");
        }
        ComputeImpl(mesh, pins, levelRatio, minCoarseVerts);
    }

    /**
     * @brief Deprecated: compute with an explicit pin pair by index.
     *
     * Builds a 2-entry PinMap using the LSCM axis-snap convention and
     * dispatches to the PinMap path.
     *
     * @deprecated Prefer `Compute(mesh, PinMap)`. This overload will be
     * removed in version 3.0.
     */
    [[deprecated("Use Compute(mesh, PinMap); will be removed in 3.0")]] static void Compute(
        typename Mesh::Pointer& mesh, std::size_t pin0Idx, std::size_t pin1Idx)
    {
        ComputeImpl(mesh, detail::lscm::AutoPlacePair<T, Mesh>(mesh, pin0Idx, pin1Idx));
    }

private:
    /**
     * @brief Copy edge angles from the original mesh to a level mesh
     *
     * At the finest hierarchy level (k=0), the level mesh has the same
     * face/edge structure as the original mesh. If ABF was run beforehand,
     * we must use the ABF-optimized angles rather than recomputing from
     * geometry. Coarser levels always use geometry angles.
     */
    static void CopyAnglesFromOriginal(const typename Mesh::Pointer& original,
                                       const typename HalfEdgeMesh<T>::Pointer& levelMesh)
    {
        for (const auto& f : levelMesh->faces()) {
            auto origFace = original->face(f->idx);
            auto le = f->head;
            auto oe = origFace->head;
            for (int j = 0; j < 3; ++j) {
                le->alpha = oe->alpha;
                le = le->next;
                oe = oe->next;
            }
        }
    }

    /**
     * @brief Core hierarchical LSCM solve given a resolved PinMap
     *
     * Builds the mesh hierarchy with each pinned vertex flagged as
     * non-collapsible, solves LSCM at the coarsest level, then prolongates and
     * refines at each finer level. Pin UVs come from the PinMap verbatim;
     * non-pin vertex UVs are written by the solve.
     */
    static void ComputeImpl(typename Mesh::Pointer& mesh, const PinMap& pins,
                            std::size_t levelRatio = 10, std::size_t minCoarseVerts = 100)
    {
        // Extract just the indices for the hierarchy's non-collapsible set.
        std::vector<std::size_t> pinIndices;
        pinIndices.reserve(pins.size());
        for (const auto& [vIdx, uv] : pins) {
            pinIndices.push_back(vIdx);
        }

        // Build mesh hierarchy
        auto [levels, collapsesByLevel] =
            detail::hlscm::BuildHierarchy<T>(mesh, pinIndices, levelRatio, minCoarseVerts);

        if (levels.size() <= 1) {
            // Mesh too small for hierarchy — single-level LSCM solve.
            // Delegate to AngleBasedLSCM with the same pins.
            AngleBasedLSCM<T, MeshType, Solver>::Compute(mesh, pins);
            return;
        }

        // UV vectors are sized to the original (finest-level) vertex count
        // so they can be indexed by `original vertex idx` at every level.
        const auto origVertCount = mesh->num_vertices();

        // Solve coarsest level (last in the array)
        auto coarsestIdx = levels.size() - 1;
        auto coarseMesh = detail::hlscm::BuildLevelMesh<T>(levels[coarsestIdx]);
        ComputeMeshAngles(coarseMesh);
        auto uvs = detail::hlscm::SolveLSCMLevel<T, Solver>(coarseMesh, levels[coarsestIdx], pins,
                                                            origVertCount, nullptr);

        // Prolongate and refine at each finer level
        for (std::size_t k = coarsestIdx; k-- > 0;) {
            // Prolongate UVs from level k+1 to level k
            uvs = detail::hlscm::ProlongateUVs<T>(std::move(uvs), collapsesByLevel[k]);

            // Build level mesh
            auto levelMesh = detail::hlscm::BuildLevelMesh<T>(levels[k]);

            if (k == 0) {
                // Finest level: use original mesh angles (may be ABF-optimized)
                CopyAnglesFromOriginal(mesh, levelMesh);
            } else {
                // Coarser levels: compute angles from 3D geometry
                ComputeMeshAngles(levelMesh);
            }

            // Solve with initial guess
            uvs = detail::hlscm::SolveLSCMLevel<T, Solver>(levelMesh, levels[k], pins,
                                                           origVertCount, &uvs);
        }

        // Transfer final UVs back to input mesh.
        // At the finest level every vertex has a UV; the unwrap is safe.
        for (const auto& v : mesh->vertices()) {
            const auto& uv = *uvs[v->idx];
            v->pos[0] = uv[0];
            v->pos[1] = uv[1];
            v->pos[2] = T(0);
        }
    }

    /** Optional explicit pin set configured via `set_pins()`. */
    std::optional<PinMap> pins_;
    /** Deprecated: legacy two-pin index pair set via `setPinnedVertices`. */
    std::optional<std::pair<std::size_t, std::size_t>> legacy_pin_indices_;
    /** Ratio of vertices between consecutive hierarchy levels */
    std::size_t level_ratio_{10};
    /** Minimum vertex count for the coarsest hierarchy level */
    std::size_t min_coarse_vertices_{100};
};

}  // namespace OpenABF


// #include "OpenABF/ChartPacking.hpp"
/*
OpenABF
https://gitlab.com/educelab/OpenABF

Copyright 2025 EduceLab

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

   http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
*/


#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace OpenABF
{

namespace detail
{
/**
 * @brief Rotate a chart within its UV plane so its axis-aligned bounding box
 * has minimum area, with the larger extent vertical
 *
 * The minimum-area enclosing rectangle of a planar point set always has one
 * edge collinear with an edge of the set's convex hull, so it suffices to test
 * the orientation induced by each hull edge. The chart is then stood on its
 * long axis (larger extent vertical) so it aligns with PackCharts's
 * tallest-first shelf strategy. Vertex positions are rotated in place about the
 * origin; only the first two components are touched. Rotation preserves
 * topology and vertex identity, so any back-maps remain valid.
 *
 * @tparam MeshType A HalfEdgeMesh specialization
 */
template <typename MeshType>
void MinimizeChartBoundingBox(const typename MeshType::Pointer& chart)
{
    using T = typename MeshType::type;
    using Point = std::array<T, 2>;

    // Gather the 2D point set.
    std::vector<Point> pts;
    pts.reserve(chart->num_vertices());
    for (const auto& v : chart->vertices()) {
        pts.push_back({v->pos[0], v->pos[1]});
    }

    // Convex hull via Andrew's monotone chain. Fewer than three unique points
    // means a point or a segment, for which no rotation reduces the area.
    std::sort(pts.begin(), pts.end());
    pts.erase(std::unique(pts.begin(), pts.end()), pts.end());
    const std::size_t m = pts.size();
    if (m < 3) {
        return;
    }
    auto crossZ = [](const Point& o, const Point& a, const Point& b) -> T {
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
    };
    std::vector<Point> hull(2 * m);
    std::size_t k = 0;
    for (std::size_t i = 0; i < m; ++i) {
        while (k >= 2 and crossZ(hull[k - 2], hull[k - 1], pts[i]) <= T(0)) {
            --k;
        }
        hull[k++] = pts[i];
    }
    for (std::size_t i = m - 1, t = k + 1; i > 0; --i) {
        while (k >= t and crossZ(hull[k - 2], hull[k - 1], pts[i - 1]) <= T(0)) {
            --k;
        }
        hull[k++] = pts[i - 1];
    }
    hull.resize(k - 1);  // drop the duplicated start point
    const std::size_t h = hull.size();
    if (h < 3) {
        return;
    }

    // Bounding-box dimensions {width, height} of the hull after rotating every
    // point by R(-theta), where (c, s) = (cos theta, sin theta).
    auto boxFor = [&](T c, T s) -> Point {
        auto mnX = std::numeric_limits<T>::max();
        auto mnY = std::numeric_limits<T>::max();
        auto mxX = std::numeric_limits<T>::lowest();
        auto mxY = std::numeric_limits<T>::lowest();
        for (const auto& p : hull) {
            const auto rx = c * p[0] + s * p[1];
            const auto ry = -s * p[0] + c * p[1];
            mnX = std::min(mnX, rx);
            mnY = std::min(mnY, ry);
            mxX = std::max(mxX, rx);
            mxY = std::max(mxY, ry);
        }
        return {mxX - mnX, mxY - mnY};
    };

    // Seed with the current (unrotated) box so we only rotate on a strict
    // area improvement.
    auto bestCos = T(1);
    auto bestSin = T(0);
    auto bestBox = boxFor(T(1), T(0));
    auto bestArea = bestBox[0] * bestBox[1];
    for (std::size_t i = 0; i < h; ++i) {
        const auto& p0 = hull[i];
        const auto& p1 = hull[(i + 1) % h];
        const auto ex = p1[0] - p0[0];
        const auto ey = p1[1] - p0[1];
        const auto len = std::sqrt(ex * ex + ey * ey);
        if (len <= T(0)) {
            continue;
        }
        // Align this hull edge with the x-axis (theta = atan2(ey, ex)).
        const auto c = ex / len;
        const auto s = ey / len;
        const auto box = boxFor(c, s);
        const auto area = box[0] * box[1];
        if (area < bestArea) {
            bestArea = area;
            bestCos = c;
            bestSin = s;
            bestBox = box;
        }
    }

    // Stand the chart on its long axis: the packer sorts tallest-first and
    // fills horizontal shelves, so the larger extent should be vertical. If the
    // min-area box is wider than tall, compose an extra 90-degree rotation
    // (R90 * R(-theta), where R90 maps (x, y) -> (-y, x)).
    if (bestBox[0] > bestBox[1]) {
        const auto c = bestCos;
        const auto s = bestSin;
        bestCos = s;
        bestSin = -c;
    }

    // Apply the chosen rotation to every vertex in place (skip the identity).
    if (bestCos != T(1) or bestSin != T(0)) {
        for (const auto& v : chart->vertices()) {
            const auto x = v->pos[0];
            const auto y = v->pos[1];
            v->pos[0] = bestCos * x + bestSin * y;
            v->pos[1] = -bestSin * x + bestCos * y;
        }
    }
}
}  // namespace detail

/**
 * @brief Options controlling PackCharts behavior
 *
 * @tparam T Floating-point scalar type
 */
template <typename T>
struct PackOptions {
    /**
     * @brief Rotate each chart in-plane to minimize its bounding-box area
     *
     * When `true` (default), each chart is rotated within its UV plane before
     * layout so its axis-aligned bounding box has minimum area, then stood on
     * its long axis (larger extent vertical) to match the tallest-first shelf
     * strategy. Shelf packing works on axis-aligned boxes, so tightening and
     * consistently orienting each box lets charts nest more densely. The
     * rotation is applied in place and preserves topology and vertex identity,
     * so any back-maps a caller holds remain valid.
     */
    bool minimize_bounding_box{true};

    /**
     * @brief Fit the packed atlas into the unit square `[0,1]^2`
     *
     * When `false` (default), charts keep their absolute (physical) scale and
     * are only translated. When `true`, a single global uniform scale is
     * applied after layout so the whole atlas fits in `[0,1]^2`. A single
     * global factor preserves relative chart sizes and cross-chart texel
     * density; only the absolute units change.
     */
    bool normalize{false};

    /**
     * @brief Optional target shelf width
     *
     * By default, each chart goes on the current shelf or a new one, whichever
     * gives the padded atlas a smaller longest side. Ties favor the smaller
     * area, then the current shelf.
     *
     * When set, a chart wraps only if its right edge (before the trailing
     * gutter) would exceed this width on a nonempty shelf. A wider chart
     * starts its own shelf. The supplied width must be positive.
     */
    std::optional<T> target_width{};

    /**
     * @brief Gutter added around every chart, in chart/absolute units
     *
     * Applied on all four sides of each chart, including against the atlas
     * boundary, so perimeter charts are inset from the returned extent by
     * `padding` as well -- not merely separated from their neighbors.
     * Defaults to `0` (charts laid out flush). `padding` is in absolute chart
     * units and is applied before any `normalize` scaling. Must be
     * non-negative.
     */
    T padding{T(0)};
};

/**
 * @brief The bounding box of the packed atlas
 *
 * `min`/`max` use the same vector type as the input meshes' vertex positions;
 * only the first two (`u`, `v`) components are meaningful.
 *
 * @tparam VecType The vertex position vector type of the packed meshes
 */
template <typename VecType>
struct PackResult {
    /** @brief Lower corner of the packed atlas */
    VecType min;
    /** @brief Upper corner of the packed atlas */
    VecType max;
};

/**
 * @brief Pack a set of parameterized charts into a shared coordinate frame
 *
 * Lays out a list of already-parameterized charts (2D meshes whose vertex
 * `pos` holds `{u, v, ...}`) into a single shared frame using shelf packing,
 * so that no two charts' bounding boxes overlap. Operates purely on geometry:
 * each chart's vertex positions are rotated (when `minimize_bounding_box` is
 * set), translated, and (when `normalize` is set) uniformly scaled **in
 * place**. Topology, vertex indices, and face indices are untouched, so any
 * `ExtractedComponent` back-maps a caller holds remain valid after packing.
 *
 * @par Scaling
 * By default charts keep their absolute scale and are only translated; the
 * returned extent is meaningful in physical units. With `opts.normalize`, one
 * global uniform scale maps the packed atlas into `[0,1]^2`.
 *
 * @par Building a per-wedge UV map
 * This function does not own a UV-map type. To build a per-corner ("wedge")
 * UV map from the packed charts, key each wedge by **vertex identity**, not by
 * corner position: a face's corner order is not stable (the half-edge mesh may
 * reverse a mis-wound face at insertion time, and that permutation is not
 * recorded). Given an `ExtractedComponent` `ec` for a chart, the robust key is:
 * @code
 * for (const auto& face : chart->faces()) {
 *     for (const auto& edge : *face) {            // walk the face's corners
 *         auto origFace = ec.face_map[face->idx];
 *         auto origVert = ec.vertex_map[edge->vertex->idx];
 *         auto uv       = edge->vertex->pos;       // packed UV
 *         // wedge (origFace, origVert) -> uv
 *     }
 * }
 * @endcode
 *
 * @par Complexity
 * `O(n log n)` in the number of charts `n` (dominated by the height sort) plus
 * `O(V)` in the total vertex count `V` (two passes: one to measure bounding
 * boxes, one to apply the transform). With `minimize_bounding_box`, each chart
 * additionally costs an `O(v log v)` convex hull over its `v` vertices plus an
 * `O(h^2)` orientation search, which measures the hull's `h` points once per
 * hull edge. Memory overhead is `O(n)`.
 *
 * @tparam MeshType A HalfEdgeMesh specialization
 * @param charts Charts to pack; each chart's vertex positions are modified
 * @param opts Packing options
 * @return The bounding box of the packed atlas
 *
 * @throws std::invalid_argument If a chart pointer is null, a chart has no
 *         vertices, `opts.padding` is negative, or `opts.target_width` is set
 *         to a non-positive value. All inputs are validated before any chart is
 *         modified, so a throw leaves every chart untouched.
 */
template <typename MeshType>
auto PackCharts(
    std::vector<std::shared_ptr<MeshType>>& charts,
    const PackOptions<typename MeshType::type>& opts = PackOptions<typename MeshType::type>{})
    -> PackResult<typename MeshType::PositionType>
{
    using T = typename MeshType::type;
    using VecType = typename MeshType::PositionType;
    static_assert(VecType::Dimensions >= 2,
                  "PackCharts requires mesh vertices with at least 2 position dimensions");

    PackResult<VecType> result{};
    if (charts.empty()) {
        return result;
    }
    const std::size_t n = charts.size();

    // Validate everything up front. This function mutates caller-owned meshes in
    // place, so throwing partway through would leave some charts rotated and
    // others not, with no way for the caller to tell which.
    if (opts.padding < T(0)) {
        throw std::invalid_argument("PackCharts: padding must be non-negative");
    }
    if (opts.target_width and *opts.target_width <= T(0)) {
        throw std::invalid_argument("PackCharts: target_width must be positive");
    }
    for (const auto& chart : charts) {
        if (not chart or chart->num_vertices() == 0) {
            throw std::invalid_argument("PackCharts: chart is null or has no vertices");
        }
    }

    // Compute each chart's 2D bounding box (origin + size).
    std::vector<T> minX(n);
    std::vector<T> minY(n);
    std::vector<T> width(n);
    std::vector<T> height(n);
    for (std::size_t i = 0; i < n; ++i) {
        const auto& chart = charts[i];
        // Tighten the chart's bounding box by rotating it in-plane first.
        if (opts.minimize_bounding_box) {
            detail::MinimizeChartBoundingBox<MeshType>(chart);
        }
        const auto& verts = chart->vertices();
        const auto cmpX = [](const auto& a, const auto& b) { return a->pos[0] < b->pos[0]; };
        const auto cmpY = [](const auto& a, const auto& b) { return a->pos[1] < b->pos[1]; };
        const auto [xlo, xhi] = std::minmax_element(verts.begin(), verts.end(), cmpX);
        const auto [ylo, yhi] = std::minmax_element(verts.begin(), verts.end(), cmpY);
        minX[i] = (*xlo)->pos[0];
        minY[i] = (*ylo)->pos[1];
        width[i] = (*xhi)->pos[0] - (*xlo)->pos[0];
        height[i] = (*yhi)->pos[1] - (*ylo)->pos[1];
    }

    // Place taller charts first so shelves pack tightly.
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::sort(order.begin(), order.end(),
              [&](std::size_t a, std::size_t b) { return height[a] > height[b]; });

    // Shelves start at the perimeter inset. Compare the two possible placements
    // in constant time per chart, including the far gutters in both extents.
    const T pad = opts.padding;
    std::vector<T> offsetX(n);
    std::vector<T> offsetY(n);
    auto cursorX = pad;
    auto cursorY = pad;
    auto shelfHeight = T(0);
    auto placedMinX = std::numeric_limits<T>::max();
    auto placedMinY = std::numeric_limits<T>::max();
    auto placedMaxX = std::numeric_limits<T>::lowest();
    auto placedMaxY = std::numeric_limits<T>::lowest();
    const auto shouldWrap = [&](std::size_t i) {
        if (opts.target_width) {
            return cursorX + width[i] > *opts.target_width;
        }
        const auto cost = [&](T x, T y) {
            const auto w = std::max(placedMaxX, x + width[i]) + pad;
            const auto h = std::max(placedMaxY, y + height[i]) + pad;
            // For equal longest sides, comparing the shorter sides orders
            // the areas without risking overflow in a product.
            return std::pair{std::max(w, h), std::min(w, h)};
        };
        return cost(pad, cursorY + (shelfHeight + pad)) < cost(cursorX, cursorY);
    };
    for (const auto i : order) {
        if (cursorX > pad and shouldWrap(i)) {
            cursorX = pad;
            cursorY += shelfHeight + pad;
            shelfHeight = T(0);
        }
        offsetX[i] = cursorX - minX[i];
        offsetY[i] = cursorY - minY[i];
        placedMinX = std::min(placedMinX, cursorX);
        placedMinY = std::min(placedMinY, cursorY);
        placedMaxX = std::max(placedMaxX, cursorX + width[i]);
        placedMaxY = std::max(placedMaxY, cursorY + height[i]);
        cursorX += width[i] + pad;
        shelfHeight = std::max(shelfHeight, height[i]);
    }

    // The atlas extent is measured from where the charts actually landed, then
    // grown by the perimeter gutter, so every chart has >= `pad` of empty space
    // on all four sides including against the atlas boundary. Measuring rather
    // than assuming the lower corner keeps the returned extent honest if the
    // layout strategy above ever changes.
    const T atlasMinX = placedMinX - pad;
    const T atlasMinY = placedMinY - pad;
    const T atlasW = (placedMaxX + pad) - atlasMinX;
    const T atlasH = (placedMaxY + pad) - atlasMinY;

    // Optional normalization: a single global uniform scale that fits the
    // padded atlas into [0,1]^2, preserving relative chart sizes.
    auto scale = T(1);
    if (opts.normalize) {
        const auto extentMax = std::max(atlasW, atlasH);
        if (extentMax > T(0)) {
            scale = T(1) / extentMax;
        }
    }

    // Apply translation (+ optional scale about the origin) in place. Shifting
    // by the measured atlas corner puts that corner on the origin by
    // construction rather than by assumption; with the shelf layout above the
    // shift is already zero.
    for (std::size_t i = 0; i < n; ++i) {
        for (const auto& v : charts[i]->vertices()) {
            v->pos[0] = (v->pos[0] + offsetX[i] - atlasMinX) * scale;
            v->pos[1] = (v->pos[1] + offsetY[i] - atlasMinY) * scale;
        }
    }

    // The atlas lower corner now sits on the origin, so result.min keeps its
    // value-initialized zero; only u/v of max are set.
    result.max[0] = atlasW * scale;
    result.max[1] = atlasH * scale;
    return result;
}

}  // namespace OpenABF

// #include "OpenABF/MeshMerge.hpp"
/*
OpenABF
https://gitlab.com/educelab/OpenABF

Copyright 2025 EduceLab

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

   http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
*/


#include <cstddef>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

namespace OpenABF
{

/**
 * @brief Result of merging several meshes into one
 *
 * The inverse bookkeeping of `HalfEdgeMesh::extract_connected_components`:
 * where extract splits one mesh into N with maps back to the source, merge
 * combines N meshes into one with maps back to each source mesh. Compose
 * `face_source`/`vertex_source` with the `face_map`/`vertex_map` of the
 * components you merged to trace a merged element all the way back to the
 * pre-extraction mesh.
 *
 * @tparam MeshType A HalfEdgeMesh specialization
 */
template <typename MeshType>
struct MergedMesh {
    /** @brief The combined mesh */
    typename MeshType::Pointer mesh;
    /** @brief `vertex_source[merged_idx] = {input mesh index, source vertex index}` */
    std::vector<std::pair<std::size_t, std::size_t>> vertex_source;
    /** @brief `face_source[merged_idx] = {input mesh index, source face index}` */
    std::vector<std::pair<std::size_t, std::size_t>> face_source;
};

/**
 * @brief Merge several meshes into a single mesh
 *
 * Concatenates the vertices and faces of each input mesh into one new mesh,
 * offsetting face vertex indices per input so the inputs remain disjoint
 * components. Returns the combined mesh alongside `vertex_source`/`face_source`
 * maps that record, for every merged vertex and face, which input mesh and
 * which source index it came from — the inverse of
 * `extract_connected_components`, so the back-map chain survives the merge.
 *
 * Vertex positions and vertex traits are preserved (via the vertex copy
 * constructor). Edge and face traits are default-constructed: merge rebuilds
 * connectivity, so per-edge/per-face solver state is not carried over.
 *
 * @tparam MeshType A HalfEdgeMesh specialization
 * @param meshes Meshes to merge
 * @return The combined mesh and its provenance maps
 *
 * @throws std::invalid_argument If an input pointer is null or has no vertices.
 */
template <typename MeshType>
auto MergeMeshes(const std::vector<std::shared_ptr<MeshType>>& meshes) -> MergedMesh<MeshType>
{
    MergedMesh<MeshType> result{MeshType::New(), {}, {}};
    auto& out = result.mesh;

    // Validate and size up the inputs before building anything.
    std::size_t totalVerts{0};
    std::size_t totalFaces{0};
    for (const auto& src : meshes) {
        if (not src or src->num_vertices() == 0) {
            throw std::invalid_argument("MergeMeshes: input mesh is null or has no vertices");
        }
        totalVerts += src->num_vertices();
        totalFaces += src->num_faces();
    }
    result.vertex_source.reserve(totalVerts);
    result.face_source.reserve(totalFaces);

    // Gather every face's (offset) vertex indices so they can be inserted in a
    // single insert_faces() call, which rebuilds the mesh boundary once at the
    // end via update_boundary(). Inserting faces one at a time with
    // insert_face() would leave the boundary stale.
    std::vector<std::vector<std::size_t>> faces;
    faces.reserve(totalFaces);
    for (std::size_t ci = 0; ci < meshes.size(); ++ci) {
        const auto& src = meshes[ci];
        // Vertices keep their relative order, so merged index == offset + sub
        // index; record provenance alongside each insertion.
        const auto offset = out->num_vertices();
        for (const auto& v : src->vertices()) {
            const auto newIdx = out->insert_vertex(*v);
            // Vertex's copy constructor copies only traits and position, but
            // null `edge` explicitly -- as clone() and
            // extract_connected_components() do -- so a merged vertex can never
            // reference a half-edge belonging to one of the source meshes.
            out->vertex(newIdx)->edge = nullptr;
            result.vertex_source.emplace_back(ci, v->idx);
        }
        // Re-emit each face against the offset vertex indices, preserving the
        // source face's corner order.
        for (const auto& face : src->faces()) {
            std::vector<std::size_t> idxs;
            for (const auto& edge : *face) {
                idxs.push_back(edge->vertex->idx + offset);
            }
            faces.push_back(std::move(idxs));
            result.face_source.emplace_back(ci, face->idx);
        }
    }
    out->insert_faces(faces);
    return result;
}

}  // namespace OpenABF


// #include "OpenABF/Injectivity.hpp"


/** @file */

#include <array>
#include <cmath>
#include <cstddef>
#include <type_traits>
#include <vector>

// #include "OpenABF/detail/LayoutBoundary.hpp"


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

// #include "OpenABF/Exceptions.hpp"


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
    for (std::size_t f = 0; f < layout.faces.size(); ++f) {
        const auto& t = layout.faces[f];
        const auto area = layout.sign(f) * dl::Orient(uv[t[0]], uv[t[1]], uv[t[2]]);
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
        area *= -layout.chart_sign[chart];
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

// #include "OpenABF/BarrierRelaxation.hpp"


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

// #include "OpenABF/Exceptions.hpp"

// #include "OpenABF/HalfEdgeMesh.hpp"

// #include "OpenABF/detail/LayoutBoundary.hpp"

// #include "OpenABF/detail/SymmetricDirichlet.hpp"


/** @file */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <type_traits>
#include <vector>

// #include "OpenABF/Math.hpp"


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
 * @brief Shape of a triangle from its two edges out of vertex 0
 *
 * @param l1sq Squared length of the edge to vertex 1
 * @param d12 Dot product of the two edges
 * @param l2sq Squared length of the edge to vertex 2
 */
template <typename T>
auto ShapeFromEdges(T l1sq, T d12, T l2sq) -> FaceShape<T>
{
    FaceShape<T> s;
    s.x1 = std::sqrt(l1sq);
    if (s.x1 > T(0)) {
        s.x2[0] = d12 / s.x1;
        s.x2[1] = std::sqrt(std::max(T(0), l2sq - s.x2[0] * s.x2[0]));
    }
    s.area = s.x1 * s.x2[1] / T(2);
    const auto tol = T(64) * std::numeric_limits<T>::epsilon() * (l1sq + l2sq);
    s.valid = s.x1 * s.x2[1] > tol;
    if (s.valid) {
        s.inv = {T(1) / s.x1, -s.x2[0] / (s.x1 * s.x2[1]), T(0), T(1) / s.x2[1]};
    }
    return s;
}

/** Shape of every face, with edges measured by the given inner product */
template <class MeshPtr, class Inner>
auto CaptureShapes(const MeshPtr& mesh, Inner&& inner)
{
    using T = typename std::remove_reference_t<decltype(*mesh)>::type;
    ReferenceShapes<T> out;
    out.faces.reserve(mesh->num_faces());
    for (const auto& f : mesh->faces()) {
        const auto& e0 = f->head;
        const auto& p0 = e0->vertex->pos;
        const auto e1 = e0->next->vertex->pos - p0;
        const auto e2 = e0->next->next->vertex->pos - p0;
        out.faces.push_back(ShapeFromEdges<T>(inner(e1, e1), inner(e1, e2), inner(e2, e2)));
    }
    return out;
}

/**
 * @brief Record the shape of every face from the mesh's current positions
 *
 * Uses all position components, so it captures a flat layout and a 3D surface
 * equally. Only edge lengths and angles are kept.
 */
template <class MeshPtr>
auto CaptureReferenceShapes(const MeshPtr& mesh)
{
    return CaptureShapes(mesh, [](const auto& a, const auto& b) { return dot(a, b); });
}

/**
 * @brief Record the shape of every face of the layout in `pos[0]`, `pos[1]`,
 * whatever the remaining components hold
 */
template <class MeshPtr>
auto CaptureLayoutShapes(const MeshPtr& mesh)
{
    return CaptureShapes(mesh,
                         [](const auto& a, const auto& b) { return a[0] * b[0] + a[1] * b[1]; });
}

/**
 * @brief Cotangent of each corner of a reference shape
 *
 * Clamped so thin or obtuse triangles can't make a Laplacian built from them
 * indefinite. All ones for an invalid shape.
 */
template <typename T>
auto CotangentWeights(const FaceShape<T>& shape) -> std::array<T, 3>
{
    const std::array<std::array<T, 2>, 3> x{{{T(0), T(0)}, {shape.x1, T(0)}, shape.x2}};
    std::array<T, 3> cot{T(1), T(1), T(1)};
    for (std::size_t k = 0; shape.valid and k < 3; ++k) {
        const std::array<T, 2> a{x[(k + 1) % 3][0] - x[k][0], x[(k + 1) % 3][1] - x[k][1]};
        const std::array<T, 2> b{x[(k + 2) % 3][0] - x[k][0], x[(k + 2) % 3][1] - x[k][1]};
        const auto cross = std::abs(a[0] * b[1] - a[1] * b[0]);
        const auto dot = a[0] * b[0] + a[1] * b[1];
        cot[k] = std::clamp(dot / std::max(cross, std::numeric_limits<T>::min()), T(1e-3), T(1e2));
    }
    return cot;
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
     * @param width Barrier width, as a multiple of each chart's scale
     * @param kappa Barrier stiffness
     * @param stiffness Optional extra distortion weight per face
     */
    Problem(const layout::Layout<T>& layout, const ReferenceShapes<T>& reference,
            const std::vector<char>& isFree, T width, T kappa, std::vector<T> stiffness = {})
        : layout_{layout}
        , reference_{reference}
        , width_{width}
        , kappa_{kappa}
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
        outer_grid_ = layout::ChartGrids<T>(layout, layout.uv, outer, T(2) * width_);
        for (std::size_t v = 0; v < onPatch.size(); ++v) {
            if (onPatch[v]) {
                boundary_vertices_.push_back(v);
            }
        }
    }

    /** @brief Indices of the vertices that may move */
    [[nodiscard]] auto free_vertices() const -> const std::vector<std::size_t>& { return free_; }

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
        layout::ChartGrids<T> grid(layout_, uv, segments_, T(2) * width_);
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
                if (layout_.near_along_loop(own, si)) {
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
            const auto e = distortion::SymmetricDirichlet(shape, Tri{uv[t[0]], uv[t[1]], uv[t[2]]},
                                                          layout_.sign(f), grad ? &g : nullptr);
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
            const auto e = Barrier(uv[pr.p], uv[s.a], uv[s.b], eps(s.a), grad ? &g : nullptr);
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
        auto step = std::numeric_limits<T>::infinity();
        for (Eigen::Index i = 0; i < dir.rows(); ++i) {
            const auto len = std::hypot(dir(i, 0), dir(i, 1));
            if (len > T(0)) {
                step = std::min(step, T(0.5) * eps(free_[static_cast<std::size_t>(i)]) / len);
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
        if (layout::HasCrossing(layout_, uv, segments_, T(4) * width_)) {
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
            const auto cot = distortion::CotangentWeights(shape);
            for (std::size_t k = 0; k < 3; ++k) {
                // Matches the energy's weighting, so charts of different size
                // are each preconditioned at their own scale
                const auto w = stiffness(f) * cot[k] / mean_area_[layout_.face_chart(f)];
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
    /** A triangle's corner positions */
    using Tri = std::array<layout::Point<T>, 3>;

    /** Barrier width of a vertex's chart */
    [[nodiscard]] auto eps(std::size_t v) const -> T { return width_ * layout_.scale(v); }

    /** Extra distortion weight of a face */
    [[nodiscard]] auto stiffness(std::size_t f) const -> T
    {
        return stiffness_.empty() ? T(1) : stiffness_[f];
    }

    /** The layout's topology and boundary */
    const layout::Layout<T>& layout_;
    /** Target shape per face */
    const ReferenceShapes<T>& reference_;
    /** Barrier width, as a multiple of each chart's scale */
    T width_;
    /** Barrier stiffness */
    T kappa_;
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
    /** End vertices of the segments touching the patch */
    std::vector<std::size_t> boundary_vertices_;
    /** The boundary segments away from the patch, which never move */
    layout::ChartGrids<T> outer_grid_;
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
                    const auto& tri = layout.faces[f];
                    if (not(isFree[tri[0]] or isFree[tri[1]] or isFree[tri[2]])) {
                        continue;
                    }
                    std::size_t far{0};
                    for (auto v : tri) {
                        far = std::max(far, std::min(dist[v], rings_));
                    }
                    const auto t = std::min(T(far) / T(rings_), T(1) - T(0.5) / T(rings_));
                    stiffness[f] = std::pow(T(1) - t, -edge_fade_);
                }
            }
        }
        // A chart with no length to its boundary has no scale to work in
        for (std::size_t v = 0; v < isFree.size(); ++v) {
            isFree[v] = isFree[v] and layout.scale(v) > T(0) ? 1 : 0;
        }
        const Problem problem(layout, reference, isFree, barrier_width_, barrier_stiffness_,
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

// #include "OpenABF/OverlapRepair.hpp"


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

// #include "OpenABF/BarrierRelaxation.hpp"

// #include "OpenABF/Exceptions.hpp"

// #include "OpenABF/HalfEdgeMesh.hpp"

// #include "OpenABF/detail/LayoutBoundary.hpp"

// #include "OpenABF/detail/SymmetricDirichlet.hpp"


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
        return run(mesh, detail::distortion::CaptureLayoutShapes(mesh));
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
        auto hits = dl::FindCrossings(layout);
        bool degenerate{false};
        for (const auto& hit : hits) {
            degenerate = degenerate or not(layout.scale(layout.segments[hit.first].a) > T(0));
        }
        if (hits.empty() or degenerate) {
            result.success = hits.empty();
            result.crossings = hits.size();
            return result;
        }

        const auto orig = uv;
        const auto adj = dl::BuildAdjacency(layout);

        // Lengths are in units of each chart's own scale
        auto planes = find_planes(layout, adj, hits);
        auto slack = [&](std::size_t v, const Plane& pl) {
            return dot(sub(uv[v], pl.origin), pl.normal) - T(0.5) * margin_ * layout.scale(v);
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
                const auto push = std::max(T(0), T(0.25) * margin_ * layout.scale(v) - s);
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
                if (targets.empty() and not hits.empty() and active == 0 and not retried) {
                    retried = true;
                    continue;
                }
                ++result.iterations;
                break;
            }
            solve(layout, reference, patch, targets);
        }

        hits = dl::FindCrossings(layout);
        result.crossings = hits.size();
        for (auto f : patch.faces) {
            const auto& t = layout.faces[f];
            if (layout.sign(f) * dl::Orient(uv[t[0]], uv[t[1]], uv[t[2]]) < T(0)) {
                ++result.flipped_faces;
            }
        }
        result.success = result.crossings == 0 and result.flipped_faces == 0;
        if (not result.success) {
            return result;
        }

        const auto tol = std::max(T(1e-6), T(100) * std::numeric_limits<T>::epsilon());
        for (auto v : patch.free) {
            if (std::hypot(uv[v][0] - orig[v][0], uv[v][1] - orig[v][1]) > tol * layout.scale(v)) {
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
                     const std::vector<std::pair<std::size_t, std::size_t>>& hits) const
        -> std::map<std::size_t, Plane>
    {
        namespace dl = detail::layout;
        const auto& uv = layout.uv;
        const auto& segs = layout.segments;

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
        const dl::ChartGrids<T> grid(layout, uv, search_radius_);
        for (std::size_t own = 0; own < segs.size(); ++own) {
            const auto v = segs[own].a;
            const auto n = vertex_normal(own);
            auto best = search_radius_ * layout.scale(v);
            Point bestPoint{};
            bool found{false};
            grid.for_each_near(segs[own].chart, uv[v], [&](std::size_t si) {
                if (layout.near_along_loop(own, si) or dot(n, segment_normal(si)) > kFacing) {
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
            const auto cell = T(2) * layout.chart_scale[chart];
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
                if (t[0] == v or t[1] == v or t[2] == v or layout.face_chart(f) != chart) {
                    continue;
                }
                const auto sign = layout.sign(f);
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
                patch.cot.push_back(detail::distortion::CotangentWeights(reference.faces[f]));
            }
        }
        return patch;
    }

    /**
     * Move the patch by ARAP local/global iterations, with a soft pull of
     * each constrained vertex toward its target. Updates layout.uv.
     */
    void solve(detail::layout::Layout<T>& layout, const Reference& reference, const Patch& patch,
               const std::vector<std::pair<std::size_t, Point>>& targets) const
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
                const auto x = reference_corners(reference.faces[f], layout.sign(f));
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
    const auto reference = detail::distortion::CaptureLayoutShapes(mesh);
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


// #include "OpenABF/MeshIO.hpp"


#include <filesystem>
#include <fstream>

// #include "OpenABF/MeshIOFormats.hpp"


#include <charconv>
#include <filesystem>
#include <iostream>
#include <string_view>
#include <vector>

// #include "OpenABF/MeshIOUtils.hpp"


#include <algorithm>
#include <cctype>
#include <charconv>
#include <locale>
#include <string_view>
#include <vector>

namespace OpenABF::io_utils
{

/** @brief Compare two string_views, ignoring case */
static auto icase_compare(const std::string_view a, const std::string_view b) -> bool
{
    // not the same length
    if (a.length() != b.length()) {
        return false;
    }

    // iterate over the characters
    for (std::size_t i = 0; i < a.length(); ++i) {
        if (std::tolower(a[i]) != std::tolower(b[i])) {
            return false;
        }
    }

    // success
    return true;
}

/** @brief Left trim */
static auto trim_left(std::string_view s) -> std::string_view
{
    const auto& loc = std::locale();
    const auto start = std::find_if_not(std::begin(s), std::end(s),
                                        [&loc](auto ch) -> bool { return std::isspace(ch, loc); });
    s.remove_prefix(std::distance(std::begin(s), start));
    return s;
}

/** @brief Right trim */
static auto trim_right(std::string_view s) -> std::string_view
{
    const auto& loc = std::locale();
    const auto start = std::find_if_not(s.rbegin(), s.rend(), [&loc](auto ch) -> bool {
                           return std::isspace(ch, loc);
                       }).base();
    s.remove_suffix(std::distance(start, std::end(s)));
    return s;
}

/** @brief Trim from both ends */
static auto trim(std::string_view s) -> std::string_view
{
    s = trim_left(s);
    s = trim_right(s);
    return s;
}

/**
 * @brief Split a string by a delimiter
 *
 * When provided conflicting delimiters, the largest delimiter will take
 * precedence:
 *
 * ```{.cpp}
 * split("a->b->c", "-", "->");  // returns {"a", "b", "c"}
 * ```
 */
template <typename... Ds>
static auto split(std::string_view s, const Ds&... ds) -> std::vector<std::string_view>
{
    constexpr std::string_view DEFAULT_DELIM{" "};

    // Build delimiters list
    std::vector<std::string_view> delimiters;
    if (sizeof...(ds) > 0) {
        delimiters = {ds...};
    } else {
        delimiters.emplace_back(DEFAULT_DELIM);
    }

    // Get a list of all delimiter start pos and sizes
    std::vector<std::pair<std::string_view::size_type, std::string_view::size_type>> delimPos;
    for (const auto& delim : delimiters) {
        auto b = s.find(delim, 0);
        while (b != std::string_view::npos) {
            delimPos.emplace_back(b, delim.size());
            b = s.find(delim, b + delim.size());
        }
    }

    // Sort the delimiter start positions by first and largest
    std::sort(delimPos.begin(), delimPos.end(),
              [](const auto& l, const auto& r) { return l.second > r.second; });
    std::sort(delimPos.begin(), delimPos.end(),
              [](const auto& l, const auto& r) { return l.first < r.first; });

    // Split string
    std::vector<std::string_view> tokens;
    std::string_view::size_type begin{0};
    for (const auto& [end, size] : delimPos) {
        // ignore nested delimiters
        if (end < begin) {
            continue;
        }
        // get from begin to delim start
        if (auto t = s.substr(begin, end - begin); not t.empty()) {
            tokens.emplace_back(t);
        }
        begin = end + size;
    }
    if (auto t = s.substr(begin); not t.empty()) {
        tokens.emplace_back(t);
    }

    return tokens;
}

/**
 * @brief Convenience wrapper around std::to_chars for converting numerics to
 * std::string_view
 *
 * Useful during file writing operations when you're reusing a buffer, but
 * don't want to duplicate the error checking code of using std::to_chars.
 */
template <typename T>
auto to_string_view(const T& a, char* buf, const std::size_t& bufSize)
{
    auto res = std::to_chars(buf, buf + bufSize, a);
    if (res.ec != std::errc()) {
        throw std::runtime_error(std::make_error_code(res.ec).message());
    }
    return std::string_view(buf, res.ptr - buf);
}

/**
 * @brief Convert a string to a numeric type.
 *
 * A drop-in replacement for the `std:sto` family of functions which uses
 * `std::from_chars` for conversion. Like `std::sto`, throws exceptions when
 * conversion fails or if the converted value is out of range of the result
 * type.
 *
 * @throws std::invalid_argument If string cannot be converted to the result
 * type.
 * @throws std::result_out_of_range If converted value is out of range for the
 * result type.
 * @tparam T Requested numeric type
 * @tparam Args Parameter pack type
 * @param str Value to convert
 * @param args Extra parameters passed directly to `std::to_chars`
 * @return Converted value
 */
template <typename T, typename... Args>
auto to_numeric(const std::string_view str, Args... args) -> T
{
    T val;
    const auto* first = std::data(str);
    const auto* last = std::data(str) + std::size(str);
    auto [ptr, ec] = std::from_chars(first, last, val, args...);
    if (ec == std::errc::invalid_argument) {
        throw std::invalid_argument("Conversion could not be performed");
    }
    if (ec == std::errc::result_out_of_range) {
        throw std::out_of_range("Value out of range for the result type");
    }
    return val;
}

/**
 * @copybrief to_numeric
 *
 * Template specialization as fallback when the compiler does not support
 * `std::from_chars` for floating point types. Converts the input to a
 * `std::string` and passes to the appropriate `std::sto` function.
 */
template <>
inline auto to_numeric<float>(const std::string_view str) -> float
{
    return std::stof(std::string(str));
}

/** @copydoc to_numeric<float> */
template <>
inline auto to_numeric<double>(const std::string_view str) -> double
{
    return std::stod(std::string(str));
}

/** @copydoc to_numeric<float> */
template <>
inline auto to_numeric<long double>(const std::string_view str) -> long double
{
    return std::stold(std::string(str));
}
}  // namespace OpenABF::io_utils


namespace OpenABF::io_formats
{

/**
 * @brief Utility function for checking whether a given path matches one of the
 * accepted file extensions for a given format.
 */
template <typename PluginType>
static auto is_file_type(const std::filesystem::path& path)
{
    auto ext = path.extension().string();
    if (ext.empty()) {
        return false;
    }
    if (ext[0] == '.') {
        ext = ext.substr(1);
    }
    for (const auto& opt : PluginType::Extensions()) {
        if (io_utils::icase_compare(ext, opt)) {
            return true;
        }
    }
    return false;
}

/**
 * @brief Wavefront %OBJ file format
 *
 * Read support:
 *   - Vertices (v)
 *   - Faces (f) but only the first element (vertex ID) is stored
 *
 * Write support:
 *   - Vertices (v)
 *   - Vertex normals (vn)
 *   - Faces (f) but only v//vn constructions
 *
 * @see [Object Files (.obj) by Paul
 * Bourke](https://paulbourke.net/dataformats/obj/)
 */
struct OBJ {
    /** @brief List of recognized file format extensions */
    static auto Extensions() -> std::vector<std::string_view> { return {"obj"}; }

    /** Read the file stream into the provided object */
    template <typename MeshType>
    static auto Read(std::istream& is, MeshType& mesh)
    {
        using namespace io_utils;
        using T = typename MeshType::type;

        // Iterate the lines
        for (std::string line; std::getline(is, line);) {
            // Remove everything after a comment
            line = line.substr(0, line.find('#'));

            // Trim leading/trailing empty space
            auto line_view = trim(line);

            // Skip empty lines
            if (line_view.empty()) {
                continue;
            }

            // Split by part
            const auto parts = split(line_view);

            // Handle vertices
            if (parts[0] == "v") {
                std::vector<T> v;
                std::transform(parts.begin() + 1, parts.end(), std::back_inserter(v),
                               to_numeric<T>);
                mesh.insert_vertex(v);
            }

            // Handle faces (v attribute only)
            else if (parts[0] == "f") {
                std::vector<std::size_t> indices;
                std::transform(
                    parts.begin() + 1, parts.end(), std::back_inserter(indices),
                    [](const auto& p) { return to_numeric<std::size_t>(split(p, "/")[0]) - 1; });
                mesh.insert_face(indices);
            }
        }
        mesh.update_boundary();
    }

    /** Write the provided object to the given file stream */
    template <typename MeshType>
    static void Write(std::ostream& os, MeshType& mesh)
    {
        // Character buffer
        constexpr auto bufSize = 128;
        char buf[bufSize];

        // Write vertices
        for (std::size_t i = 0; i < mesh.num_vertices(); ++i) {
            const auto v = mesh.vertex(i);
            // write vertex position
            os << "v";
            for (const auto& a : v->pos) {
                auto res = std::to_chars(buf, buf + bufSize, a);
                if (res.ec != std::errc()) {
                    throw std::runtime_error(std::make_error_code(res.ec).message());
                }
                os << ' ' << std::string_view(buf, res.ptr - buf);
            }
            os << "\n";

            // write vertex normal
            os << "vn";
            for (const auto& a : v->normal()) {
                auto res = std::to_chars(buf, buf + bufSize, a);
                if (res.ec != std::errc()) {
                    throw std::runtime_error(std::make_error_code(res.ec).message());
                }
                os << ' ' << std::string_view(buf, res.ptr - buf);
            }
            os << "\n";
        }

        // Write faces
        for (std::size_t i = 0; i < mesh.num_faces(); ++i) {
            const auto f = mesh.face(i);
            os << "f";
            for (const auto& e : *f) {
                auto res = std::to_chars(buf, buf + bufSize, e->vertex->idx + 1);
                if (res.ec != std::errc()) {
                    throw std::runtime_error(std::make_error_code(res.ec).message());
                }
                // write vertex and normal IDs
                const auto id = std::string_view(buf, res.ptr - buf);
                os << ' ' << id << "//" << id;
            }
            os << "\n";
        }
    }
};

/**
 * @brief %PLY Polygon file format
 *
 * Read support:
 *   - Vertex properties:
 *     - (float) x, y, z
 *   - Face properties:
 *     - (property list uchar int) vertex_index
 *
 * Write support:
 *   - Formats: ASCII
 *   - Vertex properties:
 *     - (float) x, y, z, nx, ny, nz
 *   - Face properties:
 *     - (list uchar int) vertex_index
 *
 * @see [PLY - Polygon File Format by Paul
 * Bourke](https://paulbourke.net/dataformats/ply/)
 */
struct PLY {
    /** @brief List of recognized file format extensions */
    static auto Extensions() -> std::vector<std::string_view> { return {"ply"}; }

    /** Read the file stream into the provided object */
    template <typename MeshType>
    static auto Read(std::istream& is, MeshType& mesh)
    {
        using namespace io_utils;
        using T = typename MeshType::type;

        //// Parse header ////
        // Validate the type
        std::string line;
        std::getline(is, line);
        if (line != "ply") {
            throw std::runtime_error("File header does not begin with ply");
        }
        // Read the format line
        std::getline(is, line);
        const auto fmtParts = split(line);
        if (fmtParts[0] != "format") {
            throw std::runtime_error("File header missing format declaration");
        }
        if (fmtParts[1] != "ascii") {
            const auto fmt = std::string(fmtParts[1]) + " " + std::string(fmtParts[2]);
            throw std::runtime_error("Unsupported ply format: " + fmt);
        }

        // property = (label, type)
        struct Property {
            bool is_list{false};
            std::string list_count_type;
            std::string label;
            std::string type;
        };
        // element = (label, no. of elements, property list)
        struct Element {
            std::string label;
            std::uint32_t count{0};
            std::vector<Property> properties;
        };
        // list of elements
        std::vector<Element> elements;

        // Read the remaining header lines until end_header
        while (std::getline(is, line)) {
            // Trim leading/trailing empty space
            auto line_view = trim(line);

            // Skip empty lines
            if (line_view.empty()) {
                continue;
            }

            // Split by part
            const auto parts = split(line_view);

            // Handle comments (skip)
            if (parts[0] == "comment") {
                continue;
            }

            // Handle elements
            if (parts[0] == "element") {
                elements.push_back(
                    {.label = std::string(parts[1]), .count = to_numeric<std::uint32_t>(parts[2])});
            }

            // Handle properties for the most recent element
            else if (parts[0] == "property") {
                if (parts[1] == "list") {
                    elements.back().properties.push_back({.is_list = true,
                                                          .list_count_type = std::string(parts[2]),
                                                          .label = std::string(parts[4]),
                                                          .type = std::string(parts[3])});
                } else {
                    elements.back().properties.push_back(
                        {.label = std::string(parts[2]), .type = std::string(parts[1])});
                }
            }

            // Handle the end of the header
            else if (parts[0] == "end_header") {
                break;
            }
        }

        // Set up vertex map: v[n] -> property[m]
        // Probably unnecessary
        std::array<std::size_t, 3> vmap{};
        std::array<bool, 3> vmapFound{false, false, false};
        auto v_elem = std::find_if(elements.begin(), elements.end(),
                                   [](const auto& e) { return e.label == "vertex"; });
        if (v_elem == elements.end()) {
            throw std::runtime_error("Did not find vertex element");
        }
        for (auto i = 0; i < v_elem->properties.size(); ++i) {
            if (const auto& prop = v_elem->properties[i]; prop.label == "x") {
                vmap[0] = i;
                vmapFound[0] = true;
            } else if (prop.label == "y") {
                vmap[1] = i;
                vmapFound[1] = true;
            } else if (prop.label == "z") {
                vmap[2] = i;
                vmapFound[2] = true;
            }
        }
        if (!vmapFound[0] || !vmapFound[1] || !vmapFound[2]) {
            throw std::runtime_error("PLY vertex element missing required x/y/z properties");
        }

        // Iterate the lines of the body
        constexpr auto max_line = std::numeric_limits<std::streamsize>::max();
        for (const auto e : elements) {
            // Iterate the element lines
            for (auto i = 0; i < e.count; i++) {
                // parse vertex line
                if (e.label == "vertex") {
                    std::getline(is, line);
                    const auto line_view = trim(line);
                    const auto parts = split(line_view);
                    mesh.insert_vertex(to_numeric<T>(parts[vmap[0]]), to_numeric<T>(parts[vmap[1]]),
                                       to_numeric<T>(parts[vmap[2]]));
                }

                // parse face line
                else if (e.label == "face") {
                    std::getline(is, line);
                    const auto line_view = trim(line);
                    const auto parts = split(line_view);
                    if (parts[0] != "3") {
                        throw std::runtime_error("Unsupported number of vertices in face: " +
                                                 std::string(parts[0]));
                    }
                    mesh.insert_face(to_numeric<std::size_t>(parts[1]),
                                     to_numeric<std::size_t>(parts[2]),
                                     to_numeric<std::size_t>(parts[3]));
                }

                // ignore unrecognized element
                else {
                    is.ignore(max_line, is.widen('\n'));
                }
            }
        }
        mesh.update_boundary();
    }

    /** Write the provided object to the given file stream */
    template <typename MeshType>
    static void Write(std::ostream& os, MeshType& mesh)
    {
        using namespace io_utils;

        // Character buffer
        constexpr auto bufSize = 128;
        char buf[bufSize];

        // Write header
        os << "ply" << '\n';
        os << "format ascii 1.0" << '\n';
        os << "comment OpenABF PLY IO" << '\n';
        // Vertex element
        os << "element vertex ";
        os << to_string_view(mesh.num_vertices(), buf, bufSize) << '\n';
        os << "property float x" << '\n';
        os << "property float y" << '\n';
        os << "property float z" << '\n';
        os << "property float nx" << '\n';
        os << "property float ny" << '\n';
        os << "property float nz" << '\n';
        // Face element
        os << "element face ";
        os << to_string_view(mesh.num_faces(), buf, bufSize) << '\n';
        os << "property list uchar int vertex_indices" << '\n';
        os << "end_header" << '\n';

        // Write vertices
        for (std::size_t i = 0; i < mesh.num_vertices(); ++i) {
            const auto v = mesh.vertex(i);
            // write vertex position
            bool is_first{true};
            for (const auto& a : v->pos) {
                if (not is_first) {
                    os << ' ';
                }
                os << to_string_view(a, buf, bufSize);
                is_first = false;
            }
            for (const auto& a : v->normal()) {
                os << ' ' << to_string_view(a, buf, bufSize);
            }
            os << '\n';
        }

        // Write faces
        for (std::size_t i = 0; i < mesh.num_faces(); ++i) {
            // Only supports triangular faces
            os << '3';
            const auto f = mesh.face(i);
            for (const auto& e : *f) {
                os << ' ' << to_string_view(e->vertex->idx, buf, bufSize);
            }
            os << '\n';
        }
    }
};
}  // namespace OpenABF::io_formats

namespace OpenABF
{

/** @brief Load a HalfEdgeMesh from a file */
template <class MeshType>
auto ReadMesh(const std::filesystem::path& path)
{
    // Open the file
    std::ifstream file(path, std::ios::in);
    if (not file.is_open()) {
        throw std::runtime_error("Cannot open file for reading: " + path.string());
    }

    // Read the mesh
    auto result = MeshType::New();
    if (io_formats::is_file_type<io_formats::OBJ>(path)) {
        io_formats::OBJ::Read(file, *result);
    } else if (io_formats::is_file_type<io_formats::PLY>(path)) {
        io_formats::PLY::Read(file, *result);
    } else {
        throw std::runtime_error("Unsupported file type: " + path.extension().string());
    }

    return result;
}

/** @brief Write a HalfEdgeMesh to a file */
template <class MeshPtr>
void WriteMesh(const std::filesystem::path& path, const MeshPtr& mesh)
{
    // Open the file
    std::ofstream file(path, std::ios::out);
    if (not file.is_open()) {
        throw std::runtime_error("Cannot open file for writing: " + path.string());
    }

    // Write the mesh
    if (io_formats::is_file_type<io_formats::OBJ>(path)) {
        io_formats::OBJ::Write(file, *mesh);
    } else if (io_formats::is_file_type<io_formats::PLY>(path)) {
        io_formats::PLY::Write(file, *mesh);
    } else {
        throw std::runtime_error("Unsupported file type: " + path.extension().string());
    }

    // Close file
    file.flush();
    file.close();
    if (file.fail()) {
        throw std::runtime_error("Failed to write file: " + path.string());
    }
}

}  // namespace OpenABF

// clang-format on
