// Shared helpers for the UV overlap prototypes.
#pragma once
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <queue>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using V2 = std::array<double, 2>;
using F3 = std::array<uint32_t, 3>;

static double orient(const V2& a, const V2& b, const V2& c)
{
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
}
static bool segs_cross(const V2& a, const V2& b, const V2& c, const V2& d)
{
    double d1 = orient(a, b, c), d2 = orient(a, b, d);
    double d3 = orient(c, d, a), d4 = orient(c, d, b);
    return ((d1 > 0 && d2 < 0) || (d1 < 0 && d2 > 0)) &&
           ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0));
}
static uint64_t key(uint64_t a, uint64_t b) { return (a << 32) | b; }

struct Mesh {
    std::vector<V2> uv;
    std::vector<F3> f;
    std::vector<std::vector<uint32_t>> loops;
    std::vector<uint32_t> bthird;              // per boundary seg (loop-major): opposite vertex
    std::vector<int32_t> bloop, bidx;          // per vertex: loop id / index in loop, -1 if interior
    std::vector<uint32_t> adjOff, adj;         // vertex-vertex CSR
    std::vector<uint32_t> vfOff, vf;           // vertex-face CSR
};

static bool load(const char* path, Mesh& m, double sx = 1, double sy = 1)
{
    std::FILE* fp = std::fopen(path, "rb");
    if (!fp) return false;
    size_t nv = 0;
    char line[512];
    while (std::fgets(line, sizeof line, fp)) {
        if (line[0] == 'v' && line[1] == ' ') nv++;
        else if (line[0] == 'v' && line[1] == 't') {
            char* p = line + 2;
            double u = std::strtod(p, &p), v = std::strtod(p, &p);
            m.uv.push_back({u * sx, v * sy});
        } else if (line[0] == 'f' && line[1] == ' ') {
            char* p = line + 1;
            F3 a{};
            for (int k = 0; k < 3; k++) {
                a[k] = std::strtoul(p, &p, 10) - 1;
                if (*p == '/') {
                    p++;
                    uint32_t t = std::strtoul(p, &p, 10) - 1;
                    if (t != a[k]) {
                        std::cerr << "vt index != v index; unsupported\n";
                        return false;
                    }
                    while (*p && *p != ' ' && *p != '\n') p++;
                }
            }
            m.f.push_back(a);
        }
    }
    std::fclose(fp);
    if (nv != m.uv.size()) return false;

    std::unordered_map<uint64_t, uint32_t> he;  // halfedge -> opposite vertex
    he.reserve(m.f.size() * 3 * 2);
    for (auto& t : m.f)
        for (int k = 0; k < 3; k++) he[key(t[k], t[(k + 1) % 3])] = t[(k + 2) % 3];
    std::unordered_map<uint32_t, uint32_t> next;
    for (auto& t : m.f)
        for (int k = 0; k < 3; k++) {
            uint32_t a = t[k], b = t[(k + 1) % 3];
            if (!he.count(key(b, a))) next[a] = b;
        }
    std::unordered_set<uint32_t> seen;
    for (auto& [s, _] : next) {
        if (seen.count(s)) continue;
        std::vector<uint32_t> L;
        for (uint32_t c = s; !seen.count(c);) {
            seen.insert(c);
            L.push_back(c);
            auto it = next.find(c);
            if (it == next.end()) break;
            c = it->second;
        }
        m.loops.push_back(std::move(L));
    }
    std::sort(m.loops.begin(), m.loops.end(), [](auto& a, auto& b) { return a.size() > b.size(); });
    m.bloop.assign(nv, -1);
    m.bidx.assign(nv, -1);
    for (int32_t li = 0; li < (int32_t)m.loops.size(); li++) {
        auto& L = m.loops[li];
        for (int32_t j = 0; j < (int32_t)L.size(); j++) {
            m.bloop[L[j]] = li;
            m.bidx[L[j]] = j;
            m.bthird.push_back(he[key(L[j], L[(j + 1) % L.size()])]);
        }
    }

    // CSR adjacency
    std::vector<uint32_t> deg(nv + 1, 0), fdeg(nv + 1, 0);
    for (auto& t : m.f)
        for (int k = 0; k < 3; k++) deg[t[k] + 1] += 2, fdeg[t[k] + 1]++;
    for (size_t i = 0; i < nv; i++) deg[i + 1] += deg[i], fdeg[i + 1] += fdeg[i];
    m.adjOff = deg;
    m.vfOff = fdeg;
    m.adj.resize(deg[nv]);
    m.vf.resize(fdeg[nv]);
    std::vector<uint32_t> fill(nv, 0), ffill(nv, 0);
    for (uint32_t fi = 0; fi < m.f.size(); fi++) {
        auto& t = m.f[fi];
        for (int k = 0; k < 3; k++) {
            uint32_t a = t[k];
            m.adj[deg[a] + fill[a]++] = t[(k + 1) % 3];
            m.adj[deg[a] + fill[a]++] = t[(k + 2) % 3];
            m.vf[fdeg[a] + ffill[a]++] = fi;
        }
    }
    return true;
}

// Flat list of boundary segments, matching bthird ordering
struct Seg { uint32_t loop, idx, a, b, third; };
static std::vector<Seg> boundary_segs(const Mesh& m)
{
    std::vector<Seg> s;
    uint32_t g = 0;
    for (uint32_t li = 0; li < m.loops.size(); li++) {
        auto& L = m.loops[li];
        for (uint32_t j = 0; j < L.size(); j++, g++)
            s.push_back({li, j, L[j], L[(j + 1) % L.size()], m.bthird[g]});
    }
    return s;
}

struct Grid {
    double minx, miny, cell;
    std::unordered_map<uint64_t, std::vector<uint32_t>> cells;
    uint64_t k(int x, int y) const { return key(uint32_t(x + (1 << 20)), uint32_t(y + (1 << 20))); }
    int cx(double x) const { return int(std::floor((x - minx) / cell)); }
    int cy(double y) const { return int(std::floor((y - miny) / cell)); }
};
static Grid seg_grid(const Mesh& m, const std::vector<Seg>& segs, double cell)
{
    Grid g{1e300, 1e300, cell, {}};
    for (auto& s : segs)
        for (auto v : {s.a, s.b}) g.minx = std::min(g.minx, m.uv[v][0]), g.miny = std::min(g.miny, m.uv[v][1]);
    for (uint32_t i = 0; i < segs.size(); i++) {
        auto &a = m.uv[segs[i].a], &b = m.uv[segs[i].b];
        for (int x = g.cx(std::min(a[0], b[0])); x <= g.cx(std::max(a[0], b[0])); x++)
            for (int y = g.cy(std::min(a[1], b[1])); y <= g.cy(std::max(a[1], b[1])); y++)
                g.cells[g.k(x, y)].push_back(i);
    }
    return g;
}

static size_t count_crossings(const Mesh& m, const std::vector<Seg>& segs, double h,
                              std::vector<std::pair<uint32_t, uint32_t>>* out = nullptr)
{
    auto g = seg_grid(m, segs, 2 * h);
    std::unordered_set<uint64_t> tested;
    size_t n = 0;
    for (auto& [_, cs] : g.cells)
        for (size_t i = 0; i < cs.size(); i++)
            for (size_t j = i + 1; j < cs.size(); j++) {
                uint32_t a = std::min(cs[i], cs[j]), b = std::max(cs[i], cs[j]);
                if (!tested.insert(key(a, b)).second) continue;
                if (segs_cross(m.uv[segs[a].a], m.uv[segs[a].b], m.uv[segs[b].a], m.uv[segs[b].b])) {
                    n++;
                    if (out) out->push_back({a, b});
                }
            }
    return n;
}

static size_t count_flips(const Mesh& m, double sign)
{
    size_t n = 0;
    for (auto& t : m.f)
        if (sign * orient(m.uv[t[0]], m.uv[t[1]], m.uv[t[2]]) < 0) n++;
    return n;
}


// Rewrite an OBJ, replacing vt lines (one per vertex, in order) with uv / (sx, sy)
static void write_obj(const char* in, const char* out, const std::vector<V2>& uv, double sx = 1, double sy = 1)
{
    std::ifstream is(in);
    std::FILE* os = std::fopen(out, "wb");
    std::string line;
    size_t vi = 0;
    while (std::getline(is, line)) {
        if (line.size() > 2 && line[0] == 'v' && line[1] == 't')
            std::fprintf(os, "vt %.9g %.9g\n", uv[vi][0] / sx, uv[vi][1] / sy), vi++;
        else
            std::fprintf(os, "%s\n", line.c_str());
    }
    std::fclose(os);
}

static double mean_boundary_edge(const Mesh& m, const std::vector<Seg>& segs)
{
    double h = 0;
    for (auto& s : segs) h += std::hypot(m.uv[s.b][0] - m.uv[s.a][0], m.uv[s.b][1] - m.uv[s.a][1]);
    return h / segs.size();
}

static double face_angle(const V2& a, const V2& b, const V2& c, int k)
{
    const V2* p[3] = {&a, &b, &c};
    auto &o = *p[k], &u = *p[(k + 1) % 3], &w = *p[(k + 2) % 3];
    return std::atan2(std::abs(orient(o, u, w)), (u[0] - o[0]) * (w[0] - o[0]) + (u[1] - o[1]) * (w[1] - o[1]));
}

// Max corner-angle change (degrees) of face t between two layouts
static double max_angle_change(const std::vector<V2>& A, const std::vector<V2>& B, const F3& t)
{
    double mx = 0;
    for (int k = 0; k < 3; k++)
        mx = std::max(mx, std::abs(face_angle(A[t[0]], A[t[1]], A[t[2]], k) - face_angle(B[t[0]], B[t[1]], B[t[2]], k)));
    return mx * 180 / M_PI;
}
