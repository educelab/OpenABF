// Prototype UV injectivity checker: flipped faces + boundary self-intersections.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using V2 = std::array<double, 2>;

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

int main(int argc, char** argv)
{
    if (argc < 2) {
        std::cerr << "usage: uvcheck mesh.obj [out.svg]\n";
        return 1;
    }
    std::FILE* fp = std::fopen(argv[1], "rb");
    if (!fp) return 1;
    std::vector<V2> vt;
    std::vector<std::array<uint32_t, 3>> fv, ft;
    size_t nv = 0;
    char line[512];
    while (std::fgets(line, sizeof line, fp)) {
        if (line[0] == 'v' && line[1] == ' ') nv++;
        else if (line[0] == 'v' && line[1] == 't') {
            char* p = line + 2;
            double u = std::strtod(p, &p), v = std::strtod(p, &p);
            vt.push_back({u, v});
        } else if (line[0] == 'f' && line[1] == ' ') {
            char* p = line + 1;
            std::array<uint32_t, 3> a{}, b{};
            for (int k = 0; k < 3; k++) {
                a[k] = std::strtoul(p, &p, 10) - 1;
                b[k] = a[k];
                if (*p == '/') {
                    p++;
                    if (*p != '/') b[k] = std::strtoul(p, &p, 10) - 1;
                    while (*p && *p != ' ' && *p != '\n') p++;
                }
            }
            fv.push_back(a);
            ft.push_back(b);
        }
    }
    std::fclose(fp);
    std::printf("verts %zu  uvs %zu  faces %zu\n", nv, vt.size(), fv.size());

    // UV per vertex (assumes one UV per vertex for boundary tracing)
    std::vector<V2> uv(nv, V2{NAN, NAN});
    for (size_t f = 0; f < fv.size(); f++)
        for (int k = 0; k < 3; k++) uv[fv[f][k]] = vt[ft[f][k]];

    // Signed areas
    size_t pos = 0, neg = 0, zero = 0;
    double apos = 0, aneg = 0;
    std::vector<double> sa(fv.size());
    for (size_t f = 0; f < fv.size(); f++) {
        double a = 0.5 * orient(vt[ft[f][0]], vt[ft[f][1]], vt[ft[f][2]]);
        sa[f] = a;
        if (a > 0) pos++, apos += a;
        else if (a < 0) neg++, aneg += -a;
        else zero++;
    }
    bool ccw = apos >= aneg;
    std::printf("signed area: +%zu (%.6g)  -%zu (%.6g)  zero %zu  -> majority %s\n",
                pos, apos, neg, aneg, zero, ccw ? "CCW" : "CW");
    std::printf("flipped faces: %zu\n", ccw ? neg : pos);

    // Boundary halfedges: (a,b) with no (b,a)
    auto key = [](uint64_t a, uint64_t b) { return (a << 32) | b; };
    std::unordered_set<uint64_t> he;
    he.reserve(fv.size() * 3 * 2);
    for (auto& f : fv)
        for (int k = 0; k < 3; k++) he.insert(key(f[k], f[(k + 1) % 3]));
    std::unordered_map<uint32_t, uint32_t> next;
    for (auto& f : fv)
        for (int k = 0; k < 3; k++) {
            uint32_t a = f[k], b = f[(k + 1) % 3];
            if (!he.count(key(b, a))) {
                if (next.count(a)) std::printf("warn: nonmanifold boundary vertex %u\n", a);
                next[a] = b;
            }
        }
    // Trace loops
    std::vector<std::vector<uint32_t>> loops;
    std::unordered_set<uint32_t> seen;
    for (auto& [s, _] : next) {
        if (seen.count(s)) continue;
        std::vector<uint32_t> L;
        uint32_t c = s;
        while (!seen.count(c)) {
            seen.insert(c);
            L.push_back(c);
            auto it = next.find(c);
            if (it == next.end()) break;
            c = it->second;
        }
        loops.push_back(std::move(L));
    }
    std::sort(loops.begin(), loops.end(),
              [](auto& a, auto& b) { return a.size() > b.size(); });
    std::printf("boundary loops: %zu (sizes:", loops.size());
    for (size_t i = 0; i < std::min<size_t>(loops.size(), 10); i++)
        std::printf(" %zu", loops[i].size());
    std::printf("%s)\n", loops.size() > 10 ? " ..." : "");
    for (size_t i = 0; i < std::min<size_t>(loops.size(), 5); i++) {
        double A = 0;
        auto& L = loops[i];
        for (size_t j = 0; j < L.size(); j++) {
            auto& p = uv[L[j]];
            auto& q = uv[L[(j + 1) % L.size()]];
            A += p[0] * q[1] - q[0] * p[1];
        }
        std::printf("  loop %zu enclosed signed area %.6g\n", i, 0.5 * A);
    }

    // Boundary segments + grid hash
    struct Seg { uint32_t loop, idx; V2 a, b; };
    std::vector<Seg> segs;
    double minx = 1e300, miny = 1e300, maxx = -1e300, maxy = -1e300, len = 0;
    for (uint32_t li = 0; li < loops.size(); li++) {
        auto& L = loops[li];
        for (uint32_t j = 0; j < L.size(); j++) {
            Seg s{li, j, uv[L[j]], uv[L[(j + 1) % L.size()]]};
            for (auto* p : {&s.a, &s.b}) {
                minx = std::min(minx, (*p)[0]); maxx = std::max(maxx, (*p)[0]);
                miny = std::min(miny, (*p)[1]); maxy = std::max(maxy, (*p)[1]);
            }
            len += std::hypot(s.b[0] - s.a[0], s.b[1] - s.a[1]);
            segs.push_back(s);
        }
    }
    double cell = 2.0 * len / segs.size();
    int gx = int((maxx - minx) / cell) + 1, gy = int((maxy - miny) / cell) + 1;
    std::unordered_map<uint64_t, std::vector<uint32_t>> grid;
    for (uint32_t i = 0; i < segs.size(); i++) {
        auto& s = segs[i];
        int x0 = int((std::min(s.a[0], s.b[0]) - minx) / cell);
        int x1 = int((std::max(s.a[0], s.b[0]) - minx) / cell);
        int y0 = int((std::min(s.a[1], s.b[1]) - miny) / cell);
        int y1 = int((std::max(s.a[1], s.b[1]) - miny) / cell);
        for (int x = x0; x <= x1; x++)
            for (int y = y0; y <= y1; y++) grid[uint64_t(x) * gy + y].push_back(i);
    }
    std::unordered_set<uint64_t> tested;
    std::vector<std::pair<uint32_t, uint32_t>> hits;
    for (auto& [_, cellSegs] : grid)
        for (size_t i = 0; i < cellSegs.size(); i++)
            for (size_t j = i + 1; j < cellSegs.size(); j++) {
                uint32_t a = std::min(cellSegs[i], cellSegs[j]);
                uint32_t b = std::max(cellSegs[i], cellSegs[j]);
                if (!tested.insert(key(a, b)).second) continue;
                auto& s = segs[a];
                auto& t = segs[b];
                if (segs_cross(s.a, s.b, t.a, t.b)) hits.push_back({a, b});
            }
    std::printf("boundary segment crossings: %zu\n", hits.size());
    for (size_t i = 0; i < std::min<size_t>(hits.size(), 20); i++) {
        auto& s = segs[hits[i].first];
        auto& t = segs[hits[i].second];
        size_t n = loops[s.loop].size();
        size_t d = s.loop == t.loop
                       ? std::min<size_t>((t.idx + n - s.idx) % n, (s.idx + n - t.idx) % n)
                       : 0;
        std::printf("  loop %u seg %u  x  loop %u seg %u  (loop distance %zu) at (%.5f, %.5f)\n",
                    s.loop, s.idx, t.loop, t.idx, d, s.a[0], s.a[1]);
    }

    // SVG: boundary loops + crossings + flipped faces
    if (argc > 2) {
        std::ofstream o(argv[2]);
        double W = maxx - minx, H = maxy - miny, S = 1000.0 / std::max(W, H);
        o << "<svg xmlns='http://www.w3.org/2000/svg' width='" << W * S + 20 << "' height='"
          << H * S + 20 << "'><rect width='100%' height='100%' fill='white'/>\n";
        auto X = [&](double x) { return 10 + (x - minx) * S; };
        auto Y = [&](double y) { return 10 + (maxy - y) * S; };
        for (auto& L : loops) {
            o << "<polygon fill='none' stroke='black' stroke-width='0.5' points='";
            for (auto v : L) o << X(uv[v][0]) << ',' << Y(uv[v][1]) << ' ';
            o << "'/>\n";
        }
        for (size_t f = 0; f < fv.size(); f++)
            if ((ccw && sa[f] < 0) || (!ccw && sa[f] > 0)) {
                auto& p = vt[ft[f][0]];
                o << "<circle cx='" << X(p[0]) << "' cy='" << Y(p[1])
                  << "' r='1.5' fill='blue'/>\n";
            }
        for (auto& h : hits) {
            auto& p = segs[h.first].a;
            o << "<circle cx='" << X(p[0]) << "' cy='" << Y(p[1])
              << "' r='4' fill='none' stroke='red' stroke-width='1.5'/>\n";
        }
        o << "</svg>\n";
    }
    if (argc > 6) {
        double x0 = std::atof(argv[4]), y0 = std::atof(argv[5]), x1 = std::atof(argv[6]), y1 = std::atof(argv[7]);
        std::ofstream o(argv[3]);
        double S = 1200.0 / std::max(x1 - x0, y1 - y0);
        auto X = [&](double x) { return (x - x0) * S; };
        auto Y = [&](double y) { return (y1 - y) * S; };
        o << "<svg xmlns='http://www.w3.org/2000/svg' width='" << X(x1) << "' height='" << Y(y0)
          << "'><rect width='100%' height='100%' fill='white'/>\n";
        for (size_t f = 0; f < fv.size(); f++) {
            auto &a = vt[ft[f][0]], &b = vt[ft[f][1]], &c = vt[ft[f][2]];
            if (a[0] < x0 || a[0] > x1 || a[1] < y0 || a[1] > y1) continue;
            o << "<polygon fill='#2060c0' fill-opacity='0.35' stroke='none' points='" << X(a[0]) << ','
              << Y(a[1]) << ' ' << X(b[0]) << ',' << Y(b[1]) << ' ' << X(c[0]) << ',' << Y(c[1]) << "'/>\n";
        }
        for (auto& L : loops) {
            o << "<polyline fill='none' stroke='black' stroke-width='1' points='";
            for (auto v : L)
                if (uv[v][0] > x0 && uv[v][0] < x1 && uv[v][1] > y0 && uv[v][1] < y1)
                    o << X(uv[v][0]) << ',' << Y(uv[v][1]) << ' ';
            o << "'/>\n";
        }
        for (auto& h : hits) {
            auto& p = segs[h.first].a;
            o << "<circle cx='" << X(p[0]) << "' cy='" << Y(p[1]) << "' r='6' fill='none' stroke='red' stroke-width='2'/>\n";
        }
        o << "</svg>\n";
    }
}
