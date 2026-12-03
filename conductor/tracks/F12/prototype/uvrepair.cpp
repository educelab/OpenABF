// Prototype: local repair of boundary overlap in a UV layout.
// Pushes overlapping boundary lips apart (soft constraints) while an ARAP
// energy keeps a k-ring patch close to its original (LSCM) triangle shapes.
#include <Eigen/Sparse>
#include "uvcommon.hpp"

struct Violation { uint32_t v; V2 target; double depth; };

// Boundary vertices lying inside (or within margin of) a non-local boundary
// segment's interior side. Target = closest point pushed out by margin.
static std::vector<Violation> find_violations(const Mesh& m, const std::vector<Seg>& segs, double h, double R,
                                              double margin, double thresh, uint32_t localN)
{
    auto g = seg_grid(m, segs, R * h);
    std::vector<Violation> out;
    for (auto& s0 : segs) {
        uint32_t v = s0.a;
        const V2& p = m.uv[v];
        int bx = g.cx(p[0]), by = g.cy(p[1]);
        double best = 1e300;
        V2 bestQ{}, bestN{};
        double bestS = 0;
        for (int x = bx - 1; x <= bx + 1; x++)
            for (int y = by - 1; y <= by + 1; y++) {
                auto it = g.cells.find(g.k(x, y));
                if (it == g.cells.end()) continue;
                for (uint32_t si : it->second) {
                    auto& s = segs[si];
                    if (s.loop == s0.loop) {
                        uint32_t n = m.loops[s.loop].size();
                        uint32_t d = std::min((s.idx + n - s0.idx) % n, (s0.idx + n - s.idx) % n);
                        if (d <= localN) continue;
                    }
                    auto &a = m.uv[s.a], &b = m.uv[s.b], &c = m.uv[s.third];
                    V2 e{b[0] - a[0], b[1] - a[1]};
                    double L2 = e[0] * e[0] + e[1] * e[1];
                    double t = std::clamp(((p[0] - a[0]) * e[0] + (p[1] - a[1]) * e[1]) / L2, 0.0, 1.0);
                    V2 q{a[0] + t * e[0], a[1] + t * e[1]};
                    double d = std::hypot(p[0] - q[0], p[1] - q[1]);
                    if (d < best) {
                        double L = std::sqrt(L2);
                        double side = orient(a, b, c) > 0 ? 1 : -1;
                        V2 nIn{-e[1] / L * side, e[0] / L * side};  // unit normal toward interior
                        best = d;
                        bestQ = q;
                        bestN = nIn;
                        bestS = (p[0] - a[0]) * nIn[0] + (p[1] - a[1]) * nIn[1];
                    }
                }
            }
        if (best < R * h && bestS > -thresh)
            out.push_back({v, {bestQ[0] - bestN[0] * margin, bestQ[1] - bestN[1] * margin}, bestS});
    }
    return out;
}

int main(int argc, char** argv)
{
    if (argc < 3) {
        std::cerr << "usage: uvrepair in.obj out.obj [rings=40] [marginFrac=0.25] [weight=100] [R=10] [sx=1] [sy=1]\n";
        return 1;
    }
    int K = argc > 3 ? std::atoi(argv[3]) : 40;
    double marginFrac = argc > 4 ? std::atof(argv[4]) : 0.25;
    double W = argc > 5 ? std::atof(argv[5]) : 100;
    const uint32_t localN = 50;
    double R = argc > 6 ? std::atof(argv[6]) : 10;
    double sx = argc > 7 ? std::atof(argv[7]) : 1, sy = argc > 8 ? std::atof(argv[8]) : 1;

    auto t0 = std::chrono::steady_clock::now();
    Mesh m;
    if (!load(argv[1], m, sx, sy)) return 1;
    auto segs = boundary_segs(m);
    double h = 0;
    for (auto& s : segs) h += std::hypot(m.uv[s.b][0] - m.uv[s.a][0], m.uv[s.b][1] - m.uv[s.a][1]);
    h /= segs.size();
    double margin = marginFrac * h, thresh = 0.5 * margin;
    double sign = 0;
    for (auto& t : m.f) sign += orient(m.uv[t[0]], m.uv[t[1]], m.uv[t[2]]);
    sign = sign > 0 ? 1 : -1;
    const std::vector<V2> orig = m.uv;

    std::printf("loaded %zu verts, %zu faces, %zu loops in %.1fs; mean boundary edge h=%.3g\n",
                m.uv.size(), m.f.size(), m.loops.size(),
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(), h);
    std::printf("before: crossings %zu, flips %zu\n", count_crossings(m, segs, h), count_flips(m, sign));

    std::unordered_set<uint32_t> seeds;
    std::vector<uint8_t> isFree;
    std::vector<int32_t> freeIdx;
    std::vector<uint32_t> freeV, pFaces;
    std::vector<std::array<double, 3>> cot;  // per patch face: cot at corner k (opposite edge k+1,k+2)

    auto build_patch = [&]() {
        size_t nv = m.uv.size();
        std::vector<int32_t> dist(nv, -1);
        std::queue<uint32_t> q;
        for (auto s : seeds) dist[s] = 0, q.push(s);
        while (!q.empty()) {
            uint32_t v = q.front();
            q.pop();
            if (dist[v] >= K) continue;
            for (uint32_t i = m.adjOff[v]; i < m.adjOff[v + 1]; i++) {
                uint32_t w = m.adj[i];
                if (dist[w] < 0) dist[w] = dist[v] + 1, q.push(w);
            }
        }
        isFree.assign(nv, 0);
        freeIdx.assign(nv, -1);
        freeV.clear();
        for (uint32_t v = 0; v < nv; v++)
            if (dist[v] >= 0 && dist[v] < K) isFree[v] = 1, freeIdx[v] = freeV.size(), freeV.push_back(v);
        std::unordered_set<uint32_t> fs;
        for (auto v : freeV)
            for (uint32_t i = m.vfOff[v]; i < m.vfOff[v + 1]; i++) fs.insert(m.vf[i]);
        pFaces.assign(fs.begin(), fs.end());
        cot.resize(pFaces.size());
        for (size_t i = 0; i < pFaces.size(); i++) {
            auto& t = m.f[pFaces[i]];
            for (int k = 0; k < 3; k++) {
                auto &a = orig[t[k]], &b = orig[t[(k + 1) % 3]], &c = orig[t[(k + 2) % 3]];
                V2 u{b[0] - a[0], b[1] - a[1]}, w{c[0] - a[0], c[1] - a[1]};
                double cr = std::abs(u[0] * w[1] - u[1] * w[0]);
                double dt = u[0] * w[0] + u[1] * w[1];
                cot[i][k] = std::clamp(dt / std::max(cr, 1e-300), 1e-3, 1e2);
            }
        }
        std::printf("  patch: %zu free verts, %zu faces\n", freeV.size(), pFaces.size());
    };

    // Half-plane per boundary vertex near a non-local boundary, frozen from the
    // original layout: midpoint to the other lip + own inward normal.
    struct HP { V2 m, n; };
    std::unordered_map<uint32_t, HP> hp;
    {
        auto near = find_violations(m, segs, h, R, 0, 1e300, localN);  // all with a non-local seg in 4h
        for (auto& c : near) {
            uint32_t v = c.v;
            auto& L = m.loops[m.bloop[v]];
            uint32_t j = m.bidx[v], n = L.size();
            V2 nIn{0, 0};
            for (auto [a, b] : {std::pair{L[(j + n - 1) % n], v}, std::pair{v, L[(j + 1) % n]}}) {
                // third vertex of the face on boundary halfedge a->b
                uint32_t third = 0;
                for (uint32_t i = m.vfOff[a]; i < m.vfOff[a + 1]; i++) {
                    auto& t = m.f[m.vf[i]];
                    for (int k = 0; k < 3; k++)
                        if (t[k] == a && t[(k + 1) % 3] == b) third = t[(k + 2) % 3];
                }
                V2 e{orig[b][0] - orig[a][0], orig[b][1] - orig[a][1]};
                double side = orient(orig[a], orig[b], orig[third]) > 0 ? 1 : -1;
                double Ln = std::hypot(e[0], e[1]);
                nIn[0] += -e[1] / Ln * side, nIn[1] += e[0] / Ln * side;
            }
            double Ln = std::hypot(nIn[0], nIn[1]);
            nIn = {nIn[0] / Ln, nIn[1] / Ln};
            // c.target = q (margin 0); midpoint between v and its closest non-local point
            V2 mid{0.5 * (orig[v][0] + c.target[0]), 0.5 * (orig[v][1] + c.target[1])};
            hp[v] = {mid, nIn};
        }
        // Keep only verts near an actual overlap: boundary vert strictly inside a
        // non-incident face (searched among faces within a few rings of candidates)
        std::vector<uint32_t> overl;
        {
            std::unordered_set<uint32_t> region;
            std::vector<uint32_t> frontier;
            for (auto& [v, c] : hp) region.insert(v), frontier.push_back(v);
            for (int r = 0; r < int(R) + 2; r++) {
                std::vector<uint32_t> nxt;
                for (auto v : frontier)
                    for (uint32_t i = m.adjOff[v]; i < m.adjOff[v + 1]; i++)
                        if (region.insert(m.adj[i]).second) nxt.push_back(m.adj[i]);
                frontier.swap(nxt);
            }
            std::unordered_set<uint32_t> fs;
            for (auto v : region)
                for (uint32_t i = m.vfOff[v]; i < m.vfOff[v + 1]; i++) fs.insert(m.vf[i]);
            Grid g{1e300, 1e300, 2 * h, {}};
            for (auto fi : fs)
                for (auto v : m.f[fi]) g.minx = std::min(g.minx, orig[v][0]), g.miny = std::min(g.miny, orig[v][1]);
            for (auto fi : fs) {
                auto& t = m.f[fi];
                double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
                for (auto v : t)
                    x0 = std::min(x0, orig[v][0]), x1 = std::max(x1, orig[v][0]),
                    y0 = std::min(y0, orig[v][1]), y1 = std::max(y1, orig[v][1]);
                for (int x = g.cx(x0); x <= g.cx(x1); x++)
                    for (int y = g.cy(y0); y <= g.cy(y1); y++) g.cells[g.k(x, y)].push_back(fi);
            }
            for (auto& [v, c] : hp) {
                auto itc = g.cells.find(g.k(g.cx(orig[v][0]), g.cy(orig[v][1])));
                if (itc == g.cells.end()) continue;
                for (auto fi : itc->second) {
                    auto& t = m.f[fi];
                    if (t[0] == v || t[1] == v || t[2] == v) continue;
                    double o0 = sign * orient(orig[t[0]], orig[t[1]], orig[v]);
                    double o1 = sign * orient(orig[t[1]], orig[t[2]], orig[v]);
                    double o2 = sign * orient(orig[t[2]], orig[t[0]], orig[v]);
                    if (o0 > 0 && o1 > 0 && o2 > 0) {
                        overl.push_back(v);
                        break;
                    }
                }
            }
        }
        std::unordered_set<uint32_t> keep;
        const int32_t D = 30;
        for (auto v : overl) {
            auto& L = m.loops[m.bloop[v]];
            int32_t n = L.size(), j = m.bidx[v];
            for (int32_t d = -D; d <= D; d++) {
                uint32_t w = L[((j + d) % n + n) % n];
                if (hp.count(w)) keep.insert(w);
            }
        }
        for (auto itr = hp.begin(); itr != hp.end();)
            itr = keep.count(itr->first) ? std::next(itr) : hp.erase(itr);
        std::printf("overlapping boundary verts: %zu\n", overl.size());
        std::printf("margin %.3g h, W %.3g, R %.3g h\n", marginFrac, W, R);
        std::printf("half-plane constraints: %zu boundary verts near another lip\n", hp.size());
    }
    auto slack = [&](uint32_t v) {  // >= 0 when satisfied
        auto& c = hp.at(v);
        return (m.uv[v][0] - c.m[0]) * c.n[0] + (m.uv[v][1] - c.m[1]) * c.n[1] - 0.5 * margin;
    };

    std::unordered_set<uint32_t> sticky;
    int it = 0;
    size_t lastActive = 1;
    for (; it < 300; it++) {
        std::vector<std::pair<uint32_t, uint32_t>> hits0;
        size_t cross = count_crossings(m, segs, h, &hits0);
        if (cross > 0 && lastActive == 0) {
            // Converged but still crossing: re-plane crossing endpoints against
            // the segment they cross (outward side of that segment's line).
            size_t nRef = 0;
            for (auto [p, q] : hits0)
                for (auto [si, ti] : {std::pair{p, q}, std::pair{q, p}}) {
                    auto& t = segs[ti];
                    auto &a = m.uv[t.a], &b = m.uv[t.b], &c = m.uv[t.third];
                    V2 e{b[0] - a[0], b[1] - a[1]};
                    double Ln = std::hypot(e[0], e[1]), side = orient(a, b, c) > 0 ? 1 : -1;
                    V2 nOut{e[1] / Ln * side, -e[0] / Ln * side};
                    for (auto v : {segs[si].a, segs[si].b})
                        if (orient(a, b, m.uv[v]) * side > 0) hp[v] = {a, nOut}, nRef++;
                }
            std::printf("iter %d: re-planed %zu verts at %zu crossings\n", it, nRef, cross);
        }
        std::vector<Violation> viol;
        size_t active = 0;
        for (auto& [v, c] : hp) {
            double s = slack(v);
            if (s < 0) active++;
            if (s < 0 || sticky.count(v)) {
                sticky.insert(v);
                double push = std::max(0.0, 0.25 * margin - s);  // overshoot slightly past the plane
                viol.push_back({v, {m.uv[v][0] + push * c.n[0], m.uv[v][1] + push * c.n[1]}, s});
            }
        }
        lastActive = active;
        if (it % 10 == 0 || (cross == 0 && active == 0))
            std::printf("iter %d: crossings %zu, violated %zu (constrained %zu)\n", it, cross, active, viol.size());
        if (cross == 0 && active == 0) break;
        bool grow = false;
        for (auto& v : viol)
            if (!seeds.count(v.v)) seeds.insert(v.v), grow = true;
        if (grow) build_patch();

        // Global matrix: cot Laplacian on free verts + soft constraints
        size_t n = freeV.size();
        std::vector<Eigen::Triplet<double>> trip;
        Eigen::MatrixXd fixedRhs = Eigen::MatrixXd::Zero(n, 2);
        for (size_t i = 0; i < pFaces.size(); i++) {
            auto& t = m.f[pFaces[i]];
            for (int k = 0; k < 3; k++) {
                uint32_t a = t[(k + 1) % 3], b = t[(k + 2) % 3];
                double w = cot[i][k];
                for (auto [x, y] : {std::pair{a, b}, std::pair{b, a}}) {
                    if (!isFree[x]) continue;
                    int fx = freeIdx[x];
                    trip.emplace_back(fx, fx, w);
                    if (isFree[y]) trip.emplace_back(fx, freeIdx[y], -w);
                    else fixedRhs(fx, 0) += w * m.uv[y][0], fixedRhs(fx, 1) += w * m.uv[y][1];
                }
            }
        }
        for (auto& v : viol) {
            if (!isFree[v.v]) continue;
            int fx = freeIdx[v.v];
            trip.emplace_back(fx, fx, W);
            fixedRhs(fx, 0) += W * v.target[0];
            fixedRhs(fx, 1) += W * v.target[1];
        }
        Eigen::SparseMatrix<double> A(n, n);
        A.setFromTriplets(trip.begin(), trip.end());
        Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver(A);
        if (solver.info() != Eigen::Success) {
            std::cerr << "factorization failed\n";
            return 1;
        }
        for (int inner = 0; inner < 5; inner++) {
            Eigen::MatrixXd rhs = fixedRhs;
            for (size_t i = 0; i < pFaces.size(); i++) {
                auto& t = m.f[pFaces[i]];
                // Local step: best rotation mapping reference edges to current
                double s00 = 0, s01 = 0, s10 = 0, s11 = 0;
                for (int k = 0; k < 3; k++) {
                    uint32_t a = t[(k + 1) % 3], b = t[(k + 2) % 3];
                    double w = cot[i][k];
                    double eu0 = m.uv[a][0] - m.uv[b][0], eu1 = m.uv[a][1] - m.uv[b][1];
                    double ex0 = orig[a][0] - orig[b][0], ex1 = orig[a][1] - orig[b][1];
                    s00 += w * eu0 * ex0, s01 += w * eu0 * ex1, s10 += w * eu1 * ex0, s11 += w * eu1 * ex1;
                }
                double th = std::atan2(s10 - s01, s00 + s11), c = std::cos(th), s = std::sin(th);
                for (int k = 0; k < 3; k++) {
                    uint32_t a = t[(k + 1) % 3], b = t[(k + 2) % 3];
                    double w = cot[i][k];
                    double ex0 = orig[a][0] - orig[b][0], ex1 = orig[a][1] - orig[b][1];
                    double r0 = c * ex0 - s * ex1, r1 = s * ex0 + c * ex1;
                    if (isFree[a]) rhs(freeIdx[a], 0) += w * r0, rhs(freeIdx[a], 1) += w * r1;
                    if (isFree[b]) rhs(freeIdx[b], 0) -= w * r0, rhs(freeIdx[b], 1) -= w * r1;
                }
            }
            Eigen::MatrixXd sol = solver.solve(rhs);
            for (size_t i = 0; i < n; i++) m.uv[freeV[i]] = {sol(i, 0), sol(i, 1)};
        }
    }

    std::vector<std::pair<uint32_t, uint32_t>> hits;
    size_t cross = count_crossings(m, segs, h, &hits);
    size_t flips = count_flips(m, sign);
    std::printf("after %d iterations: crossings %zu, flips %zu\n", it, cross, flips);
    for (auto& [a, b] : hits)
        for (auto si : {a, b}) {
            auto& s = segs[si];
            std::printf("  seg loop %u idx %u: v%u hp=%d free=%d, v%u hp=%d free=%d  (%.5f,%.5f)\n", s.loop, s.idx,
                        s.a, (int)hp.count(s.a), (int)isFree[s.a], s.b, (int)hp.count(s.b), (int)isFree[s.b],
                        m.uv[s.a][0], m.uv[s.a][1]);
        }
    for (auto fi : pFaces) {
        auto& t = m.f[fi];
        if (sign * orient(m.uv[t[0]], m.uv[t[1]], m.uv[t[2]]) < 0)
            std::printf("  flip face %u: v%u(b%d,hp%d) v%u(b%d,hp%d) v%u(b%d,hp%d) at (%.5f,%.5f)\n", fi, t[0],
                        m.bloop[t[0]], (int)hp.count(t[0]), t[1], m.bloop[t[1]], (int)hp.count(t[1]), t[2],
                        m.bloop[t[2]], (int)hp.count(t[2]), m.uv[t[0]][0], m.uv[t[0]][1]);
    }

    // Distortion relative to the original layout, over patch faces
    double maxDisp = 0, minAr = 1e300, maxAr = 0, maxAng = 0;
    size_t moved = 0;
    for (auto v : freeV) {
        double d = std::hypot(m.uv[v][0] - orig[v][0], m.uv[v][1] - orig[v][1]);
        maxDisp = std::max(maxDisp, d);
        moved += d > 1e-3 * h;
    }
    auto angles = [](const V2& a, const V2& b, const V2& c, int k) {
        const V2* p[3] = {&a, &b, &c};
        auto &o = *p[k], &u = *p[(k + 1) % 3], &w = *p[(k + 2) % 3];
        return std::atan2(std::abs(orient(o, u, w)),
                          (u[0] - o[0]) * (w[0] - o[0]) + (u[1] - o[1]) * (w[1] - o[1]));
    };
    for (auto fi : pFaces) {
        auto& t = m.f[fi];
        double a0 = orient(orig[t[0]], orig[t[1]], orig[t[2]]);
        double a1 = orient(m.uv[t[0]], m.uv[t[1]], m.uv[t[2]]);
        if (a0 == 0) continue;
        minAr = std::min(minAr, a1 / a0), maxAr = std::max(maxAr, a1 / a0);
        for (int k = 0; k < 3; k++)
            maxAng = std::max(maxAng, std::abs(angles(m.uv[t[0]], m.uv[t[1]], m.uv[t[2]], k) -
                                               angles(orig[t[0]], orig[t[1]], orig[t[2]], k)));
    }
    {
        size_t a5 = 0, a15 = 0, a30 = 0, ar = 0, worst = 0; double wa = 0;
        for (auto fi : pFaces) {
            auto& t = m.f[fi];
            double a0 = orient(orig[t[0]], orig[t[1]], orig[t[2]]);
            if (a0 == 0) continue;
            double r = orient(m.uv[t[0]], m.uv[t[1]], m.uv[t[2]]) / a0, mx = 0;
            for (int k = 0; k < 3; k++)
                mx = std::max(mx, std::abs(angles(m.uv[t[0]], m.uv[t[1]], m.uv[t[2]], k) -
                                           angles(orig[t[0]], orig[t[1]], orig[t[2]], k)) * 180 / M_PI);
            a5 += mx > 5, a15 += mx > 15, a30 += mx > 30, ar += (r < 0.8 || r > 1.25);
            if (mx > wa) wa = mx, worst = fi;
        }
        auto& t = m.f[worst];
        std::printf("patch faces %zu: angle change >5deg %zu, >15deg %zu, >30deg %zu; area ratio outside [0.8,1.25] %zu\n",
                    pFaces.size(), a5, a15, a30, ar);
        std::printf("worst face %zu at (%.5f,%.5f), orig angles", worst, m.uv[t[0]][0], m.uv[t[0]][1]);
        for (int k = 0; k < 3; k++) std::printf(" %.1f", angles(orig[t[0]], orig[t[1]], orig[t[2]], k) * 180 / M_PI);
        std::printf("\n");
        for (auto& [v, c] : hp)
            if (slack(v) < 0) std::printf("unsatisfied v%u slack %.2f h at (%.5f,%.5f)\n", v, slack(v) / h, m.uv[v][0], m.uv[v][1]);
    }
    std::printf("patch: %zu verts, %zu moved; max displacement %.3g (= %.2f h)\n", freeV.size(), moved,
                maxDisp, maxDisp / h);
    std::printf("patch face area ratio [%.3f, %.3f], max angle change %.2f deg\n", minAr, maxAr,
                maxAng * 180 / M_PI);

    write_obj(argv[1], argv[2], m.uv, sx, sy);
    std::printf("wrote %s (%.1fs total)\n", argv[2],
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}
