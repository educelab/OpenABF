// Prototype: relax a repaired (overlap-free) UV patch toward the original LSCM
// triangle shapes. Symmetric Dirichlet energy + IPC-style boundary barrier,
// Laplacian-preconditioned descent, line search rejects flips and crossings.
// usage: uvrelax orig.obj start.obj out.obj sx sy [rings=60] [epsFrac=0.5] [kappa=1] [maxIter=3000]
#include <Eigen/Sparse>
#include "uvcommon.hpp"

int main(int argc, char** argv)
{
    if (argc < 6) {
        std::cerr << "usage: uvrelax orig.obj start.obj out.obj sx sy [rings] [epsFrac] [kappa] [maxIter]\n";
        return 1;
    }
    double sx = std::atof(argv[4]), sy = std::atof(argv[5]);
    int K = argc > 6 ? std::atoi(argv[6]) : 60;
    double epsFrac = argc > 7 ? std::atof(argv[7]) : 0.5;
    double kappa = argc > 8 ? std::atof(argv[8]) : 1.0;
    int maxIter = argc > 9 ? std::atoi(argv[9]) : 3000;
    auto t0 = std::chrono::steady_clock::now();
    auto secs = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };

    Mesh ref, m;
    if (!load(argv[1], ref, sx, sy) || !load(argv[2], m, sx, sy)) return 1;
    const auto& orig = ref.uv;
    auto segs = boundary_segs(m);
    double h = mean_boundary_edge(ref, segs), eps = epsFrac * h;
    double sign = 0;
    for (auto& t : m.f) sign += orient(orig[t[0]], orig[t[1]], orig[t[2]]);
    sign = sign > 0 ? 1 : -1;
    std::printf("loaded in %.1fs; h=%.2f px, eps=%.2f px, kappa=%g, rings=%d\n", secs(), h, eps, kappa, K);
    std::printf("start: crossings %zu, flips %zu\n", count_crossings(m, segs, h), count_flips(m, sign));

    // Patch: everything the repair moved, plus K rings
    size_t nv = m.uv.size();
    std::vector<int32_t> dist(nv, -1);
    std::queue<uint32_t> q;
    for (uint32_t v = 0; v < nv; v++)
        if (std::hypot(m.uv[v][0] - orig[v][0], m.uv[v][1] - orig[v][1]) > 1e-6) dist[v] = 0, q.push(v);
    while (!q.empty()) {
        uint32_t v = q.front();
        q.pop();
        if (dist[v] >= K) continue;
        for (uint32_t i = m.adjOff[v]; i < m.adjOff[v + 1]; i++)
            if (dist[m.adj[i]] < 0) dist[m.adj[i]] = dist[v] + 1, q.push(m.adj[i]);
    }
    std::vector<int32_t> fidx(nv, -1);
    std::vector<uint32_t> freeV;
    for (uint32_t v = 0; v < nv; v++)
        if (dist[v] >= 0 && dist[v] < K) fidx[v] = freeV.size(), freeV.push_back(v);
    std::vector<uint32_t> pf;
    {
        std::unordered_set<uint32_t> fs;
        for (auto v : freeV)
            for (uint32_t i = m.vfOff[v]; i < m.vfOff[v + 1]; i++) fs.insert(m.vf[i]);
        pf.assign(fs.begin(), fs.end());
        std::sort(pf.begin(), pf.end());
    }
    size_t n = freeV.size();

    // Reference shapes: inverse edge matrix and area per patch face
    struct Ref { double xi[4]; double w; bool ok; };  // xi row-major 2x2
    std::vector<Ref> R(pf.size());
    double meanA = 0;
    for (size_t i = 0; i < pf.size(); i++) {
        auto& t = m.f[pf[i]];
        double a = orig[t[1]][0] - orig[t[0]][0], b = orig[t[2]][0] - orig[t[0]][0];
        double c = orig[t[1]][1] - orig[t[0]][1], d = orig[t[2]][1] - orig[t[0]][1];
        double det = a * d - b * c;
        R[i].ok = std::abs(det) > 1e-9;
        R[i].w = std::abs(det) / 2;
        if (R[i].ok) R[i].xi[0] = d / det, R[i].xi[1] = -b / det, R[i].xi[2] = -c / det, R[i].xi[3] = a / det;
        meanA += R[i].w;
    }
    meanA /= pf.size();
    for (auto& r : R) r.w /= meanA;

    // Boundary verts / segments touching the patch
    std::vector<uint32_t> pSeg;  // indices into segs
    std::unordered_set<uint32_t> pBV;
    {
        std::vector<uint8_t> inPatch(nv, 0);
        for (auto fi : pf)
            for (auto v : m.f[fi]) inPatch[v] = 1;
        for (uint32_t i = 0; i < segs.size(); i++)
            if (inPatch[segs[i].a] || inPatch[segs[i].b]) pSeg.push_back(i), pBV.insert(segs[i].a), pBV.insert(segs[i].b);
    }
    std::printf("patch: %zu free verts, %zu faces, %zu boundary segs\n", n, pf.size(), pSeg.size());

    // Preconditioner: cot Laplacian of the reference over free verts
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> L;
    {
        std::vector<Eigen::Triplet<double>> trip;
        for (auto fi : pf) {
            auto& t = m.f[fi];
            for (int k = 0; k < 3; k++) {
                auto &o = orig[t[k]], &a = orig[t[(k + 1) % 3]], &b = orig[t[(k + 2) % 3]];
                double cr = std::abs(orient(o, a, b));
                double dt = (a[0] - o[0]) * (b[0] - o[0]) + (a[1] - o[1]) * (b[1] - o[1]);
                double w = std::clamp(dt / std::max(cr, 1e-300), 1e-3, 1e2);
                uint32_t i = t[(k + 1) % 3], j = t[(k + 2) % 3];
                for (auto [x, y] : {std::pair{i, j}, std::pair{j, i}}) {
                    if (fidx[x] < 0) continue;
                    trip.emplace_back(fidx[x], fidx[x], w);
                    if (fidx[y] >= 0) trip.emplace_back(fidx[x], fidx[y], -w);
                }
            }
        }
        Eigen::SparseMatrix<double> A(n, n);
        A.setFromTriplets(trip.begin(), trip.end());
        L.compute(A);
        if (L.info() != Eigen::Success) return 1;
    }

    auto locDist = [&](const Seg& s, uint32_t v) {  // loop distance from v to segment s, or big
        if (m.bloop[v] != int32_t(s.loop)) return 1u << 30;
        uint32_t N = m.loops[s.loop].size(), j = m.bidx[v];
        auto dd = [&](uint32_t x) { return std::min((x + N - j) % N, (j + N - x) % N); };
        return std::min(dd(s.idx), dd((s.idx + 1) % N));
    };
    struct Pair { uint32_t p, s; };
    auto gather_pairs = [&](double radius) {
        Grid g{1e300, 1e300, radius, {}};
        for (auto si : pSeg)
            for (auto v : {segs[si].a, segs[si].b}) g.minx = std::min(g.minx, m.uv[v][0]), g.miny = std::min(g.miny, m.uv[v][1]);
        g.minx -= radius, g.miny -= radius;
        for (auto si : pSeg) {
            auto &a = m.uv[segs[si].a], &b = m.uv[segs[si].b];
            for (int x = g.cx(std::min(a[0], b[0])); x <= g.cx(std::max(a[0], b[0])); x++)
                for (int y = g.cy(std::min(a[1], b[1])); y <= g.cy(std::max(a[1], b[1])); y++) g.cells[g.k(x, y)].push_back(si);
        }
        std::vector<Pair> out;
        for (auto p : pBV) {
            int bx = g.cx(m.uv[p][0]), by = g.cy(m.uv[p][1]);
            std::unordered_set<uint32_t> seen;
            for (int x = bx - 1; x <= bx + 1; x++)
                for (int y = by - 1; y <= by + 1; y++) {
                    auto it = g.cells.find(g.k(x, y));
                    if (it == g.cells.end()) continue;
                    for (auto si : it->second) {
                        auto& s = segs[si];
                        if (s.a == p || s.b == p || locDist(s, p) <= 2 || !seen.insert(si).second) continue;
                        if (fidx[p] < 0 && fidx[s.a] < 0 && fidx[s.b] < 0) continue;
                        out.push_back({p, si});
                    }
                }
        }
        return out;
    };
    auto pointSeg = [&](const std::vector<V2>& U, const Pair& pr, double& t, V2& diff) {
        auto &p = U[pr.p], &a = U[segs[pr.s].a], &b = U[segs[pr.s].b];
        V2 e{b[0] - a[0], b[1] - a[1]};
        t = std::clamp(((p[0] - a[0]) * e[0] + (p[1] - a[1]) * e[1]) / (e[0] * e[0] + e[1] * e[1]), 0.0, 1.0);
        diff = {p[0] - a[0] - t * e[0], p[1] - a[1] - t * e[1]};
        return std::hypot(diff[0], diff[1]);
    };

    // Energy (and optionally gradient over free verts). Returns inf if infeasible.
    double lastEd = 0, lastEb = 0, minD = 0;
    auto energy = [&](const std::vector<V2>& U, const std::vector<Pair>& pairs, Eigen::MatrixXd* g) {
        double Ed = 0, Eb = 0;
        if (g) g->setZero(n, 2);
        for (size_t i = 0; i < pf.size(); i++) {
            if (!R[i].ok) continue;
            auto& t = m.f[pf[i]];
            double u00 = U[t[1]][0] - U[t[0]][0], u01 = U[t[2]][0] - U[t[0]][0];
            double u10 = U[t[1]][1] - U[t[0]][1], u11 = U[t[2]][1] - U[t[0]][1];
            auto& x = R[i].xi;
            double a = u00 * x[0] + u01 * x[2], b = u00 * x[1] + u01 * x[3];
            double c = u10 * x[0] + u11 * x[2], d = u10 * x[1] + u11 * x[3];
            double det = a * d - b * c;
            if (det <= 0) return std::numeric_limits<double>::infinity();
            double fro = a * a + b * b + c * c + d * d;
            Ed += R[i].w * (fro * (1 + 1 / (det * det)) - 4);
            if (g) {
                double k1 = 2 * (1 + 1 / (det * det)), k2 = 2 * fro / (det * det * det);
                double G0 = R[i].w * (k1 * a - k2 * d), G1 = R[i].w * (k1 * b + k2 * c);
                double G2 = R[i].w * (k1 * c + k2 * b), G3 = R[i].w * (k1 * d - k2 * a);
                // dE/dU = G * Xinv^T
                double g00 = G0 * x[0] + G1 * x[1], g01 = G0 * x[2] + G1 * x[3];
                double g10 = G2 * x[0] + G3 * x[1], g11 = G2 * x[2] + G3 * x[3];
                auto add = [&](uint32_t v, double gx, double gy) {
                    if (fidx[v] >= 0) (*g)(fidx[v], 0) += gx, (*g)(fidx[v], 1) += gy;
                };
                add(t[1], g00, g10);
                add(t[2], g01, g11);
                add(t[0], -g00 - g01, -g10 - g11);
            }
        }
        minD = 1e300;
        for (auto& pr : pairs) {
            double tt;
            V2 df;
            double dd = pointSeg(U, pr, tt, df);
            minD = std::min(minD, dd);
            if (dd >= eps) continue;
            if (dd <= 1e-9) return std::numeric_limits<double>::infinity();
            double lg = std::log(dd / eps);
            Eb += kappa * -(dd - eps) * (dd - eps) * lg / (eps * eps);
            if (g) {
                double db = kappa * (-2 * (dd - eps) * lg - (dd - eps) * (dd - eps) / dd) / (eps * eps);
                double gx = db * df[0] / dd, gy = db * df[1] / dd;
                auto add = [&](uint32_t v, double s) {
                    if (fidx[v] >= 0) (*g)(fidx[v], 0) += s * gx, (*g)(fidx[v], 1) += s * gy;
                };
                add(pr.p, 1);
                add(segs[pr.s].a, -(1 - tt));
                add(segs[pr.s].b, -tt);
            }
        }
        lastEd = Ed, lastEb = Eb;
        return Ed + Eb;
    };
    auto patch_crossings = [&](const std::vector<V2>& U) {
        Grid g{1e300, 1e300, 2 * h, {}};
        for (auto si : pSeg)
            for (auto v : {segs[si].a, segs[si].b}) g.minx = std::min(g.minx, U[v][0]), g.miny = std::min(g.miny, U[v][1]);
        for (auto si : pSeg) {
            auto &a = U[segs[si].a], &b = U[segs[si].b];
            for (int x = g.cx(std::min(a[0], b[0])); x <= g.cx(std::max(a[0], b[0])); x++)
                for (int y = g.cy(std::min(a[1], b[1])); y <= g.cy(std::max(a[1], b[1])); y++) g.cells[g.k(x, y)].push_back(si);
        }
        for (auto& [_, cs] : g.cells)
            for (size_t i = 0; i < cs.size(); i++)
                for (size_t j = i + 1; j < cs.size(); j++) {
                    auto &s = segs[cs[i]], &t = segs[cs[j]];
                    if (segs_cross(U[s.a], U[s.b], U[t.a], U[t.b])) return true;
                }
        return false;
    };

    std::vector<V2> U = m.uv, trial;
    Eigen::MatrixXd g, dir;
    double alpha = 1, E = 0;
    int it = 0, stall = 0;
    for (; it < maxIter; it++) {
        auto pairs = gather_pairs(2 * eps);
        E = energy(U, pairs, &g);
        if (it % 100 == 0)
            std::printf("iter %4d: E %.6g (distortion %.6g, barrier %.4g), min gap %.2f px, step %.3g, %.1fs\n", it, E, lastEd,
                        lastEb, minD, alpha, secs());
        dir = -L.solve(g);
        double slope = (g.array() * dir.array()).sum();
        if (slope > -1e-12) break;
        // Max step: no face may reach zero area, no vertex may move more than eps/2
        double amax = 1e300, maxDir = 0;
        for (size_t i = 0; i < n; i++) maxDir = std::max(maxDir, std::hypot(dir(i, 0), dir(i, 1)));
        amax = 0.5 * eps / std::max(maxDir, 1e-300);
        for (auto fi : pf) {
            auto& t = m.f[fi];
            auto dv = [&](uint32_t v) { return fidx[v] >= 0 ? V2{dir(fidx[v], 0), dir(fidx[v], 1)} : V2{0, 0}; };
            V2 d0 = dv(t[0]), d1 = dv(t[1]), d2 = dv(t[2]);
            double e1x = U[t[1]][0] - U[t[0]][0], e1y = U[t[1]][1] - U[t[0]][1];
            double e2x = U[t[2]][0] - U[t[0]][0], e2y = U[t[2]][1] - U[t[0]][1];
            double f1x = d1[0] - d0[0], f1y = d1[1] - d0[1], f2x = d2[0] - d0[0], f2y = d2[1] - d0[1];
            double qa = f1x * f2y - f1y * f2x, qb = e1x * f2y + f1x * e2y - e1y * f2x - f1y * e2x, qc = e1x * e2y - e1y * e2x;
            // smallest positive root of qa a^2 + qb a + qc (sign of qc is the face's current orientation)
            double r = 1e300;
            if (std::abs(qa) < 1e-30) {
                if (std::abs(qb) > 1e-30 && -qc / qb > 0) r = -qc / qb;
            } else {
                double disc = qb * qb - 4 * qa * qc;
                if (disc >= 0) {
                    double sq = std::sqrt(disc);
                    for (double rt : {(-qb - sq) / (2 * qa), (-qb + sq) / (2 * qa)})
                        if (rt > 0) r = std::min(r, rt);
                }
            }
            amax = std::min(amax, 0.9 * r);
        }
        double a = std::min(amax, 2 * alpha);
        bool ok = false;
        for (int ls = 0; ls < 40; ls++, a *= 0.5) {
            trial = U;
            for (size_t i = 0; i < n; i++) trial[freeV[i]] = {U[freeV[i]][0] + a * dir(i, 0), U[freeV[i]][1] + a * dir(i, 1)};
            double Et = energy(trial, pairs, nullptr);
            if (Et <= E + 1e-4 * a * slope && !patch_crossings(trial)) {
                ok = true;
                break;
            }
        }
        if (!ok) break;
        alpha = a;
        double dE = E - energy(trial, pairs, nullptr);
        U.swap(trial);
        stall = dE < 1e-7 * std::max(E, 1.0) ? stall + 1 : 0;
        if (stall >= 20) break;
    }
    auto pairs = gather_pairs(2 * eps);
    E = energy(U, pairs, nullptr);
    std::printf("stopped at iter %d: E %.6g (distortion %.6g, barrier %.4g), min gap %.2f px, %.1fs\n", it, E, lastEd, lastEb,
                minD, secs());

    // Start energy for comparison
    {
        double Es = energy(m.uv, pairs, nullptr);
        std::printf("energy: start %.6g -> end %.6g\n", Es, E);
    }
    m.uv = U;
    std::printf("after: crossings %zu, flips %zu\n", count_crossings(m, segs, h), count_flips(m, sign));
    size_t a5 = 0, a15 = 0, a30 = 0, moved = 0;
    double worst = 0, maxMove = 0;
    for (auto fi : pf) {
        if (std::abs(orient(orig[m.f[fi][0]], orig[m.f[fi][1]], orig[m.f[fi][2]])) < 1e-9) continue;
        double c = max_angle_change(orig, U, m.f[fi]);
        a5 += c > 5, a15 += c > 15, a30 += c > 30, worst = std::max(worst, c);
    }
    for (uint32_t v = 0; v < nv; v++) {
        double d = std::hypot(U[v][0] - orig[v][0], U[v][1] - orig[v][1]);
        moved += d > 1e-6, maxMove = std::max(maxMove, d);
    }
    std::printf("vs original: moved %zu, max move %.1f px; faces >5deg %zu, >15deg %zu, >30deg %zu, worst %.1f deg\n", moved,
                maxMove, a5, a15, a30, worst);
    write_obj(argv[2], argv[3], U, sx, sy);
    std::printf("wrote %s (%.1fs)\n", argv[3], secs());
}
