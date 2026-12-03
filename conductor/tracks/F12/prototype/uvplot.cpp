// Rasterize a UV layout to PNG.
//   cov:  coverage (blue = 1 layer, red = overlap), boundary in black, crossings circled
//   dist: per-face max angle change vs a reference layout (heatmap)
// usage: uvplot ref.obj|- cur.obj outprefix sx sy maxpx name:x0,y0,x1,y1 ...
#include <zlib.h>
#include "uvcommon.hpp"

struct Img {
    int w, h;
    std::vector<uint8_t> px;
    std::vector<uint8_t> cnt;
    Img(int w_, int h_) : w(w_), h(h_), px(size_t(w_) * h_ * 3, 255), cnt(size_t(w_) * h_, 0) {}
    void set(int x, int y, std::array<uint8_t, 3> c)
    {
        if (x < 0 || y < 0 || x >= w || y >= h) return;
        auto* p = &px[(size_t(y) * w + x) * 3];
        p[0] = c[0], p[1] = c[1], p[2] = c[2];
    }
    void line(double x0, double y0, double x1, double y1, std::array<uint8_t, 3> c)
    {
        int n = int(std::max(std::abs(x1 - x0), std::abs(y1 - y0))) + 1;
        for (int i = 0; i <= n; i++) {
            double t = double(i) / n;
            set(int(x0 + t * (x1 - x0)), int(y0 + t * (y1 - y0)), c);
        }
    }
    void circle(double cx, double cy, double r, std::array<uint8_t, 3> c)
    {
        for (int i = 0; i < 64; i++) {
            double a0 = i * M_PI / 32, a1 = (i + 1) * M_PI / 32;
            for (double dr : {0.0, 1.0})
                line(cx + (r + dr) * std::cos(a0), cy + (r + dr) * std::sin(a0), cx + (r + dr) * std::cos(a1),
                     cy + (r + dr) * std::sin(a1), c);
        }
    }
    bool write_png(const std::string& path) const
    {
        std::vector<uint8_t> raw;
        raw.reserve(size_t(h) * (w * 3 + 1));
        for (int y = 0; y < h; y++) {
            raw.push_back(0);
            raw.insert(raw.end(), px.begin() + size_t(y) * w * 3, px.begin() + size_t(y + 1) * w * 3);
        }
        uLongf zlen = compressBound(raw.size());
        std::vector<uint8_t> z(zlen);
        compress2(z.data(), &zlen, raw.data(), raw.size(), 6);
        std::FILE* f = std::fopen(path.c_str(), "wb");
        if (!f) return false;
        auto be32 = [](uint32_t v) { return std::array<uint8_t, 4>{uint8_t(v >> 24), uint8_t(v >> 16), uint8_t(v >> 8), uint8_t(v)}; };
        auto chunk = [&](const char* type, const uint8_t* d, uint32_t n) {
            auto l = be32(n);
            std::fwrite(l.data(), 1, 4, f);
            uLong crc = crc32(0, reinterpret_cast<const Bytef*>(type), 4);
            std::fwrite(type, 1, 4, f);
            if (n) std::fwrite(d, 1, n, f), crc = crc32(crc, d, n);
            auto c = be32(uint32_t(crc));
            std::fwrite(c.data(), 1, 4, f);
        };
        const uint8_t sig[8] = {137, 80, 78, 71, 13, 10, 26, 10};
        std::fwrite(sig, 1, 8, f);
        uint8_t ihdr[13];
        auto W = be32(w), H = be32(h);
        std::copy(W.begin(), W.end(), ihdr);
        std::copy(H.begin(), H.end(), ihdr + 4);
        ihdr[8] = 8, ihdr[9] = 2, ihdr[10] = 0, ihdr[11] = 0, ihdr[12] = 0;
        chunk("IHDR", ihdr, 13);
        chunk("IDAT", z.data(), uint32_t(zlen));
        chunk("IEND", nullptr, 0);
        std::fclose(f);
        return true;
    }
};

static std::array<uint8_t, 3> heat(double deg)
{
    // 0 -> light gray-blue, 2 -> pale yellow, 10 -> orange, 30+ -> dark red
    struct Stop { double v; std::array<double, 3> c; };
    static const Stop s[] = {{0, {214, 224, 238}}, {2, {254, 236, 170}}, {10, {253, 141, 60}},
                             {30, {189, 0, 38}}, {90, {80, 0, 20}}};
    if (deg <= 0) deg = 0;
    for (int i = 0; i < 4; i++)
        if (deg <= s[i + 1].v) {
            double t = (deg - s[i].v) / (s[i + 1].v - s[i].v);
            return {uint8_t(s[i].c[0] + t * (s[i + 1].c[0] - s[i].c[0])), uint8_t(s[i].c[1] + t * (s[i + 1].c[1] - s[i].c[1])),
                    uint8_t(s[i].c[2] + t * (s[i + 1].c[2] - s[i].c[2]))};
        }
    return {80, 0, 20};
}

int main(int argc, char** argv)
{
    if (argc < 8) {
        std::cerr << "usage: uvplot ref.obj|- cur.obj outprefix sx sy maxpx name:x0,y0,x1,y1 ...\n";
        return 1;
    }
    double sx = std::atof(argv[4]), sy = std::atof(argv[5]);
    int maxpx = std::atoi(argv[6]);
    Mesh cur, ref;
    if (!load(argv[2], cur, sx, sy)) return 1;
    bool haveRef = std::string(argv[1]) != "-";
    if (haveRef && !load(argv[1], ref, sx, sy)) return 1;
    auto segs = boundary_segs(cur);
    double hb = mean_boundary_edge(cur, segs);
    std::vector<std::pair<uint32_t, uint32_t>> hits;
    count_crossings(cur, segs, hb, &hits);
    std::vector<double> dist;
    if (haveRef) {
        dist.resize(cur.f.size());
        for (size_t i = 0; i < cur.f.size(); i++) dist[i] = max_angle_change(ref.uv, cur.uv, cur.f[i]);
    }

    for (int a = 7; a < argc; a++) {
        std::string spec = argv[a];
        auto colon = spec.find(':');
        std::string name = spec.substr(0, colon);
        double x0, y0, x1, y1;
        if (std::sscanf(spec.c_str() + colon + 1, "%lf,%lf,%lf,%lf", &x0, &y0, &x1, &y1) != 4) {
            x0 = y0 = 1e300, x1 = y1 = -1e300;
            for (auto& p : cur.uv)
                x0 = std::min(x0, p[0]), x1 = std::max(x1, p[0]), y0 = std::min(y0, p[1]), y1 = std::max(y1, p[1]);
            double pad = 0.01 * std::max(x1 - x0, y1 - y0);
            x0 -= pad, y0 -= pad, x1 += pad, y1 += pad;
        }
        double S = maxpx / std::max(x1 - x0, y1 - y0);
        int W = int((x1 - x0) * S + 0.5), H = int((y1 - y0) * S + 0.5);
        auto X = [&](double x) { return (x - x0) * S; };
        auto Y = [&](double y) { return (y1 - y) * S; };  // v up
        double edgePx = hb * S;
        bool wire = edgePx > 7;

        for (int mode = 0; mode < (haveRef ? 2 : 1); mode++) {
            Img im(W, H);
            for (size_t fi = 0; fi < cur.f.size(); fi++) {
                auto& t = cur.f[fi];
                V2 p[3];
                for (int k = 0; k < 3; k++) p[k] = {X(cur.uv[t[k]][0]), Y(cur.uv[t[k]][1])};
                double bx0 = std::min({p[0][0], p[1][0], p[2][0]}), bx1 = std::max({p[0][0], p[1][0], p[2][0]});
                double by0 = std::min({p[0][1], p[1][1], p[2][1]}), by1 = std::max({p[0][1], p[1][1], p[2][1]});
                if (bx1 < 0 || by1 < 0 || bx0 >= W || by0 >= H) continue;
                std::array<uint8_t, 3> col = mode == 0 ? std::array<uint8_t, 3>{176, 198, 232} : heat(dist[fi]);
                double ar = orient(p[0], p[1], p[2]);
                bool hit = false;
                for (int y = std::max(0, int(std::ceil(by0 - 0.5))); y <= std::min(H - 1, int(by1)); y++)
                    for (int x = std::max(0, int(std::ceil(bx0 - 0.5))); x <= std::min(W - 1, int(bx1)); x++) {
                        V2 c{x + 0.5, y + 0.5};
                        double o0 = orient(p[0], p[1], c), o1 = orient(p[1], p[2], c), o2 = orient(p[2], p[0], c);
                        bool in = ar < 0 ? (o0 <= 0 && o1 <= 0 && o2 <= 0) : (o0 >= 0 && o1 >= 0 && o2 >= 0);
                        if (!in) continue;
                        hit = true;
                        auto& n = im.cnt[size_t(y) * W + x];
                        if (n < 255) n++;
                        if (mode == 0) im.set(x, y, n >= 2 ? std::array<uint8_t, 3>{220, 30, 30} : col);
                        else if (n == 1 || dist[fi] > 0) im.set(x, y, col);
                    }
                if (!hit) {  // sub-pixel triangle: splat centroid
                    int cx = int((p[0][0] + p[1][0] + p[2][0]) / 3), cy = int((p[0][1] + p[1][1] + p[2][1]) / 3);
                    if (cx >= 0 && cy >= 0 && cx < W && cy < H && im.cnt[size_t(cy) * W + cx] == 0) im.set(cx, cy, col);
                }
            }
            if (wire)
                for (auto& t : cur.f) {
                    double fx = X(cur.uv[t[0]][0]), fy = Y(cur.uv[t[0]][1]);
                    if (fx < -50 || fy < -50 || fx > W + 50 || fy > H + 50) continue;
                    for (int k = 0; k < 3; k++) {
                        auto &a = cur.uv[t[k]], &b = cur.uv[t[(k + 1) % 3]];
                        im.line(X(a[0]), Y(a[1]), X(b[0]), Y(b[1]), {120, 130, 150});
                    }
                }
            for (auto& s : segs) {
                auto &a = cur.uv[s.a], &b = cur.uv[s.b];
                im.line(X(a[0]), Y(a[1]), X(b[0]), Y(b[1]), {20, 20, 20});
            }
            for (auto& [i, j] : hits) {
                auto& p = cur.uv[segs[i].a];
                im.circle(X(p[0]), Y(p[1]), std::max(6.0, maxpx / 150.0), {230, 0, 0});
            }
            std::string out = std::string(argv[3]) + "_" + name + (mode == 0 ? "_cov.png" : "_dist.png");
            im.write_png(out);
            std::printf("%s (%dx%d, edge %.1f px)\n", out.c_str(), W, H, edgePx);
        }
    }
    std::printf("crossings %zu\n", hits.size());
}
