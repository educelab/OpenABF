/**
 * @example RepairOverlap.cpp
 *
 * # Overlap repair tool
 *
 * Demo utility that checks the UV layout stored in an OBJ file for overlap,
 * repairs it, and writes the OBJ back out with the new UVs.
 *
 * The OBJ must have one `vt` per `v`, in the same order. If the UVs are
 * normalized to a texture that isn't square, pass the texture size so the
 * repair works in pixels rather than in stretched [0, 1] coordinates.
 */
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "OpenABF/OpenABF.hpp"

using T = double;
using Mesh = OpenABF::HalfEdgeMesh<T>;
using UV = std::array<T, 2>;

namespace fs = std::filesystem;

namespace
{
/** Seconds since `start` */
auto Elapsed(std::chrono::steady_clock::time_point start) -> double
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

void PrintCheck(const std::string& label, const OpenABF::InjectivityResult& check)
{
    std::cout << label << ": " << check.crossings.size() << " boundary crossings, "
              << check.flipped_faces.size() << " flipped faces, " << check.degenerate_faces.size()
              << " degenerate faces, " << check.inverted_loops.size() << " inverted loops ("
              << check.num_boundary_loops << " boundary loops)\n";
}

/** Largest change of any corner angle of a triangle between two layouts, in degrees */
auto MaxAngleChange(const std::array<UV, 3>& a, const std::array<UV, 3>& b) -> T
{
    auto angle = [](const std::array<UV, 3>& p, std::size_t k) {
        const auto& o = p[k];
        const auto& u = p[(k + 1) % 3];
        const auto& w = p[(k + 2) % 3];
        const auto ux = u[0] - o[0], uy = u[1] - o[1], wx = w[0] - o[0], wy = w[1] - o[1];
        return std::atan2(std::abs(ux * wy - uy * wx), ux * wx + uy * wy);
    };
    T worst{0};
    for (std::size_t k = 0; k < 3; ++k) {
        worst = std::max(worst, std::abs(angle(a, k) - angle(b, k)));
    }
    return worst * T(180) / OpenABF::PI<T>;
}
}  // namespace

auto main(const int argc, char* argv[]) -> int
{
    if (argc != 3 and argc != 5) {
        std::cerr << "Usage: " << fs::path(argv[0]).filename().string()
                  << " input.obj output.obj [texture-width texture-height]\n";
        return EXIT_FAILURE;
    }
    const fs::path inputPath = argv[1];
    const fs::path outputPath = argv[2];
    const T scaleU = argc == 5 ? std::atof(argv[3]) : T(1);
    const T scaleV = argc == 5 ? std::atof(argv[4]) : T(1);
    if (not(scaleU > 0 and scaleV > 0)) {
        std::cerr << "Texture size must be positive\n";
        return EXIT_FAILURE;
    }

    // Read positions, UVs and faces
    std::cout << "Reading mesh...\n";
    auto start = std::chrono::steady_clock::now();
    std::vector<std::array<T, 3>> positions;
    std::vector<UV> uvs;
    std::vector<std::vector<std::size_t>> faces;
    // Kept so the output can be written over the input
    std::vector<std::string> lines;
    {
        std::ifstream file(inputPath);
        if (not file) {
            std::cerr << "Cannot open " << inputPath << "\n";
            return EXIT_FAILURE;
        }
        std::string line;
        while (std::getline(file, line)) {
            lines.push_back(line);
            std::istringstream ss(line);
            std::string tag;
            ss >> tag;
            if (tag == "v") {
                std::array<T, 3> p{};
                ss >> p[0] >> p[1] >> p[2];
                positions.push_back(p);
            } else if (tag == "vt") {
                UV uv{};
                ss >> uv[0] >> uv[1];
                uvs.push_back({uv[0] * scaleU, uv[1] * scaleV});
            } else if (tag == "f") {
                std::vector<std::size_t> face;
                std::string corner;
                while (ss >> corner) {
                    // v, v/vt, v//vn or v/vt/vn
                    const auto slash = corner.find('/');
                    const auto v = std::stoul(corner.substr(0, slash));
                    if (slash != std::string::npos and slash + 1 < corner.size() and
                        corner[slash + 1] != '/') {
                        if (std::stoul(corner.substr(slash + 1)) != v) {
                            std::cerr << "Unsupported OBJ: vt index differs from v index\n";
                            return EXIT_FAILURE;
                        }
                    }
                    face.push_back(v - 1);
                }
                faces.push_back(face);
            }
        }
    }
    if (uvs.size() != positions.size()) {
        std::cerr << "Unsupported OBJ: need exactly one vt per v\n";
        return EXIT_FAILURE;
    }

    // Build the mesh from the 3D surface, then swap in the UV layout
    auto mesh = Mesh::New();
    mesh->insert_vertices(positions);
    mesh->insert_faces(faces);
    for (const auto& v : mesh->vertices()) {
        v->pos = {uvs[v->idx][0], uvs[v->idx][1], T(0)};
    }
    std::cout << " - Num. vertices: " << mesh->num_vertices() << "\n";
    std::cout << " - Num. faces: " << mesh->num_faces() << "\n";
    std::cout << " - Read in " << std::fixed << std::setprecision(1) << Elapsed(start) << " s\n\n";

    start = std::chrono::steady_clock::now();
    const auto before = OpenABF::CheckInjectivity(mesh);
    PrintCheck("Before", before);
    std::cout << " - Checked in " << Elapsed(start) << " s\n\n";

    std::cout << "Repairing...\n";
    start = std::chrono::steady_clock::now();
    OpenABF::RepairOverlapsResult<T> result;
    try {
        result = OpenABF::RepairOverlaps(mesh);
    } catch (const OpenABF::SolverException& e) {
        std::cerr << "Repair failed: " << e.what() << "\n";
        return EXIT_FAILURE;
    }
    std::cout << " - Repair: " << (result.repair.success ? "succeeded" : "failed") << " after "
              << result.repair.iterations << " iterations, " << result.repair.moved_vertices.size()
              << " vertices moved\n";
    std::cout << " - Relaxation: " << result.relaxation.iterations << " iterations, energy "
              << std::setprecision(4) << result.relaxation.initial_energy << " -> "
              << result.relaxation.final_energy << "\n";
    std::cout << " - Finished in " << std::setprecision(1) << Elapsed(start) << " s\n\n";

    PrintCheck("After", OpenABF::CheckInjectivity(mesh));

    // How far the result is from the layout we were given
    std::size_t over5{0}, over15{0}, over30{0};
    T worst{0}, maxMove{0};
    for (const auto& f : mesh->faces()) {
        std::array<UV, 3> was{}, now{};
        std::size_t k{0};
        for (const auto& e : *f) {
            was[k] = uvs[e->vertex->idx];
            now[k] = {e->vertex->pos[0], e->vertex->pos[1]};
            ++k;
        }
        const auto change = MaxAngleChange(was, now);
        over5 += change > 5 ? 1 : 0;
        over15 += change > 15 ? 1 : 0;
        over30 += change > 30 ? 1 : 0;
        worst = std::max(worst, change);
    }
    for (const auto& v : mesh->vertices()) {
        maxMove =
            std::max(maxMove, std::hypot(v->pos[0] - uvs[v->idx][0], v->pos[1] - uvs[v->idx][1]));
    }
    std::cout << "Angle change against the input layout: " << over5 << " faces over 5 deg, "
              << over15 << " over 15 deg, " << over30 << " over 30 deg; worst " << worst
              << " deg\n";
    std::cout << "Largest vertex move: " << std::setprecision(3) << maxMove << "\n\n";

    if (not result.success()) {
        std::cerr << "Repair failed; not writing output\n";
        return EXIT_FAILURE;
    }

    // Copy the input, replacing each vt line in order
    std::cout << "Writing mesh...\n";
    std::ofstream out(outputPath);
    out << std::setprecision(9) << std::defaultfloat;
    std::size_t next{0};
    for (const auto& line : lines) {
        std::istringstream ss(line);
        std::string tag;
        ss >> tag;
        if (tag == "vt") {
            const auto& pos = mesh->vertex(next++)->pos;
            out << "vt " << pos[0] / scaleU << " " << pos[1] / scaleV << "\n";
        } else {
            out << line << "\n";
        }
    }
    out.flush();
    if (not out) {
        std::cerr << "Cannot write " << outputPath << "\n";
        return EXIT_FAILURE;
    }
    std::cout << "Done.\n";
    return EXIT_SUCCESS;
}
