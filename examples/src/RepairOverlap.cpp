/**
 * @example RepairOverlap.cpp
 *
 * # Overlap repair tool
 *
 * Demo utility that checks a flattened mesh for overlap and repairs it. The
 * input is a mesh whose vertex positions are the layout, such as the output
 * of the flattening tool.
 */
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <string>

#include "OpenABF/OpenABF.hpp"

using T = double;
using Mesh = OpenABF::HalfEdgeMesh<T>;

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
}  // namespace

auto main(const int argc, char* argv[]) -> int
{
    if (argc != 3) {
        std::cerr << "Usage: " << fs::path(argv[0]).filename().string()
                  << " [flattened.(obj|ply)] [output.(obj|ply)]\n";
        return EXIT_FAILURE;
    }
    const fs::path inputPath = argv[1];
    const fs::path outputPath = argv[2];

    std::cout << "Reading mesh...\n";
    auto mesh = OpenABF::ReadMesh<Mesh>(inputPath);
    std::cout << " - Num. vertices: " << mesh->num_vertices() << "\n";
    std::cout << " - Num. faces: " << mesh->num_faces() << "\n\n";
    std::cout << std::fixed << std::setprecision(1);

    auto start = std::chrono::steady_clock::now();
    PrintCheck("Before", OpenABF::CheckInjectivity(mesh));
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
    if (not result.success()) {
        std::cerr << "Repair failed; not writing output\n";
        return EXIT_FAILURE;
    }

    std::cout << "Writing mesh...\n";
    OpenABF::WriteMesh(outputPath, mesh);
    std::cout << "Done.\n";
    return EXIT_SUCCESS;
}
