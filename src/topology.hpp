#pragma once
#include "feature_mesh.hpp"

// Private CLI pipeline. The public fm::simplify API remains strictly
// manifold-only.
namespace fm::cli {
enum class Mode { automatic, repair_only, strict };
enum class Path { direct, repaired, frozen };
struct Report {
    Path path = Path::direct;
    Stats work; // only the part passed to the strict kernel
    std::size_t input_faces = 0, output_faces = 0;
    std::size_t collinear_flips = 0, fan_copies = 0, subdivided_faces = 0;
    std::size_t nonmanifold_edges = 0, winding_conflicts = 0,
                duplicate_adjacencies = 0;
    std::size_t frozen_faces = 0, collar_pins = 0;
    std::string freeze_reason;
};
Report process(Mesh&, std::size_t target, const Options&, Mode);
} // namespace fm::cli
