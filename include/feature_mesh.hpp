#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace fm {
using Index = std::uint32_t;
struct Vec3 {
    double x, y, z;
};
using Triangle = std::array<Index, 3>;
inline constexpr Index palette_size =
    16; // Facet Studio V1; 0 is the base color
struct Mesh {
    std::vector<Vec3> vertices;
    std::vector<Triangle> faces; // zero-based, consistently wound triangles
    // Optional, aligned with faces. 0..15: uniform palette index; >=16: an
    // opaque ID for a face-local paint subdivision (see facet_paint.hpp).
    // Its three ordered corners must stay fixed in world space.
    std::vector<Index> face_paint{};
    // Optional per-face provenance. Surviving/retriangulated faces inherit
    // their source ID; it NEVER constrains a geometric operation.
    std::vector<Index> face_sources{};
};

struct Options {
    double sharp_angle_deg =
        40.0; // face-normal angle; 180 disables automatic creases
    double corner_angle_deg =
        35.0; // feature-chain turning angle; 180 disables turn locks
    double feature_tolerance =
        0.001; // fraction of longest input bounding-box side
    double max_normal_change_deg =
        65.0; // per surviving triangle, per collapse, (0,90]
    std::vector<std::array<Index, 2>>
        crease_edges; // additional hard feature edges, input indices
    std::vector<Index> pinned_vertices; // never removed or repositioned
};

struct FeatureEdge {
    Index a, b;       // indices in the compacted output
    bool is_boundary; // otherwise a crease or paint seam
    double
        deviation_bound; // relative to the longest original bounding-box side
};

struct Stats {
    std::size_t input_faces = 0, output_faces = 0, collapses = 0;
    std::size_t passes = 0; // queue builds: general and/or boundary-only
    std::size_t boundary_edges = 0, crease_edges = 0,
                locked_vertices = 0; // input counts
    double max_feature_bound =
        0.0; // conservative chain deviation, same units as feature_tolerance
    bool target_reached = false;
};

// In-memory, single-threaded. Rejects invalid/non-manifold input
// (std::invalid_argument). Never crosses below target_faces. Constraints can
// prevent reaching it. Compacts indices; isolated vertices are discarded. No
// texture UVs, normals, OBJ materials or skinning data are transferred. Paint
// IDs follow surviving faces; seams are features and detailed faces stay fixed.
// If requested, replaces output_features with retained feature edges.
Stats simplify(Mesh& mesh, std::size_t target_faces,
               const Options& options = {},
               std::vector<FeatureEdge>* output_features = nullptr);

// Geometry-only, triangulated OBJ. Throws std::runtime_error on parse or I/O
// failure.
Mesh read_obj(const std::string& path);
void write_obj(const std::string& path, const Mesh& mesh);
} // namespace fm
