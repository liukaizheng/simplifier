#pragma once
#include "feature_mesh.hpp"
#include <cstdint>

namespace fm {
// Facet Studio V1: each UV is three barycentric weights in the ordered
// parent triangle, NOT a texture coordinate. labels index the fixed palette.
struct Subdivision {
    std::vector<std::array<double, 3>> uvs;
    std::vector<Triangle> triangles;
    std::vector<std::uint8_t> labels;
};
struct FacetProject {
    std::string name;
    Mesh mesh;
    // Mixed faces use mesh.face_paint[f] == palette_size + index in details.
    // The simplifier only needs the compact IDs, not a copy of the artwork.
    std::vector<Subdivision> details;
};
FacetProject read_facet(const std::string& path);
void write_facet(const std::string& path, const FacetProject& project);

// Geometry-first workflow: simplify this unpainted copy (preserving its
// face_sources), then transfer paint from the still-intact source project.
Mesh make_transfer_mesh(const FacetProject& source);
struct PaintTransferStats {
    std::size_t copied_faces = 0, projected_faces = 0, sampled_faces = 0;
};
FacetProject reproject_paint(const FacetProject& source, Mesh lod,
                             PaintTransferStats* stats = nullptr);
} // namespace fm
