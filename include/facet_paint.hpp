#pragma once
#include "feature_mesh.hpp"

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
} // namespace fm
