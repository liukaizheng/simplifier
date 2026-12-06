#pragma once
#include "feature_mesh.hpp"
#include <stdexcept>

namespace fm::detail {
// Thrown ONLY during the read-only initialization of the strict kernel. Other
// input, option, allocation and I/O errors must not trigger a topology
// fallback.
enum class Issue { zero_area, connectivity };
struct MeshIssue : std::invalid_argument {
    Issue kind;
    MeshIssue(Issue why, const std::string& msg)
        : std::invalid_argument(msg), kind(why) {}
};
// For stitching: output vertex -> surviving vertex ID in the working input.
// This is an identity map for pins, not a map of all original vertices to
// collapse clusters.
Stats simplify_with_survivors(Mesh&, std::size_t, const Options&,
                              std::vector<std::size_t>&);
} // namespace fm::detail
