#pragma once
#include "facet_internal.hpp"
#include <algorithm>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>

namespace fm::paint {
struct UV {
    double x, y;
};
using Polygon = std::vector<UV>;
inline UV uv(const Weights& w) { return {w[1], w[2]}; }
inline Weights weights(UV p) {
    // Subtract the larger component first so 1 - u - v does not round past
    // zero on a representable diagonal of the unit simplex.
    return {1 - std::max(p.x, p.y) - std::min(p.x, p.y), p.x, p.y};
}
inline double orient(UV a, UV b, UV c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}
inline UV mix(UV a, UV b, double t) {
    return {a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t};
}

struct DepthPlane;

// A single overlay batch; its only exterior contour is the destination rim.
class Partition {
    struct Parent {
        std::size_t face;
        std::shared_ptr<const DepthPlane> depth;
    };
    struct Ring {
        std::vector<std::size_t> vertices;
        std::size_t parent, subtriangle;
        std::uint8_t label;
        UV lo, hi;
    };
    std::map<std::pair<double, double>, std::size_t> point_ids;
    std::vector<UV> points;
    std::vector<Parent> parents;
    std::vector<Ring> rings;
    bool usable = true;

    std::size_t vertex(UV p);

public:
    Partition();
    std::optional<std::size_t> add_parent(std::size_t face,
                                          const std::array<UV, 3>& p,
                                          const std::array<double, 3>& h);
    std::optional<std::size_t>
    add_projected_parent(std::size_t face, const std::array<UV, 3>& p,
                         std::shared_ptr<const DepthPlane> depth);
    void add(Polygon poly, std::size_t parent, std::size_t subtriangle,
             std::uint8_t label);
    std::optional<Subdivision> triangulate() &&;
};

// Only for a validated, completely covered projection. Changes labels, not
// topology, so optional compaction can retain this subdivision on failure.
void absorb_thin_colors(Subdivision& s);
} // namespace fm::paint
