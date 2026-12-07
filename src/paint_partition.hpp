#pragma once
#include "facet_internal.hpp"
#include <cstdint>
#include <map>
#include <optional>
#include <tuple>

namespace fm::paint {
// All clipping and welding takes place in the unit destination simplex. None
// of these tolerances depends on the size or offset of the model in the world.
constexpr double uv_eps = 1e-12;
struct UV {
    double x, y;
};
using Polygon = std::vector<UV>;
inline UV uv(const Weights& w) { return {w[1], w[2]}; }
inline Weights weights(UV p) { return {1 - p.x - p.y, p.x, p.y}; }
inline double orient(UV a, UV b, UV c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}
inline UV mix(UV a, UV b, double t) {
    return {a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t};
}
inline UV evaluate(const std::array<UV, 3>& p, const Weights& w) {
    return {p[0].x + w[1] * (p[1].x - p[0].x) + w[2] * (p[2].x - p[0].x),
            p[0].y + w[1] * (p[1].y - p[0].y) + w[2] * (p[2].y - p[0].y)};
}

// A single overlay batch; its only exterior contour is the destination rim.
class Partition {
    struct Parent {
        std::size_t face;
        std::array<UV, 3> points;
        std::array<double, 3> heights;
    };
    struct Ring {
        std::vector<std::size_t> vertices;
        std::size_t parent, subtriangle;
        std::uint8_t label;
        UV lo, hi;
    };
    using Key = std::tuple<std::int64_t, std::int64_t, unsigned>;
    std::map<Key, std::size_t> bins;
    std::vector<UV> points;
    std::vector<Parent> parents;
    std::vector<Ring> rings;
    bool usable = true;

    static Key key(UV p);
    std::size_t vertex(UV p);
    Polygon clip(Polygon poly);
    bool covers(const Ring& ring, UV p) const;

public:
    Partition();
    std::optional<std::size_t> add_parent(std::size_t face,
                                          const std::array<UV, 3>& p,
                                          const std::array<double, 3>& h);
    void add(Polygon poly, std::size_t parent, std::size_t subtriangle,
             std::uint8_t label);
    std::optional<Subdivision> triangulate() &&;
};
} // namespace fm::paint
