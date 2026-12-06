#pragma once
#include "facet_internal.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>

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
// Sutherland-Hodgman against the three barycentric half spaces. Preserve
// collinear boundary knots: the adjacent polygon must use the same edges.
inline Polygon clip(Polygon poly) {
    Polygon out;
    for (int axis = 0; axis < 3 && !poly.empty(); ++axis) {
        out.clear();
        // Treat a round-off sliver along a clipping line as contact, not a
        // paper-thin polygon whose snapped vertices would all be collinear.
        auto distance = [axis](UV p) {
            double d = weights(p)[axis];
            return std::abs(d) <= uv_eps ? 0. : d;
        };
        if (std::none_of(poly.begin(), poly.end(),
                         [&](UV p) { return distance(p) > 0; })) {
            return {};
        }
        UV a = poly.back();
        double da = distance(a);
        for (UV b : poly) {
            double db = distance(b);
            if ((da < 0) != (db < 0)) {
                auto p = mix(a, b, da / (da - db));
                if (axis == 0) {
                    p.y = 1 - p.x;
                } else if (axis == 1) {
                    p.x = 0;
                } else {
                    p.y = 0;
                }
                out.push_back(p);
            }
            if (db >= 0) {
                out.push_back(b);
            }
            a = b;
            da = db;
        }
        poly.swap(out);
    }
    return poly;
}

class Partition {
    using Key = std::pair<std::int64_t, std::int64_t>;
    std::map<Key, std::size_t> cells;
    std::size_t vertex(UV p) {
        p.x = std::clamp(p.x, 0., 1.);
        p.y = std::clamp(p.y, 0., 1.);
        if (p.x < uv_eps) {
            p.x = 0;
        }
        if (p.y < uv_eps) {
            p.y = 0;
        }
        if (1 - p.x - p.y < uv_eps) {
            p.x = 1 - p.y;
        }
        Key k{static_cast<std::int64_t>(p.x / uv_eps),
              static_cast<std::int64_t>(p.y / uv_eps)};
        auto exact = cells.find(k);
        if (exact != cells.end()) {
            return exact->second;
        }
        for (int dx = -1; dx <= 1; ++dx) {
            for (int dy = -1; dy <= 1; ++dy) {
                auto it = cells.find({k.first + dx, k.second + dy});
                if (it != cells.end()) {
                    auto q = uv(s.uvs[it->second]);
                    if (std::abs(p.x - q.x) <= uv_eps &&
                        std::abs(p.y - q.y) <= uv_eps) {
                        return it->second;
                    }
                }
            }
        }
        if (s.uvs.size() >= std::numeric_limits<std::size_t>::max()) {
            throw std::length_error("paint subdivision exceeds index capacity");
        }
        auto id = s.uvs.size();
        s.uvs.push_back(weights(p));
        cells.emplace(k, id);
        return id;
    }
    void triangle(std::size_t a, std::size_t b, std::size_t c,
                  std::uint8_t label) {
        s.triangles.push_back({a, b, c});
        s.labels.push_back(label);
    }

public:
    Subdivision s;
    Partition() {
        for (const auto& w : corners) {
            vertex(uv(w));
        }
    }
    void add(const Polygon& poly, std::uint8_t label) {
        if (poly.size() < 3) {
            return;
        }
        double area = 0;
        for (std::size_t i = 2; i < poly.size(); ++i) {
            area += orient(poly[0], poly[i - 1], poly[i]);
        }
        if (!(area > 0)) {
            return;
        } // includes contacts along the parent rim
        std::vector<std::size_t> ring;
        for (auto p : poly) {
            std::size_t id = vertex(p);
            if (ring.empty() || ring.back() != id) {
                ring.push_back(id);
            }
        }
        if (ring.front() == ring.back()) {
            ring.pop_back();
        }
        if (ring.size() < 3) {
            return;
        }
        if (ring.size() == 3) {
            triangle(ring[0], ring[1], ring[2], label);
            return;
        }
        // A corner fan could produce zero-area triangles at hanging nodes.
        // The mean is strictly interior to a convex polygon of positive area.
        UV center{};
        for (std::size_t id : ring) {
            auto p = uv(s.uvs[id]);
            center.x += p.x;
            center.y += p.y;
        }
        auto c = vertex({center.x / ring.size(), center.y / ring.size()});
        for (std::size_t i = 0; i < ring.size(); ++i) {
            triangle(c, ring[i], ring[(i + 1) % ring.size()], label);
        }
    }
};
} // namespace fm::paint
