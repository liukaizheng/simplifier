#pragma once
#include "geometry.hpp"
#include "mesh_edges.hpp"
#include "topology.hpp"
#include <limits>
#include <numeric>
#include <stdexcept>

namespace fm::cli::prep {
using namespace fm::detail;
constexpr std::size_t nil = std::numeric_limits<std::size_t>::max();
inline std::size_t next(std::size_t h) { return h % 3 == 2 ? h - 2 : h + 1; }
inline std::size_t prev(std::size_t h) { return h % 3 == 0 ? h + 2 : h - 1; }
inline std::size_t from(const Mesh& m, std::size_t h) {
    return m.faces[h / 3][h % 3];
}
inline std::size_t to(const Mesh& m, std::size_t h) { return from(m, next(h)); }
inline std::size_t tip(const Mesh& m, std::size_t h) {
    return from(m, prev(h));
}
inline std::size_t append_vertex(Mesh& m, Vec3 p) {
    if (m.vertices.size() >= nil - 1) {
        throw std::length_error(
            "topology preprocessing exceeds vertex index capacity");
    }
    std::size_t i = m.vertices.size();
    m.vertices.push_back(p);
    return i;
}

// Strict initialization already checked sizes, indices, finite coordinates and
// bbox before signaling a recoverable issue. Use the very same frame/area
// predicate here.
struct Frame {
    Vec3 center;
    double scale;
    explicit Frame(const Mesh& m) {
        Vec3 lo = m.vertices[m.faces.front()[0]], hi = lo;
        for (auto t : m.faces) {
            for (auto v : t) {
                auto p = m.vertices[v];
                lo = {std::min(lo.x, p.x), std::min(lo.y, p.y),
                      std::min(lo.z, p.z)};
                hi = {std::max(hi.x, p.x), std::max(hi.y, p.y),
                      std::max(hi.z, p.z)};
            }
        }
        auto ext = hi - lo;
        scale = std::max({ext.x, ext.y, ext.z});
        center = lo + ext * .5;
    }
    Vec3 point(Vec3 p) const { return (p - center) / scale; }
    Vec3 normal(const Mesh& m, Triangle t) const {
        Vec3 a = point(m.vertices[t[0]]), b = point(m.vertices[t[1]]),
             c = point(m.vertices[t[2]]);
        return cross(b - a, c - a);
    }
};
struct Sets {
    std::vector<std::size_t> parent;
    explicit Sets(std::size_t n) : parent(n) {
        std::iota(parent.begin(), parent.end(), std::size_t{0});
    }
    std::size_t root(std::size_t i) {
        while (i != parent[i]) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    }
    void join(std::size_t a, std::size_t b) {
        a = root(a);
        b = root(b);
        if (a != b) {
            parent[a] = b;
        }
    }
    void pair_sides(std::size_t a, std::size_t b) {
        join(a, next(b));
        join(next(a), b);
    }
};
std::size_t flip_collinear(Mesh& m);
void frozen_lod(Mesh& m, std::size_t target, const Options&, Report&);
} // namespace fm::cli::prep
