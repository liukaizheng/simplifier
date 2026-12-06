// Independent diagnostic: area-uniform point samples against the opposite
// triangle surface.
#include "geometry.hpp"
#include <algorithm>
#include <charconv>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string_view>

namespace {
using namespace fm;
using namespace fm::detail;
struct Box {
    static constexpr double inf = std::numeric_limits<double>::infinity();
    Vec3 lo{inf, inf, inf}, hi{-inf, -inf, -inf};
    void add(Vec3 p) {
        lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
        hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
    }
    double lower_bound2(Vec3 p) const {
        Vec3 q{std::clamp(p.x, lo.x, hi.x), std::clamp(p.y, lo.y, hi.y),
               std::clamp(p.z, lo.z, hi.z)};
        return norm2(p - q);
    }
};
double segment2(Vec3 p, Vec3 a, Vec3 b) {
    Vec3 v = b - a;
    return norm2((p - a) - v * std::clamp(dot(p - a, v) / norm2(v), 0., 1.));
}
double triangle2(Vec3 p, Vec3 a, Vec3 b, Vec3 c) {
    Vec3 n = cross(b - a, c - a);
    if (dot(cross(b - a, p - a), n) >= 0 && dot(cross(c - b, p - b), n) >= 0 &&
        dot(cross(a - c, p - c), n) >= 0) {
        double plane = dot(p - a, n) / std::sqrt(norm2(n));
        return plane * plane;
    }
    return std::min({segment2(p, a, b), segment2(p, b, c), segment2(p, c, a)});
}
struct BVH {
    struct Node {
        Box box;
        std::size_t first = 0, end = 0, left = 0, right = 0;
    };
    const Mesh& m;
    std::vector<std::size_t> order;
    std::vector<Node> nodes;
    explicit BVH(const Mesh& mesh) : m(mesh), order(mesh.faces.size()) {
        std::iota(order.begin(), order.end(), std::size_t(0));
        build(0, order.size());
    }
    std::size_t build(std::size_t first, std::size_t end) {
        std::size_t i = nodes.size();
        nodes.emplace_back();
        Box box;
        for (auto k = first; k < end; ++k) {
            for (auto v : m.faces[order[k]]) {
                box.add(m.vertices[v]);
            }
        }
        nodes[i] = {box, first, end, 0, 0};
        if (end - first > 8) {
            Vec3 extent = box.hi - box.lo;
            int axis = extent.x >= extent.y && extent.x >= extent.z ? 0
                       : extent.y >= extent.z                       ? 1
                                                                    : 2;
            auto key = [&](std::size_t f) {
                auto t = m.faces[f];
                auto p = m.vertices[t[0]] + m.vertices[t[1]] + m.vertices[t[2]];
                return axis == 0 ? p.x : axis == 1 ? p.y : p.z;
            };
            auto mid = first + (end - first) / 2;
            std::nth_element(
                order.begin() + first, order.begin() + mid, order.begin() + end,
                [&](std::size_t a, std::size_t b) { return key(a) < key(b); });
            auto l = build(first, mid), r = build(mid, end);
            nodes[i].left = l;
            nodes[i].right = r;
        }
        return i;
    }
    void nearest(std::size_t i, Vec3 p, double& best) const {
        const Node& n = nodes[i];
        if (!n.left) {
            for (auto k = n.first; k < n.end; ++k) {
                auto t = m.faces[order[k]];
                best = std::min(best,
                                triangle2(p, m.vertices[t[0]], m.vertices[t[1]],
                                          m.vertices[t[2]]));
            }
        } else {
            auto a = n.left, b = n.right;
            double da = nodes[a].box.lower_bound2(p),
                   db = nodes[b].box.lower_bound2(p);
            if (da > db) {
                std::swap(a, b);
                std::swap(da, db);
            }
            if (da < best) {
                nearest(a, p, best);
            }
            if (db < best) {
                nearest(b, p, best);
            }
        }
    }
};
void measure(const Mesh& from, const Mesh& to, std::size_t count,
             const char* direction) {
    BVH dst(to);
    std::vector<double> cdf;
    cdf.reserve(from.faces.size());
    double sum = 0;
    for (auto [a, b, c] : from.faces) {
        sum += std::sqrt(norm2(cross(from.vertices[b] - from.vertices[a],
                                     from.vertices[c] - from.vertices[a])));
        cdf.push_back(sum);
    }
    std::mt19937_64 rng(12345);
    auto unit = [&]() { return static_cast<double>(rng() >> 11) * 0x1p-53; };
    double sum2 = 0, max2 = 0;
    for (std::size_t i = 0; i < count; ++i) {
        auto it = std::upper_bound(cdf.begin(), cdf.end(), unit() * sum);
        auto [a, b, c] =
            from.faces[std::min<std::size_t>(it - cdf.begin(), cdf.size() - 1)];
        double s = std::sqrt(unit()), v = unit();
        Vec3 p = from.vertices[a] +
                 (from.vertices[b] - from.vertices[a]) * (s * (1 - v)) +
                 (from.vertices[c] - from.vertices[a]) * (s * v);
        double d = Box::inf;
        dst.nearest(0, p, d);
        sum2 += d;
        max2 = std::max(max2, d);
    }
    std::cout << direction << " samples=" << count
              << " rms_rel=" << std::sqrt(sum2 / count)
              << " sampled_max_rel=" << std::sqrt(max2) << '\n';
}
} // namespace
int main(int argc, char** argv) {
    try {
        if (argc < 3 || argc > 4) {
            throw std::invalid_argument(
                "usage: surface_error REF.obj LOD.obj [samples_per_direction]");
        }
        std::size_t n = 20000;
        if (argc == 4) {
            std::string_view v(argv[3]);
            auto r = std::from_chars(v.data(), v.data() + v.size(), n);
            if (r.ec != std::errc{} || r.ptr != v.data() + v.size() || !n) {
                throw std::invalid_argument("invalid sample count");
            }
        }
        auto a = read_obj(argv[1]), b = read_obj(argv[2]);
        if (a.faces.empty() || b.faces.empty()) {
            throw std::invalid_argument("empty surface");
        }
        Box box;
        for (auto t : a.faces) {
            for (auto i : t) {
                box.add(a.vertices[i]);
            }
        }
        Vec3 ext = box.hi - box.lo, center = box.lo + ext * .5;
        double scale = std::max({ext.x, ext.y, ext.z});
        if (!std::isfinite(scale) || !(scale > 0)) {
            throw std::invalid_argument("invalid bounding box");
        }
        for (auto m : {&a, &b}) {
            for (auto& p : m->vertices) {
                p = (p - center) / scale;
            }
            for (auto [i, j, k] : m->faces) {
                double area2 = norm2(cross(m->vertices[j] - m->vertices[i],
                                           m->vertices[k] - m->vertices[i]));
                if (!std::isfinite(area2) || !(area2 > 0)) {
                    throw std::invalid_argument(
                        "invalid triangle in distance input");
                }
            }
        }
        measure(a, b, n, "ref_to_lod");
        measure(b, a, n, "lod_to_ref");
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
