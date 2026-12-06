#include "topology_detail.hpp"

namespace fm::cli::prep {
namespace {
double coord(Vec3 p, int axis) {
    return axis == 0 ? p.x : axis == 1 ? p.y : p.z;
}
// Do not interpret an arbitrary numerically tiny but bent triangle as
// collinear. Power-of-two local scaling avoids squaring a small world-space
// area to zero.
bool collinear(Vec3 a, Vec3 b, Vec3 c) {
    Vec3 u = b - a, v = c - a;
    double largest = std::max({std::abs(u.x), std::abs(u.y), std::abs(u.z),
                               std::abs(v.x), std::abs(v.y), std::abs(v.z)});
    if (!(largest > 0)) {
        return false;
    }
    int exponent = 0;
    std::frexp(largest, &exponent);
    auto scaled = [&](Vec3 p) {
        return Vec3{std::scalbn(p.x, -exponent), std::scalbn(p.y, -exponent),
                    std::scalbn(p.z, -exponent)};
    };
    return same(cross(scaled(u), scaled(v)), {0, 0, 0});
}
struct Stars {
    Mesh& m;
    std::vector<std::size_t> head, link;
    explicit Stars(Mesh& mesh)
        : m(mesh), head(m.vertices.size(), nil), link(3 * m.faces.size()) {
        for (std::size_t f = 0; f < m.faces.size(); ++f) {
            insert(f);
        }
    }
    void insert(std::size_t f) {
        for (std::size_t h = 3 * f; h < 3 * f + 3; ++h) {
            auto& first = head[from(m, h)];
            link[h] = first;
            first = h;
        }
    }
    void erase(std::size_t f) {
        for (std::size_t h = 3 * f; h < 3 * f + 3; ++h) {
            std::size_t* p = &head[from(m, h)];
            while (*p != h) {
                p = &link[*p];
            }
            *p = link[h];
        }
    }
    bool adjacent(std::size_t a, std::size_t b) const {
        for (std::size_t h = head[a]; h != nil; h = link[h]) {
            if (to(m, h) == b || tip(m, h) == b) {
                return true;
            }
        }
        return false;
    }
    bool flip(std::size_t f, const Frame& frame) {
        auto t = m.faces[f];
        const auto& p = m.vertices;
        if (!collinear(p[t[0]], p[t[1]], p[t[2]])) {
            return false;
        }
        int axis = 0;
        double span = 0;
        for (int j = 0; j < 3; ++j) {
            auto x = coord(p[t[0]], j), y = coord(p[t[1]], j),
                 z = coord(p[t[2]], j);
            double s = std::max({x, y, z}) - std::min({x, y, z});
            if (s > span) {
                span = s;
                axis = j;
            }
        }
        std::sort(t.begin(), t.end(), [&](std::size_t a, std::size_t b) {
            return coord(p[a], axis) < coord(p[b], axis);
        });
        auto [a, b, c] = t;
        if (!(coord(p[a], axis) < coord(p[b], axis) &&
              coord(p[b], axis) < coord(p[c], axis))) {
            return false;
        }
        // Find the unique opposite halfedge on AC. Same-side winding, missing
        // or extra faces, and an existing BD diagonal all preclude this
        // operation.
        std::size_t side = nil, ours = nil;
        for (std::size_t h = head[a]; h != nil; h = link[h]) {
            std::size_t k = to(m, h) == c ? h : tip(m, h) == c ? prev(h) : nil;
            if (k == nil) {
                continue;
            }
            if (k / 3 == f) {
                ours = k;
            } else if (side == nil) {
                side = k;
            } else {
                return false;
            }
        }
        if (side == nil || ours == nil || from(m, ours) == from(m, side)) {
            return false;
        }
        a = from(m, side);
        c = to(m, side);
        std::size_t d = tip(m, side), g = side / 3;
        if (b == d || adjacent(b, d)) {
            return false;
        }
        Triangle left{a, b, d}, right{b, c, d};
        Vec3 n = frame.normal(m, m.faces[g]);
        Vec3 nl = frame.normal(m, left), nr = frame.normal(m, right);
        if (!(norm2(nl) > 0 && norm2(nr) > 0 && dot(n, nl) > 0 &&
              dot(n, nr) > 0)) {
            return false;
        }
        erase(f);
        erase(g);
        m.faces[f] = left;
        m.faces[g] = right;
        insert(f);
        insert(g);
        return true;
    }
};
} // namespace
std::size_t flip_collinear(Mesh& mesh) {
    Frame frame(mesh);
    std::vector<std::size_t> bad;
    for (std::size_t f = 0; f < mesh.faces.size(); ++f) {
        if (!(norm2(frame.normal(mesh, mesh.faces[f])) > 0)) {
            bad.push_back(f);
        }
    }
    const auto count = bad.size();
    Stars stars(mesh);
    // Adjacent collinear faces may become flippable after a neighbor is fixed.
    for (int pass = 0; !bad.empty() && pass < 32; ++pass) {
        auto old = bad.size();
        bad.erase(
            std::remove_if(bad.begin(), bad.end(),
                           [&](std::size_t f) { return stars.flip(f, frame); }),
            bad.end());
        if (bad.size() == old) {
            break;
        }
    }
    if (!bad.empty()) {
        throw std::invalid_argument("cannot retriangulate zero-area face " +
                                    std::to_string(bad.front()) +
                                    " without changing the surface");
    }
    return count;
}
} // namespace fm::cli::prep
