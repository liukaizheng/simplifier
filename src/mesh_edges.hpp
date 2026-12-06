#pragma once
#include "feature_mesh.hpp"
#include <algorithm>
#include <functional>
#include <utility>

namespace fm::detail {
// Keep the full width of each endpoint, independent of the hash width.
using EdgeKey = std::pair<std::size_t, std::size_t>;
inline EdgeKey edge_key(std::size_t a, std::size_t b) {
    return {std::min(a, b), std::max(a, b)};
}
struct EdgeKeyHash {
    std::size_t operator()(const EdgeKey& edge) const noexcept {
        const std::hash<std::size_t> hash;
        const auto lo = hash(edge.first);
        return lo ^ (hash(edge.second) + 0x9e3779b9 + (lo << 6) + (lo >> 2));
    }
};

// Sorted incidences, including all sides of a defective edge. Shared by the
// topology adapter and paint-transfer charts; neither welds by position.
struct Side {
    std::size_t lo, hi, h;
};
struct Edges {
    std::vector<Side> sides;
    explicit Edges(const Mesh& m) : sides(3 * m.faces.size()) {
        for (std::size_t h = 0; h < sides.size(); ++h) {
            const auto& t = m.faces[h / 3];
            std::size_t a = t[h % 3], b = t[(h + 1) % 3];
            sides[h] = {std::min(a, b), std::max(a, b), h};
        }
        std::sort(sides.begin(), sides.end(), [](Side a, Side b) {
            return a.lo != b.lo   ? a.lo < b.lo
                   : a.hi != b.hi ? a.hi < b.hi
                                  : a.h < b.h;
        });
    }
    template <class Fn> void groups(Fn fn) const {
        for (std::size_t i = 0; i < sides.size();) {
            std::size_t j = i + 1;
            while (j < sides.size() && sides[j].lo == sides[i].lo &&
                   sides[j].hi == sides[i].hi) {
                ++j;
            }
            fn(sides.data() + i, j - i);
            i = j;
        }
    }
};
} // namespace fm::detail
