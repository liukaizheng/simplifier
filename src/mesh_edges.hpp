#pragma once
#include "feature_mesh.hpp"
#include <algorithm>

namespace fm::detail {
// Sorted incidences, including all sides of a defective edge. Shared by the
// topology adapter and paint-transfer charts; neither welds by position.
struct Side {
    Index lo, hi, h;
};
struct Edges {
    std::vector<Side> sides;
    explicit Edges(const Mesh& m) : sides(3 * m.faces.size()) {
        for (Index h = 0; h < sides.size(); ++h) {
            const auto& t = m.faces[h / 3];
            Index a = t[h % 3], b = t[(h + 1) % 3];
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
