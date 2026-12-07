#include "paint_partition.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <ostream>
#include <set>

#include <gpf/triangulation.hpp>
#include <predicates/float_number.hpp>

namespace fm::paint {
namespace {
bool finite(UV p) { return std::isfinite(p.x) && std::isfinite(p.y); }
bool in_simplex(UV p) {
    return finite(p) && p.x >= -uv_eps && p.y >= -uv_eps &&
           1 - p.x - p.y >= -uv_eps;
}
UV snap_to_rim(UV p) {
    const bool diagonal = 1 - p.x - p.y <= uv_eps;
    if (p.x <= uv_eps) {
        return {0, diagonal ? 1. : (p.y <= uv_eps ? 0. : p.y)};
    }
    if (p.y <= uv_eps) {
        return {diagonal ? 1. : p.x, 0};
    }
    if (diagonal) {
        // The larger component is rounded first (if needed); subtraction
        // from 1 is exact for that component. GPF must see u+v=1 exactly.
        const double u = 1 - p.y;
        return {u, 1 - u};
    }
    return p;
}
double determinant(UV a, UV b, UV c) {
    const double pa[]{a.x, a.y}, pb[]{b.x, b.y}, pc[]{c.x, c.y};
    return predicates::orient2d(pa, pb, pc);
}

using Exact = predicates::FloatNumber;
using ExactUV = std::array<Exact, 2>;
Exact dyadic(double x) {
    // Use an explicit significand so even subnormal inputs convert exactly.
    int exponent;
    const double fraction = std::frexp(x, &exponent);
    constexpr int bits = std::numeric_limits<double>::digits;
    const auto mantissa =
        static_cast<std::uint64_t>(std::ldexp(std::abs(fraction), bits));
    return {predicates::NaturalNumber(mantissa), exponent - bits,
            x < 0 ? -1 : 1};
}

struct DepthPlane {
    Exact area, du, dv, intercept3;
    DepthPlane(const std::array<UV, 3>& p, const std::array<double, 3>& h) {
        const auto u0 = dyadic(p[0].x), v0 = dyadic(p[0].y), h0 = dyadic(h[0]);
        const auto u1 = dyadic(p[1].x) - u0, v1 = dyadic(p[1].y) - v0;
        const auto u2 = dyadic(p[2].x) - u0, v2 = dyadic(p[2].y) - v0;
        const auto h1 = dyadic(h[1]) - h0, h2 = dyadic(h[2]) - h0;
        // Solve the barycentric interpolation for area * height(u,v).
        area = u1 * v2 - u2 * v1;
        du = h1 * v2 - h2 * v1;
        dv = u1 * h2 - u2 * h1;
        intercept3 = dyadic(3.) * (area * h0 - du * u0 - dv * v0);
    }
    Exact abs_numerator(const ExactUV& sum) const {
        // Evaluate 3 * area * height at the exact centroid sum/3, without
        // rounding its coordinates or dividing by the projected parent area.
        auto n = intercept3 + du * sum[0] + dv * sum[1];
        if (n.sgn() < 0) {
            n.negate();
        }
        return n;
    }
};
} // namespace

Partition::Key Partition::key(UV p) {
    // Don't weld a snapped rim vertex to a nearby point off that rim.
    const unsigned rim =
        (p.x == 0) | ((p.y == 0) << 1) | ((1 - p.x - p.y == 0) << 2);
    return {static_cast<std::int64_t>(p.x / uv_eps),
            static_cast<std::int64_t>(p.y / uv_eps), rim};
}

std::size_t Partition::vertex(UV p) {
    const auto k = key(p);
    if (auto it = bins.find(k); it != bins.end()) {
        return it->second;
    }
    auto [x, y, rim] = k;
    for (int dx = -1; dx <= 1; ++dx) {
        for (int dy = -1; dy <= 1; ++dy) {
            auto it = bins.find({x + dx, y + dy, rim});
            if (it != bins.end()) {
                auto q = points[it->second];
                if (std::abs(p.x - q.x) <= uv_eps &&
                    std::abs(p.y - q.y) <= uv_eps) {
                    return it->second;
                }
            }
        }
    }
    auto id = points.size();
    points.push_back(p);
    bins.emplace(k, id);
    return id;
}

Partition::Partition() {
    for (const auto& w : corners) {
        vertex(uv(w));
    }
}

// Sutherland-Hodgman against the three barycentric half spaces. Preserve
// collinear boundary knots: the adjacent polygon must use the same edges.
Polygon Partition::clip(Polygon poly) {
    if (!std::all_of(poly.begin(), poly.end(), finite)) {
        usable = false;
        return {};
    }
    Polygon out;
    for (int axis = 0; axis < 3 && !poly.empty(); ++axis) {
        out.clear();
        auto distance = [axis](UV p) {
            double d = weights(p)[axis];
            return std::abs(d) <= uv_eps ? 0. : d;
        };
        if (std::none_of(poly.begin(), poly.end(),
                         [&](UV p) { return distance(p) > 0; })) {
            return {}; // contact along a clipping line, not a region
        }
        UV a = poly.back();
        double da = distance(a);
        for (UV b : poly) {
            double db = distance(b);
            if ((da < 0) != (db < 0)) {
                // Evaluate shared edges in the same direction on either side.
                auto p = da >= 0 ? mix(a, b, da / (da - db))
                                 : mix(b, a, db / (db - da));
                if (!finite(p)) {
                    usable = false;
                    return {};
                }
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

std::optional<std::size_t>
Partition::add_parent(std::size_t face, const std::array<UV, 3>& p,
                      const std::array<double, 3>& h) {
    if (!usable) {
        return {};
    }
    if (!std::all_of(p.begin(), p.end(), finite) ||
        !std::all_of(h.begin(), h.end(),
                     [](double d) { return std::isfinite(d); })) {
        usable = false;
        return {};
    }
    const double area = determinant(p[0], p[1], p[2]);
    if (!std::isfinite(area)) {
        usable = false;
        return {};
    }
    if (!(area > 0) || clip({p[0], p[1], p[2]}).size() < 3) {
        return {};
    }
    parents.push_back({face, p, h});
    return parents.size() - 1;
}

void Partition::add(Polygon poly, std::size_t parent, std::size_t subtriangle,
                    std::uint8_t label) {
    if (!usable) {
        return;
    }
    poly = clip(std::move(poly));
    if (poly.size() < 3) {
        return;
    }
    if (!std::all_of(poly.begin(), poly.end(), in_simplex)) {
        usable = false;
        return;
    }
    const auto start = points.size();
    std::vector<std::size_t> ids;
    ids.reserve(poly.size());
    for (auto p : poly) {
        auto id = vertex(snap_to_rim(p));
        if (ids.empty() || ids.back() != id) {
            ids.push_back(id);
        }
    }
    if (ids.front() == ids.back()) {
        ids.pop_back();
    }
    long double area = 0;
    for (std::size_t i = 2; i < ids.size(); ++i) {
        area += determinant(points[ids[0]], points[ids[i - 1]], points[ids[i]]);
    }
    if (!(area > 0)) {
        // Don't leave vertices from a discarded point/line contact in the CDT.
        while (points.size() > start) {
            bins.erase(key(points.back()));
            points.pop_back();
        }
        usable = area == 0;
        return;
    }
    UV lo = points[ids[0]], hi = lo;
    for (auto id : ids) {
        auto p = points[id];
        lo = {std::min(lo.x, p.x), std::min(lo.y, p.y)};
        hi = {std::max(hi.x, p.x), std::max(hi.y, p.y)};
    }
    rings.push_back({std::move(ids), parent, subtriangle, label, lo, hi});
}

bool Partition::covers(const Ring& ring, UV p) const {
    if (p.x < ring.lo.x || p.x > ring.hi.x || p.y < ring.lo.y ||
        p.y > ring.hi.y) {
        return false;
    }
    // Test the welded boundary itself; collinear knots may be slightly bent
    // by roundoff. No area epsilon, which could lose thin painted regions.
    bool inside = false;
    UV a = points[ring.vertices.back()];
    for (auto id : ring.vertices) {
        const UV b = points[id];
        if (p.y >= std::min(a.y, b.y) && p.y <= std::max(a.y, b.y)) {
            const double side = determinant(a, b, p);
            if (side == 0 && p.x >= std::min(a.x, b.x) &&
                p.x <= std::max(a.x, b.x)) {
                return true;
            }
            if ((a.y > p.y) != (b.y > p.y) &&
                (b.y > a.y ? side > 0 : side < 0)) {
                inside = !inside;
            }
        }
        a = b;
    }
    return inside;
}

std::optional<Subdivision> Partition::triangulate() && {
    if (!usable) {
        return {};
    }
    std::vector<double> xy;
    xy.reserve(2 * points.size());
    for (auto p : points) {
        xy.push_back(p.x);
        xy.push_back(p.y);
    }
    std::vector<std::size_t> segments{0, 1, 1, 2, 2, 0};
    std::set<std::pair<std::size_t, std::size_t>> edges{{0, 1}, {1, 2}, {0, 2}};
    for (const auto& ring : rings) {
        auto a = ring.vertices.back();
        for (auto b : ring.vertices) {
            if (a != b && edges.emplace(std::minmax(a, b)).second) {
                segments.push_back(a);
                segments.push_back(b);
            }
            a = b;
        }
    }
    auto [new_points, triangles] =
        gpf::triangulate_with_new_points(xy, segments, 3, true);
    if (new_points.size() % 2 || triangles.empty() || triangles.size() % 3) {
        return {};
    }
    // GPF indices address the original points followed by the intersections,
    // in order. Don't snap or weld the converted intersections.
    for (std::size_t i = 0; i < new_points.size(); i += 2) {
        UV p{new_points[i], new_points[i + 1]};
        if (!in_simplex(p)) {
            return {};
        }
        points.push_back(p);
    }

    // Only build exact planes for parents that compete to cover a cell.
    // Reuse their coefficients for the rest of this destination face.
    std::map<std::size_t, DepthPlane> depth_planes;
    const auto depth_plane = [&](std::size_t id) -> const DepthPlane& {
        const auto& p = parents[id];
        return depth_planes.try_emplace(id, p.points, p.heights).first->second;
    };
    const auto source_key = [&](const Ring& ring) {
        return std::pair{parents[ring.parent].face, ring.subtriangle};
    };
    Subdivision s;
    s.triangles.reserve(triangles.size() / 3);
    s.labels.reserve(triangles.size() / 3);
    for (std::size_t i = 0; i < triangles.size(); i += 3) {
        Triangle t{triangles[i], triangles[i + 1], triangles[i + 2]};
        if (*std::max_element(t.begin(), t.end()) >= points.size()) {
            return {};
        }
        const UV a = points[t[0]];
        UV b = points[t[1]], c = points[t[2]];
        const double area = determinant(a, b, c);
        if (area == 0) {
            return {};
        }
        if (area < 0) {
            std::swap(t[1], t[2]);
            std::swap(b, c);
        }
        const UV centroid{(a.x + b.x + c.x) / 3, (a.y + b.y + c.y) / 3};
        // A positive-area cell can be too thin to represent its centroid as
        // an interior point. Don't mistake a rounded edge hit for coverage.
        if (!(determinant(a, b, centroid) > 0 &&
              determinant(b, c, centroid) > 0 &&
              determinant(c, a, centroid) > 0)) {
            return {};
        }
        const Ring* winner = nullptr;
        const DepthPlane* best_plane = nullptr;
        Exact best_numerator;
        ExactUV centroid_sum;
        for (const auto& ring : rings) {
            if (!covers(ring, centroid)) {
                continue;
            }
            if (!winner) {
                winner = &ring;
                continue;
            }
            if (ring.parent == winner->parent) {
                if (ring.subtriangle < winner->subtriangle) {
                    winner = &ring;
                }
                continue;
            }
            if (!best_plane) {
                centroid_sum = {dyadic(a.x) + dyadic(b.x) + dyadic(c.x),
                                dyadic(a.y) + dyadic(b.y) + dyadic(c.y)};
                best_plane = &depth_plane(winner->parent);
                best_numerator = best_plane->abs_numerator(centroid_sum);
            }
            const auto& plane = depth_plane(ring.parent);
            if (plane.area.sgn() <= 0 || best_plane->area.sgn() <= 0) {
                return {};
            }
            auto n = plane.abs_numerator(centroid_sum);
            // Both denominators are positive and the common factor 3 drops
            // out. A zero cross-difference is a genuine equal-depth tie.
            const auto order =
                (n * best_plane->area - best_numerator * plane.area).sgn();
            if (order < 0 ||
                (order == 0 && source_key(ring) < source_key(*winner))) {
                winner = &ring;
                best_plane = &plane;
                best_numerator = std::move(n);
            }
        }
        if (!winner) {
            return {}; // The rim triangulates even where no source covers it.
        }
        s.triangles.push_back(t);
        s.labels.push_back(winner->label);
    }
    s.uvs.reserve(points.size());
    for (auto p : points) {
        s.uvs.push_back(weights(p));
    }
    if (subdivision_error(s)) {
        return {};
    }
    return s;
}
} // namespace fm::paint
