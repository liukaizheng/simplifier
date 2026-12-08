#include "paint_partition.hpp"
#include "mesh_edges.hpp"
#include "paint_exact.hpp"
#include <algorithm>
#include <limits>
#include <set>
#include <unordered_map>

#include <gpf/triangulation.hpp>

namespace fm::paint {
namespace {
constexpr auto nil = std::numeric_limits<std::size_t>::max();
bool finite(UV p) { return std::isfinite(p.x) && std::isfinite(p.y); }
double determinant(UV a, UV b, UV c) {
    const double pa[]{a.x, a.y}, pb[]{b.x, b.y}, pc[]{c.x, c.y};
    return predicates::orient2d(pa, pb, pc);
}

// Reject only regions proven to have no area inside one of the three rim
// lines. In particular, having all vertices outside is not enough.
template <class Points> bool separated(const Points& p) {
    const auto all = [&](auto test) {
        return std::all_of(p.begin(), p.end(), test);
    };
    return all([](UV q) { return q.x <= 0; }) ||
           all([](UV q) { return q.y <= 0; }) || all([](UV q) {
               const double cut = 1 - q.x;
               return q.y != cut
                          ? q.y > cut
                          : (dyadic(q.x) + dyadic(q.y) - dyadic(1)).sgn() >= 0;
           });
}

Exact exact_area(UV a, UV b, UV c) {
    const auto x = dyadic(a.x), y = dyadic(a.y);
    return (dyadic(b.x) - x) * (dyadic(c.y) - y) -
           (dyadic(b.y) - y) * (dyadic(c.x) - x);
}
int winding(UV a, UV b, UV c) {
    const double d = determinant(a, b, c);
    return std::isfinite(d) && d != 0 ? (d > 0 ? 1 : -1)
                                      : exact_area(a, b, c).sgn();
}
int winding(const Polygon& poly) {
    if (poly.size() == 3) {
        return winding(poly[0], poly[1], poly[2]);
    }
    Exact area;
    for (std::size_t i = 2; i < poly.size(); ++i) {
        area += exact_area(poly[0], poly[i - 1], poly[i]);
    }
    return area.sgn();
}

// A point (x/d,y/d) with d > 0. GPF's SSI stores its numerator relative
// to the first endpoint. Add that anchor before dividing (or comparing),
// so even intersections of very distant input edges retain their low bits.
using Homogeneous = predicates::Implicit2DCache<Exact>;
Homogeneous intersection(const predicates::ImplicitPointSSI& ssi,
                         const std::vector<UV>& points) {
    const auto [ai, bi, ci, di] = ssi.data;
    const auto a = points[ai], b = points[bi], c = points[ci], d = points[di];
    const auto ax = dyadic(a.x), ay = dyadic(a.y);
    auto h = predicates::ssi_lambda<false>(ax, ay, dyadic(b.x), dyadic(b.y),
                                           dyadic(c.x), dyadic(c.y),
                                           dyadic(d.x), dyadic(d.y));
    h.x += ax * h.d;
    h.y += ay * h.d;
    if (h.d.sgn() < 0) {
        h.x.negate();
        h.y.negate();
        h.d.negate();
    }
    return h;
}
struct DomainVertex {
    std::size_t id;
    unsigned rim = 0; // bit per barycentric weight fixed by the contour
    UV approximate{};
    std::optional<Homogeneous> exact;

    const Homogeneous& coordinates() {
        if (!exact) {
            exact.emplace(Homogeneous{dyadic(approximate.x),
                                      dyadic(approximate.y), dyadic(1)});
        }
        return *exact;
    }
};

class Centroid {
    const Triangle& cell;
    std::vector<DomainVertex>& vertices;
    std::optional<Homogeneous> exact;

public:
    UV lo, hi;
    Centroid(const Triangle& t, std::vector<DomainVertex>& v)
        : cell(t), vertices(v) {
        const auto a = v[t[0]].approximate, b = v[t[1]].approximate,
                   c = v[t[2]].approximate;
        const double u = (a.x + b.x + c.x) / 3, w = (a.y + b.y + c.y) / 3;
        // The CDT domain bounds the exact coordinates by [0,1]. Allow for
        // rounding the three vertices, two adds, division, and box endpoints.
        // This is a filter, not a coverage tolerance: uncertain tests go exact.
        constexpr double error = 8 * std::numeric_limits<double>::epsilon();
        lo = {u - error, w - error};
        hi = {u + error, w + error};
    }
    const Homogeneous& coordinates() {
        if (!exact) {
            const auto& a = vertices[cell[0]].coordinates();
            const auto& b = vertices[cell[1]].coordinates();
            const auto& c = vertices[cell[2]].coordinates();
            const auto wa = b.d * c.d, wb = a.d * c.d, wc = a.d * b.d;
            exact.emplace(Homogeneous{wa * a.x + wb * b.x + wc * c.x,
                                      wa * a.y + wb * b.y + wc * c.y,
                                      dyadic(3) * a.d * wa});
        }
        return *exact;
    }
    bool below(double y) {
        if (hi.y < y) {
            return true;
        }
        if (lo.y > y) {
            return false;
        }
        const auto& h = coordinates();
        return (h.y - dyadic(y) * h.d).sgn() < 0;
    }
    int side(UV a, UV b) {
        // The determinant is affine in the query. Check its extreme values
        // on the box before evaluating it at the exact homogeneous centroid.
        const double min_x = b.y > a.y ? hi.x : lo.x;
        const double min_y = b.x < a.x ? hi.y : lo.y;
        const double lower = determinant(a, b, {min_x, min_y});
        if (std::isfinite(lower) && lower > 0) {
            return 1;
        }
        const double upper = determinant(
            a, b, {b.y > a.y ? lo.x : hi.x, b.x < a.x ? lo.y : hi.y});
        if (std::isfinite(upper) && upper < 0) {
            return -1;
        }
        const auto& h = coordinates();
        const auto ax = dyadic(a.x), ay = dyadic(a.y);
        return ((dyadic(b.x) - ax) * (h.y - ay * h.d) -
                (dyadic(b.y) - ay) * (h.x - ax * h.d))
            .sgn();
    }
};

} // namespace

std::size_t Partition::vertex(UV p) {
    auto [it, inserted] = point_ids.try_emplace({p.x, p.y}, points.size());
    if (inserted) {
        points.push_back(p);
    }
    return it->second;
}

Partition::Partition() {
    for (const auto& w : corners) {
        vertex(uv(w));
    }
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
    const auto u0 = dyadic(p[0].x), v0 = dyadic(p[0].y), h0 = dyadic(h[0]);
    const auto u1 = dyadic(p[1].x) - u0, v1 = dyadic(p[1].y) - v0;
    const auto u2 = dyadic(p[2].x) - u0, v2 = dyadic(p[2].y) - v0;
    const auto h1 = dyadic(h[1]) - h0, h2 = dyadic(h[2]) - h0;
    const auto area = u1 * v2 - u2 * v1;
    const auto du = h1 * v2 - h2 * v1, dv = u1 * h2 - u2 * h1;
    return add_projected_parent(
        face, p,
        std::make_shared<DepthPlane>(
            DepthPlane{area, du, dv, area * h0 - du * u0 - dv * v0}));
}

std::optional<std::size_t>
Partition::add_projected_parent(std::size_t face, const std::array<UV, 3>& p,
                                std::shared_ptr<const DepthPlane> depth) {
    if (!usable) {
        return {};
    }
    if (!std::all_of(p.begin(), p.end(), finite)) {
        usable = false;
        return {};
    }
    if (winding(p[0], p[1], p[2]) <= 0) {
        return {};
    }
    if (depth->denominator.sgn() <= 0) {
        usable = false; // Rounded constraints cannot create a new
                        // forward-facing layer.
        return {};
    }
    parents.push_back({face, std::move(depth)});
    return parents.size() - 1;
}

void Partition::add(Polygon poly, std::size_t parent, std::size_t subtriangle,
                    std::uint8_t label) {
    if (!usable) {
        return;
    }
    if (!std::all_of(poly.begin(), poly.end(), finite)) {
        usable = false;
        return;
    }
    if (poly.size() < 3 || separated(poly)) {
        return;
    }
    const int sign = winding(poly);
    if (sign <= 0) {
        usable = sign == 0;
        return;
    }
    std::vector<std::size_t> ids;
    ids.reserve(poly.size());
    UV lo = poly.front(), hi = lo;
    for (auto p : poly) {
        const auto id = vertex(p);
        if (ids.empty() || ids.back() != id) {
            ids.push_back(id);
        }
        lo = {std::min(lo.x, p.x), std::min(lo.y, p.y)};
        hi = {std::max(hi.x, p.x), std::max(hi.y, p.y)};
    }
    if (ids.front() == ids.back()) {
        ids.pop_back();
    }
    rings.push_back({std::move(ids), parent, subtriangle, label, lo, hi});
}

std::optional<Subdivision> Partition::triangulate() && {
    if (!usable || rings.empty()) {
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
    // triangulate_mesh returns the CDT's marked mesh, including its SSI
    // vertices. Extract the domain on that same mesh, without rebuilding it.
    gpf::triangulation::CDT cdt{xy, segments,
                                gpf::triangulate_mesh(xy, segments, true)};
    // Only the first three segments bound the domain; source rings aren't
    // holes.
    const auto faces = cdt.extract_valid_faces(3);
    if (faces.empty()) {
        return {};
    }

    std::vector<std::size_t> remap(cdt.mesh.n_vertices_capacity(), nil);
    std::vector<DomainVertex> vertices;
    Subdivision s;
    s.triangles.reserve(faces.size());
    s.labels.reserve(faces.size());
    const auto ref = [&](std::size_t id) {
        if (remap[id] == nil) {
            remap[id] = vertices.size();
            vertices.push_back({id, 0, {}, {}});
        }
        return remap[id];
    };
    for (std::size_t i = 0; i < corners.size(); ++i) {
        ref(i);
    }
    for (auto id : faces) {
        Triangle t;
        std::size_t i = 0;
        for (const auto& he : cdt.mesh.face(id).halfedges()) {
            const auto to = ref(he.to().id.idx);
            t[i++] = to;
            for (const auto mark : he.prop().mark.range()) {
                if (const auto segment = mark >> 1; segment < 3) {
                    const unsigned bit = 1u << ((segment + 2) % 3);
                    vertices[to].rim |= bit;
                    vertices[ref(he.from().id.idx)].rim |= bit;
                }
            }
        }
        s.triangles.push_back(t);
    }
    for (auto& v : vertices) {
        const auto& p = cdt.mesh.vertex_prop(gpf::VertexId{v.id}).pt;
        if (const auto explicit_id = std::get_if<std::size_t>(&p)) {
            v.approximate = points[*explicit_id];
        } else {
            const auto& h = v.exact.emplace(intersection(
                std::get<predicates::ImplicitPointSSI>(p), points));
            if (h.d.is_zero()) {
                return {};
            }
            v.approximate = {rounded_ratio(h.x, h.d), rounded_ratio(h.y, h.d)};
        }
        if (!finite(v.approximate)) {
            return {};
        }
    }

    auto covers = [&](const Ring& ring, Centroid& p) {
        if (p.hi.x < ring.lo.x || p.lo.x > ring.hi.x || p.hi.y < ring.lo.y ||
            p.lo.y > ring.hi.y) {
            return false;
        }
        // Ray parity on the actual ring (possibly with rounded edge knots).
        // A positive-area CDT cell cannot straddle a ring edge.
        bool inside = false;
        auto a = points[ring.vertices.back()];
        for (auto id : ring.vertices) {
            const auto b = points[id];
            if (a.y != b.y && p.below(a.y) != p.below(b.y)) {
                const int side = p.side(a, b);
                if (b.y > a.y ? side > 0 : side < 0) {
                    inside = !inside;
                }
            }
            a = b;
        }
        return inside;
    };
    const auto depth_plane = [&](std::size_t id) -> const DepthPlane& {
        return *parents[id].depth;
    };
    const auto source_key = [&](const Ring& ring) {
        return std::pair{parents[ring.parent].face, ring.subtriangle};
    };
    for (const auto& t : s.triangles) {
        Centroid centroid(t, vertices);
        const Ring* winner = nullptr;
        const DepthPlane* best_plane = nullptr;
        Exact best_numerator;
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
            const auto& h = centroid.coordinates();
            if (!best_plane) {
                best_plane = &depth_plane(winner->parent);
                best_numerator = best_plane->magnitude_at(h.x, h.y, h.d);
            }
            const auto& plane = depth_plane(ring.parent);
            auto n = plane.magnitude_at(h.x, h.y, h.d);
            // The common positive centroid denominator drops out.
            const auto order = (n * best_plane->denominator -
                                best_numerator * plane.denominator)
                                   .sgn();
            if (order < 0 ||
                (order == 0 && source_key(ring) < source_key(*winner))) {
                winner = &ring;
                best_plane = &plane;
                best_numerator = std::move(n);
            }
        }
        if (!winner) {
            return {}; // A genuine gap cannot be removed as a thin color.
        }
        s.labels.push_back(winner->label);
    }

    // Export only references from the domain, keeping independent vertices
    // independent. A rounded point that cannot be represented without losing
    // the topology is a numeric failure, not a reason to weld it to the rim.
    s.uvs.assign(corners.begin(), corners.end());
    s.uvs.reserve(vertices.size());
    for (std::size_t i = corners.size(); i < vertices.size(); ++i) {
        auto [u, v] = vertices[i].approximate;
        const auto rim = vertices[i].rim;
        if (rim & 2) {
            u = 0;
        }
        if (rim & 4) {
            v = 0;
        }
        if (rim & 1) {
            if (u >= v) {
                v = 1 - u;
            } else {
                u = 1 - v;
            }
        }
        const auto w = weights({u, v});
        for (std::size_t j = 0; j < w.size(); ++j) {
            if (!(w[j] >= 0 && w[j] <= 1) ||
                (w[j] == 0) != static_cast<bool>(rim & (1u << j))) {
                return {};
            }
        }
        s.uvs.push_back(w);
    }
    // Use both the robust winding of the exported UVs and Facet's own
    // validity checks. Rounding must not flip or collapse any cell.
    if (std::any_of(s.triangles.begin(), s.triangles.end(),
                    [&](Triangle t) {
                        return winding(uv(s.uvs[t[0]]), uv(s.uvs[t[1]]),
                                       uv(s.uvs[t[2]])) <= 0;
                    }) ||
        subdivision_error(s)) {
        return {};
    }
    return s;
}

namespace {
// The minimum-width strip of a convex polygon is supported by a hull edge
// and its farthest vertex. Test the whole component, not individual cells.
bool thinner_than(Polygon points, double width) {
    std::sort(points.begin(), points.end(), [](UV a, UV b) {
        return std::pair{a.x, a.y} < std::pair{b.x, b.y};
    });
    points.erase(
        std::unique(points.begin(), points.end(),
                    [](UV a, UV b) { return a.x == b.x && a.y == b.y; }),
        points.end());
    Polygon hull;
    auto half = [&](auto first, auto last) {
        const auto start = hull.size();
        for (; first != last; ++first) {
            while (hull.size() > start + 1 &&
                   winding(hull[hull.size() - 2], hull.back(), *first) <= 0) {
                hull.pop_back();
            }
            hull.push_back(*first);
        }
        hull.pop_back(); // the next half starts at this endpoint
    };
    half(points.begin(), points.end());
    half(points.rbegin(), points.rend());
    const auto width2 = dyadic(width) * dyadic(width);
    std::size_t far = 2; // non-collinear hull, CCW from the first edge
    for (std::size_t i = 0; i < hull.size(); ++i) {
        const auto a = hull[i], b = hull[(i + 1) % hull.size()];
        auto height = exact_area(a, b, hull[far]);
        // Rotating calipers: the supporting vertex advances around the hull.
        for (;;) {
            const auto next = (far + 1) % hull.size();
            auto h = exact_area(a, b, hull[next]);
            if ((h - height).sgn() < 0) {
                break;
            }
            far = next;
            height = std::move(h);
        }
        const auto dx = dyadic(b.x) - dyadic(a.x);
        const auto dy = dyadic(b.y) - dyadic(a.y);
        if ((height * height - width2 * (dx * dx + dy * dy)).sgn() < 0) {
            return true;
        }
    }
    return false;
}

struct SharedSide {
    UV a, b;
    std::uint8_t label;
};
using Direction = std::array<Exact, 2>;
int compare_direction(const Direction& a, const Direction& b) {
    return (a[0] * b[1] - a[1] * b[0]).sgn();
}

using Natural = predicates::NaturalNumber;

// Digit-by-digit square root. After each bit pair, root is the floor
// square root of the prefix and remainder is the amount above its square.
std::pair<Natural, bool> integer_root(const Natural& n) {
    Natural root, remainder;
    for (auto i = static_cast<std::uint32_t>((n.num_bits() + 1) / 2); i != 0;) {
        --i;
        remainder <<= 2;
        remainder += static_cast<Natural::digit_t>(2 * n.get_bit(2 * i + 1) +
                                                   n.get_bit(2 * i));
        const auto trial = (root << 2) + Natural::digit_t{1};
        root <<= 1;
        if (remainder >= trial) {
            remainder -= trial;
            root += Natural::digit_t{1};
        }
    }
    return {std::move(root), remainder.is_zero()};
}

std::pair<Exact, Exact> root_bounds(const Exact& squared, int bits) {
    const int unit = squared.log2() / 2 - bits;
    const int shift = squared.get_exponent() - 2 * unit;
    const auto& m = squared.get_mantissa();
    auto [floor, integral] =
        integer_root(shift >= 0 ? m << shift : m >> -shift);
    Exact lo{floor, unit, 1};
    // Floor(sqrt(x)) == floor(sqrt(floor(x))). A right shift discarded a
    // fraction because the normalized mantissa is odd, so lo is not exact.
    if (integral && shift >= 0) {
        return {lo, lo};
    }
    floor += Natural::digit_t{1};
    return {std::move(lo), Exact{floor, unit, 1}};
}

std::optional<Exact> exact_root(const Exact& squared) {
    const auto& m = squared.get_mantissa();
    const int exponent = squared.get_exponent();
    // A normalized dyadic is a rational square iff its exponent is even
    // and its odd mantissa is an integer square (necessarily 1 mod 8).
    if (exponent % 2 != 0 || m.least_significant() % 8 != 1) {
        return {};
    }
    const auto [root, integral] = integer_root(m);
    if (!integral) {
        return {};
    }
    return Exact{root, exponent / 2, 1};
}

int compare_lengths(const std::vector<Exact>& a, const std::vector<Exact>& b) {
    if (a.empty() || b.empty()) {
        return static_cast<int>(b.empty()) - static_cast<int>(a.empty());
    }
    if (a.size() == 1 && b.size() == 1) {
        return (a.front() - b.front()).sgn();
    }
    const auto enclosed_order = [&](int bits) -> std::optional<int> {
        Exact lo, hi;
        for (const auto& squared : a) {
            const auto [l, h] = root_bounds(squared, bits);
            lo += l;
            hi += h;
        }
        for (const auto& squared : b) {
            const auto [l, h] = root_bounds(squared, bits);
            lo -= h;
            hi -= l;
        }
        if (lo.sgn() > 0 || hi.sgn() < 0 || lo == hi) {
            return (hi.sgn() < 0 ? hi : lo).sgn();
        }
        return {};
    };
    constexpr int initial_bits = 56;
    if (const auto order = enclosed_order(initial_bits)) {
        return *order;
    }

    // Group radicals by rational square class without factoring. For a
    // representative r, sqrt(q) is a rational multiple of sqrt(r) iff
    // q*r is a rational square. Sum +/-sqrt(q*r) in each class; dividing
    // by sqrt(r) would recover its exact contribution to the difference.
    struct SquareClass {
        Exact representative, net;
    };
    std::vector<SquareClass> classes;
    const auto collect = [&](const Exact& q, int sign) {
        for (auto& group : classes) {
            if (q == group.representative) {
                group.net += sign > 0 ? q : -q;
                return;
            }
            if (auto coefficient = exact_root(q * group.representative)) {
                if (sign < 0) {
                    coefficient->negate();
                }
                group.net += *coefficient;
                return;
            }
        }
        classes.push_back({q, sign > 0 ? q : -q});
    };
    for (const auto& q : a) {
        collect(q, 1);
    }
    for (const auto& q : b) {
        collect(q, -1);
    }
    bool positive = false, negative = false;
    for (const auto& group : classes) {
        positive |= group.net.sgn() > 0;
        negative |= group.net.sgn() < 0;
    }
    if (!positive || !negative) {
        return static_cast<int>(positive) - static_cast<int>(negative);
    }
    // Radicals from distinct square classes are linearly independent over
    // the rationals. This difference is nonzero, so refinement terminates.
    for (int bits = 2 * initial_bits;; bits *= 2) {
        if (const auto order = enclosed_order(bits)) {
            return *order;
        }
    }
}

std::uint8_t longest_shared_boundary(const std::vector<SharedSide>& shared) {
    std::array<std::vector<Direction>, palette_size> by_label;
    for (const auto& [a, b, label] : shared) {
        auto x = dyadic(b.x) - dyadic(a.x);
        auto y = dyadic(b.y) - dyadic(a.y);
        if (x.sgn() < 0 || (x.is_zero() && y.sgn() < 0)) {
            x.negate();
            y.negate();
        }
        by_label[label].push_back({std::move(x), std::move(y)});
    }
    std::size_t best = 0;
    std::vector<Exact> best_lengths;
    for (std::size_t label = 0; label < by_label.size(); ++label) {
        auto& edges = by_label[label];
        if (edges.empty()) {
            continue;
        }
        // Same-direction lengths add as vectors. Aggregate exactly before
        // taking any square roots, so a collinear knot cannot affect the
        // total, even if the other color has no matching knot.
        std::sort(edges.begin(), edges.end(),
                  [](const Direction& a, const Direction& b) {
                      return compare_direction(a, b) > 0;
                  });
        std::vector<Exact> squared_lengths;
        for (std::size_t i = 0; i < edges.size();) {
            auto [x, y] = edges[i];
            const auto& dir = edges[i++];
            while (i < edges.size() && compare_direction(dir, edges[i]) == 0) {
                x += edges[i][0];
                y += edges[i][1];
                ++i;
            }
            squared_lengths.push_back(x * x + y * y);
        }
        if (compare_lengths(squared_lengths, best_lengths) > 0) {
            best = label; // equal totals keep the lower label
            best_lengths = std::move(squared_lengths);
        }
    }
    return static_cast<std::uint8_t>(best);
}
} // namespace

void absorb_thin_colors(Subdivision& s) {
    const auto n = s.triangles.size();
    if (std::all_of(s.labels.begin(), s.labels.end(),
                    [&](auto label) { return label == s.labels.front(); })) {
        return;
    }
    std::vector<Triangle> across(n, {nil, nil, nil});
    std::unordered_map<detail::EdgeKey, std::size_t, detail::EdgeKeyHash> open;
    for (std::size_t i = 0; i < n; ++i) {
        const auto t = s.triangles[i];
        for (std::size_t j = 0; j < 3; ++j) {
            auto [it, inserted] =
                open.emplace(detail::edge_key(t[j], t[(j + 1) % 3]), 3 * i + j);
            if (!inserted) {
                const auto twin = it->second;
                across[i][j] = twin / 3;
                across[twin / 3][twin % 3] = i;
                open.erase(it);
            }
        }
    }
    // Cell order is stable. Traverse by *current* labels, even through
    // previously visited cells: after a recolor they belong to their new
    // neighbor. An already-wide block cannot become thin by gaining cells.
    std::vector<bool> visited(n, false);
    std::vector<std::size_t> seen(n, nil), block;
    for (std::size_t seed = 0; seed < n; ++seed) {
        if (visited[seed]) {
            continue;
        }
        const auto label = s.labels[seed];
        block.assign(1, seed);
        seen[seed] = seed;
        Polygon boundary;
        std::vector<SharedSide> shared;
        for (std::size_t k = 0; k < block.size(); ++k) {
            const auto i = block[k];
            visited[i] = true;
            const auto t = s.triangles[i];
            for (std::size_t j = 0; j < 3; ++j) {
                const auto neighbor = across[i][j];
                if (neighbor != nil && s.labels[neighbor] == label) {
                    if (seen[neighbor] != seed) {
                        seen[neighbor] = seed;
                        block.push_back(neighbor);
                    }
                    continue;
                }
                const auto a = uv(s.uvs[t[j]]), b = uv(s.uvs[t[(j + 1) % 3]]);
                boundary.push_back(a);
                boundary.push_back(b);
                if (neighbor != nil) {
                    shared.push_back({a, b, s.labels[neighbor]});
                }
            }
        }
        constexpr double thin_width = 1e-12; // in destination UV only
        if (!shared.empty() && thinner_than(std::move(boundary), thin_width)) {
            const auto best = longest_shared_boundary(shared);
            for (auto i : block) {
                s.labels[i] = best;
            }
        }
    }
}
} // namespace fm::paint
