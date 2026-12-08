#include "paint_partition.hpp"
#include "geometry.hpp"
#include "paint_exact.hpp"
#include "mesh_edges.hpp"
#include "strict_internal.hpp"
#include <deque>
#include <limits>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <unordered_map>

namespace fm {
namespace {
using namespace detail;
using namespace paint;
constexpr std::size_t nil = std::numeric_limits<std::size_t>::max();
using Corners3 = std::array<Vec3, 3>;
Corners3 positions(const Mesh& m, std::size_t f) {
    const auto t = m.faces[f];
    return {m.vertices.at(t[0]), m.vertices.at(t[1]), m.vertices.at(t[2])};
}
double span(Vec3 v) {
    return std::max({std::abs(v.x), std::abs(v.y), std::abs(v.z)});
}
struct Basis {
    Corners3 p;
    Vec3 normal, du, dv;
    double scale;
    explicit Basis(Corners3 pts) : p(pts) {
        auto ab = p[1] - p[0], ac = p[2] - p[0];
        scale = std::max(span(ab), span(ac));
        ab = ab / scale;
        ac = ac / scale;
        auto n = cross(ab, ac);
        auto length = std::hypot(n.x, n.y, n.z);
        if (!(length > 0)) {
            throw std::invalid_argument("degenerate paint-transfer parent");
        }
        normal = n / length;
        du = cross(ac, normal) / length;
        dv = cross(normal, ab) / length;
    }
    UV project(Vec3 v) const {
        auto d = (v - p[0]) / scale;
        return {dot(d, du), dot(d, dv)};
    }
    Vec3 world(UV w) const {
        return p[0] + (p[1] - p[0]) * w.x + (p[2] - p[0]) * w.y;
    }
    // Closest point on the finite triangle, not a nearest vertex or centroid.
    UV closest(Vec3 q, double& d2) const {
        UV w = project(q);
        if (w.x >= 0 && w.y >= 0 && w.x + w.y <= 1) {
            const double d = dot(q - p[0], normal);
            d2 = d * d;
            return w;
        }
        d2 = std::numeric_limits<double>::infinity();
        for (int i = 0; i < 3; ++i) {
            int j = (i + 1) % 3;
            Vec3 e = p[j] - p[i], v = q - p[i];
            double t = std::clamp(dot(v, e) / norm2(e), 0., 1.);
            double dist = norm2(v - e * t);
            if (dist < d2) {
                d2 = dist;
                w = mix(uv(corners[i]), uv(corners[j]), t);
            }
        }
        return w;
    }
};

// A cut is measured from the nearer endpoint of a canonically directed
// source edge. In particular, 1 - t need not round to the far endpoint when
// a real cut lies very close to it.
struct Cut {
    bool from_high;
    double distance;
    bool operator==(const Cut&) const = default;
    bool operator<(Cut other) const {
        if (from_high != other.from_high) {
            return !from_high;
        }
        return from_high ? distance > other.distance
                         : distance < other.distance;
    }
    bool interior() const { return distance > 0 && distance <= .5; }
};
struct SourceSide {
    int low, high;
    SourceSide(Triangle t, int opposite)
        : low((opposite + 1) % 3), high((opposite + 2) % 3) {
        if (t[low] > t[high]) {
            std::swap(low, high);
        }
    }
    EdgeKey key(Triangle t) const { return {t[low], t[high]}; }
    Cut parameter(const Weights& w) const {
        if (w[high] <= w[low]) {
            return {false, w[high]};
        }
        return {w[low] != .5, w[low]};
    }
};

struct SourceBoundary {
    std::vector<std::size_t> next;
    std::vector<int> side; // index of the opposite corner; -1 for interior
};
std::optional<SourceBoundary> source_boundary(const Subdivision& s) {
    // Unpaired directed edges form paths between the three ordered corners.
    // A small (even nonzero) weight is not evidence of a boundary vertex.
    std::unordered_map<EdgeKey, std::size_t, EdgeKeyHash> open;
    for (auto t : s.triangles) {
        for (int i = 0; i < 3; ++i) {
            const auto a = t[i], b = t[(i + 1) % 3];
            if (auto [it, inserted] = open.emplace(edge_key(a, b), a);
                !inserted) {
                open.erase(it);
            }
        }
    }
    SourceBoundary result{std::vector<std::size_t>(s.uvs.size(), nil),
                          std::vector<int>(s.uvs.size(), -1)};
    for (const auto& [edge, a] : open) {
        if (result.next[a] != nil) {
            return {};
        }
        result.next[a] = a == edge.first ? edge.second : edge.first;
    }
    std::size_t visited = 0;
    for (std::size_t a = 0; a < 3; ++a) {
        const auto end = (a + 1) % 3;
        result.side[a] = static_cast<int>((a + 2) % 3);
        ++visited;
        for (auto v = result.next[a]; v != end; v = result.next[v]) {
            if (v == nil || v < 3 || result.side[v] != -1) {
                return {};
            }
            result.side[v] = result.side[a];
            ++visited;
        }
    }
    if (visited != open.size()) {
        return {};
    }
    return result;
}

using Exact3 = std::array<Exact, 3>;
Exact3 difference(Vec3 a, Vec3 b) {
    return {dyadic(a.x) - dyadic(b.x), dyadic(a.y) - dyadic(b.y),
            dyadic(a.z) - dyadic(b.z)};
}
Exact3 exact_cross(const Exact3& a, const Exact3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]};
}
Exact exact_dot(const Exact3& a, const Exact3& b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

// One destination face's projection cache. Exact numerators let us recognize
// a true projected rim hit (including shared corners) before choosing its UV.
// The constraints themselves still enter the CDT as doubles.
class Projection {
    using Numerators = std::array<Exact, 2>;

public:
    struct Point {
        Numerators n;
        UV uv;
        std::size_t id;
        bool coarse_rounding;
        std::optional<Numerators> rounded;

        const Numerators& rounded_n() const { return rounded ? *rounded : n; }
    };
    using Face = std::array<const Point*, 3>;

private:
    struct Layer {
        std::size_t source;
        std::shared_ptr<const DepthPlane> depth;
    };
    struct PaintRing {
        std::vector<const Point*> points;
        std::size_t layer, subtriangle;
        std::uint8_t label;
        bool adjusted;
    };
    struct Contribution {
        std::size_t layer;
        std::uint8_t label;
        std::ptrdiff_t winding;
    };
    struct Sweep {
        std::array<Numerators, 4> corners; // exact a,b then rounded b,a
        unsigned domain_parts;
        bool moves_coarse_edge;
        std::ptrdiff_t winding = 0;
        std::vector<Contribution> changes;
    };
    const Basis& dst;
    const Mesh& src;
    Exact3 ab, ac, normal, du, dv;
    Exact denominator;
    std::deque<Point>
        projected_points; // Keep exact ring points for validation.
    std::vector<Layer> layers;
    std::vector<PaintRing> paint_rings;
    std::unordered_map<EdgeKey, Sweep, EdgeKeyHash> in_domain_sweeps;

    const Point* point(Numerators n) {
        UV p{rounded_ratio(n[0], denominator),
             rounded_ratio(n[1], denominator)};
        if ((denominator - n[0] - n[1]).is_zero()) {
            // On the diagonal, round the larger coordinate first so its
            // complement on the unit rim is exactly representable.
            if (p.x >= p.y) {
                p.y = 1 - p.x;
            } else {
                p.x = 1 - p.y;
            }
        }
        // Inexact exterior coordinates can have coarser spacing than any
        // coordinate in the unit target. Even a very small discarded offset
        // can define the entire position of a line between distant points.
        bool coarse_rounding = false;
        std::optional<Numerators> rounded;
        if (std::isfinite(p.x) && std::isfinite(p.y)) {
            Numerators r{dyadic(p.x) * denominator, dyadic(p.y) * denominator};
            if (r != n) {
                for (int i = 0; i < 2; ++i) {
                    const auto magnitude = n[i].sgn() < 0 ? -n[i] : n[i];
                    coarse_rounding |=
                        r[i] != n[i] && (magnitude - denominator).sgn() > 0;
                }
                rounded.emplace(std::move(r));
            }
        }
        projected_points.push_back({std::move(n), p, projected_points.size(),
                                    coarse_rounding, std::move(rounded)});
        return &projected_points.back();
    }

public:
    Projection(const Basis& dst, const Mesh& src) : dst(dst), src(src) {
        ab = difference(dst.p[1], dst.p[0]);
        ac = difference(dst.p[2], dst.p[0]);
        normal = exact_cross(ab, ac);
        denominator = exact_dot(normal, normal);
        du = exact_cross(ac, normal);
        dv = exact_cross(normal, ab);
    }
    const Point* vertex(std::size_t id) {
        auto [it, inserted] = vertices.try_emplace(id);
        if (inserted) {
            const auto d = difference(src.vertices[id], dst.p[0]);
            it->second = point({exact_dot(d, du), exact_dot(d, dv)});
        }
        return it->second;
    }
    const Point* piece_vertex(const Face& face, const Weights& w) {
        const auto a = dyadic(w[1]), b = dyadic(w[2]);
        Numerators n;
        for (int j = 0; j < 2; ++j) {
            const auto& origin = face[0]->n[j];
            n[j] = origin + a * (face[1]->n[j] - origin) +
                   b * (face[2]->n[j] - origin);
        }
        return point(std::move(n));
    }
    const std::vector<const Point*>& edge(EdgeKey key,
                                          const std::vector<Cut>& cuts) {
        auto [it, inserted] = edges.try_emplace(key);
        auto& projected = it->second;
        if (inserted) {
            const auto& a = vertex(key.first)->n;
            const auto& b = vertex(key.second)->n;
            projected.reserve(cuts.size());
            for (auto cut : cuts) {
                const auto& u = cut.from_high ? b : a;
                const auto& v = cut.from_high ? a : b;
                const auto t = dyadic(cut.distance);
                projected.push_back(point(
                    {u[0] + t * (v[0] - u[0]), u[1] + t * (v[1] - u[1])}));
            }
        }
        return projected;
    }

    bool preserves_constraint(const Point& a, const Point& b) const {
        if ((!a.coarse_rounding && !b.coarse_rounding) || a.n == b.n) {
            return true;
        }
        if (!(std::isfinite(a.uv.x) && std::isfinite(a.uv.y) &&
              std::isfinite(b.uv.x) && std::isfinite(b.uv.y))) {
            return false;
        }
        const auto &ra = a.rounded_n(), &rb = b.rounded_n();
        // An edge staying entirely on the same exterior side cannot change
        // an interior color. Do not construct any clipped input vertices.
        for (int j = 0; j < 2; ++j) {
            if (a.n[j].sgn() <= 0 && b.n[j].sgn() <= 0 && ra[j].sgn() <= 0 &&
                rb[j].sgn() <= 0) {
                return true;
            }
        }
        const auto beyond_diagonal = [&](const Numerators& p) {
            return (p[0] + p[1] - denominator).sgn() >= 0;
        };
        if (beyond_diagonal(a.n) && beyond_diagonal(b.n) &&
            beyond_diagonal(ra) && beyond_diagonal(rb)) {
            return true;
        }

        // A directed line is an affine form on the target, determined by
        // its values at the three corners. If rounding stays on the same
        // side throughout the interior or preserves the line itself, it
        // cannot displace the boundary there. Corner signs alone are not
        // sufficient when a line crosses the interior before and after.
        const auto f = line_at_corners(a.n, b.n), g = line_at_corners(ra, rb);
        const auto interior_side = [](const Exact3& values) {
            int side = 0;
            for (const auto& v : values) {
                if (v.sgn() == 0) {
                    continue;
                }
                if (side != 0 && side != v.sgn()) {
                    return 0;
                }
                side = v.sgn();
            }
            return side;
        };
        if (const int side = interior_side(f);
            side && side == interior_side(g)) {
            return true;
        }
        for (std::size_t i = 0; i < f.size(); ++i) {
            if (f[i].sgn() != 0) {
                if (f[i].sgn() != g[i].sgn()) {
                    return false;
                }
                for (std::size_t j = 0; j < f.size(); ++j) {
                    if (f[j] * g[i] != g[j] * f[i]) {
                        return false;
                    }
                }
                return true;
            }
        }
        return false;
    }

    std::shared_ptr<const DepthPlane> depth_plane(Triangle t) const {
        const auto a = src.vertices[t[0]];
        const auto m = exact_cross(difference(src.vertices[t[1]], a),
                                   difference(src.vertices[t[2]], a));
        // Intersect dst.p[0] + u*ab + v*ac + height*normal with the
        // original source plane. The normal's length is common to every
        // layer, so height suffices without normalizing or rounding it.
        return std::make_shared<DepthPlane>(DepthPlane{
            exact_dot(m, normal), -exact_dot(m, ab), -exact_dot(m, ac),
            exact_dot(m, difference(a, dst.p[0]))});
    }

    // The layer order is the same as Partition's accepted parent order.
    void add_layer(std::size_t source,
                   std::shared_ptr<const DepthPlane> depth) {
        layers.push_back({source, std::move(depth)});
    }

    bool track_ring(std::vector<const Point*> ring, const Face& core,
                    std::size_t layer, std::size_t subtriangle,
                    std::uint8_t label) {
        bool adjusted = false;
        for (const auto* point : ring) {
            if (!(std::isfinite(point->uv.x) && std::isfinite(point->uv.y))) {
                return false;
            }
            adjusted |= point->rounded.has_value();
        }
        if (adjusted && !track_adjustment(ring, core, layer, label)) {
            return false;
        }
        paint_rings.push_back(
            {std::move(ring), layer, subtriangle, label, adjusted});
        return true;
    }

private:
    bool track_adjustment(std::span<const Point* const> ring, const Face& core,
                          std::size_t layer, std::uint8_t label) {
        // For a split ring, rule out a rounded fold: the fan about the
        // original three vertices' rounded centroid must have no negative
        // triangles. Then an accepted ring contributes nonnegative winding
        // everywhere, just like an ordinary non-reversed triangle.
        std::optional<Numerators> centroid_sum;
        if (ring.size() > 3) {
            const auto &a = core[0]->rounded_n(), &b = core[1]->rounded_n(),
                       &c = core[2]->rounded_n();
            centroid_sum.emplace(
                Numerators{a[0] + b[0] + c[0], a[1] + b[1] + c[1]});
        }
        const auto three = dyadic(3);
        auto* a = ring.back();
        for (const auto* b : ring) {
            if (centroid_sum) {
                const auto &u = a->rounded_n(), &v = b->rounded_n();
                const auto area =
                    (v[0] - u[0]) * ((*centroid_sum)[1] - three * u[1]) -
                    (v[1] - u[1]) * ((*centroid_sum)[0] - three * u[0]);
                if (area.sgn() < 0) {
                    return false;
                }
            }
            track_sweep(*a, *b, layer, label);
            a = b;
        }
        return true;
    }

public:
    bool preserves_projection() const {
        for (const auto& entry : in_domain_sweeps) {
            const auto& sweep = entry.second;
            // The winding changes of reverse edge sweeps cancel. This
            // proves coverage, but not that a moved coarse color edge is
            // invisible. Conversely, nonzero winding can just add/remove
            // a hidden layer, without changing the union or visible paint.
            if (sweep.winding == 0 && !sweep.moves_coarse_edge) {
                continue;
            }
            const auto& p = sweep.corners;
            if (((sweep.domain_parts & 1) &&
                 !same_visible_paint(p[0], p[1], p[2])) ||
                ((sweep.domain_parts & 2) &&
                 !same_visible_paint(p[0], p[2], p[3]))) {
                return false;
            }
        }
        return true;
    }

private:
    struct Location {
        Numerators n;
        Exact divisor; // positive: n/divisor in the same units as Point::n
    };

    using Line = Exact3;
    struct Corner {
        Location point;
        std::size_t
            incoming; // support line of the edge from the preceding corner
    };
    using Region = std::vector<Corner>;
    using Candidates = std::vector<const PaintRing*>;

    static Line through(const Numerators& a, const Numerators& b) {
        const auto dx = b[0] - a[0], dy = b[1] - a[1];
        return {-dy, dx, dy * a[0] - dx * a[1]};
    }
    static int side(const Line& line, const Location& p) {
        return (line[0] * p.n[0] + line[1] * p.n[1] + line[2] * p.divisor)
            .sgn();
    }
    static Location crossing(const Line& a, const Line& b) {
        // Intersect the original support lines; recursively interpolating
        // homogeneous vertices would grow their common factors at each cut.
        auto [x, y, d] = exact_cross(a, b);
        if (d.sgn() < 0) {
            x.negate();
            y.negate();
            d.negate();
        }
        return {{std::move(x), std::move(y)}, std::move(d)};
    }
    static Region clip_region(const Region& region,
                              const std::vector<Line>& lines, std::size_t cut,
                              int direction) {
        Region out;
        const auto& line = lines[cut];
        int a = direction * side(line, region.back().point);
        for (const auto& corner : region) {
            const int b = direction * side(line, corner.point);
            if (a * b < 0) {
                out.push_back({crossing(lines[corner.incoming], line),
                               a < 0 ? cut : corner.incoming});
            }
            if (b >= 0) {
                out.push_back(
                    {corner.point, a < 0 && b == 0 ? cut : corner.incoming});
            }
            a = b;
        }
        return out;
    }
    static void split_regions(std::vector<Region>& regions,
                              std::vector<Line>& lines, Line line) {
        const auto cut = lines.size();
        lines.push_back(std::move(line));
        const auto count = regions.size();
        for (std::size_t i = 0; i < count; ++i) {
            bool positive = false, negative = false;
            for (const auto& c : regions[i]) {
                const int s = side(lines[cut], c.point);
                positive |= s > 0;
                negative |= s < 0;
                if (positive && negative) {
                    break;
                }
            }
            if (positive && negative) {
                auto other = clip_region(regions[i], lines, cut, -1);
                regions[i] = clip_region(regions[i], lines, cut, 1);
                regions.push_back(std::move(other));
            }
        }
        if (regions.size() == count) {
            lines.pop_back(); // No region needs this support line.
        }
    }
    static Location interior_probe(const Region& region) {
        // Inhomogeneously this is a positive weighted mean of the corners.
        Location p{};
        for (const auto& c : region) {
            p.n[0] += c.point.n[0];
            p.n[1] += c.point.n[1];
            p.divisor += c.point.divisor;
        }
        return p;
    }
    static bool bounds_overlap(const PaintRing& ring, const Region& region) {
        for (int axis = 0; axis < 2; ++axis) {
            auto* lo = &ring.points.front()->n[axis];
            auto* hi = lo;
            for (const auto* point : ring.points) {
                for (const auto* n : {&point->n, &point->rounded_n()}) {
                    const auto& v = (*n)[axis];
                    if ((v - *lo).sgn() < 0) {
                        lo = &v;
                    }
                    if ((v - *hi).sgn() > 0) {
                        hi = &v;
                    }
                }
            }
            const auto outside = [&](const Exact& bound, int sign) {
                return std::all_of(
                    region.begin(), region.end(), [&](const Corner& c) {
                        return sign *
                                   (c.point.n[axis] - bound * c.point.divisor)
                                       .sgn() <=
                               0;
                    });
            };
            if (outside(*lo, 1) || outside(*hi, -1)) {
                return false;
            }
        }
        return true;
    }
    static const Numerators& coordinates(const Point* p, bool rounded) {
        return rounded ? p->rounded_n() : p->n;
    }
    static bool covers(const PaintRing& ring, const Location& p, bool rounded) {
        bool inside = false;
        auto* a = &coordinates(ring.points.back(), rounded);
        bool a_above = ((*a)[1] * p.divisor - p.n[1]).sgn() > 0;
        for (const auto* point : ring.points) {
            const auto& b = coordinates(point, rounded);
            const bool b_above = (b[1] * p.divisor - p.n[1]).sgn() > 0;
            if (a_above != b_above &&
                (b_above ? 1 : -1) * side(through(*a, b), p) > 0) {
                inside = !inside;
            }
            a = &b;
            a_above = b_above;
        }
        return inside;
    }
    std::uint8_t visible_label(const Candidates& state,
                               const Location& p) const {
        const auto w = p.divisor * denominator;
        const auto key = [&](const PaintRing* ring) {
            return std::pair{layers[ring->layer].source, ring->subtriangle};
        };
        const auto depth = [&](const PaintRing* ring) -> const DepthPlane& {
            return *layers[ring->layer].depth;
        };
        auto* winner = state.front();
        auto distance = depth(winner).magnitude_at(p.n[0], p.n[1], w);
        for (std::size_t i = 1; i < state.size(); ++i) {
            auto* ring = state[i];
            auto n = depth(ring).magnitude_at(p.n[0], p.n[1], w);
            const int order = (n * depth(winner).denominator -
                               distance * depth(ring).denominator)
                                  .sgn();
            if (order < 0 || (order == 0 && key(ring) < key(winner))) {
                winner = ring;
                distance = std::move(n);
            }
        }
        return winner->label;
    }
    bool same_visible_cell(const Region& cell, const Candidates& nearby,
                           std::vector<Line>& lines) const {
        const auto probe = interior_probe(cell);
        Candidates before, after;
        for (const auto* ring : nearby) {
            const bool original = covers(*ring, probe, false);
            if (original) {
                before.push_back(ring);
            }
            if (ring->adjusted ? covers(*ring, probe, true) : original) {
                after.push_back(ring);
            }
        }
        if (before.empty() || after.empty()) {
            return false;
        }
        const auto label = before.front()->label;
        const auto all_one_label = [&](const Candidates& state) {
            return std::all_of(state.begin(), state.end(),
                               [label](const PaintRing* ring) {
                                   return ring->label == label;
                               });
        };
        if (before == after ||
            (all_one_label(before) && all_one_label(after))) {
            return true;
        }

        // Coverage is constant on this open cell. Absolute depth order can
        // only change where signed heights are equal or are negatives.
        std::vector<std::size_t> sources;
        for (const auto* state : {&before, &after}) {
            for (const auto* ring : *state) {
                sources.push_back(ring->layer);
            }
        }
        std::sort(sources.begin(), sources.end());
        sources.erase(std::unique(sources.begin(), sources.end()),
                      sources.end());
        std::vector<Region> rankings{cell};
        const auto geometry_lines = lines.size();
        for (std::size_t i = 0; i < sources.size(); ++i) {
            const auto& a = *layers[sources[i]].depth;
            for (std::size_t j = i + 1; j < sources.size(); ++j) {
                const auto& b = *layers[sources[j]].depth;
                const auto ax = a.du * b.denominator, bx = b.du * a.denominator;
                const auto ay = a.dv * b.denominator, by = b.dv * a.denominator;
                const auto az = a.intercept * b.denominator;
                const auto bz = b.intercept * a.denominator;
                split_regions(rankings, lines,
                              {ax - bx, ay - by, (az - bz) * denominator});
                split_regions(rankings, lines,
                              {ax + bx, ay + by, (az + bz) * denominator});
            }
        }
        lines.resize(geometry_lines);
        const auto agrees = [&](const Location& p) {
            return visible_label(before, p) == visible_label(after, p);
        };
        for (const auto& region : rankings) {
            if (!agrees(interior_probe(region))) {
                return false;
            }
            // Also certify the depth ties on edges and at their junctions.
            auto* a = &region.back().point;
            for (const auto& c : region) {
                const auto& b = c.point;
                if (!agrees(b) || !agrees({{a->n[0] + b.n[0], a->n[1] + b.n[1]},
                                           a->divisor + b.divisor})) {
                    return false;
                }
                a = &b;
            }
        }
        return true;
    }
    bool same_visible_paint(const Numerators& a, const Numerators& b,
                            const Numerators& c) const {
        // Validation only, restricted to an ambiguous swept part. These
        // exact cells and depth lines do not enter the CDT or the output.
        const auto one = dyadic(1);
        std::vector<Line> lines{through(c, a),
                                through(a, b),
                                through(b, c),
                                Line{one, Exact{}, Exact{}},
                                Line{Exact{}, one, Exact{}},
                                Line{-one, -one, denominator}};
        Region region{{{a, one}, 0}, {{b, one}, 1}, {{c, one}, 2}};
        for (std::size_t rim = 3; rim < 6; ++rim) {
            region = clip_region(region, lines, rim, 1);
        }
        Candidates nearby;
        for (const auto& ring : paint_rings) {
            if (bounds_overlap(ring, region)) {
                nearby.push_back(&ring);
            }
        }
        std::vector<Region> cells;
        cells.push_back(std::move(region));
        for (const auto* ring : nearby) {
            for (bool rounded : {false, true}) {
                if (rounded && !ring->adjusted) {
                    break;
                }
                auto* u = &coordinates(ring->points.back(), rounded);
                for (const auto* point : ring->points) {
                    const auto& v = coordinates(point, rounded);
                    split_regions(cells, lines, through(*u, v));
                    u = &v;
                }
            }
        }
        return std::all_of(cells.begin(), cells.end(), [&](const Region& cell) {
            return same_visible_cell(cell, nearby, lines);
        });
    }

    Exact3 line_at_corners(const Numerators& a, const Numerators& b) const {
        const auto dx = b[0] - a[0], dy = b[1] - a[1];
        const auto origin = dy * a[0] - dx * a[1];
        return {origin, origin - dy * denominator, origin + dx * denominator};
    }

    bool meets_open_target(const Numerators& a, const Numerators& b,
                           const Numerators& c) const {
        const auto area =
            (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        const int sign = area.sgn();
        if (sign == 0) {
            return false;
        }
        // Separating axes of the two triangles. Touching along a line or
        // point does not give a positive-area sweep, and this test needs
        // no new intersection points.
        for (int i = 0; i < 2; ++i) {
            if (a[i].sgn() <= 0 && b[i].sgn() <= 0 && c[i].sgn() <= 0) {
                return false;
            }
        }
        const auto beyond_diagonal = [&](const Numerators& p) {
            return (p[0] + p[1] - denominator).sgn() >= 0;
        };
        if (beyond_diagonal(a) && beyond_diagonal(b) && beyond_diagonal(c)) {
            return false;
        }
        const auto separates = [&](const Numerators& u, const Numerators& v) {
            const auto side = line_at_corners(u, v);
            return std::all_of(side.begin(), side.end(), [&](const Exact& s) {
                return sign * s.sgn() <= 0;
            });
        };
        return !(separates(a, b) || separates(b, c) || separates(c, a));
    }

    void track_sweep(const Point& a, const Point& b, std::size_t layer,
                     std::uint8_t label) {
        if ((!a.rounded && !b.rounded) || a.id == b.id) {
            return;
        }
        const auto key = edge_key(a.id, b.id);
        const int direction = a.id < b.id ? 1 : -1;
        auto it = in_domain_sweeps.find(key);
        if (it == in_domain_sweeps.end()) {
            // Use the same diagonal for both directions of an edge sweep.
            const auto &p = direction > 0 ? a : b, &q = direction > 0 ? b : a;
            unsigned parts = meets_open_target(p.n, q.n, q.rounded_n()) ? 1 : 0;
            parts |=
                meets_open_target(p.n, q.rounded_n(), p.rounded_n()) ? 2 : 0;
            if (!parts) {
                return;
            }
            it = in_domain_sweeps
                     .emplace(key,
                              Sweep{{p.n, q.n, q.rounded_n(), p.rounded_n()},
                                    parts,
                                    !preserves_constraint(p, q),
                                    0,
                                    {}})
                     .first;
        }
        auto& sweep = it->second;
        sweep.winding += direction;
        // Reverse sweeps from the same parent and color cancel even when
        // their support line moves: neither the paint nor the depth changes.
        auto pos = std::find_if(sweep.changes.begin(), sweep.changes.end(),
                                [&](const Contribution& c) {
                                    return c.layer == layer && c.label == label;
                                });
        if (pos == sweep.changes.end()) {
            sweep.changes.push_back({layer, label, direction});
        } else {
            pos->winding += direction;
            if (!pos->winding) {
                sweep.changes.erase(pos);
            }
        }
        if (sweep.changes.empty()) {
            in_domain_sweeps.erase(it);
        }
    }

    std::unordered_map<std::size_t, const Point*> vertices;
    std::unordered_map<EdgeKey, std::vector<const Point*>, EdgeKeyHash> edges;
};

struct Surface {
    const FacetProject& src;
    std::vector<Triangle> adj;
    std::vector<std::size_t> seen;
    // A painter subdivision is conforming INSIDE a parent, but two parent
    // faces can have completely different paint knots along their shared edge.
    std::vector<std::optional<SourceBoundary>> boundaries;
    std::unordered_map<EdgeKey, std::vector<Cut>, EdgeKeyHash> knots;
    explicit Surface(const FacetProject& p)
        : src(p), adj(p.mesh.faces.size(), {nil, nil, nil}),
          seen(adj.size(), nil) {
        const auto& m = p.mesh;
        Edges(m).groups([&](const Side* edge, std::size_t count) {
            if (count != 2) {
                return;
            }
            std::size_t h = edge[0].h, k = edge[1].h;
            if (m.faces[h / 3][h % 3] != m.faces[k / 3][k % 3]) {
                adj[h / 3][h % 3] = k / 3;
                adj[k / 3][k % 3] = h / 3;
            }
        });
        boundaries.reserve(src.details.size());
        for (const auto& s : src.details) {
            boundaries.push_back(source_boundary(s));
        }
        for (std::size_t f = 0; f < adj.size(); ++f) {
            const auto id = m.face_paint[f];
            if (id < palette_size || !boundaries[id - palette_size]) {
                continue;
            }
            const auto t = m.faces[f];
            const auto& s = src.details[id - palette_size];
            const auto& boundary = *boundaries[id - palette_size];
            for (std::size_t i = 3; i < s.uvs.size(); ++i) {
                if (boundary.side[i] < 0) {
                    continue;
                }
                const SourceSide side(t, boundary.side[i]);
                const auto cut = side.parameter(s.uvs[i]);
                if (cut.interior()) {
                    knots[side.key(t)].push_back(cut);
                }
            }
        }
        for (auto& item : knots) {
            auto& v = item.second;
            std::sort(v.begin(), v.end());
            v.erase(std::unique(v.begin(), v.end()), v.end());
        }
    }
    // Start on the actual surviving source face. Walk only paired sides in a
    // local window, and never continue through a back-facing fold. In
    // particular a coincident/disconnected sheet is not a candidate even at
    // distance zero.
    std::vector<std::size_t> chart(const Basis& dst, std::size_t seed,
                                   std::size_t stamp) {
        const auto& m = src.mesh;
        Vec3 lo = dst.p[0], hi = lo;
        auto extend = [&](Vec3 v) {
            lo = {std::min(lo.x, v.x), std::min(lo.y, v.y),
                  std::min(lo.z, v.z)};
            hi = {std::max(hi.x, v.x), std::max(hi.y, v.y),
                  std::max(hi.z, v.z)};
        };
        for (auto v : dst.p) {
            extend(v);
        }
        for (auto v : positions(m, seed)) {
            extend(v);
        }
        double pad = dst.scale * .25;
        lo = lo - Vec3{pad, pad, pad};
        hi = hi + Vec3{pad, pad, pad};
        std::vector<std::size_t> work{seed}, patch;
        seen[seed] = stamp;
        for (std::size_t k = 0; k < work.size(); ++k) {
            std::size_t f = work[k];
            auto [a, b, c] = positions(m, f);
            if (std::max({a.x, b.x, c.x}) < lo.x ||
                std::min({a.x, b.x, c.x}) > hi.x ||
                std::max({a.y, b.y, c.y}) < lo.y ||
                std::min({a.y, b.y, c.y}) > hi.y ||
                std::max({a.z, b.z, c.z}) < lo.z ||
                std::min({a.z, b.z, c.z}) > hi.z) {
                continue;
            }
            if (dot(cross(b - a, c - a), dst.normal) > 0) {
                patch.push_back(f);
            } else if (f != seed) {
                continue;
            }
            for (std::size_t n : adj[f]) {
                if (n != nil && seen[n] != stamp) {
                    seen[n] = stamp;
                    work.push_back(n);
                }
            }
        }
        if (patch.empty()) {
            patch.push_back(seed);
        }
        return patch;
    }
    struct EdgeCuts {
        SourceSide side;
        std::span<const Cut> params;
        std::span<const Projection::Point* const> projected;
    };
    static bool piece(Partition& out, Projection& projection, Triangle t,
                      std::span<const Weights> w,
                      std::span<const Projection::Point* const> p,
                      const SourceBoundary* boundary,
                      const std::array<EdgeCuts, 3>& edges, std::size_t parent,
                      std::size_t subtriangle, std::uint8_t label) {
        std::vector<const Projection::Point*> ring;
        ring.reserve(3);
        for (int i = 0; i < 3; ++i) {
            const auto a = t[i], b = t[(i + 1) % 3];
            ring.push_back(p[a]);
            if (boundary && boundary->next[a] != b) {
                continue;
            }
            const int axis = boundary ? boundary->side[a] : (i + 2) % 3;
            const auto& edge = edges[axis];
            if (edge.params.empty()) {
                continue;
            }
            const auto start = edge.side.parameter(w[a]);
            const auto end = edge.side.parameter(w[b]);
            const bool forward = (axis + 1) % 3 == edge.side.low;
            if (forward ? !(start < end) : !(end < start)) {
                return false; // The source boundary cannot be represented.
            }
            const auto first = std::upper_bound(
                edge.params.begin(), edge.params.end(), forward ? start : end);
            const auto last = std::lower_bound(first, edge.params.end(),
                                               forward ? end : start);
            auto u = edge.projected.begin() + (first - edge.params.begin());
            auto v = edge.projected.begin() + (last - edge.params.begin());
            if (forward) {
                while (u != v) {
                    ring.push_back(*u++);
                }
            } else {
                while (v != u) {
                    ring.push_back(*--v);
                }
            }
        }
        Polygon poly;
        poly.reserve(ring.size());
        for (auto* point : ring) {
            poly.push_back(point->uv);
        }
        if (!projection.track_ring(std::move(ring), {p[t[0]], p[t[1]], p[t[2]]},
                                   parent, subtriangle, label)) {
            return false;
        }
        out.add(std::move(poly), parent, subtriangle, label);
        return true;
    }
    bool overlay(Partition& out, Projection& projection, std::size_t f) const {
        const auto t = src.mesh.faces[f];
        const Projection::Face p{projection.vertex(t[0]),
                                 projection.vertex(t[1]),
                                 projection.vertex(t[2])};
        auto depth = projection.depth_plane(t);
        auto parent =
            out.add_projected_parent(f, {p[0]->uv, p[1]->uv, p[2]->uv}, depth);
        if (!parent) {
            // A rounded area test must not discard a contributing parent.
            // For accepted parents, piece() checks the actual split edges.
            for (int i = 0; i < 3; ++i) {
                if (!projection.preserves_constraint(*p[i], *p[(i + 1) % 3])) {
                    return false;
                }
            }
            return true;
        }
        projection.add_layer(f, std::move(depth));
        const auto edge_cuts = [&](int axis) -> EdgeCuts {
            const SourceSide side(t, axis);
            const auto key = side.key(t);
            if (auto it = knots.find(key); it != knots.end()) {
                return {side, it->second, projection.edge(key, it->second)};
            }
            return {side, {}, {}};
        };
        const std::array edges{edge_cuts(0), edge_cuts(1), edge_cuts(2)};
        const auto id = src.mesh.face_paint[f];
        if (id < palette_size) {
            return piece(out, projection, {0, 1, 2}, corners, p, nullptr, edges,
                         *parent, 0, static_cast<std::uint8_t>(id));
        }
        const auto& s = src.details[id - palette_size];
        const auto& boundary = boundaries[id - palette_size];
        if (!boundary) {
            return false;
        }
        std::vector<const Projection::Point*> projected(p.begin(), p.end());
        projected.reserve(s.uvs.size());
        for (std::size_t i = 3; i < s.uvs.size(); ++i) {
            if (boundary->side[i] < 0) {
                projected.push_back(projection.piece_vertex(p, s.uvs[i]));
            } else {
                const auto& edge = edges[boundary->side[i]];
                const auto cut = edge.side.parameter(s.uvs[i]);
                if (!cut.interior()) {
                    return false;
                }
                const auto it = std::lower_bound(edge.params.begin(),
                                                 edge.params.end(), cut);
                projected.push_back(edge.projected[it - edge.params.begin()]);
            }
        }
        // The outer edges of these pieces already submit the parent's sides
        // with their shared knots. Do not also insert unsplit copies of them.
        for (std::size_t i = 0; i < s.triangles.size(); ++i) {
            if (!piece(out, projection, s.triangles[i], s.uvs, projected,
                       &*boundary, edges, *parent, i, s.labels[i])) {
                return false;
            }
        }
        return true;
    }
    std::uint8_t label_at(std::size_t f, UV p) const {
        std::size_t id = src.mesh.face_paint[f];
        if (id < palette_size) {
            return static_cast<std::uint8_t>(id);
        }
        const auto& s = src.details[id - palette_size];
        double best = -std::numeric_limits<double>::infinity();
        std::uint8_t label = s.labels[0];
        for (std::size_t i = 0; i < s.triangles.size(); ++i) {
            auto t = s.triangles[i];
            auto a = uv(s.uvs[t[0]]), b = uv(s.uvs[t[1]]), c = uv(s.uvs[t[2]]);
            double side =
                std::min({orient(a, b, p), orient(b, c, p), orient(c, a, p)});
            if (side >= 0) {
                return s.labels[i];
            }
            // Closest barycentric margin if roundoff puts a point on neither
            // side.
            side /= orient(a, b, c);
            if (side > best) {
                best = side;
                label = s.labels[i];
            }
        }
        return label;
    }
    // Only used if the overlay has gaps or cannot make a valid subdivision.
    // A shared lattice gives painter a valid partition for the whole parent.
    Subdivision sample(const Basis& dst,
                       const std::vector<std::size_t>& patch) const {
        std::vector<Basis> bases;
        bases.reserve(patch.size());
        for (auto f : patch) {
            bases.emplace_back(positions(src.mesh, f));
        }
        constexpr int n = 16;
        std::size_t ids[n + 1][n + 1]{};
        Subdivision s;
        s.uvs.assign(corners.begin(), corners.end());
        for (int i = 0; i <= n; ++i) {
            for (int j = 0; j <= n - i; ++j) {
                if (!i && !j) {
                    ids[i][j] = 0;
                } else if (i == n) {
                    ids[i][j] = 1;
                } else if (j == n) {
                    ids[i][j] = 2;
                } else {
                    ids[i][j] = s.uvs.size();
                    s.uvs.push_back(weights({double(i) / n, double(j) / n}));
                }
            }
        }
        auto sample_tri = [&](std::size_t a, std::size_t b, std::size_t c) {
            const auto &u = s.uvs[a], &v = s.uvs[b], &w = s.uvs[c];
            auto q =
                dst.world({(u[1] + v[1] + w[1]) / 3, (u[2] + v[2] + w[2]) / 3});
            double best = std::numeric_limits<double>::infinity();
            std::size_t face = patch.front();
            UV point{};
            for (std::size_t k = 0; k < bases.size(); ++k) {
                double d2;
                UV bary = bases[k].closest(q, d2);
                if (d2 < best) {
                    best = d2;
                    face = patch[k];
                    point = bary;
                }
            }
            s.triangles.push_back({a, b, c});
            s.labels.push_back(label_at(face, point));
        };
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n - i; ++j) {
                sample_tri(ids[i][j], ids[i + 1][j], ids[i][j + 1]);
                if (i + j + 1 < n) {
                    sample_tri(ids[i + 1][j], ids[i + 1][j + 1], ids[i][j + 1]);
                }
            }
        }
        return s;
    }
};

// The overlay retains old grid edges even where they carry no paint
// information. Simplify the *2D artwork*, not the parent geometry. Here the
// palette seams really are features: zero deviation permits only redundant
// straight knots.
void remove_redundant_cells(Subdivision& s) {
    if (s.triangles.size() <= 2 || s.triangles.size() >= nil / 3) {
        return;
    }
    Mesh flat;
    flat.vertices.reserve(s.uvs.size());
    for (const auto& w : s.uvs) {
        flat.vertices.push_back({w[1], w[2], 0});
    }
    flat.faces = s.triangles;
    flat.face_paint.assign(s.labels.begin(), s.labels.end());
    Options opt;
    opt.pinned_vertices = {0, 1, 2};
    opt.sharp_angle_deg = 180;
    opt.feature_tolerance = 0;
    try {
        if (!simplify(flat, 1, opt).collapses) {
            return;
        }
    } catch (const MeshIssue&) {
        // Painter's numeric partition checks are not the strict kernel's
        // manifold preconditions. Compaction is optional; keep the valid cut.
        return;
    }
    Subdivision compact;
    compact.uvs.reserve(flat.vertices.size());
    for (auto p : flat.vertices) {
        const auto w = weights({p.x, p.y});
        if (std::any_of(w.begin(), w.end(),
                        [](double v) { return !(v >= 0 && v <= 1); })) {
            return;
        }
        compact.uvs.push_back(w);
    }
    compact.triangles = std::move(flat.faces);
    compact.labels.reserve(flat.face_paint.size());
    for (std::size_t label : flat.face_paint) {
        compact.labels.push_back(static_cast<std::uint8_t>(label));
    }
    if (!subdivision_error(compact)) {
        s = std::move(compact);
    }
}
std::size_t store(FacetProject& p, Subdivision s, bool compact = true) {
    auto id = s.labels.front();
    if (std::all_of(s.labels.begin(), s.labels.end(),
                    [&](auto l) { return l == id; })) {
        return id;
    }
    if (p.details.size() >= nil - palette_size) {
        throw std::length_error("too many projected paint subdivisions");
    }
    if (compact) {
        remove_redundant_cells(s);
    }
    auto index = palette_size + p.details.size();
    p.details.push_back(std::move(s));
    return index;
}
} // namespace

Mesh make_transfer_mesh(const FacetProject& source) {
    paint::validate_project(source);
    Mesh lod{source.mesh.vertices, source.mesh.faces};
    lod.face_sources.resize(lod.faces.size());
    std::iota(lod.face_sources.begin(), lod.face_sources.end(), std::size_t{0});
    return lod;
}
FacetProject reproject_paint(const FacetProject& source, Mesh lod,
                             PaintTransferStats* stats) {
    paint::validate_project(source);
    for (const auto& s : source.details) {
        if (auto why = paint::subdivision_error(s)) {
            throw std::invalid_argument(why);
        }
    }
    if (lod.faces.empty() || lod.faces.size() >= nil / 3 ||
        lod.face_sources.size() != lod.faces.size()) {
        throw std::invalid_argument(
            "paint transfer needs an original face ID per LOD face");
    }
    FacetProject result{source.name, std::move(lod), {}};
    auto& m = result.mesh;
    m.face_paint.resize(m.faces.size());
    const auto& colors = source.mesh.face_paint;
    const bool one_color =
        colors.front() < palette_size &&
        std::all_of(
            colors.begin(), colors.end(),
            [&](std::size_t c) { return c == colors.front(); });
    PaintTransferStats r;
    std::optional<Surface> surface;
    for (std::size_t f = 0; f < m.faces.size(); ++f) {
        std::size_t seed = m.face_sources[f];
        if (seed >= colors.size()) {
            throw std::invalid_argument("paint source face out of range");
        }
        auto orig = positions(source.mesh, seed), pts = positions(m, f);
        std::size_t id = colors[seed];
        if (std::equal(orig.begin(), orig.end(), pts.begin(), same)) {
            m.face_paint[f] =
                id < palette_size
                    ? id
                    : store(result, source.details[id - palette_size], false);
            ++r.copied_faces;
            continue;
        }
        if (one_color) {
            m.face_paint[f] = id;
            ++r.projected_faces;
            continue;
        }
        if (!surface) {
            surface.emplace(source);
        }
        Basis dst(pts);
        auto patch = surface->chart(dst, seed, f);
        if (id < palette_size &&
            std::all_of(
                patch.begin(), patch.end(),
                [&](std::size_t k) { return colors[k] == id; })) {
            m.face_paint[f] = id;
            ++r.projected_faces;
            continue;
        }
        const auto project = [&]() -> std::optional<Subdivision> {
            Partition out;
            Projection projection(dst, source.mesh);
            for (auto k : patch) {
                if (!surface->overlay(out, projection, k)) {
                    return {};
                }
            }
            if (!projection.preserves_projection()) {
                return {}; // Rounding could hide a gap or change visible paint.
            }
            return std::move(out).triangulate();
        };
        if (auto cut = project()) {
            absorb_thin_colors(*cut);
            m.face_paint[f] = store(result, std::move(*cut));
            ++r.projected_faces;
        } else {
            m.face_paint[f] = store(result, surface->sample(dst, patch));
            ++r.sampled_faces;
        }
    }
    m.face_sources.clear();
    if (stats) {
        *stats = r;
    }
    return result;
}
} // namespace fm
