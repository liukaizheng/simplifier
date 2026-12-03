#include "feature_mesh.hpp"
#include "geometry.hpp"
#include "strict_internal.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace fm {
namespace {
using namespace detail;
constexpr Index nil = std::numeric_limits<Index>::max();
constexpr double anchor_weight = 1e-4;
Index next(Index h) { return h % 3 == 2 ? h - 2 : h + 1; }
Index prev(Index h) { return h % 3 == 0 ? h + 2 : h - 1; }
std::uint64_t edge_key(Index a, Index b) {
    return (std::uint64_t(std::min(a, b)) << 32) | std::max(a, b);
}
[[noreturn]] void invalid(const std::string& message) {
    throw std::invalid_argument(message);
}

struct EdgeRef {
    Index a, b, h;
};
struct Feature {
    double bound;
    bool boundary;
}; // original polyline -> current segment bound
struct Candidate {
    double cost;
    Index h;
};
struct Move {
    Vec3 p;
    double cost;
    Index keep, drop;
    Index leg;
    double bound; // surviving feature edge to update (0 = none)
};
struct Moves {
    std::array<Move, 4> items;
    int count = 0;
    void add(Vec3 p, double cost, Index keep, Index drop, Index leg = 0,
             double bound = 0) {
        items[count++] = {p, cost, keep, drop, leg, bound};
    }
};
enum class ProposalMode { score_only, all_moves };
enum Role : unsigned char { smooth, chain, locked };

class Engine {
    Mesh& mesh;
    const Options& opt;
    Stats stats;
    std::size_t live;
    Vec3 center{};
    double scale = 0, normal_cos = 0;
    // Halfedge h is face h/3, corner h%3. Deleted face slots are not reused in
    // a pass.
    std::vector<Index> twin, head, around_next, label;
    std::vector<Feature> features{
        {0, false}}; // 0 = ordinary edge; twins share a feature ID
    std::vector<Vec3> pos;
    std::vector<Quadric> quad;
    std::vector<Role> role;
    std::vector<unsigned char> boundary, busy;
    std::vector<Index> mark;
    Index epoch = 0;

    Index from(Index h) const { return mesh.faces[h / 3][h % 3]; }
    Index to(Index h) const { return from(next(h)); }
    template <class Fn> void neighbors(Index v, Fn fn) const {
        for (Index h = head[v]; h != nil; h = around_next[h]) {
            fn(h, to(h));
            // An incoming boundary edge has no outgoing twin at v.
            Index p = prev(h);
            if (twin[p] == nil) {
                fn(p, from(p));
            }
        }
    }
    void check_options() const {
        auto angle = [](double x, double maximum) {
            return x > 0 && x <= maximum;
        };
        if (!angle(opt.sharp_angle_deg, 180) ||
            !angle(opt.corner_angle_deg, 180) ||
            !angle(opt.max_normal_change_deg, 90) ||
            !std::isfinite(opt.feature_tolerance) ||
            opt.feature_tolerance < 0) {
            invalid("invalid angle or feature tolerance");
        }
        if (mesh.faces.empty() || mesh.vertices.empty()) {
            invalid("expected a nonempty triangle mesh");
        }
        if (!mesh.face_paint.empty() &&
            mesh.face_paint.size() != mesh.faces.size()) {
            invalid("face_paint must have one entry per face");
        }
        if (!mesh.face_sources.empty() &&
            mesh.face_sources.size() != mesh.faces.size()) {
            invalid("face_sources must have one entry per face");
        }
        if (mesh.faces.size() >= nil / 3 || mesh.vertices.size() >= nil) {
            invalid("mesh exceeds 32-bit index capacity");
        }
    }
    void index_faces() {
        const auto n = mesh.vertices.size(), m = mesh.faces.size();
        head.assign(n, nil);
        around_next.resize(3 * m);
        twin.assign(3 * m, nil);
        label.assign(3 * m, 0);
        for (Index f = 0; f < m; ++f) {
            const auto& t = mesh.faces[f];
            if (t[0] >= n || t[1] >= n || t[2] >= n) {
                invalid("index out of range at face " + std::to_string(f));
            }
            if (t[0] == t[1] || t[1] == t[2] || t[2] == t[0]) {
                invalid("repeated index at face " + std::to_string(f));
            }
            for (Index j = 0; j < 3; ++j) {
                Index h = 3 * f + j, v = t[j];
                around_next[h] = head[v];
                head[v] = h;
            }
        }
        Vec3 lo = mesh.vertices[mesh.faces[0][0]], hi = lo;
        for (Index i = 0; i < n; ++i) {
            Vec3 p = mesh.vertices[i];
            if (!finite(p)) {
                invalid("non-finite coordinate at vertex " + std::to_string(i));
            }
            if (head[i] == nil) {
                continue;
            }
            lo = {std::min(lo.x, p.x), std::min(lo.y, p.y),
                  std::min(lo.z, p.z)};
            hi = {std::max(hi.x, p.x), std::max(hi.y, p.y),
                  std::max(hi.z, p.z)};
        }
        Vec3 ext = hi - lo;
        scale = std::max({ext.x, ext.y, ext.z});
        center = lo + ext * 0.5;
        if (!(scale > 0) || !std::isfinite(scale)) {
            invalid("invalid bounding box; rescale the input coordinates");
        }
        pos.resize(n);
        quad.resize(n);
        for (Index i = 0; i < n; ++i) {
            if (head[i] != nil) {
                pos[i] = (mesh.vertices[i] - center) / scale;
            }
        }
    }
    void build_edges() {
        std::vector<std::uint64_t> requested;
        for (auto e : opt.crease_edges) {
            if (e[0] >= pos.size() || e[1] >= pos.size() || e[0] == e[1]) {
                invalid("invalid user crease indices");
            }
            requested.push_back(edge_key(e[0], e[1]));
        }
        std::sort(requested.begin(), requested.end());
        requested.erase(std::unique(requested.begin(), requested.end()),
                        requested.end());
        std::size_t req = 0;
        std::vector<Vec3> normals(mesh.faces.size());
        std::vector<EdgeRef> edges(3 * mesh.faces.size());
        for (Index f = 0; f < mesh.faces.size(); ++f) {
            const auto& t = mesh.faces[f];
            Vec3 p = pos[t[0]];
            Vec3 n = cross(pos[t[1]] - p, pos[t[2]] - p);
            const double twice_area = std::sqrt(norm2(n));
            if (!(twice_area > 0)) {
                throw MeshIssue(Issue::zero_area,
                                "zero or unrepresentably small area at face " +
                                    std::to_string(f));
            }
            n = n / twice_area;
            normals[f] = n;
            const double d = -dot(n, p),
                         w = twice_area / 6.0; // one third of face area
            for (Index j = 0; j < 3; ++j) {
                Index a = t[j], b = t[(j + 1) % 3];
                quad[a].plane(n, d, w);
                quad[a].anchor(pos[a], anchor_weight * w);
                edges[3 * f + j] = {std::min(a, b), std::max(a, b), 3 * f + j};
            }
        }
        std::sort(edges.begin(), edges.end(), [](EdgeRef x, EdgeRef y) {
            return x.a != y.a ? x.a < y.a : x.b < y.b;
        });
        const double sharp_cos = cos_deg(opt.sharp_angle_deg);
        for (std::size_t i = 0; i < edges.size();) {
            std::size_t j = i + 1;
            while (j < edges.size() && edges[j].a == edges[i].a &&
                   edges[j].b == edges[i].b) {
                ++j;
            }
            Index h = edges[i].h, k = nil;
            const bool rim = j == i + 1;
            bool sharp = false;
            if (!rim) {
                if (j - i != 2) {
                    throw MeshIssue(Issue::connectivity,
                                    "non-manifold edge at vertices " +
                                        std::to_string(edges[i].a) + "," +
                                        std::to_string(edges[i].b));
                }
                k = edges[i + 1].h;
                if (from(h) == from(k)) {
                    throw MeshIssue(Issue::connectivity,
                                    "inconsistent winding at face " +
                                        std::to_string(h / 3));
                }
                if (from(prev(h)) == from(prev(k))) {
                    throw MeshIssue(Issue::connectivity,
                                    "duplicate triangle at face " +
                                        std::to_string(h / 3));
                }
                twin[h] = k;
                twin[k] = h;
                const bool seam =
                    !mesh.face_paint.empty() &&
                    mesh.face_paint[h / 3] != mesh.face_paint[k / 3];
                sharp =
                    seam || (opt.sharp_angle_deg < 180 &&
                             dot(normals[h / 3], normals[k / 3]) <= sharp_cos);
            }
            const auto key = edge_key(edges[i].a, edges[i].b);
            if (req < requested.size() && requested[req] < key) {
                invalid("requested crease is not a mesh edge");
            }
            if (req < requested.size() && requested[req] == key) {
                sharp = true;
                ++req;
            }
            if (rim || sharp) {
                Index id = static_cast<Index>(features.size());
                features.push_back({0, rim});
                label[h] = id;
                if (k != nil) {
                    label[k] = id;
                }
                if (rim) {
                    ++stats.boundary_edges;
                } else {
                    ++stats.crease_edges;
                }
            }
            i = j;
        }
        if (req != requested.size()) {
            invalid("requested crease is not a mesh edge");
        }
    }
    void classify_vertices() {
        const auto n = pos.size();
        role.assign(n, smooth);
        boundary.assign(n, 0);
        for (Index v : opt.pinned_vertices) {
            if (v >= n || head[v] == nil) {
                invalid("invalid or unreferenced pinned vertex");
            }
            role[v] = locked;
        }
        // A mixed subdivision is expressed in the ordered parent triangle's
        // barycentric frame. Pinning all three corners preserves every stroke,
        // including holes and tiny islands, without sampling or reprojection.
        for (std::size_t f = 0; f < mesh.face_paint.size(); ++f) {
            if (mesh.face_paint[f] >= palette_size) {
                for (Index v : mesh.faces[f]) {
                    role[v] = locked;
                }
            }
        }
        const double corner_cos = cos_deg(opt.corner_angle_deg);
        for (Index v = 0; v < n; ++v) {
            Index start = head[v];
            if (start == nil) {
                continue;
            }
            // Edge-manifold does not imply vertex-manifold: check the fan is
            // one disk/half-disk.
            std::size_t degree = 0, walked = 0;
            for (Index h = head[v]; h != nil; h = around_next[h]) {
                ++degree;
                if (twin[h] == nil) {
                    start = h;
                    boundary[v] = 1;
                }
            }
            Index h = start;
            do {
                ++walked;
                h = twin[prev(h)];
            } while (h != nil && h != start && walked <= degree);
            if (walked != degree) {
                throw MeshIssue(Issue::connectivity,
                                "disconnected face fan at vertex " +
                                    std::to_string(v));
            }
            Index adj[2]{}, ids[2]{};
            unsigned count = 0;
            neighbors(v, [&](Index e, Index w) {
                if (label[e]) {
                    if (count < 2) {
                        adj[count] = w;
                        ids[count] = label[e];
                    }
                    ++count;
                }
            });
            if (count && role[v] != locked) {
                role[v] = locked;
                if (count == 2 &&
                    features[ids[0]].boundary == features[ids[1]].boundary) {
                    Vec3 a = pos[adj[0]] - pos[v], b = pos[adj[1]] - pos[v];
                    // Outward directions oppose on a straight chain; turning
                    // angle is zero there.
                    if (opt.corner_angle_deg == 180 ||
                        -dot(a, b) > corner_cos * std::sqrt(norm2(a)) *
                                         std::sqrt(norm2(b))) {
                        role[v] = chain;
                    }
                }
            }
            if (role[v] == locked) {
                ++stats.locked_vertices;
            }
        }
    }
    void feature_move(Moves& out, Index keep, Index drop, Index edge,
                      const Quadric& q) const {
        if (role[drop] != chain) {
            return;
        }
        Index leg = 0, other = nil;
        neighbors(drop, [&](Index h, Index w) {
            if (label[h] && label[h] != edge) {
                leg = label[h];
                other = w;
            }
        });
        if (!leg || other == keep) {
            return;
        }
        // AB + BC -> AC. By convexity of distance to AC, the old two segments
        // deviate by at most dist(B,AC). Carry both historical bounds, not just
        // this step's error.
        double d = point_segment_distance(pos[drop], pos[keep], pos[other]);
        double bound = std::max(features[edge].bound, features[leg].bound) + d;
        if (bound <= opt.feature_tolerance) {
            out.add(pos[keep], q.cost(pos[keep]), keep, drop, leg, bound);
        }
    }
    void proposals(Index h, Moves& out, ProposalMode mode) const {
        Index u = from(h), v = to(h);
        if (u > v) {
            std::swap(u, v); // repeatable tie-break and smooth survivor
        }
        if (role[u] == locked && role[v] == locked) {
            return;
        }
        if (boundary[u] && boundary[v] && twin[h] != nil) {
            return; // interior chord pinches boundary
        }
        if (role[u] != smooth && role[v] != smooth && !label[h]) {
            return;
        }
        const Quadric q = quad[u] + quad[v];
        if (role[u] != smooth && role[v] != smooth) {
            feature_move(out, u, v, label[h], q);
            feature_move(out, v, u, label[h], q);
        } else if (role[u] != smooth || role[v] != smooth) {
            if (role[v] != smooth) {
                std::swap(u, v);
            }
            out.add(pos[u], q.cost(pos[u]), u,
                    v); // a smooth sample may be absorbed, never pull a feature
        } else {
            Vec3 a = pos[u], b = pos[v], mid = (a + b) * 0.5, x;
            if (q.minimizer(x) && norm2(x - mid) <= norm2(a - b)) {
                out.add(x, q.cost(x), u, v);
                if (mode == ProposalMode::score_only) {
                    return; // the free minimum suffices to rank this edge
                }
            }
            const auto [s, solved] = q.segment_min(a, b);
            out.add(s, q.cost(s), u, v);
            if (mode == ProposalMode::score_only && solved) {
                return; // the segment minimum includes both endpoints
            }
            if (!same(s, a)) {
                out.add(a, q.cost(a), u, v);
            }
            if (!same(s, b)) {
                out.add(b, q.cost(b), u, v);
            }
        }
    }
    bool link_ok(Index h) {
        Index k = twin[h], u = from(h), v = to(h), a = from(prev(h)),
              b = k == nil ? nil : from(prev(k));
        for (Index side : {h, k}) {
            if (side != nil) {
                Index l = next(side), r = prev(side);
                // Don't fuse two labeled edges of a 3-cycle or remove the last
                // triangle of a disk.
                if ((label[l] && label[r]) ||
                    (twin[l] == nil && twin[r] == nil)) {
                    return false;
                }
            }
        }
        if (++epoch == 0) {
            std::fill(mark.begin(), mark.end(), 0);
            ++epoch;
        }
        neighbors(u, [&](Index, Index w) { mark[w] = epoch; });
        bool ok = true;
        neighbors(v, [&](Index, Index w) {
            if (mark[w] == epoch && w != a && w != b) {
                ok = false;
            }
        });
        if (!ok || b == nil) {
            return ok;
        }
        // Lk(u) intersection Lk(v) must not contain the EDGE ab either
        // (tetrahedron shell).
        auto has_ab = [&](Index x) {
            for (Index e = head[x]; e != nil; e = around_next[e]) {
                Index p = to(e), q = from(prev(e));
                if ((p == a && q == b) || (p == b && q == a)) {
                    return true;
                }
            }
            return false;
        };
        return !(has_ab(u) && has_ab(v));
    }
    bool geometry_ok(Index v, Vec3 p, Index f0, Index f1) const {
        if (same(p, pos[v])) {
            return true;
        }
        for (Index h = head[v]; h != nil; h = around_next[h]) {
            if (h / 3 == f0 || h / 3 == f1) {
                continue;
            }
            const Vec3 a = pos[to(h)], b = pos[from(prev(h))];
            const Vec3 n = cross(a - pos[v], b - pos[v]),
                       m = cross(a - p, b - p);
            double n2 = norm2(n), m2 = norm2(m), d = dot(n, m);
            if (!(m2 > 1e-16 * n2 && d > 0 &&
                  d >= normal_cos * std::sqrt(n2) * std::sqrt(m2))) {
                return false;
            }
        }
        return true;
    }
    void unlink_corner(Index h) {
        Index* link = &head[from(h)];
        while (*link != h) {
            link = &around_next[*link];
        }
        *link = around_next[h];
    }
    void contract(Index h, const Move& m, Vec3 world) {
        const std::array<Index, 2> sides{h, twin[h]};
        for (Index s : sides) {
            if (s != nil) {
                Index l = next(s), r = prev(s), a = twin[l], b = twin[r];
                Index id = label[l]
                               ? label[l]
                               : label[r]; // link_ok excludes two labeled sides
                if (a != nil) {
                    twin[a] = b;
                    label[a] = id;
                }
                if (b != nil) {
                    twin[b] = a;
                    label[b] = id;
                }
                unlink_corner(s);
                unlink_corner(l);
                unlink_corner(r);
                mesh.faces[s / 3][0] = nil;
                --live;
            }
        }
        for (Index e = head[m.drop]; e != nil;) {
            Index following = around_next[e];
            mesh.faces[e / 3][e % 3] = m.keep;
            around_next[e] = head[m.keep];
            head[m.keep] = e;
            e = following;
        }
        head[m.drop] = nil;
        pos[m.keep] = m.p;
        mesh.vertices[m.keep] = world;
        quad[m.keep] = quad[m.keep] + quad[m.drop];
        if (m.leg) {
            features[m.leg].bound = m.bound;
            stats.max_feature_bound =
                std::max(stats.max_feature_bound, m.bound);
        }
        busy[m.keep] = busy[m.drop] = 1;
        ++stats.collapses;
    }
    bool try_collapse(Index h) {
        if (!link_ok(h)) {
            return false;
        }
        Moves moves;
        // Feature neighbors may have changed earlier in this pass.
        proposals(h, moves, ProposalMode::all_moves);
        Index f0 = h / 3, f1 = twin[h] == nil ? nil : twin[h] / 3;
        while (moves.count) {
            // At most 4 candidates. Try the next admissible placement if the
            // cheapest flips a face.
            int best = 0;
            for (int i = 1; i < moves.count; ++i) {
                if (moves.items[i].cost < moves.items[best].cost) {
                    best = i;
                }
            }
            Move m = moves.items[best];
            moves.items[best] = moves.items[--moves.count];
            Vec3 world;
            if (same(m.p, pos[m.keep])) {
                world = mesh.vertices[m.keep];
            } else if (same(m.p, pos[m.drop])) {
                world = mesh.vertices[m.drop];
            } else {
                world = center + m.p * scale;
                if (!finite(world)) {
                    continue;
                }
                m.p = (world - center) /
                      scale; // check the placement representable in output
                             // coordinates
            }
            if (geometry_ok(m.keep, m.p, f0, f1) &&
                geometry_ok(m.drop, m.p, f0, f1)) {
                contract(h, m, world);
                return true;
            }
        }
        return false;
    }
    void decimate(std::size_t target) {
        busy.resize(pos.size());
        mark.resize(pos.size());
        std::vector<Candidate> candidates;
        candidates.reserve((3 * live + stats.boundary_edges) / 2);
        while (live > target) {
            ++stats.passes;
            std::fill(busy.begin(), busy.end(), static_cast<unsigned char>(0));
            candidates.clear();
            for (Index f = 0; f < mesh.faces.size(); ++f) {
                if (mesh.faces[f][0] != nil) {
                    for (Index h = 3 * f; h < 3 * f + 3; ++h) {
                        if (twin[h] < h) {
                            continue;
                        }
                        Moves m;
                        proposals(h, m, ProposalMode::score_only);
                        if (!m.count) {
                            continue;
                        }
                        double cost = m.items[0].cost;
                        for (int i = 1; i < m.count; ++i) {
                            cost = std::min(cost, m.items[i].cost);
                        }
                        candidates.push_back({cost, h});
                    }
                }
            }
            std::sort(candidates.begin(), candidates.end(),
                      [](Candidate a, Candidate b) {
                          return a.cost != b.cost ? a.cost < b.cost : a.h < b.h;
                      });
            std::size_t accepted = 0,
                        quota = std::max<std::size_t>(1, live / 10);
            for (Candidate c : candidates) {
                Index h = c.h;
                if (mesh.faces[h / 3][0] == nil || busy[from(h)] ||
                    busy[to(h)]) {
                    continue;
                }
                std::size_t removed = twin[h] == nil ? 1 : 2;
                if (removed > live - target) {
                    continue;
                }
                if (try_collapse(h)) {
                    if (++accepted >= quota || live == target) {
                        break;
                    }
                }
            }
            if (!accepted) {
                break; // complete scan, fresh costs, no admissible operation
            }
        }
    }
    void compact(std::vector<FeatureEdge>* output_features,
                 std::vector<Index>* survivors) {
        Index n = 0;
        if (survivors) {
            survivors->clear();
        }
        for (Index v = 0; v < pos.size(); ++v) {
            if (head[v] != nil) {
                if (survivors) {
                    survivors->push_back(v);
                }
                mesh.vertices[n] = mesh.vertices[v];
                head[v] = n++;
            }
        }
        mesh.vertices.resize(n);
        if (output_features) {
            output_features->clear();
            for (Index f = 0; f < mesh.faces.size(); ++f) {
                if (mesh.faces[f][0] != nil) {
                    for (Index h = 3 * f; h < 3 * f + 3; ++h) {
                        if (label[h] && h < twin[h]) {
                            const Feature& edge = features[label[h]];
                            output_features->push_back(
                                {head[from(h)], head[to(h)], edge.boundary,
                                 edge.bound});
                        }
                    }
                }
            }
        }
        std::size_t m = 0;
        for (std::size_t f = 0; f < mesh.faces.size(); ++f) {
            const auto t = mesh.faces[f];
            if (t[0] != nil) {
                if (!mesh.face_paint.empty()) {
                    mesh.face_paint[m] = mesh.face_paint[f];
                }
                if (!mesh.face_sources.empty()) {
                    mesh.face_sources[m] = mesh.face_sources[f];
                }
                mesh.faces[m++] = {head[t[0]], head[t[1]], head[t[2]]};
            }
        }
        mesh.faces.resize(m);
        if (!mesh.face_paint.empty()) {
            mesh.face_paint.resize(m);
        }
        if (!mesh.face_sources.empty()) {
            mesh.face_sources.resize(m);
        }
    }

public:
    Engine(Mesh& m, const Options& o) : mesh(m), opt(o), live(m.faces.size()) {}
    Stats run(std::size_t target, std::vector<FeatureEdge>* output_features,
              std::vector<Index>* survivors = nullptr) {
        check_options();
        stats.input_faces = live;
        normal_cos = cos_deg(opt.max_normal_change_deg);
        index_faces();
        build_edges();
        classify_vertices();
        if (live > target) {
            decimate(target);
        }
        compact(output_features, survivors);
        stats.output_faces = live;
        stats.target_reached = live <= target;
        return stats;
    }
};
} // namespace
Stats simplify(Mesh& mesh, std::size_t target_faces, const Options& options,
               std::vector<FeatureEdge>* output_features) {
    return Engine(mesh, options).run(target_faces, output_features);
}
Stats detail::simplify_with_survivors(Mesh& mesh, std::size_t target,
                                      const Options& opt,
                                      std::vector<Index>& survivors) {
    return Engine(mesh, opt).run(target, nullptr, &survivors);
}
} // namespace fm
