#include "feature_mesh.hpp"
#include "geometry.hpp"
#include "strict_internal.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <gpf/manifold_mesh.hpp>
#include <limits>
#include <memory>
#include <queue>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fm {
namespace {
using namespace detail;
using gpf::EdgeId;
using gpf::FaceId;
using gpf::HalfedgeId;
using gpf::VertexId;
constexpr std::size_t nil = std::numeric_limits<std::size_t>::max();
constexpr double anchor_weight = 1e-4;
[[noreturn]] void invalid(const std::string& message) {
    throw std::invalid_argument(message);
}

struct Feature {
    double bound;
    bool boundary;
}; // original polyline -> current segment bound
// Use the exponent and four high fraction bits of a nonnegative score.
// A normal-value bin spans at most 6.25% in relative QEM cost. Nonempty
// bins are indexed by bitsets, and ties use FIFO. This avoids sifting
// through millions of edge records for every pop or reschedule.
class EdgeQueue {
    static_assert(std::numeric_limits<double>::is_iec559 &&
                  sizeof(double) == sizeof(std::uint64_t));
    static constexpr unsigned bin_count = 1u << 15;
    static constexpr std::size_t rejected = nil - 1;
    struct Bin {
        std::size_t head, tail;
    };
    struct Entry {
        std::size_t next = nil;
        std::size_t scored_at =
            nil; // queued epoch, rejected, or nil (not queued)
    };
    // Contents of a bin are read only while the corresponding bit is set.
    std::unique_ptr<Bin[]> bins =
        std::make_unique_for_overwrite<Bin[]>(bin_count);
    std::array<std::uint64_t, bin_count / 64> occupied{};
    std::array<std::uint64_t, bin_count / 4096> groups{};
    unsigned active = 0;
    std::vector<Entry> entries;

public:
    struct Item {
        EdgeId edge;
        std::size_t scored_at;
        unsigned bin;
    };
    explicit EdgeQueue(std::size_t edges) : entries(edges) {}
    static unsigned key(double cost) {
        return static_cast<unsigned>(std::bit_cast<std::uint64_t>(cost) >> 48);
    }
    bool queued(EdgeId e) const { return entries[e.idx].scored_at < rejected; }
    bool blocked(EdgeId e) const { return entries[e.idx].scored_at == rejected; }
    void block(EdgeId e) { entries[e.idx].scored_at = rejected; }
    void discard(EdgeId e) { entries[e.idx].scored_at = nil; }
    bool empty() const { return active == 0; }
    void push(EdgeId e, unsigned bin, std::size_t epoch) {
        assert(!queued(e) && epoch < rejected && bin < bin_count);
        const auto edge = e.idx;
        entries[edge] = {nil, epoch};
        auto& list = bins[bin];
        const auto w = bin / 64, g = w / 64;
        const auto bit = std::uint64_t{1} << (bin % 64);
        if (occupied[w] & bit) {
            entries[list.tail].next = edge;
        } else {
            list.head = edge;
            occupied[w] |= bit;
            groups[g] |= std::uint64_t{1} << (w % 64);
            active |= 1u << g;
        }
        list.tail = edge;
    }
    Item pop() {
        assert(!empty());
        const auto g = std::countr_zero(active);
        const auto w = 64u * g + std::countr_zero(groups[g]);
        const auto bin = 64u * w + std::countr_zero(occupied[w]);
        auto& list = bins[bin];
        const EdgeId edge{list.head};
        const auto entry = entries[edge.idx];
        list.head = entry.next;
        if (list.head == nil) {
            occupied[w] &= ~(std::uint64_t{1} << (bin % 64));
            if (occupied[w] == 0) {
                groups[g] &= ~(std::uint64_t{1} << (w % 64));
                if (groups[g] == 0) {
                    active &= ~(1u << g);
                }
            }
        }
        discard(edge);
        return {edge, entry.scored_at, bin};
    }
};
struct Move {
    Vec3 p;
    double cost;
    std::size_t keep, drop;
    EdgeId leg; // the other feature edge at drop, if any
    double bound;
};
struct Moves {
    std::array<Move, 4> items;
    int count = 0;
    void add(Vec3 p, double cost, std::size_t keep, std::size_t drop,
             EdgeId leg = {}, double bound = 0) {
        items[count++] = {p, cost, keep, drop, leg, bound};
    }
};
enum Role : unsigned char { smooth, feature_endpoint, chain, locked };

class Engine {
    Mesh& mesh;
    const Options& opt;
    Stats stats;
    Vec3 center{};
    double scale = 0, normal_cos = 0;
    // The working connectivity lives in gpf. Original vertex/face IDs
    // remain stable, so geometry and per-face paint/provenance stay in place.
    gpf::ManifoldMesh<gpf::Empty, gpf::Empty, std::size_t> topology;
    std::vector<Feature> features{{0, false}}; // edge property 0 = ordinary
    std::vector<Vec3> pos;
    std::vector<Quadric> quad;
    std::vector<Role> role;
    std::vector<std::size_t> link_marks;
    std::size_t link_epoch = 0;

    bool live_vertex(std::size_t v) const {
        return v < topology.n_vertices_capacity() &&
               !topology.vertex_is_deleted(VertexId{v});
    }
    // Decimation visits real face corners only; use an invalid ID in place
    // of the exterior twin when checking for a boundary.
    HalfedgeId face_twin(HalfedgeId h) const {
        const auto k = topology.he_twin(h);
        return topology.he_is_boundary(k) ? HalfedgeId{} : k;
    }
    template <class Fn> void for_each_edge_corner(Fn fn) const {
        for (const auto f : topology.faces()) {
            auto h = topology.f_halfedge(f.id);
            for (int c = 0; c < 3; ++c, h = topology.he_next(h)) {
                const auto other = topology.he_face(topology.he_twin(h));
                if (!other.valid() || f.id < other) {
                    fn(h);
                }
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
        // Each triangle contributes at most six halfedges including twins.
        if (mesh.faces.size() > nil / 6 || mesh.vertices.size() >= nil) {
            invalid("mesh exceeds index capacity");
        }
    }
    void normalize_input() {
        const auto n = mesh.vertices.size(), m = mesh.faces.size();
        std::vector<unsigned char> referenced(n);
        for (std::size_t f = 0; f < m; ++f) {
            const auto& t = mesh.faces[f];
            if (t[0] >= n || t[1] >= n || t[2] >= n) {
                invalid("index out of range at face " + std::to_string(f));
            }
            if (t[0] == t[1] || t[1] == t[2] || t[2] == t[0]) {
                invalid("repeated index at face " + std::to_string(f));
            }
            for (std::size_t v : t) {
                referenced[v] = 1;
            }
        }
        Vec3 lo = mesh.vertices[mesh.faces[0][0]], hi = lo;
        for (std::size_t i = 0; i < n; ++i) {
            Vec3 p = mesh.vertices[i];
            if (!finite(p)) {
                invalid("non-finite coordinate at vertex " + std::to_string(i));
            }
            if (!referenced[i]) {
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
        for (std::size_t i = 0; i < n; ++i) {
            if (referenced[i]) {
                pos[i] = (mesh.vertices[i] - center) / scale;
            }
        }
    }
    Vec3 face_cross(const Triangle& t) const {
        const Vec3 p = pos[t[0]];
        return cross(pos[t[1]] - p, pos[t[2]] - p);
    }
    void build_quadrics() {
        quad.resize(pos.size());
        for (std::size_t f = 0; f < mesh.faces.size(); ++f) {
            const auto& t = mesh.faces[f];
            Vec3 n = face_cross(t);
            const double twice_area = std::sqrt(norm2(n));
            if (!(twice_area > 0)) {
                throw MeshIssue(Issue::zero_area,
                                "zero or unrepresentably small area at face " +
                                    std::to_string(f));
            }
            n = n / twice_area;
            const double d = -dot(n, pos[t[0]]),
                         w = twice_area / 6.0; // one third of face area
            for (std::size_t v : t) {
                quad[v].plane(n, d, w);
                quad[v].anchor(pos[v], anchor_weight * w);
            }
        }
    }
    void check_triangle_topology() const {
        // Edge pairing and boundary linking leave disjoint fan cycles at
        // each vertex. Walking one cycle per vertex must cover all halfedges.
        std::size_t walked = 0;
        for (const auto v : topology.vertices()) {
            const auto start = topology.v_halfedge(v.id);
            auto h = start;
            std::size_t degree = 0;
            do {
                h = topology.he_twin(topology.he_prev(h));
                ++degree;
            } while (h != start);
            walked += degree;

            // A two-halfedge interior fan consists of the same triangle in
            // opposite windings. A valid fan of size two has an exterior side.
            if (degree == 2 && !topology.he_is_boundary(start)) {
                const auto other = topology.he_twin(topology.he_prev(start));
                const auto duplicate =
                    std::max(topology.he_face(start), topology.he_face(other));
                invalid("duplicate triangle at face " +
                        std::to_string(duplicate.idx));
            }
        }
        if (walked != topology.n_halfedges()) {
            invalid("disconnected vertex face fan");
        }
    }
    void build_topology() {
        try {
            topology = decltype(topology)::new_in(mesh.faces);
            check_triangle_topology();
        } catch (const std::invalid_argument& error) {
            // Keep the CLI's collinear-face repair ahead of connectivity
            // recovery when both issues are present.
            build_quadrics();
            throw MeshIssue(Issue::connectivity, error.what());
        }
    }
    void classify_edges() {
        role.assign(pos.size(), smooth);
        // Area was validated when building quadrics. Recompute normals only
        // for dihedral tests, avoiding an input-sized temporary array.
        const auto normal = [&](std::size_t f) {
            const Vec3 n = face_cross(mesh.faces[f]);
            return n / std::sqrt(norm2(n));
        };
        for (const auto& [a, b] : opt.crease_edges) {
            if (!live_vertex(a) || !live_vertex(b)) {
                invalid("requested crease is not a mesh edge");
            }
            const auto e = topology.e_from_vertices(VertexId{a}, VertexId{b});
            if (!e.valid()) {
                invalid("requested crease is not a mesh edge");
            }
            topology.edge_prop(e) = 1; // mark before assigning feature IDs
        }
        const double sharp_cos = cos_deg(opt.sharp_angle_deg);
        for (const auto e : topology.edges()) {
            const auto h = topology.e_halfedge(e.id);
            const auto k = face_twin(h);
            auto& id = topology.edge_prop(e.id);
            const bool rim = !k.valid();
            if (!rim && !id) {
                const auto f = topology.he_face(h).idx,
                           g = topology.he_face(k).idx;
                const bool seam = !mesh.face_paint.empty() &&
                                  mesh.face_paint[f] != mesh.face_paint[g];
                if (!seam && !(opt.sharp_angle_deg < 180 &&
                               dot(normal(f), normal(g)) <= sharp_cos)) {
                    continue;
                }
            }
            id = features.size();
            features.push_back({0, rim});
            const auto [a, b] = topology.he_vertices(h);
            role[a.idx] = role[b.idx] = feature_endpoint;
            if (rim) {
                ++stats.boundary_edges;
            } else {
                ++stats.crease_edges;
            }
        }
    }
    void classify_vertices() {
        for (std::size_t v : opt.pinned_vertices) {
            if (!live_vertex(v)) {
                invalid("invalid or unreferenced pinned vertex");
            }
            role[v] = locked;
        }
        // A mixed subdivision is expressed in the ordered parent triangle's
        // barycentric frame. Pinning all three corners preserves every stroke,
        // including holes and tiny islands, without sampling or reprojection.
        for (std::size_t f = 0; f < mesh.face_paint.size(); ++f) {
            if (mesh.face_paint[f] >= palette_size) {
                for (std::size_t v : mesh.faces[f]) {
                    role[v] = locked;
                }
            }
        }
        const double corner_cos = cos_deg(opt.corner_angle_deg);
        for (std::size_t v = 0; v < role.size(); ++v) {
            // Smooth and already-pinned vertices need no fan traversal.
            if (role[v] == feature_endpoint) {
                std::size_t adj[2]{}, ids[2]{};
                unsigned count = 0;
                for (const auto h :
                     topology.vertex(VertexId{v}).outgoing_halfedges()) {
                    if (const auto id = topology.edge_prop(h.edge().id); id) {
                        if (count++ == 2) {
                            break; // a junction is locked regardless of angle
                        }
                        adj[count - 1] = h.to().id.idx;
                        ids[count - 1] = id;
                    }
                }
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
    void feature_move(Moves& out, std::size_t keep, std::size_t drop,
                      std::size_t edge, const Quadric& q) const {
        if (role[drop] != chain) {
            return;
        }
        EdgeId leg;
        std::size_t leg_feature = 0, other = nil;
        for (const auto h :
             topology.vertex(VertexId{drop}).outgoing_halfedges()) {
            const auto e = h.edge().id;
            if (const auto id = topology.edge_prop(e); id && id != edge) {
                leg = e;
                leg_feature = id;
                other = h.to().id.idx;
                break;
            }
        }
        if (!leg.valid() || other == keep) {
            return;
        }
        // AB + BC -> AC. By convexity of distance to AC, the old two segments
        // deviate by at most dist(B,AC). Carry both historical bounds, not just
        // this step's error.
        double d = point_segment_distance(pos[drop], pos[keep], pos[other]);
        double bound =
            std::max(features[edge].bound, features[leg_feature].bound) + d;
        if (bound <= opt.feature_tolerance) {
            out.add(pos[keep], q.cost(pos[keep]), keep, drop, leg, bound);
        }
    }
    void proposals(HalfedgeId h, Moves& out, bool score_only) const {
        const auto [a_id, b_id] = topology.he_vertices(h);
        std::size_t u = a_id.idx, v = b_id.idx;
        if (u > v) {
            std::swap(u, v); // repeatable tie-break and smooth survivor
        }
        if (role[u] == locked && role[v] == locked) {
            return;
        }
        if (role[u] != smooth && role[v] != smooth) {
            const auto e = topology.he_edge(h);
            const auto id = topology.edge_prop(e);
            if (!id || (topology.v_is_boundary(a_id) &&
                        topology.v_is_boundary(b_id) && face_twin(h).valid())) {
                return; // unmarked shortcut or an interior boundary chord
            }
            const Quadric q = quad[u] + quad[v];
            feature_move(out, u, v, id, q);
            feature_move(out, v, u, id, q);
            return;
        }
        const Quadric q = quad[u] + quad[v];
        if (role[u] != smooth || role[v] != smooth) {
            if (role[v] != smooth) {
                std::swap(u, v);
            }
            out.add(pos[u], q.cost(pos[u]), u,
                    v); // a smooth sample may be absorbed, never pull a feature
        } else {
            Vec3 a = pos[u], b = pos[v], mid = (a + b) * 0.5, x;
            if (q.minimizer(x) && norm2(x - mid) <= norm2(a - b)) {
                out.add(x, q.cost(x), u, v);
                if (score_only) {
                    return; // the free minimum suffices to rank this edge
                }
            }
            const auto [s, solved] = q.segment_min(a, b);
            out.add(s, q.cost(s), u, v);
            if (score_only && solved) {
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
    bool link_ok(HalfedgeId h, HalfedgeId k) {
        for (const auto side : {h, k}) {
            if (!side.valid()) {
                continue;
            }
            const auto p = topology.he_prev(side), n = topology.he_next(side);
            if ((topology.edge_prop(topology.he_edge(p)) &&
                 topology.edge_prop(topology.he_edge(n))) ||
                (!face_twin(p).valid() && !face_twin(n).valid())) {
                return false; // don't fuse feature labels or erase a disk
            }
        }
        const auto a = topology.he_to(topology.he_next(h));
        const auto b =
            k.valid() ? topology.he_to(topology.he_next(k)) : VertexId{};
        if (++link_epoch == 0) {
            std::fill(link_marks.begin(), link_marks.end(), 0);
            ++link_epoch;
        }
        const auto rotate = [&](HalfedgeId out) {
            return topology.he_twin(topology.he_prev(out));
        };
        auto out = h;
        std::size_t degree_u = 0, degree_v = 0;
        do {
            link_marks[topology.he_to(out).idx] = link_epoch;
            ++degree_u;
            out = rotate(out);
        } while (out != h);
        const auto start = topology.he_twin(h); // may be on the boundary loop
        out = start;
        do {
            const auto v = topology.he_to(out);
            if (v != a && v != b && link_marks[v.idx] == link_epoch) {
                return false;
            }
            ++degree_v;
            out = rotate(out);
        } while (out != start);
        // With only a and b shared, their edge is in both vertex links
        // iff both links are 3-cycles (a tetrahedral shell).
        return !k.valid() || degree_u != 3 || degree_v != 3 ||
               topology.v_is_boundary(topology.he_from(h)) ||
               topology.v_is_boundary(topology.he_to(h));
    }
    bool geometry_ok(std::size_t v, Vec3 p, FaceId f0, FaceId f1) const {
        if (same(p, pos[v])) {
            return true;
        }
        for (const auto h : topology.vertex(VertexId{v}).outgoing_halfedges()) {
            const auto f = h.face().id;
            if (!f.valid() || f == f0 || f == f1) {
                continue;
            }
            const Vec3 a = pos[h.to().id.idx], b = pos[h.next().to().id.idx];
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
    void contract(HalfedgeId h, const Move& m, Vec3 world) {
        const VertexId keep{m.keep}, drop{m.drop};
        std::size_t leg_feature = 0;
        VertexId other;
        if (m.leg.valid()) {
            leg_feature = topology.edge_prop(m.leg);
            const auto [a, b] = topology.e_vertices(m.leg);
            other = a == drop ? b : a;
        }
        topology.collapse_edge(topology.he_edge(h), keep, drop);
        pos[m.keep] = m.p;
        mesh.vertices[m.keep] = world;
        quad[m.keep] = quad[m.keep] + quad[m.drop];
        if (leg_feature) {
            // Unchanged endpoint pairs retain their edge properties. A
            // deleted vertex's only surviving label is on this renamed leg
            // (which can also merge into an ordinary edge at keep).
            const auto leg = topology.e_from_vertices(keep, other);
            assert(leg.valid());
            topology.edge_prop(leg) = leg_feature;
            features[leg_feature].bound = m.bound;
            stats.max_feature_bound =
                std::max(stats.max_feature_bound, m.bound);
        }
        ++stats.collapses;
    }
    std::size_t try_collapse(HalfedgeId h) {
        const auto k = face_twin(h);
        Moves moves;
        // Check actual placements against the current one-ring, regardless
        // of the score used to place this edge in the queue.
        proposals(h, moves, /*score_only=*/false);
        if (!moves.count || !link_ok(h, k)) {
            return nil;
        }
        const auto f0 = topology.he_face(h);
        const auto f1 = k.valid() ? topology.he_face(k) : FaceId{};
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
                return m.keep;
            }
        }
        return nil;
    }
    HalfedgeId real_halfedge(EdgeId e) const {
        const auto h = topology.e_halfedge(e);
        return topology.he_is_boundary(h) ? topology.he_twin(h) : h;
    }
    double score(HalfedgeId h) const {
        Moves m;
        proposals(h, m, /*score_only=*/true);
        if (!m.count) {
            return std::numeric_limits<double>::infinity();
        }
        double cost = m.items[0].cost;
        for (int i = 1; i < m.count; ++i) {
            cost = std::min(cost, m.items[i].cost);
        }
        return cost;
    }
    void decimate_edges(std::size_t target) {
        ++stats.passes;
        EdgeQueue queue(topology.n_edges_capacity());
        std::vector<std::size_t> changed(topology.n_vertices_capacity());
        std::vector<unsigned char> retry(changed.size());
        const auto epoch = [&] { return stats.collapses; };
        const auto block = [&](EdgeId e, VertexId a, VertexId b) {
            queue.block(e);
            retry[a.idx] = retry[b.idx] = 1;
        };
        const auto no_score = [&](EdgeId e, VertexId a, VertexId b) {
            // A feature move with no admissible placement can become
            // available if a neighboring feature segment is replaced.
            if (topology.edge_prop(e) &&
                (role[a.idx] == chain || role[b.idx] == chain)) {
                block(e, a, b);
            } else {
                queue.discard(e);
            }
        };
        const auto offer = [&](EdgeId e) {
            const auto h = real_halfedge(e);
            if (const auto cost = score(h); std::isfinite(cost)) {
                queue.push(e, EdgeQueue::key(cost), epoch());
            } else {
                const auto [a, b] = topology.he_vertices(h);
                no_score(e, a, b);
            }
        };
        for (const auto e : topology.edges()) {
            offer(e.id);
        }
        while (!queue.empty() && topology.n_faces() - target > 1) {
            const auto [e, scored_at, bin] = queue.pop();
            if (topology.edge_is_deleted(e)) {
                continue;
            }
            const auto h = real_halfedge(e);
            const auto [a, b] = topology.he_vertices(h);
            if (std::max(changed[a.idx], changed[b.idx]) > scored_at) {
                const auto cost = score(h);
                if (!std::isfinite(cost)) {
                    no_score(e, a, b);
                    continue;
                }
                // Only delay a candidate when its refreshed bin is worse.
                // Unpopped stale scores can underestimate or overestimate;
                // queue order is approximate, not an exact QEM minimum.
                if (const auto rank = EdgeQueue::key(cost); rank > bin) {
                    queue.push(e, rank, epoch());
                    continue;
                }
            }
            const bool feature = topology.edge_prop(e) != 0;
            const auto keep = try_collapse(h);
            if (keep == nil) {
                block(e, a, b);
                continue;
            }
            changed[keep] = epoch();
            retry[keep] = 0;
            for (const auto out :
                 topology.vertex(VertexId{keep}).outgoing_halfedges()) {
                const auto neighbor = out.to();
                if (feature && role[neighbor.id.idx] != smooth) {
                    // Includes the other end of a transferred feature leg.
                    changed[neighbor.id.idx] = epoch();
                }
                // Adjacent faces can change even for candidates that do not
                // touch keep. Revive blocked edges at each affected vertex.
                if (retry[neighbor.id.idx]) {
                    retry[neighbor.id.idx] = 0;
                    for (const auto side : neighbor.outgoing_halfedges()) {
                        const auto adjacent = side.edge().id;
                        if (queue.blocked(adjacent) && side.to().id.idx != keep) {
                            offer(adjacent);
                        }
                    }
                }
                const auto edge = out.edge().id;
                if (!queue.queued(edge)) {
                    offer(edge);
                }
            }
        }
    }
    void decimate_last_face() {
        // With only one face left to remove, interior edges cannot help.
        // Each live boundary vertex anchors exactly one exterior halfedge.
        ++stats.passes;
        using RimCandidate = std::pair<double, std::size_t>;
        std::vector<RimCandidate> rim;
        for (const auto v : topology.vertices()) {
            const auto exterior = topology.v_halfedge(v.id);
            if (topology.he_is_boundary(exterior)) {
                const auto h = topology.he_twin(exterior);
                if (const auto cost = score(h); std::isfinite(cost)) {
                    rim.emplace_back(cost, h.idx);
                }
            }
        }
        std::priority_queue queue(std::greater<RimCandidate>{}, std::move(rim));
        while (!queue.empty()) {
            const HalfedgeId h{queue.top().second};
            queue.pop();
            if (try_collapse(h) != nil) {
                return;
            }
        }
    }
    void decimate(std::size_t target) {
        link_marks.resize(topology.n_vertices_capacity());
        if (topology.n_faces() - target > 1) {
            decimate_edges(target);
        }
        if (topology.n_faces() - target == 1 && stats.boundary_edges) {
            decimate_last_face();
        }
    }
    void compact(std::vector<FeatureEdge>* output_features,
                 std::vector<std::size_t>* survivors) {
        std::vector<std::size_t> remap(topology.n_vertices_capacity());
        std::size_t n = 0;
        if (survivors) {
            survivors->clear();
            survivors->reserve(topology.n_vertices());
        }
        for (const auto vertex : topology.vertices()) {
            const auto v = vertex.id.idx;
            if (survivors) {
                survivors->push_back(v);
            }
            mesh.vertices[n] = mesh.vertices[v];
            remap[v] = n++;
        }
        mesh.vertices.resize(n);
        if (output_features) {
            output_features->clear();
            for_each_edge_corner([&](HalfedgeId h) {
                if (const auto id = topology.edge_prop(topology.he_edge(h));
                    id) {
                    const auto [a, b] = topology.he_vertices(h);
                    const auto& edge = features[id];
                    output_features->push_back({remap[a.idx], remap[b.idx],
                                                edge.boundary, edge.bound});
                }
            });
        }
        std::size_t m = 0;
        for (const auto face : topology.faces()) {
            const auto h = topology.f_halfedge(face.id);
            const auto [a, b] = topology.he_vertices(h);
            const auto c = topology.he_to(topology.he_next(h));
            if (!mesh.face_paint.empty()) {
                mesh.face_paint[m] = mesh.face_paint[face.id.idx];
            }
            if (!mesh.face_sources.empty()) {
                mesh.face_sources[m] = mesh.face_sources[face.id.idx];
            }
            mesh.faces[m++] = {remap[a.idx], remap[b.idx], remap[c.idx]};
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
    Engine(Mesh& m, const Options& o) : mesh(m), opt(o) {}
    Stats run(std::size_t target, std::vector<FeatureEdge>* output_features,
              std::vector<std::size_t>* survivors = nullptr) {
        check_options();
        stats.input_faces = mesh.faces.size();
        normal_cos = cos_deg(opt.max_normal_change_deg);
        normalize_input();
        for (const auto& [a, b] : opt.crease_edges) {
            if (a >= pos.size() || b >= pos.size() || a == b) {
                invalid("invalid user crease indices");
            }
        }
        build_topology();
        build_quadrics();
        classify_edges();
        classify_vertices();
        if (topology.n_faces() > target) {
            decimate(target);
        }
        compact(output_features, survivors);
        stats.output_faces = topology.n_faces();
        stats.target_reached = stats.output_faces <= target;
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
                                      std::vector<std::size_t>& survivors) {
    return Engine(mesh, opt).run(target, nullptr, &survivors);
}
} // namespace fm
