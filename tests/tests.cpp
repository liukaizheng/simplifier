#include "feature_mesh.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace fm;
void check(bool ok, const char* message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}
Vec3 sub(Vec3 a, Vec3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
Vec3 cross(Vec3 a, Vec3 b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z,
            a.x * b.y - a.y * b.x};
}
double dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
Vec3 normal(const Mesh& m, Triangle f) {
    return cross(sub(m.vertices[f[1]], m.vertices[f[0]]),
                 sub(m.vertices[f[2]], m.vertices[f[0]]));
}
bool eq(Vec3 a, Vec3 b) { return a.x == b.x && a.y == b.y && a.z == b.z; }
bool contains(const Mesh& m, Vec3 p) {
    return std::any_of(m.vertices.begin(), m.vertices.end(),
                       [&](Vec3 q) { return eq(p, q); });
}
using Pair = std::pair<std::size_t, std::size_t>;
using Graph = std::vector<std::vector<std::size_t>>;
int components(const Graph& g) {
    std::vector<bool> seen(g.size());
    int count = 0;
    for (std::size_t v = 0; v < g.size(); ++v) {
        if (!seen[v] && !g[v].empty()) {
            ++count;
            std::vector<std::size_t> stack{v};
            seen[v] = true;
            while (!stack.empty()) {
                std::size_t a = stack.back();
                stack.pop_back();
                for (std::size_t b : g[a]) {
                    if (!seen[b]) {
                        seen[b] = true;
                        stack.push_back(b);
                    }
                }
            }
        }
    }
    return count;
}
struct Edge {
    std::vector<std::size_t> faces;
    int balance = 0;
};
// Independent face-soup audit: no reliance on the simplifier's halfedges or
// edge labels.
std::map<Pair, Edge> audit(const Mesh& m, int euler, int shells, int loops) {
    std::map<Pair, Edge> edges;
    std::set<Triangle> unique;
    Graph adj(m.vertices.size()), rim(m.vertices.size());
    std::vector<std::vector<Pair>> links(m.vertices.size());
    for (std::size_t f = 0; f < m.faces.size(); ++f) {
        auto t = m.faces[f], sorted = t;
        std::sort(sorted.begin(), sorted.end());
        check(sorted[0] != sorted[1] && sorted[1] != sorted[2] &&
                  sorted[2] < m.vertices.size(),
              "invalid output indices");
        check(unique.insert(sorted).second, "duplicate output face");
        Vec3 n = normal(m, t);
        check(std::isfinite(dot(n, n)) && dot(n, n) > 0,
              "degenerate output face");
        for (int j = 0; j < 3; ++j) {
            std::size_t a = t[j], b = t[(j + 1) % 3];
            auto& e = edges[std::minmax(a, b)];
            e.faces.push_back(f);
            e.balance += a < b ? 1 : -1;
            links[a].emplace_back(b, t[(j + 2) % 3]);
        }
    }
    for (auto& item : edges) {
        auto [a, b] = item.first;
        auto& e = item.second;
        adj[a].push_back(b);
        adj[b].push_back(a);
        if (e.faces.size() == 1) {
            rim[a].push_back(b);
            rim[b].push_back(a);
        } else {
            check(e.faces.size() == 2 && e.balance == 0,
                  "bad edge incidence or winding");
        }
    }
    for (std::size_t v = 0; v < adj.size(); ++v) {
        check(!adj[v].empty() && (rim[v].empty() || rim[v].size() == 2),
              "isolated or bad boundary vertex");
        std::map<std::size_t, std::size_t> local;
        for (std::size_t w : adj[v]) {
            local[w] = local.size();
        }
        Graph fan(local.size());
        for (auto [a, b] : links[v]) {
            fan[local.at(a)].push_back(local.at(b));
            fan[local.at(b)].push_back(local.at(a));
        }
        check(components(fan) == 1, "disconnected output vertex link");
    }
    check(int(m.vertices.size()) - int(edges.size()) + int(m.faces.size()) ==
              euler,
          "Euler characteristic changed");
    check(components(adj) == shells && components(rim) == loops,
          "components or boundary loops changed");
    return edges;
}
Mesh grid(std::size_t n, bool fold) {
    Mesh m;
    for (std::size_t j = 0; j <= n; ++j) {
        for (std::size_t i = 0; i <= n; ++i) {
            double x = 2.0 * i / n - 1;
            m.vertices.push_back(
                {x, double(j) / n, fold ? .75 * std::abs(x) : 0.0});
        }
    }
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < n; ++i) {
            std::size_t a = j * (n + 1) + i, b = a + 1, c = a + n + 1,
                        d = c + 1;
            m.faces.push_back({a, b, d});
            m.faces.push_back({a, d, c});
        }
    }
    return m;
}
void folded_sheet() {
    Mesh m = grid(16, true), copy = m;
    auto s = simplify(m, 96);
    simplify(copy, 96);
    check(s.target_reached && s.output_faces == 96 && s.crease_edges == 16 &&
              s.locked_vertices == 6,
          "fold counts");
    check(copy.faces == m.faces &&
              std::equal(copy.vertices.begin(), copy.vertices.end(),
                         m.vertices.begin(), m.vertices.end(), eq),
          "nondeterministic result");
    auto edges = audit(m, 1, 1, 1);
    Graph ridge(m.vertices.size());
    double length = 0;
    for (auto& item : edges) {
        auto [a, b] = item.first;
        auto p = m.vertices[a], q = m.vertices[b];
        if (p.x == 0 && q.x == 0) {
            const auto& fs = item.second.faces;
            check(fs.size() == 2, "ridge on wrong boundary");
            auto n = normal(m, m.faces[fs[0]]), k = normal(m, m.faces[fs[1]]);
            check(dot(n, k) < 0.5 * std::sqrt(dot(n, n) * dot(k, k)),
                  "lost dihedral");
            ridge[a].push_back(b);
            ridge[b].push_back(a);
            length += std::abs(p.y - q.y);
        }
    }
    check(components(ridge) == 1 && std::abs(length - 1) < 1e-12,
          "broken ridge");
    for (auto p : m.vertices) {
        check(std::abs(p.z - .75 * std::abs(p.x)) < 1e-8,
              "surface drift on planar patch");
    }
    for (auto f : m.faces) {
        check(normal(m, f).z > 0, "folded sheet flipped");
    }
    for (double x : {-1., 0., 1.}) {
        for (double y : {0., 1.}) {
            check(contains(m, {x, y, .75 * std::abs(x)}),
                  "moved crease endpoint or corner");
        }
    }
}
Mesh cube() {
    return {{{-1, -1, -1},
             {1, -1, -1},
             {1, 1, -1},
             {-1, 1, -1},
             {-1, -1, 1},
             {1, -1, 1},
             {1, 1, 1},
             {-1, 1, 1}},
            {{0, 2, 1},
             {0, 3, 2},
             {4, 5, 6},
             {4, 6, 7},
             {0, 1, 5},
             {0, 5, 4},
             {1, 2, 6},
             {1, 6, 5},
             {2, 3, 7},
             {2, 7, 6},
             {3, 0, 4},
             {3, 4, 7}}};
}
void subdivide(Mesh& m, bool sphere) {
    std::map<Pair, std::size_t> mids;
    std::vector<Triangle> fs;
    auto midpoint = [&](std::size_t i, std::size_t j) {
        Pair k = std::minmax(i, j);
        auto it = mids.find(k);
        if (it != mids.end()) {
            return it->second;
        }
        Vec3 a = m.vertices[i], b = m.vertices[j],
             p = {(a.x + b.x) / 2, (a.y + b.y) / 2, (a.z + b.z) / 2};
        if (sphere) {
            double r = std::sqrt(dot(p, p));
            p = {p.x / r, p.y / r, p.z / r};
        }
        std::size_t v = m.vertices.size();
        m.vertices.push_back(p);
        mids[k] = v;
        return v;
    };
    for (auto [a, b, c] : m.faces) {
        auto i = midpoint(a, b), j = midpoint(b, c), k = midpoint(c, a);
        fs.insert(fs.end(), {{a, i, k}, {i, b, j}, {k, j, c}, {i, j, k}});
    }
    m.faces.swap(fs);
}
Mesh tetrahedron() {
    return {{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}},
            {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {2, 0, 3}}};
}
void solid_cases() {
    auto m = cube();
    auto s = simplify(m, 6);
    check(!s.target_reached && m.faces.size() == 12 && s.crease_edges == 12 &&
              s.locked_vertices == 8,
          "cube must not lose corners");
    for (int i = 0; i < 2; ++i) {
        subdivide(m, false);
    }
    s = simplify(m, 12);
    audit(m, 2, 1, 0);
    check(s.target_reached && m.vertices.size() == 8 && s.locked_vertices == 8,
          "subdivided cube failed to reduce to eight corners");
    for (auto p : cube().vertices) {
        check(contains(m, p), "cube corner displaced");
    }
    Mesh ball = {
        {{0, 0, 1}, {0, 0, -1}, {1, 0, 0}, {0, 1, 0}, {-1, 0, 0}, {0, -1, 0}},
        {}};
    for (std::size_t i = 0; i < 4; ++i) {
        std::size_t a = 2 + i, b = 2 + (i + 1) % 4;
        ball.faces.push_back({0, a, b});
        ball.faces.push_back({1, b, a});
    }
    for (int i = 0; i < 3; ++i) {
        subdivide(ball, true);
    }
    s = simplify(ball, 101);
    audit(ball, 2, 1, 0);
    check(!s.target_reached && ball.faces.size() == 102,
          "closed mesh must respect odd budget without undershoot");
    for (auto f : ball.faces) {
        check(dot(normal(ball, f), ball.vertices[f[0]]) > 0, "sphere foldover");
    }
    for (auto p : ball.vertices) {
        check(std::abs(std::sqrt(dot(p, p)) - 1) < .1,
              "excessive sphere drift");
    }
    auto tet = tetrahedron();
    Options o;
    o.sharp_angle_deg = 180;
    s = simplify(tet, 0, o);
    check(!s.target_reached && s.locked_vertices == 0 && tet.faces.size() == 4,
          "tetrahedron link edge not protected");
}
void rejected_cheapest_edges() {
    // The tiny tetrahedron offers six cheap but topologically forbidden
    // edges. Rejecting them must not stop the search of the sheet.
    auto m = grid(2, false), tet = tetrahedron();
    const auto offset = m.vertices.size();
    for (auto& p : tet.vertices) {
        p = {2 + .001 * p.x, .001 * p.y, .001 * p.z};
        m.vertices.push_back(p);
    }
    for (const auto& [a, b, c] : tet.faces) {
        m.faces.push_back({a + offset, b + offset, c + offset});
    }
    Options o;
    o.sharp_angle_deg = 180;
    const auto s = simplify(m, 10, o);
    check(s.target_reached && s.output_faces == 10,
          "candidate search stopped after rejected cheap edges");
    for (auto p : tet.vertices) {
        check(contains(m, p), "tiny tetrahedron was modified");
    }
    audit(m, 3, 2, 1);
}
void retry_after_neighbor_collapse() {
    auto m = grid(3, false);
    constexpr std::array heights{-16, 2, -2, -32};
    Options o;
    o.sharp_angle_deg = 180;
    o.max_normal_change_deg = 15;
    for (std::size_t j = 0; j < 4; ++j) {
        for (std::size_t i = 0; i < 4; ++i) {
            const auto v = 4 * j + i;
            const bool rim = i == 0 || i == 3 || j == 0 || j == 3;
            if (rim) {
                o.pinned_vertices.push_back(v);
            }
            const double z = rim ? 0.0 : heights[2 * (j - 1) + i - 1] / 64.0;
            m.vertices[v] = {double(i), double(j), z};
        }
    }
    // One edge fails the normal check, then becomes legal when a neighbor
    // collapses without changing either endpoint of the rejected edge.
    const auto s = simplify(m, 12, o);
    check(s.target_reached && s.output_faces == 12,
          "a rejected edge was not revived after a one-ring change");
    audit(m, 1, 1, 1);
}
void last_face_on_boundary() {
    Mesh m = {{{0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {2, 1, 0}, {0, 1, 0}},
              {{0, 1, 4}, {1, 3, 4}, {1, 2, 3}}};
    const auto s = simplify(m, 2);
    check(s.target_reached && s.output_faces == 2 && s.collapses == 1 &&
              !contains(m, {1, 0, 0}),
          "one remaining face must be removed at the boundary");
    audit(m, 1, 1, 1);
}
Mesh annulus(std::size_t n) {
    Mesh m;
    for (double r : {0.5, 1.0}) {
        for (std::size_t i = 0; i < n; ++i) {
            double t = 6.283185307179586 * i / n;
            m.vertices.push_back({r * std::cos(t), r * std::sin(t), 0});
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        std::size_t j = (i + 1) % n;
        m.faces.push_back({i, i + n, j + n});
        m.faces.push_back({i, j + n, j});
    }
    return m;
}
double segment_dist(Vec3 p, Vec3 a, Vec3 b) {
    auto v = sub(b, a), w = sub(p, a);
    double t = std::clamp(dot(w, v) / dot(v, v), 0., 1.);
    return std::hypot(w.x - t * v.x, w.y - t * v.y);
}
void curved_boundary() {
    auto src = annulus(64), m = src;
    Options o;
    o.feature_tolerance = 0;
    auto s = simplify(m, 0, o);
    check(m.faces.size() == src.faces.size(),
          "zero budget changed curved rims");
    m = src;
    o.feature_tolerance = .025;
    std::vector<FeatureEdge> retained;
    s = simplify(m, 0, o, &retained);
    auto edges = audit(m, 0, 1, 2);
    check(m.faces.size() < src.faces.size() / 2 && !s.target_reached,
          "curved rims not simplified or hole lost");
    std::set<Pair> labeled;
    for (const auto& e : retained) {
        Pair key = std::minmax(e.a, e.b);
        check(labeled.insert(key).second && e.is_boundary &&
                  edges.count(key) == 1 && edges.at(key).faces.size() == 1 &&
                  e.deviation_bound <= o.feature_tolerance,
              "bad migrated boundary label");
    }
    for (const auto& [e, incidences] : edges) {
        check(incidences.faces.size() != 1 || labeled.count(e) == 1,
              "lost boundary label after contraction");
    }
    double worst = 0;
    for (auto p : src.vertices) {
        double d = 1e9, uncovered = 1e9;
        for (const auto& e : retained) {
            auto a = m.vertices[e.a], b = m.vertices[e.b];
            if ((dot(a, a) > .6) == (dot(p, p) > .6)) {
                const double dist = segment_dist(p, a, b);
                d = std::min(d, dist);
                uncovered = std::min(uncovered, dist - 2 * e.deviation_bound);
            }
        }
        check(uncovered <= 1e-12, "bound did not follow its boundary edge");
        worst = std::max(worst, d);
    }
    check(worst > 0 && worst <= 2 * s.max_feature_bound + 1e-12 &&
              s.max_feature_bound <= o.feature_tolerance,
          "historical feature bound violated");
}
void user_features() {
    Mesh m = grid(8, false);
    Options o;
    o.sharp_angle_deg = 180;
    for (std::size_t j = 1; j < 7; ++j) {
        o.crease_edges.push_back({9 * j + 4, 9 * (j + 1) + 4});
    }
    std::vector<FeatureEdge> retained;
    o.pinned_vertices = {9 * 4 + 4, 9 * 4 + 2};
    auto s = simplify(m, 24, o, &retained);
    auto edges = audit(m, 1, 1, 1);
    check(s.crease_edges == 6 && s.target_reached, "user crease counts");
    for (auto p : {Vec3{0, .125, 0}, Vec3{0, .875, 0}, Vec3{0, .5, 0},
                   Vec3{-.5, .5, 0}}) {
        check(contains(m, p), "user pin or crease endpoint lost");
    }
    double length = 0;
    std::set<Pair> labels;
    for (auto e : retained) {
        Pair key = std::minmax(e.a, e.b);
        check(labels.insert(key).second && edges.count(key) == 1,
              "bad output feature indices");
        check(e.is_boundary == (edges.at(key).faces.size() == 1) &&
                  e.deviation_bound <= o.feature_tolerance,
              "bad output feature label");
        if (!e.is_boundary) {
            auto p = m.vertices[e.a], q = m.vertices[e.b];
            check(p.x == 0 && q.x == 0 && std::min(p.y, q.y) >= .125 &&
                      std::max(p.y, q.y) <= .875,
                  "displaced user crease");
            length += std::abs(p.y - q.y);
        }
    }
    for (auto& item : edges) {
        if (item.second.faces.size() == 1) {
            check(labels.count(item.first) == 1, "missing boundary label");
        }
    }
    check(std::abs(length - .75) < 1e-12, "missing user crease span");
}
void invalid_inputs() {
    auto bad = [](Mesh m, Options o = {}) {
        try {
            simplify(m, 0, o);
        } catch (const std::invalid_argument&) {
            return;
        }
        throw std::runtime_error("malformed mesh/option accepted");
    };
    auto m = grid(1, false);
    auto nan = m;
    nan.vertices[0].x = std::numeric_limits<double>::quiet_NaN();
    bad(nan);
    auto wrong = m;
    std::swap(wrong.faces[0][1], wrong.faces[0][2]);
    bad(wrong);
    auto dup = m;
    dup.faces = {{0, 1, 2}, {2, 1, 0}};
    bad(dup);
    auto zero = m;
    zero.faces = {{0, 1, 1}};
    bad(zero);
    zero.faces = {{0, 1, 4}};
    bad(zero);
    zero.vertices[2] = {0, 0, 0};
    zero.faces = {{0, 1, 2}};
    bad(zero);
    m.vertices.push_back({2, 0, 1});
    m.vertices.push_back({2, 1, 0});
    m.faces = {{0, 1, 2}, {1, 0, 3}, {0, 1, 4}};
    bad(m);
    m.faces = {{0, 1, 2}, {0, 4, 5}};
    bad(m); // two disks touching at a bow-tie vertex
    m = grid(1, false);
    Options o;
    o.crease_edges = {{1, 2}};
    bad(m, o);
    o = {};
    o.pinned_vertices = {400};
    bad(m, o);
    o = {};
    o.feature_tolerance = -.01;
    bad(m, o);
    o = {};
    o.max_normal_change_deg = 91;
    bad(m, o);
    m.vertices.push_back({1e15, 1e15, 0});
    o = {};
    o.crease_edges = {{4, 0}};
    bad(m, o); // in-range vertex ID, but not present in the topology
    o = {};
    o.pinned_vertices = {4};
    bad(m, o);
    auto s = simplify(m, 100);
    audit(m, 1, 1, 1);
    check(s.target_reached && m.vertices.size() == 4 && s.passes == 0,
          "no-op or isolated compaction");
}
void islands_and_scale() {
    auto m = grid(8, true), island = m;
    for (auto p : island.vertices) {
        m.vertices.push_back({p.x + 5, p.y, p.z});
    }
    for (auto t : island.faces) {
        for (auto& v : t) {
            v += island.vertices.size();
        }
        m.faces.push_back(t);
    }
    for (auto& p : m.vertices) {
        p = {1e12 + 32 * p.x, -1e12 + 32 * p.y, 2e12 + 32 * p.z};
    }
    auto s = simplify(m, 52);
    audit(m, 2, 2, 2);
    check(s.target_reached && s.locked_vertices == 12,
          "separate scaled islands not preserved");
    check(contains(m, {1e12, -1e12, 2e12}) &&
              contains(m, {1e12 + 160, -1e12 + 32, 2e12}),
          "translated feature corners drifted");
}
} // namespace
int main() {
    try {
        folded_sheet();
        solid_cases();
        rejected_cheapest_edges();
        retry_after_neighbor_collapse();
        last_face_on_boundary();
        curved_boundary();
        user_features();
        invalid_inputs();
        islands_and_scale();
        std::cout << "mesh invariants passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "test failed: " << e.what() << '\n';
        return 1;
    }
}
