#include "topology.hpp"
#include "strict_internal.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>

namespace {
using namespace fm;
using namespace fm::cli;
void check(bool ok, const char* why) {
    if (!ok) {
        throw std::runtime_error(why);
    }
}
bool eq(Vec3 a, Vec3 b) { return a.x == b.x && a.y == b.y && a.z == b.z; }
bool equal(const Mesh& a, const Mesh& b) {
    return a.faces == b.faces &&
           std::equal(a.vertices.begin(), a.vertices.end(), b.vertices.begin(),
                      b.vertices.end(), eq);
}
void strict_accepts(Mesh mesh) {
    auto s = simplify(mesh, mesh.faces.size());
    check(s.target_reached, "strict readback failed");
}
void rejects(Mesh mesh, Mode mode) {
    try {
        process(mesh, 0, {}, mode);
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error("unexpected acceptance");
}
void direct_and_errors() {
    Mesh a = {{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {.5, .5, 0}},
              {{0, 1, 4}, {1, 2, 4}, {2, 3, 4}, {3, 0, 4}}},
         b = a;
    auto s = simplify(a, 2);
    auto r = process(b, 2, {}, Mode::automatic);
    check(r.path == Path::direct && equal(a, b) &&
              r.work.collapses == s.collapses,
          "direct fast path changed");
    auto m = b;
    m.faces[0][0] = 999;
    rejects(m, Mode::automatic);
    m = b;
    m.faces[0][0] = m.faces[0][1];
    rejects(m, Mode::automatic);
    m = b;
    m.vertices[0].x = std::numeric_limits<double>::infinity();
    rejects(m, Mode::automatic);
    Options o;
    o.feature_tolerance = -.1;
    try {
        process(b, 2, o, Mode::automatic);
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error("invalid options bypassed by auto mode");
}
void collinear_patch() {
    Mesh a = {{{0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {0, 2, 0}},
              {{2, 0, 1}, {0, 2, 3}}};
    rejects(a, Mode::strict);
    Mesh orphan = a;
    orphan.faces.resize(1);
    rejects(orphan, Mode::automatic);
    // The opposite patch must not get cut open or welded to an existing BD
    // edge.
    Mesh blocked = a;
    blocked.vertices.push_back({1, 1, 1});
    blocked.faces.push_back({1, 3, 4});
    rejects(blocked, Mode::automatic);
    auto before = a.vertices;
    auto r = process(a, 2, {}, Mode::automatic);
    check(r.path == Path::repaired && r.collinear_flips == 1 &&
              a.faces.size() == 2,
          "collinear classification");
    check(std::equal(before.begin(), before.end(), a.vertices.begin(),
                     a.vertices.end(), eq),
          "moved collinear-patch vertex");
    double area2 = 0;
    for (auto [i, j, k] : a.faces) {
        auto p = a.vertices[i], q = a.vertices[j], s = a.vertices[k];
        double n = (q.x - p.x) * (s.y - p.y) - (s.x - p.x) * (q.y - p.y);
        check(n > 0, "flipped repaired patch");
        area2 += n;
    }
    check(area2 == 4, "collinear flip changed patch area");
    strict_accepts(a);
}
void strict_connectivity_and_area_priority() {
    using fm::detail::Issue;
    const auto expect_issue = [](Mesh mesh, Issue expected) {
        try {
            process(mesh, mesh.faces.size(), {}, Mode::strict);
        } catch (const fm::detail::MeshIssue& e) {
            check(e.kind == expected, "wrong strict topology error priority");
            return;
        }
        throw std::runtime_error("strict mode accepted malformed topology");
    };

    Mesh winding = {{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}},
                    {{0, 1, 2}, {0, 1, 3}}};
    expect_issue(winding, Issue::connectivity);
    winding.vertices[2] = {2, 0, 0};
    expect_issue(winding, Issue::zero_area);

    // A closed shell and an open face share only one vertex. Pairing edges
    // alone cannot see the second fan at that vertex.
    Mesh disconnected = {
        {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {-1, 0, 0}, {0, -1, 0}},
        {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {2, 0, 3}, {0, 4, 5}}};
    expect_issue(disconnected, Issue::connectivity);
    disconnected.vertices[5] = {-2, 0, 0};
    expect_issue(disconnected, Issue::zero_area);
}
void fans_and_duplicate() {
    Mesh bow = {{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {-1, 0, 0}, {0, -1, 0}},
                {{0, 1, 2}, {0, 3, 4}}};
    auto rb = process(bow, 2, {}, Mode::repair_only);
    check(rb.path == Path::repaired && rb.fan_copies == 1 &&
              bow.vertices.size() == 6,
          "bow tie not split");
    strict_accepts(bow);
    // Two oriented tetrahedral shells touch along one edge: both fan pairings
    // are unique.
    Mesh two = {
        {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {0, -1, 0}, {0, 0, -1}},
        {{0, 2, 1},
         {0, 1, 3},
         {1, 2, 3},
         {2, 0, 3},
         {0, 4, 1},
         {0, 1, 5},
         {1, 4, 5},
         {4, 0, 5}}};
    auto raw = two;
    rejects(raw, Mode::strict);
    auto r = process(two, 8, {}, Mode::automatic);
    check(r.path == Path::repaired && r.nonmanifold_edges == 1 &&
              r.fan_copies == 2 && r.frozen_faces == 0,
          "shared edge not separated into sheets");
    for (std::size_t f = 0; f < 8; ++f) {
        for (std::size_t j = 0; j < 3; ++j) {
            check(eq(raw.vertices[raw.faces[f][j]],
                     two.vertices[two.faces[f][j]]),
                  "fan split changed a corner");
        }
    }
    strict_accepts(two);
    Mesh dup = {{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, {{0, 1, 2}, {2, 1, 0}}};
    auto rd = process(dup, 2, {}, Mode::repair_only);
    check(rd.subdivided_faces == 1 && rd.input_faces == 2 &&
              rd.output_faces == 4,
          "two-sided duplicate must keep both sides");
    double pos = 0, neg = 0;
    for (auto [i, j, k] : dup.faces) {
        auto a = dup.vertices[i], b = dup.vertices[j], c = dup.vertices[k];
        check(a.z == 0 && b.z == 0 && c.z == 0, "nonplanar subdivision");
        double n = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
        if (n > 0) {
            pos += n;
        } else {
            neg += n;
        }
    }
    check(pos == 1 && neg == -1, "lost one side of a duplicate");
    strict_accepts(dup);
    // Tiny duplicates far from the global center still have an accurately
    // representable local plane.
    double e = std::ldexp(1., -14);
    Mesh tiny = {{{10, 20, 30},
                  {10 + 3 * e, 20 + e, 30 - e},
                  {10 - 2 * e, 20 + 5 * e, 30 + 3 * e},
                  {7000, 9000, 13000},
                  {7001, 9000, 13000},
                  {7000, 9001, 13000}},
                 {{0, 1, 2}, {2, 1, 0}, {3, 4, 5}}};
    auto rt = process(tiny, 5, {}, Mode::repair_only);
    check(rt.subdivided_faces == 1,
          "false rejection due to global frame cancellation");
    strict_accepts(tiny);
}
std::map<std::pair<std::size_t, std::size_t>, int> incidence(const Mesh& m) {
    std::map<std::pair<std::size_t, std::size_t>, int> e;
    for (auto t : m.faces) {
        for (int i = 0; i < 3; ++i) {
            ++e[std::minmax(t[i], t[(i + 1) % 3])];
        }
    }
    return e;
}
void ambiguous_open_sheets() {
    constexpr std::size_t n = 12;
    Mesh m;
    for (std::size_t i = 0; i <= n; ++i) {
        m.vertices.push_back({double(i), 0, 0});
    }
    // Two coincident (but differently indexed) sheets, and a third
    // perpendicular one. All three share the same open base row. Never infer
    // connectivity from coordinates.
    for (std::size_t side = 0; side < 3; ++side) {
        std::vector<std::size_t> row(n + 1);
        for (std::size_t i = 0; i <= n; ++i) {
            row[i] = i;
        }
        for (std::size_t j = 1; j <= n; ++j) {
            std::vector<std::size_t> upper;
            for (std::size_t i = 0; i <= n; ++i) {
                upper.push_back(m.vertices.size());
                m.vertices.push_back({double(i), side == 2 ? 0. : double(j),
                                      side == 2 ? double(j) : 0.});
            }
            for (std::size_t i = 0; i < n; ++i) {
                m.faces.push_back({row[i], row[i + 1], upper[i + 1]});
                m.faces.push_back({row[i], upper[i + 1], upper[i]});
            }
            row = upper;
        }
    }
    auto raw = m;
    rejects(raw, Mode::repair_only);
    auto r = process(m, raw.faces.size() / 2, {}, Mode::automatic);
    check(r.path == Path::frozen && r.frozen_faces == 6 * n &&
              r.nonmanifold_edges == n && r.collar_pins > 0 &&
              r.work.collapses > 0,
          "ambiguous geometry not isolated");
    check(m.faces.size() >= raw.faces.size() / 2 &&
              m.faces.size() < raw.faces.size(),
          "wrong total face budget");
    auto count_inc = [](const auto& edges, int n) {
        return std::count_if(edges.begin(), edges.end(),
                             [&](const auto& kv) { return kv.second == n; });
    };
    auto old = incidence(raw), now = incidence(m);
    check(count_inc(now, 3) == n && count_inc(now, 1) == count_inc(old, 1),
          "changed triple edges or boundary");
    check(std::count_if(m.vertices.begin(), m.vertices.end(),
                        [](Vec3 p) { return eq(p, {0, 12, 0}); }) == 2,
          "coincident seam pins welded");
    // Every original face touching the base is present verbatim (including
    // winding).
    std::size_t cursor = m.faces.size() - r.frozen_faces;
    for (auto t : raw.faces) {
        if (t[0] <= n || t[1] <= n || t[2] <= n) {
            auto out = m.faces.at(cursor++);
            for (int j = 0; j < 3; ++j) {
                check(eq(m.vertices[out[j]], raw.vertices[t[j]]),
                      "frozen face moved");
            }
        }
    }
    check(cursor == m.faces.size(), "lost frozen faces");
    // Balanced incidence alone must NOT choose between two unsupported
    // pairings.
    Mesh tied = {
        {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {0, -1, 0}, {0, 0, -1}},
        {{0, 1, 2}, {1, 0, 3}, {0, 1, 4}, {1, 0, 5}}};
    rejects(tied, Mode::repair_only);
    auto rt = process(tied, 0, {}, Mode::automatic);
    check(rt.path == Path::frozen && rt.nonmanifold_edges == 1 &&
              rt.frozen_faces == 4,
          "guessed a balanced pairing");
    Mesh wrong = {{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}},
                  {{0, 1, 2}, {0, 3, 2}}};
    auto untouched = wrong;
    auto w = process(wrong, 0, {}, Mode::automatic);
    check(w.path == Path::frozen && w.frozen_faces == 2 &&
              w.work.input_faces == 0 && w.winding_conflicts == 1 &&
              equal(wrong, untouched),
          "fully frozen case");
}
} // namespace
int main() {
    try {
        direct_and_errors();
        collinear_patch();
        strict_connectivity_and_area_priority();
        fans_and_duplicate();
        ambiguous_open_sheets();
        std::cout << "automatic topology pipeline passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
