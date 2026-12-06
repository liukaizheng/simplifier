#include "facet_paint.hpp"
#include "json_reader.hpp"
#include "mesh_edges.hpp"
#include "topology.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <unordered_map>

namespace {
using namespace fm;
using namespace fm::cli;
void check(bool ok, const char* why) {
    if (!ok) {
        throw std::runtime_error(why);
    }
}
void full_width_indices() {
    using namespace fm::detail;
    static_assert(std::is_same_v<Triangle::value_type, std::size_t>);
    const auto parse = [](std::string_view text) {
        json::Reader r(text);
        const auto n = r.unsigned_integer();
        r.finish();
        return n;
    };
    const auto max = std::numeric_limits<std::size_t>::max();
    const auto digits = std::to_string(max);
    check(parse(digits) == max && parse(digits + "0e-1") == max,
          "JSON index lost precision near the native limit");
    check(parse("-0.0") == 0 && parse("0.02e+2") == 2 && parse("12.00") == 12,
          "integral JSON number spellings no longer accepted");
    const auto reject = [&](std::string_view text) {
        try {
            parse(text);
        } catch (const std::runtime_error&) {
            return;
        }
        throw std::runtime_error("invalid JSON index accepted");
    };
    reject(digits + "0");
    reject(digits + ".1");
    reject("-1");
    reject("2e-1");

    if constexpr (std::numeric_limits<std::size_t>::digits > 32) {
        // These distinct edges used to have the same packed key.
        const auto wide = static_cast<std::size_t>(0x100000002ULL);
        std::unordered_map<EdgeKey, int, EdgeKeyHash> edges;
        edges[edge_key(1, 2)] = 1;
        edges[edge_key(1, wide)] = 2;
        check(edges.size() == 2 && edges.at(edge_key(2, 1)) == 1 &&
                  edges.at(edge_key(wide, 1)) == 2,
              "undirected edge key lost endpoint bits");
    }
}
bool same(Vec3 p, Vec3 q) { return p.x == q.x && p.y == q.y && p.z == q.z; }
constexpr std::size_t n = 12, detail_face = 2 * (4 * n + 8);
FacetProject swatch() {
    FacetProject p;
    p.name = u8"\u7ec6\u7ebf \"LOD\" \\ \n\U0001f58c";
    auto& m = p.mesh;
    for (std::size_t y = 0; y <= n; ++y) {
        for (std::size_t x = 0; x <= n; ++x) {
            m.vertices.push_back({double(x), double(y), 0});
        }
    }
    for (std::size_t y = 0; y < n; ++y) {
        for (std::size_t x = 0; x < n; ++x) {
            std::size_t a = y * (n + 1) + x, b = a + 1, d = a + n + 1,
                        c = d + 1;
            m.faces.push_back({a, b, c});
            m.faces.push_back({a, c, d});
            m.face_paint.insert(m.face_paint.end(), 2, x < n / 2 ? 0 : 15);
        }
    }
    // Tiny painted tip in an otherwise uniform region: a centroid or
    // majority-color transfer would erase it entirely.
    p.details.push_back(
        {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {.99, .01, 0}, {.99, 0, .01}},
         {{0, 3, 4}, {3, 1, 2}, {3, 2, 4}},
         {2, 15, 15}});
    m.face_paint[detail_face] = palette_size;
    return p;
}
void check_swatch(const FacetProject& before, const FacetProject& lod) {
    const auto& m = lod.mesh;
    check(m.face_paint.size() == m.faces.size(), "misaligned paint IDs");
    check(lod.name == before.name && lod.details.size() == 1,
          "lost project name or detail");
    const auto &a = before.details[0], &b = lod.details[0];
    check(a.uvs == b.uvs && a.triangles == b.triangles && a.labels == b.labels,
          "tiny stroke changed");
    double area[2]{};
    int mixed = 0;
    for (std::size_t f = 0; f < m.faces.size(); ++f) {
        std::size_t id = m.face_paint[f];
        const auto t = m.faces[f];
        if (id == 5 || id == 6) {
            continue; // detached frozen defect in the second test
        }
        if (id == palette_size) {
            ++mixed;
            for (int j = 0; j < 3; ++j) {
                const auto v = before.mesh.faces[detail_face][j];
                check(same(m.vertices[t[j]], before.mesh.vertices[v]),
                      "mixed face moved or reordered");
            }
        } else {
            check(id == 0 || id == 15, "unexpected palette label");
        }
        for (std::size_t v : t) {
            check(id ? m.vertices[v].x >= n / 2 : m.vertices[v].x <= n / 2,
                  "flat color seam crossed or mislabelled");
        }
        auto p = m.vertices[t[0]], q = m.vertices[t[1]], r = m.vertices[t[2]];
        area[id != 0] +=
            ((q.x - p.x) * (r.y - p.y) - (q.y - p.y) * (r.x - p.x)) / 2;
    }
    check(mixed == 1, "lost or duplicated mixed face");
    for (double a2 : area) {
        check(std::abs(a2 - n * n / 2.) < 1e-10, "color region changed area");
    }
}
void compact_and_roundtrip(const std::filesystem::path& dir) {
    auto original = swatch();
    const auto path = (dir / "swatch.facet.json").string();
    write_facet(path, original);
    auto p = read_facet(path);
    Options opt;
    opt.sharp_angle_deg =
        180; // disabling dihedral creases must not disable color seams
    const auto target = p.mesh.faces.size() / 4;
    auto s = simplify(p.mesh, target, opt);
    check(s.target_reached && s.collapses > 0 && s.output_faces == target,
          "same-color regions not simplified");
    write_facet(path, p);
    check_swatch(original, read_facet(path));
}
void topology_paths() {
    auto p = swatch();
    std::size_t a = p.mesh.vertices.size();
    p.mesh.vertices.insert(p.mesh.vertices.end(),
                           {{20, 0, 0}, {21, 0, 0}, {20, 1, 0}});
    p.mesh.faces.insert(p.mesh.faces.end(), 2, Triangle{a, a + 1, a + 2});
    p.mesh.face_paint.insert(p.mesh.face_paint.end(), {5, 6});
    auto orig = p;
    auto r = process(p.mesh, orig.mesh.faces.size() / 2, {}, Mode::automatic);
    check(r.path == Path::frozen && r.frozen_faces == 2 && r.work.collapses > 0,
          "expected stitched work and frozen faces");
    auto end = p.mesh.face_paint.end();
    check(end[-2] == 5 && end[-1] == 6,
          "frozen coincident faces exchanged colors");
    check_swatch(orig, p);

    // Opposite sides have different artwork, even at identical coordinates.
    Mesh sides = {{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}},
                  {{0, 1, 2}, {2, 1, 0}},
                  {7, palette_size}};
    auto before = sides;
    auto rr = process(sides, 2, {}, Mode::repair_only);
    check(rr.path == Path::repaired && rr.subdivided_faces == 1 &&
              sides.face_paint ==
                  std::vector<std::size_t>{7, palette_size, 7, 7},
          "repaired side did not inherit uniform paint");
    for (int j = 0; j < 3; ++j) {
        check(same(sides.vertices[sides.faces[1][j]],
                   before.vertices[before.faces[1][j]]),
              "repaired mixed side changed");
    }
    before.face_paint[0] = palette_size + 1;
    sides = before;
    rr = process(sides, 0, {}, Mode::automatic);
    check(rr.path == Path::frozen && sides.faces == before.faces &&
              sides.face_paint == before.face_paint,
          "mixed duplicates must stay intact");
    try {
        process(sides, 0, {}, Mode::repair_only);
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error("repair-only changed a detailed duplicate");
}
} // namespace
int main(int argc, char** argv) {
    try {
        check(argc == 2, "expected a scratch directory");
        std::filesystem::create_directories(argv[1]);
        full_width_indices();
        compact_and_roundtrip(argv[1]);
        topology_paths();
        std::cout
            << "paint constraints, topology paths and round trip passed\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
