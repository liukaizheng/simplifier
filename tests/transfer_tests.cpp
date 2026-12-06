#include "facet_paint.hpp"
#include "topology.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>

namespace {
using namespace fm;
using namespace fm::cli;
using W = std::array<double, 3>;
using P = std::array<Vec3, 3>;
void check(bool ok, const char* msg) {
    if (!ok) {
        throw std::runtime_error(msg);
    }
}
Subdivision tip(double t, std::uint8_t ink, std::uint8_t base) {
    return {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1 - t, t, 0}, {1 - t, 0, t}},
            {{0, 3, 4}, {3, 1, 2}, {3, 2, 4}},
            {ink, base, base}};
}
constexpr std::size_t n = 8;
FacetProject swatch() {
    FacetProject p;
    p.name = "local paint knots";
    for (std::size_t y = 0; y <= n; ++y) {
        for (std::size_t x = 0; x <= n; ++x) {
            p.mesh.vertices.push_back(
                {20. + x, -10. + y, 2. + .25 * x - .5 * y});
        }
    }
    for (std::size_t y = 0; y < n; ++y) {
        for (std::size_t x = 0; x < n; ++x) {
            std::size_t a = y * (n + 1) + x, b = a + 1, d = a + n + 1,
                        c = d + 1;
            p.mesh.faces.insert(p.mesh.faces.end(), {{a, b, c}, {a, c, d}});
            for (int j = 0; j < 2; ++j) {
                p.mesh.face_paint.push_back(palette_size + p.details.size());
                // Different cuts on each side of the original diagonal. Half
                // the brush tips are much too small for a sampling grid.
                p.details.push_back(
                    tip(j ? .002 : .27, j ? 4 : 12, x < n / 2 ? 0 : 15));
            }
        }
    }
    return p;
}
P points(const Mesh& m, std::size_t f) {
    auto [a, b, c] = m.faces[f];
    return {m.vertices[a], m.vertices[b], m.vertices[c]};
}
Vec3 eval(P p, W w) {
    return {w[0] * p[0].x + w[1] * p[1].x + w[2] * p[2].x,
            w[0] * p[0].y + w[1] * p[1].y + w[2] * p[2].y,
            w[0] * p[0].z + w[1] * p[1].z + w[2] * p[2].z};
}
double area(Vec3 a, Vec3 b, Vec3 c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}
struct Piece {
    P p;
    std::size_t label;
};
std::vector<Piece> pieces(const FacetProject& p) {
    std::vector<Piece> out;
    for (std::size_t f = 0; f < p.mesh.faces.size(); ++f) {
        auto tri = points(p.mesh, f);
        std::size_t id = p.mesh.face_paint[f];
        if (id < palette_size) {
            out.push_back({tri, id});
        } else {
            const auto& s = p.details[id - palette_size];
            for (std::size_t i = 0; i < s.labels.size(); ++i) {
                auto [a, b, c] = s.triangles[i];
                out.push_back({{eval(tri, s.uvs[a]), eval(tri, s.uvs[b]),
                                eval(tri, s.uvs[c])},
                               s.labels[i]});
            }
        }
    }
    return out;
}
int label_at(const std::vector<Piece>& parts, Vec3 p) {
    for (const auto& part : parts) {
        auto [a, b, c] = part.p;
        if (area(a, b, p) >= -1e-14 && area(b, c, p) >= -1e-14 &&
            area(c, a, p) >= -1e-14) {
            return part.label;
        }
    }
    return -1;
}
void dense_swatch(const std::filesystem::path& dir) {
    const auto original = swatch();
    auto protected_mesh = original.mesh;
    check(simplify(protected_mesh, 2).collapses == 0,
          "protect control did not lock dense artwork");
    Mesh plain{original.mesh.vertices, original.mesh.faces};
    auto geometry = make_transfer_mesh(original);
    simplify(plain, 2);
    auto report = process(geometry, 2, {}, Mode::automatic);
    check(report.work.collapses > 0 && geometry.faces.size() == 2 &&
              plain.faces == geometry.faces &&
              plain.vertices.size() == geometry.vertices.size(),
          "paint constrained geometry");
    for (std::size_t i = 0; i < plain.vertices.size(); ++i) {
        auto a = plain.vertices[i], b = geometry.vertices[i];
        check(a.x == b.x && a.y == b.y && a.z == b.z,
              "paint changed a collapse position");
    }
    PaintTransferStats r;
    auto lod = reproject_paint(original, std::move(geometry), &r);
    check(r.projected_faces == 2 && r.sampled_faces == 0 &&
              lod.details.size() == 2,
          "dense planar cuts not transferred by clipping");
    auto path = (dir / "transferred.facet.json").string();
    write_facet(path, lod);
    lod = read_facet(path);
    check(lod.name == original.name && lod.mesh.faces.size() == 2,
          "round trip changed parent mesh");
    auto before = pieces(original), after = pieces(lod);
    std::array<double, palette_size> delta{};
    for (auto part : before) {
        delta[part.label] += area(part.p[0], part.p[1], part.p[2]);
    }
    for (auto part : after) {
        delta[part.label] -= area(part.p[0], part.p[1], part.p[2]);
    }
    for (double d : delta) {
        check(std::abs(d) < 1e-10, "changed projected area of a color");
    }
    for (auto part : before) {
        auto p = eval(part.p, {.2, .3, .5});
        check(label_at(after, p) == static_cast<int>(part.label),
              "lost a small painted island");
    }
    for (int x = 0; x < 97; ++x) {
        for (int y = 0; y < 79; ++y) {
            Vec3 p{20 + (x + .37) * n / 97, -10 + (y + .61) * n / 79, 0};
            int label = label_at(before, p);
            check(label >= 0 && label == label_at(after, p),
                  "flat swatch sample changed color");
        }
    }
}
void uniform_halves() {
    auto p = swatch();
    p.details.clear();
    for (std::size_t f = 0; f < p.mesh.faces.size(); ++f) {
        p.mesh.face_paint[f] = (f / 2) % n < n / 2 ? 0 : 15;
    }
    auto lod = make_transfer_mesh(p);
    simplify(lod, 2);
    auto cells = pieces(reproject_paint(p, std::move(lod)));
    check(cells.size() < p.mesh.faces.size() / 4,
          "retained the old interior grid in the new paint partition");
    for (const auto& cell : cells) {
        for (auto v : cell.p) {
            check(cell.label == 0
                      ? v.x <= 20 + n / 2 + 1e-12
                      : (cell.label == 15 && v.x >= 20 + n / 2 - 1e-12),
                  "compaction crossed the straight color seam");
        }
    }
}
void curved_cap() {
    // Four sloping triangles simplify to a flat square. The brush tip and
    // the four color regions should still have the same orthogonal footprint.
    FacetProject p{
        "cap",
        {{{-1, -1, 0}, {1, -1, 0}, {1, 1, 0}, {-1, 1, 0}, {0, 0, .18}},
         {{0, 1, 4}, {1, 2, 4}, {2, 3, 4}, {3, 0, 4}},
         {palette_size, 6, 15, 11}},
        {tip(.08, 2, 0)}};
    auto m = make_transfer_mesh(p);
    auto report = process(m, 2, {}, Mode::strict);
    check(report.output_faces == 2, "cap not flattened");
    PaintTransferStats r;
    auto lod = reproject_paint(p, std::move(m), &r);
    check(r.sampled_faces == 0 && r.projected_faces == 2,
          "curved cap not covered by projected pieces");
    auto after = pieces(lod);
    for (auto part : pieces(p)) {
        auto q = eval(part.p, {.32, .37, .31});
        check(label_at(after, q) == static_cast<int>(part.label),
              "curved cap lost source paint");
    }
}
void sheets_and_fallback(const std::filesystem::path& dir) {
    FacetProject p{"sheets",
                   {{{0, 0, 0},
                     {1, 0, 0},
                     {0, 1, 0},
                     {0, 0, .01},
                     {1, 0, .01},
                     {0, 1, .01}},
                    {{0, 1, 2}, {3, 4, 5}},
                    {palette_size, 9}},
                   {tip(.6, 1, 15)}};
    // First an exact projected cover on a different plane, then an overhang
    // requiring nearest-surface sampling. The WRONG sheet is closer throughout.
    for (bool gap : {false, true}) {
        Mesh m{{{0, 0, .009}, {1, 0, .009}, {0, gap ? 1.15 : 1., .009}},
               {{0, 1, 2}},
               {},
               {0}};
        PaintTransferStats stats;
        auto lod = reproject_paint(p, std::move(m), &stats);
        check(stats.sampled_faces == std::size_t(gap) &&
                  stats.projected_faces == std::size_t(!gap),
              "unexpected transfer path for offset sheet");
        auto part = pieces(lod);
        check(label_at(part, {.05, .05, 0}) == 1 &&
                  label_at(part, {.7, .1, 0}) == 15,
              "wrong closest source label");
        for (auto t : part) {
            check(t.label == 1 || t.label == 15,
                  "paint bled from nearby sheet");
        }
        write_facet((dir / "offset.facet.json").string(), lod);
    }
}
void topology(const std::filesystem::path& dir) {
    FacetProject p{"opposite",
                   {{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}},
                    {{0, 1, 2}, {2, 1, 0}},
                    {palette_size, palette_size + 1}},
                   {tip(.2, 2, 8), tip(.5, 4, 11)}};
    auto m = make_transfer_mesh(p);
    auto rep = process(m, 2, {}, Mode::repair_only);
    check(rep.subdivided_faces == 1 && rep.path == Path::repaired &&
              m.face_sources == std::vector<std::size_t>{0, 1, 1, 1},
          "lost repaired-side source IDs");
    PaintTransferStats stats;
    auto lod = reproject_paint(p, std::move(m), &stats);
    check(stats.sampled_faces == 0 && lod.mesh.faces.size() == 4,
          "two-sided paint did not transfer");
    for (auto t : pieces(lod)) {
        bool front = area(t.p[0], t.p[1], t.p[2]) > 0;
        check(front ? (t.label == 2 || t.label == 8)
                    : (t.label == 4 || t.label == 11),
              "opposite sides exchanged artwork");
    }
    write_facet((dir / "repaired.facet.json").string(), lod);
    auto src = swatch();
    std::size_t a = src.mesh.vertices.size();
    src.mesh.vertices.insert(src.mesh.vertices.end(),
                             {{40, 0, 0}, {41, 0, 0}, {40, 1, 0}});
    src.mesh.faces.insert(src.mesh.faces.end(), 2, Triangle{a, a + 1, a + 2});
    src.mesh.face_paint.insert(src.mesh.face_paint.end(), {3, 6});
    m = make_transfer_mesh(src);
    rep = process(m, 8, {}, Mode::automatic);
    check(rep.path == Path::frozen && rep.work.collapses > 0,
          "frozen stitching not exercised");
    lod = reproject_paint(src, std::move(m), &stats);
    auto end = lod.mesh.face_paint.end();
    check(end[-2] == 3 && end[-1] == 6 && stats.copied_faces >= 2,
          "indistinguishable frozen faces exchanged paint");
}
} // namespace
int main(int argc, char** argv) {
    try {
        check(argc == 2, "expected scratch directory");
        std::filesystem::create_directories(argv[1]);
        dense_swatch(argv[1]);
        uniform_halves();
        curved_cap();
        sheets_and_fallback(argv[1]);
        topology(argv[1]);
        std::cout << "geometry-first paint transfer, side identity and "
                     "fallback passed\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
