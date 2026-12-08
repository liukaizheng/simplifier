#include "facet_internal.hpp"
#include "facet_paint.hpp"
#include "paint_partition.hpp"
#include "topology.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <numeric>
#include <set>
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
void check_domain(const Subdivision& s);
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
    const auto start = std::chrono::steady_clock::now();
    auto lod = reproject_paint(original, std::move(geometry), &r);
    const auto duration = std::chrono::steady_clock::now() - start;
    std::cout << "dense swatch reprojection (128 -> 2): "
              << std::chrono::duration<double, std::milli>(duration).count()
              << " ms\n";
    check(r.projected_faces == 2 && r.sampled_faces == 0 &&
              lod.details.size() == 2,
          "dense planar cuts not transferred by the CDT");
    auto path = (dir / "transferred.facet.json").string();
    write_facet(path, lod);
    lod = read_facet(path);
    check(lod.name == original.name && lod.mesh.faces.size() == 2,
          "round trip changed parent mesh");
    for (const auto& s : lod.details) {
        check_domain(s);
    }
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
Subdivision horizontal_cut(double t, std::uint8_t below, std::uint8_t above) {
    return {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1 - t, 0, t}, {0, 1 - t, t}},
            {{0, 1, 4}, {0, 4, 3}, {3, 4, 2}},
            {below, below, above}};
}
FacetProject overlap_fan(double rise) {
    // All five wedges are front-facing, and edge adjacency connects the
    // first to the last. Their footprints coincide, with distinct outer
    // vertex IDs. Intermediate wedges only touch the rim of the destination.
    FacetProject p{
        "connected overlap",
        {{{0, 0, 0},
          {1, 0, 0},
          {0, 1, 0},
          {-1, 0, 0},
          {0, -1, 0},
          {1, 0, rise},
          {0, 1, 0}},
         {{0, 1, 2}, {0, 2, 3}, {0, 3, 4}, {0, 4, 5}, {0, 5, 6}},
         {palette_size, 9, 10, 11, palette_size + 1}},
        {{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {.75, .25, 0}, {0, .25, .75}},
          {{0, 3, 4}, {0, 4, 2}, {3, 1, 4}},
          {1, 1, 2}},
         horizontal_cut(.25, 3, 4)}};
    // Add a T-junction to the first wedge's x = 1/4 constraint, without
    // pre-splitting the actual crossing of the color cuts at (1/4, 1/4).
    auto& s = p.details.back();
    s.uvs.push_back({.625, .25, .125});
    s.triangles[1] = {0, 4, 5};
    s.triangles.insert(s.triangles.end(), {{4, 3, 5}, {3, 0, 5}});
    s.labels.insert(s.labels.end(), {3, 3});
    return p;
}
const Subdivision& mixed_face(const FacetProject& p, std::size_t face) {
    auto id = p.mesh.face_paint.at(face);
    check(id >= palette_size, "expected a mixed destination face");
    const auto& s = p.details.at(id - palette_size);
    check(!paint::subdivision_error(s), "invalid destination partition");
    return s;
}
std::array<double, palette_size> color_areas(const Subdivision& s) {
    std::array<double, palette_size> areas{};
    for (std::size_t i = 0; i < s.triangles.size(); ++i) {
        auto [a, b, c] = s.triangles[i];
        auto point = [&](std::size_t j) {
            return Vec3{s.uvs[j][1], s.uvs[j][2], 0};
        };
        double cell = area(point(a), point(b), point(c));
        check(cell > 0, "expected a CCW, nondegenerate cell");
        areas[s.labels[i]] += cell;
    }
    return areas; // in units of the complete destination area
}
void check_domain(const Subdivision& s) {
    check(!paint::subdivision_error(s), "invalid destination partition");
    check(
        std::equal(paint::corners.begin(), paint::corners.end(), s.uvs.begin()),
        "destination corners changed order");
    for (const auto& w : s.uvs) {
        check(std::all_of(w.begin(), w.end(),
                          [](double v) { return v >= 0 && v <= 1; }) &&
                  1 - std::max(w[1], w[2]) >= std::min(w[1], w[2]),
              "exported UV outside the destination rim");
    }
    std::vector<bool> used(s.uvs.size());
    for (const auto& t : s.triangles) {
        for (auto id : t) {
            used.at(id) = true;
        }
    }
    check(std::find(used.begin(), used.end(), false) == used.end(),
          "exported UV not referenced by a domain cell");
    const auto areas = color_areas(s);
    check(std::abs(std::accumulate(areas.begin(), areas.end(), 0.) - 1) < 1e-12,
          "domain cells do not cover the unit triangle");
}
Mesh unit_target() {
    constexpr double z = 1. / 64;
    return {{{0, 0, z}, {1, 0, z}, {0, 1, z}}, {{0, 1, 2}}, {}, {0}};
}
void enclosing_source(const std::filesystem::path& dir) {
    for (double extent : {2., 0x1p36}) {
        // All three original vertices are exterior. The visible color line
        // y = 1/4 crosses both the left and diagonal sides of the target.
        FacetProject source{"uncut enclosing source",
                            {{{-extent, -extent, 0},
                              {3 * extent, -extent, 0},
                              {-extent, 3 * extent, 0}},
                             {{0, 1, 2}},
                             {palette_size}},
                            {horizontal_cut(.25 + 1. / (16 * extent), 5, 11)}};
        PaintTransferStats stats;
        auto lod = reproject_paint(source, unit_target(), &stats);
        check(stats.projected_faces == 1 && stats.sampled_faces == 0,
              "an enclosing source with all corners outside must project");
        const auto path = (dir / "enclosing.facet.json").string();
        write_facet(path, lod);
        lod = read_facet(path);
        const auto& s = mixed_face(lod, 0);
        check_domain(s);
        const auto areas = color_areas(s);
        check(std::abs(areas[5] - 7. / 16) < 1e-12 &&
                  std::abs(areas[11] - 9. / 16) < 1e-12,
              "wrong areas for a color line crossing two target edges");
        const auto cells = pieces(lod);
        check(label_at(cells, {.2, .24, 0}) == 5 &&
                  label_at(cells, {.2, .26, 0}) == 11,
              "wrong colors on the two sides of an uncut color line");
    }
}
void translated_distant_constraints() {
    const Mesh target{{{-.25, 0, .125}, {.75, 0, .125}, {-.25, 1, .125}},
                      {{0, 1, 2}},
                      {},
                      {0}};
    for (double h : {0x1p36, 0x1p54}) {
        // The shared edge x+y=0 maps to u+v=1/4. At the larger
        // extent, rounding the two distant u coordinates can erase 1/4.
        FacetProject source{"translated distant seam",
                            {{{-h, -h, 0}, {h, -h, 0}, {h, h, 0}, {-h, h, 0}},
                             {{0, 1, 3}, {1, 2, 3}},
                             {9, 4}},
                            {}};
        PaintTransferStats stats;
        const auto lod = reproject_paint(source, target, &stats);
        if (stats.projected_faces == 1) {
            check(stats.sampled_faces == 0 &&
                      lod.mesh.face_paint[0] >= palette_size,
                  "distant endpoint rounding erased a color but reported "
                  "projection");
            const auto& s = mixed_face(lod, 0);
            check_domain(s);
            const auto areas = color_areas(s);
            check(std::abs(areas[9] - 1. / 16) < 1e-12 &&
                      std::abs(areas[4] - 15. / 16) < 1e-12,
                  "distant endpoint rounding moved the shared color boundary");
            const auto cells = pieces(lod);
            check(label_at(cells, {-.2, .05, .125}) == 9 &&
                      label_at(cells, {.1, .1, .125}) == 4,
                  "wrong colors across the distant shared edge");
        } else {
            check(h == 0x1p54 && stats.projected_faces == 0 &&
                      stats.sampled_faces == 1,
                  "a faithfully representable distant seam should project");
        }

        // Keep only the positive side. Mixed paint avoids the uniform fast
        // path. The same 1/16 of the target now has no source at all.
        source.mesh.faces = {{1, 2, 3}};
        source.mesh.face_paint = {palette_size};
        source.details = {tip(.125, 7, 4)};
        reproject_paint(source, target, &stats);
        check(stats.projected_faces == 0 && stats.sampled_faces == 1,
              "distant endpoint rounding hid a real coverage gap");
    }

    {
        // Inside a single painted parent, a distant color line can move
        // without crossing any target corner: 3/8 rounds to a line at 1/2.
        constexpr double h = 0x1p51;
        const FacetProject source{
            "shifted internal color line",
            {{{-h, -h, 0}, {3 * h, -h, 0}, {-h, 3 * h, 0}},
             {{0, 1, 2}},
             {palette_size}},
            {tip(.5, 9, 4)}};
        auto shifted = target;
        for (auto& p : shifted.vertices) {
            p.x -= .125;
        }
        PaintTransferStats stats;
        const auto lod = reproject_paint(source, shifted, &stats);
        if (stats.projected_faces == 1) {
            const auto areas = color_areas(mixed_face(lod, 0));
            check(stats.sampled_faces == 0 &&
                      std::abs(areas[9] - 9. / 64) < 1e-12,
                  "distant rounding moved an interior color line");
        } else {
            check(stats.projected_faces == 0 && stats.sampled_faces == 1,
                  "an unfaithful interior color line must fall back");
        }
    }

    // Losing the x offset along a horizontal seam does not move its line.
    // Even the large input should project when its constraints stay faithful.
    constexpr double h = 0x1p54;
    FacetProject source{"distant seam with harmless rounding",
                        {{{-h, 0, 0}, {h, 0, 0}, {0, h, 0}, {0, -h, 0}},
                         {{0, 1, 2}, {1, 0, 3}},
                         {4, 9}},
                        {}};
    auto shifted = target;
    for (auto& p : shifted.vertices) {
        p.y -= .25;
    }
    PaintTransferStats stats;
    auto lod = reproject_paint(source, shifted, &stats);
    check(stats.projected_faces == 1 && stats.sampled_faces == 0,
          "rounding along an unchanged seam should not cause fallback");
    const auto areas = color_areas(mixed_face(lod, 0));
    check(std::abs(areas[9] - 7. / 16) < 1e-12,
          "rounding along an unchanged seam moved the color boundary");
}
void rounded_same_color_diagonal() {
    const Mesh target{{{0, 0, 0}, {3, 0, 0}, {0, 3, 0}}, {{0, 1, 2}}, {}, {0}};
    for (double extent : {6., 4.}) {
        // The brush tip always ends at 1/64 in target UV. At extent 4,
        // the same-color diagonal runs to (0,4/3) and rounds, unlike its
        // neighboring paint seam.
        FacetProject source{"same-color rounded diagonal",
                            {{{0, 0, 0}, {extent, 0, 0}, {0, extent, 0}},
                             {{0, 1, 2}},
                             {palette_size}},
                            {tip(3 / (64 * extent), 9, 4)}};
        PaintTransferStats stats;
        auto lod = reproject_paint(source, target, &stats);
        check(stats.projected_faces == 1 && stats.sampled_faces == 0,
              "rounding a same-parent same-color diagonal should not sample");
        const auto& s = mixed_face(lod, 0);
        check_domain(s);
        const auto areas = color_areas(s);
        check(std::abs(areas[9] - 1. / 4096) < 1e-15 &&
                  std::abs(areas[4] - 4095. / 4096) < 1e-15,
              "a redundant diagonal changed the small brush tip");
        const auto cells = pieces(lod);
        check(label_at(cells, {.01, .01, 0}) == 9 &&
                  label_at(cells, {.08, .02, 0}) == 4,
              "wrong colors around the brush tip and redundant diagonal");

        if (extent == 4.) {
            source.details[0].labels[2] = 5;
            reproject_paint(source, target, &stats);
            check(stats.projected_faces == 0 && stats.sampled_faces == 1,
                  "the same rounded diagonal must not move a real color seam");
        }
    }
}
void rounded_coplanar_parent_diagonal() {
    const Mesh target{{{0, 0, 0}, {3, 0, 0}, {0, 3, 0}}, {{0, 1, 2}}, {}, {0}};
    constexpr double cut = 3. / 64;
    // The same color partition as tip(), but each cell is now its own
    // parent. The 4-to-4 seam rounds while the real brush boundary does not.
    FacetProject source{
        "rounded same-color seam between parents",
        {{{0, 0, 0}, {4, 0, 0}, {0, 4, 0}, {cut, 0, 0}, {0, cut, 0}},
         {{0, 3, 4}, {3, 1, 2}, {3, 2, 4}},
         {9, 4, 4}},
        {}};
    PaintTransferStats stats;
    auto lod = reproject_paint(source, target, &stats);
    check(
        stats.projected_faces == 1 && stats.sampled_faces == 0,
        "rounding a seam across same-color coplanar parents should not sample");
    const auto& s = mixed_face(lod, 0);
    check_domain(s);
    const auto areas = color_areas(s);
    check(std::abs(areas[9] - 1. / 4096) < 1e-15 &&
              std::abs(areas[4] - 4095. / 4096) < 1e-15,
          "rounding across coplanar parents changed the small brush tip");
    const auto cells = pieces(lod);
    check(label_at(cells, {.01, .01, 0}) == 9 &&
              label_at(cells, {.08, .02, 0}) == 4,
          "wrong labels at the cross-parent brush tip");

    source.mesh.face_paint[2] = 5;
    reproject_paint(source, target, &stats);
    check(stats.projected_faces == 0 && stats.sampled_faces == 1,
          "moving a real seam across coplanar parents must still sample");
}
void rounded_overlap_multiplicity() {
    const Mesh target{{{0, 0, 0}, {1, 0, 0}, {0, 1, 1}}, {{0, 1, 2}}, {}, {0}};
    for (bool nearer : {false, true}) {
        // Face 0 covers the target and its brush tip is far from the
        // overlapping wedges. In the nearer case the last wedge can win,
        // so full coverage alone must not excuse a moved boundary.
        for (std::size_t wedge_label : {4u, 11u}) {
            for (bool rounded : {false, true}) {
                constexpr double y = 5. / 16;
                FacetProject source{
                    "rounded overlap multiplicity",
                    {{{0, 0, 0},
                      {1, 0, 0},
                      {0, 1, 1},
                      {-1, 0, 0},
                      {0, -1, -1},
                      {.5, y, rounded ? std::nextafter(y, 1.) : y},
                      {0, .75, .75}},
                     {{1, 2, 0}, {0, 2, 3}, {0, 3, 4}, {0, 4, 5}, {0, 5, 6}},
                     {palette_size, 4, 4, 4, wedge_label}},
                    {tip(1. / 64, 9, 4)}};
                if (nearer) {
                    for (std::size_t i = 0; i < 5; ++i) {
                        source.mesh.vertices[i].y -= .125;
                        source.mesh.vertices[i].z += .125;
                    }
                }
                PaintTransferStats stats;
                auto lod = reproject_paint(source, target, &stats);
                const bool visible_wedge = nearer && wedge_label != 4;
                if (visible_wedge && rounded) {
                    check(stats.projected_faces == 0 &&
                              stats.sampled_faces == 1,
                          "full cover is not enough when a changing layer can "
                          "win");
                    continue;
                }
                check(
                    stats.projected_faces == 1 && stats.sampled_faces == 0,
                    "rounding changed overlap count but not the visible cover");
                const auto& s = mixed_face(lod, 0);
                check_domain(s);
                const auto areas = color_areas(s);
                check(std::abs(areas[9] - 1. / 4096) < 1e-15 &&
                          std::abs(areas[11] - (visible_wedge ? 3. / 8 : 0.)) <
                              1e-15,
                      "a rounded overlap changed the visible brush tip or "
                      "winner");
                const auto cells = pieces(lod);
                check(label_at(cells, {.99, .002, .002}) == 9 &&
                          label_at(cells, {.2, .3, .3}) ==
                              (visible_wedge ? 11 : 4),
                      "wrong labels at the brush tip or in the overlap");
            }
        }
    }

    // The winning parent may itself round at exterior endpoints and on a
    // same-color diagonal. Its in-domain paint support and depth are still
    // unchanged, so it can witness that the overlapping sheets stay hidden.
    constexpr double y = 15. / 16;
    const Mesh larger_target{
        {{0, 0, 0}, {3, 0, 0}, {0, 3, 3}}, {{0, 1, 2}}, {}, {0}};
    const FacetProject extended{
        "rounded overlap with a stable inexact cover",
        {{{-1, 0, 0},
          {3, 0, 0},
          {-1, 4, 4},
          {-4, 0, 0},
          {-1, -3, -3},
          {1.5, y, std::nextafter(y, 1.)},
          {0, 2.25, 2.25}},
         {{1, 2, 0}, {0, 2, 3}, {0, 3, 4}, {0, 4, 5}, {0, 5, 6}},
         {palette_size, 4, 4, 4, 11}},
        {tip(3. / 256, 9, 4)}};
    PaintTransferStats stats;
    const auto lod = reproject_paint(extended, larger_target, &stats);
    check(stats.projected_faces == 1 && stats.sampled_faces == 0,
          "harmless rounding should not disqualify the stable cover");
    const auto& s = mixed_face(lod, 0);
    check_domain(s);
    const auto areas = color_areas(s);
    check(std::abs(areas[9] - 1. / 4096) < 1e-15 && areas[11] == 0,
          "the inexact stable layer lost paint or showed the hidden layer");
}
void crossing_overlap(const std::filesystem::path& dir) {
    constexpr double z = 1. / 64;
    Mesh m{{{0, 0, z}, {1, 0, z}, {0, 1, z}}, {{0, 1, 2}}, {}, {0}};
    PaintTransferStats stats;
    auto lod = reproject_paint(overlap_fan(1. / 8), std::move(m), &stats);
    check(stats.projected_faces == 1 && stats.sampled_faces == 0,
          "connected front-facing overlap should project, not sample");
    const auto path = (dir / "crossing.facet.json").string();
    write_facet(path, lod);
    lod = read_facet(path);
    const auto& s = mixed_face(lod, 0);
    check_domain(s);
    auto areas = color_areas(s);
    check(std::abs(areas[2] - 9. / 16) < 1e-12 &&
              std::abs(areas[3] - 1. / 8) < 1e-12 &&
              std::abs(areas[4] - 5. / 16) < 1e-12,
          "wrong visible color areas for the overlapping sheets");
    auto cells = pieces(lod);
    check(label_at(cells, {.125, .1, z}) == 3 &&
              label_at(cells, {.125, .4, z}) == 4 &&
              label_at(cells, {.5, .1, z}) == 2 &&
              label_at(cells, {.5, .4, z}) == 2,
          "wrong nearest labels on opposite sides of the crossing");

    std::size_t junction = s.uvs.size();
    for (std::size_t i = 0; i < s.uvs.size(); ++i) {
        const auto& w = s.uvs[i];
        if (std::abs(w[1] - .25) < 1e-14 && std::abs(w[2] - .25) < 1e-14) {
            check(junction == s.uvs.size(), "duplicated crossing vertex");
            junction = i;
        }
    }
    check(junction < s.uvs.size(), "missing shared crossing vertex");
    std::vector<std::array<int, 2>> radial(s.uvs.size(), {-1, -1});
    for (std::size_t i = 0; i < s.triangles.size(); ++i) {
        const auto& t = s.triangles[i];
        for (int j = 0; j < 3; ++j) {
            if (t[j] == junction) {
                auto& next = radial[t[(j + 1) % 3]][0];
                auto& prev = radial[t[(j + 2) % 3]][1];
                check(next == -1 && prev == -1, "overlapping radial edges");
                next = prev = s.labels[i];
            }
        }
    }
    std::set<std::pair<int, int>> seams;
    for (auto [a, b] : radial) {
        if (a != -1 || b != -1) {
            check(a >= 0 && b >= 0, "unpaired incident edge at the junction");
            if (a != b) {
                seams.emplace(std::minmax(a, b));
            }
        }
    }
    check(seams == std::set<std::pair<int, int>>{{2, 3}, {2, 4}, {3, 4}},
          "expected three conforming color seams at the junction");
}
void exterior_crossing(const std::filesystem::path& dir) {
    auto m = unit_target();
    m.vertices[1].x = m.vertices[2].y = 3. / 8;
    // The same two cuts intersect at (1/4,1/4), now outside the target.
    // They also share parts of the target rim with the other constraints.
    PaintTransferStats stats;
    auto lod = reproject_paint(overlap_fan(1. / 8), std::move(m), &stats);
    check(stats.projected_faces == 1 && stats.sampled_faces == 0,
          "an exterior constraint intersection should not cause fallback");
    const auto path = (dir / "exterior-crossing.facet.json").string();
    write_facet(path, lod);
    lod = read_facet(path);
    const auto& s = mixed_face(lod, 0);
    check_domain(s);
    const auto areas = color_areas(s);
    check(std::abs(areas[2] - 1. / 9) < 1e-12 &&
              std::abs(areas[4] - 1. / 9) < 1e-12 &&
              std::abs(areas[3] - 7. / 9) < 1e-12,
          "wrong colors after discarding the exterior crossing");
    const auto cells = pieces(lod);
    check(label_at(cells, {.3, .03, 0}) == 2 &&
              label_at(cells, {.03, .3, 0}) == 4 &&
              label_at(cells, {.1, .08, 0}) == 3,
          "exterior crossing changed an interior color probe");
}
void tied_depth_and_patch_isolation() {
    auto source = overlap_fan(0);
    // A disconnected patch nearer to the first destination than either of
    // its tied wedges. The second destination has the same unit footprint.
    source.mesh.vertices.insert(source.mesh.vertices.end(),
                                {{0, 0, .01}, {1, 0, .01}, {0, 1, .01}});
    source.mesh.faces.push_back({7, 8, 9});
    source.mesh.face_paint.push_back(palette_size + source.details.size());
    source.details.push_back(horizontal_cut(.5, 7, 8));
    constexpr double z = 1. / 64;
    // Start the first chart on wedge 4, so its conflicting labels are seen
    // before those of wedge 0. Equal depths must prefer the lower source ID.
    Mesh m{{{0, 0, z},
            {1, 0, z},
            {0, 1, z},
            {0, 0, 2 * z},
            {1, 0, 2 * z},
            {0, 1, 2 * z}},
           {{0, 1, 2}, {3, 4, 5}},
           {},
           {4, 5}};
    PaintTransferStats stats;
    auto lod = reproject_paint(source, std::move(m), &stats);
    check(stats.projected_faces == 2 && stats.sampled_faces == 0,
          "expected two independent projected partitions");
    auto first = color_areas(mixed_face(lod, 0));
    auto second = color_areas(mixed_face(lod, 1));
    for (std::size_t i = 0; i < palette_size; ++i) {
        double a = i == 1 ? 7. / 16 : (i == 2 ? 9. / 16 : 0.);
        double b = i == 7 ? .75 : (i == 8 ? .25 : 0.);
        check(std::abs(first[i] - a) < 1e-12, "unstable equal-depth winner");
        check(std::abs(second[i] - b) < 1e-12,
              "paint bled between destinations");
    }
}
FacetProject uniform_overlap_fan() {
    auto source = overlap_fan(0);
    source.mesh.face_paint = {1, 1, 1, 1, 2};
    source.details.clear();
    return source;
}
void check_uniform_overlap(const FacetProject& source, double size,
                           std::size_t label, const char* failure) {
    Mesh m{{{0, 0, 0}, {size, 0, 0}, {0, size, 0}}, {{0, 1, 2}}, {}, {0}};
    PaintTransferStats stats;
    auto lod = reproject_paint(source, std::move(m), &stats);
    check(stats.projected_faces == 1 && stats.sampled_faces == 0,
          "covered overlap should project, not sample");
    check(lod.mesh.face_paint[0] == label, failure);
}
void coplanar_nonbinary_depth_tie() {
    for (double extent : {6., 4.}) {
        auto source = uniform_overlap_fan();
        source.mesh.vertices[1].x = source.mesh.vertices[2].y = extent;
        source.mesh.vertices[5].x = source.mesh.vertices[6].y = 3;
        for (auto& v : source.mesh.vertices) {
            v.z = v.x / 8;
        }
        // Both faces cover the target on z=x/8. The nonbinary UV 4/3
        // must not change face 0's depth slope and break the true tie.
        check_uniform_overlap(source, 3, 1,
                              "rounded UV changed the coplanar depth winner");
    }
}
void sloped_depth_tie() {
    auto source = uniform_overlap_fan();
    source.mesh.vertices[2].z = source.mesh.vertices[6].z = 1. / 8;
    // Both overlapping wedges are on z = y/8. Cyclically re-anchor the
    // second wedge without changing its geometry, winding or source ID.
    auto& last = source.mesh.faces.back();
    for (int rotation = 0; rotation < 3; ++rotation) {
        check_uniform_overlap(
            source, 1, 1, "cyclic source order changed the equal-depth winner");
        std::rotate(last.begin(), last.begin() + 1, last.end());
    }
    // A different barycentric scale on the same plane can still round
    // the interpolated depths apart if the weights are computed in double.
    auto& north = source.mesh.vertices[6];
    north.y = 277. / 256;
    north.z = north.y / 8;
    check_uniform_overlap(
        source, 1, 1, "interpolation roundoff changed the equal-depth winner");
}
void coplanar_narrow_wedge() {
    auto source = uniform_overlap_fan();
    source.mesh.vertices[5] = {5. / 16, 3. / 16, 0};
    source.mesh.vertices[6] = {8. / 16, 5. / 16, 0};
    for (auto& v : source.mesh.vertices) {
        v.z = v.x / 8;
    }
    // The last wedge covers 1/256 of the footprint, at exactly the same
    // depth as face 0. It must not leave a differently painted island.
    check_uniform_overlap(source, 1, 1,
                          "narrow coplanar wedge overrode the lower source ID");
}
void distinct_depth_after_cancellation() {
    auto source = uniform_overlap_fan();
    constexpr double h = 0x1p51;
    for (auto& v : source.mesh.vertices) {
        v.x *= h;
        v.y *= h;
    }
    source.mesh.vertices[1].z = -h;
    source.mesh.vertices[2].z = h + 3;
    // The first wedge evaluates to 1 at the centroid, not 0 as on the last
    // wedge. Large terms that cancel must not turn that difference into a tie.
    check_uniform_overlap(source, h, 2,
                          "depth cancellation preferred the farther source");
}
void rounded_gap_centroid() {
    // A connected, mixed-color patch surrounds (3,4,5). The gap is one
    // or two representable steps high, but its three vertices can't weld:
    // their x coordinates are separated by at least 1/8.
    for (double height : {0., 0x1p-53, 0x1p-52}) {
        FacetProject source{
            "narrow internal gap",
            {{{0, 0, 0},
              {1, 0, 0},
              {0, 1, 0},
              {.125, .5, 0},
              {.375, .5, 0},
              {.25, .5 + height, 0}},
             {{0, 1, 4}, {0, 4, 3}, {1, 2, 4}, {2, 5, 4}, {2, 0, 3}, {2, 3, 5}},
             {1, 1, 2, 2, 2, 2}},
            {}};
        Mesh m{{{0, 0, .01}, {1, 0, .01}, {0, 1, .01}}, {{0, 1, 2}}, {}, {0}};
        PaintTransferStats stats;
        auto lod = reproject_paint(source, std::move(m), &stats);
        if (height == 0) {
            check(stats.projected_faces == 1 && stats.sampled_faces == 0,
                  "zero-area contact should not count as a gap");
        } else {
            check(stats.projected_faces == 0 && stats.sampled_faces == 1,
                  "rounded centroid hid a positive-area gap");
        }
        mixed_face(lod, 0);
    }
}
void rounded_projection_gaps() {
    const Mesh corner_target{
        {{0, 0, 0}, {1, 0, 1}, {0, 1, 0}}, {{0, 1, 2}}, {}, {0}};
    for (double z : {1., std::nextafter(1., 0.)}) {
        // The tilted target projects the second source corner to
        // u=(1+z)/2. With z just below 1, u is interior but rounds to 1.
        // Cyclic order makes the exact-cover control take the projection path.
        FacetProject source{
            "gap at rounded rim",
            {{{0, 0, 0}, {1, 0, z}, {0, 1, 0}}, {{1, 2, 0}}, {palette_size}},
            {tip(.375, 9, 4)}};
        const bool gap = z < 1;
        PaintTransferStats stats;
        auto lod = reproject_paint(source, corner_target, &stats);
        check(stats.sampled_faces == std::size_t(gap) &&
                  stats.projected_faces == std::size_t(!gap),
              "rounding a projected corner to the rim hid a gap");
        check_domain(mixed_face(lod, 0));
    }

    const Mesh target{{{0, 0, 0}, {1, 0, 0}, {0, 1, 1}}, {{0, 1, 2}}, {}, {0}};
    for (double z : {.5, std::nextafter(.5, 1.)}) {
        // No vertices weld. Projection puts the exact tip of the hole at
        // v=.5+2^-54, but all three of its vertices round to the same v.
        FacetProject source{
            "gap collapsed by projection",
            {{{0, 0, 0},
              {1, 0, 0},
              {0, 1, 1},
              {.125, .5, .5},
              {.375, .5, .5},
              {.25, .5, z}},
             {{0, 1, 4}, {0, 4, 3}, {1, 2, 4}, {2, 5, 4}, {2, 0, 3}, {2, 3, 5}},
             {1, 1, 2, 2, 2, 2}},
            {}};
        const bool gap = z > .5;
        PaintTransferStats stats;
        auto lod = reproject_paint(source, target, &stats);
        check(stats.sampled_faces == std::size_t(gap) &&
                  stats.projected_faces == std::size_t(!gap),
              "collinear rounded UVs hid a positive-area internal gap");
        check_domain(mixed_face(lod, 0));
    }

    // Rounding an interior vertex is harmless when the two sides of each
    // affected edge still use the same projection and the cover is complete.
    const FacetProject covered{
        "rounded shared interior vertex",
        {{{0, 0, 0}, {1, 0, 0}, {0, 1, 1}, {.25, .25, std::nextafter(.25, 1.)}},
         {{0, 1, 3}, {1, 2, 3}, {2, 0, 3}},
         {1, 2, 2}},
        {}};
    PaintTransferStats stats;
    auto lod = reproject_paint(covered, target, &stats);
    check(stats.projected_faces == 1 && stats.sampled_faces == 0,
          "rounding a shared interior vertex should not force fallback");
    const auto areas = color_areas(mixed_face(lod, 0));
    check(std::abs(areas[1] - .25) < 1e-15 && std::abs(areas[2] - .75) < 1e-15,
          "rounding a shared interior vertex changed visible color areas");
}
using paint::Partition;
using paint::UV;
std::size_t unit_parent(Partition& partition) {
    const auto id = partition.add_parent(0, {{{0, 0}, {1, 0}, {0, 1}}}, {});
    check(id.has_value(), "expected a positive unit parent");
    return *id;
}
void narrow_rim_band() {
    for (double h : {0x1p-44, 0x1p-39}) {
        Partition partition;
        const std::array<UV, 3> outer{{{-1, 0}, {2, 0}, {-1, 3}}};
        const auto id = partition.add_parent(0, outer, {});
        check(id.has_value(), "expected uncut band parent");
        const UV left{-1, h}, right{2 - h, h};
        partition.add({outer[0], outer[1], right, left}, *id, 0, 9);
        partition.add({left, right, outer[2]}, *id, 1, 4);
        auto raw = std::move(partition).triangulate();
        check(raw.has_value(), "representable thin rim strip should be valid");
        check_domain(*raw);
        const double band = h * (2 - h);
        check(std::abs(color_areas(*raw)[9] - band) < h * 1e-12,
              "the CDT welded or miscolored a real narrow rim band");
        paint::absorb_thin_colors(*raw);
        const bool thin = h < 1e-12;
        check(std::abs(color_areas(*raw)[9] - (thin ? 0 : band)) < h * 1e-12,
              "incorrect width threshold in post-color cleanup");

        FacetProject source{
            "rim band",
            {{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, {{0, 1, 2}}, {palette_size}},
            {horizontal_cut(h, 9, 4)}};
        PaintTransferStats stats;
        auto lod = reproject_paint(source, unit_target(), &stats);
        check(stats.projected_faces == 1 && stats.sampled_faces == 0,
              "thin paint should not trigger coverage fallback");
        if (thin) {
            check(lod.mesh.face_paint[0] == 4 && lod.details.empty(),
                  "absorbing the only thin paint should store a solid face");
            const auto copy =
                reproject_paint(source, make_transfer_mesh(source), &stats);
            const auto& s = mixed_face(copy, 0);
            check(stats.copied_faces == 1 && stats.projected_faces == 0 &&
                      stats.sampled_faces == 0 &&
                      s.labels == source.details[0].labels &&
                      s.uvs == source.details[0].uvs &&
                      s.triangles == source.details[0].triangles,
                  "unchanged source artwork went through cleanup");
        } else {
            const auto& s = mixed_face(lod, 0);
            check_domain(s);
            check(std::abs(color_areas(s)[9] - band) < h * 1e-12,
                  "cleanup or compaction lost the thicker rim band");
        }

        // Move the mixed source inside the target, leaving an equally narrow
        // *uncovered* band. There is no label to absorb in that band.
        source.mesh.vertices[0].y = source.mesh.vertices[1].y = h;
        source.mesh.vertices[1].x = 1 - h;
        source.details[0] = tip(.4, 9, 4);
        lod = reproject_paint(source, unit_target(), &stats);
        check(stats.projected_faces == 0 && stats.sampled_faces == 1,
              "a narrow uncovered band must sample the entire destination");
        mixed_face(lod, 0);
    }
}
void unrepresentable_rim_intersections() {
    // The two lines are distinct and cover the target, but they meet its
    // diagonal where their rounded larger barycentric weights are identical.
    // Export must not merge the two CDT vertices into a degenerate cell.
    constexpr double a = .25, b = a + 0x1p-54;
    FacetProject source{
        "unrepresentable rim intersections",
        {{{-1, 0, 0}, {2, 0, 0}, {0, 1, 0}}, {{0, 1, 2}}, {palette_size}},
        {{{{1, 0, 0},
           {0, 1, 0},
           {0, 0, 1},
           {1 - a, 0, a},
           {0, 1 - a, a},
           {1 - b, 0, b},
           {0, 1 - b, b}},
          {{0, 1, 4}, {0, 4, 3}, {3, 4, 6}, {3, 6, 5}, {5, 6, 2}},
          {2, 2, 5, 5, 3}}}};
    PaintTransferStats stats;
    auto lod = reproject_paint(source, unit_target(), &stats);
    check(
        stats.projected_faces == 0 && stats.sampled_faces == 1,
        "degenerate rounded output must sample rather than weld intersections");
    check_domain(mixed_face(lod, 0));
}
void thin_component_neighbors() {
    // One ULP of height: rounding a centroid to double puts it on a color
    // boundary. The longer shared boundary is split into two separate edges.
    constexpr double a = .5, h = 0x1p-53, b = a + h;
    const UV left{0, a}, mid{.25, a}, right{1 - a, a};
    const UV left_high{0, b}, right_high{1 - b, b};
    for (bool part_of_wide_block : {false, true}) {
        Partition partition;
        const auto id = unit_parent(partition);
        const std::uint8_t band = part_of_wide_block ? 11 : 9;
        partition.add({{0, 0}, {1, 0}, right, mid, left}, id, 0, 11);
        partition.add({left, mid, right, right_high, left_high}, id, 1, band);
        partition.add({left_high, right_high, {0, 1}}, id, 2, 3);
        auto raw = std::move(partition).triangulate();
        check(raw.has_value(), "exact centroid should resolve a one-ULP band");
        check_domain(*raw);
        auto before = color_areas(*raw);
        auto labels = raw->labels;
        paint::absorb_thin_colors(*raw);
        if (part_of_wide_block) {
            check(raw->labels == labels, "a skinny cell eroded a wider block");
        } else {
            check(std::abs(before[9] - h * (2 - a - b)) < h * 1e-12,
                  "incorrect coverage within the one-ULP band");
            check(std::any_of(labels.begin(), labels.end(),
                              [](auto l) { return l == 9; }),
                  "lost the thin component before cleanup");
            for (std::size_t i = 0; i < labels.size(); ++i) {
                check(raw->labels[i] == (labels[i] == 9 ? 11 : labels[i]),
                      "thin block did not join the greatest total common edge "
                      "length");
            }
        }
    }

    const auto check_wedge = [](UV tip, double split, std::uint8_t expected) {
        Partition partition;
        const auto id = unit_parent(partition);
        const UV low{.5 + 0x1p-44, .5 - 0x1p-44}, high{low.y, low.x};
        paint::Polygon wedge{tip, low, high}, neighbor{{0, 0}, tip};
        if (split > 0) {
            // Add a collinear cut only on the side shared with color 4.
            const auto knot = paint::mix(tip, high, split);
            wedge.push_back(knot);
            neighbor.push_back(knot);
        }
        neighbor.insert(neighbor.end(), {high, {0, 1}});
        partition.add({{0, 0}, {1, 0}, low, tip}, id, 0, 12);
        partition.add(std::move(wedge), id, 1, 6);
        partition.add(std::move(neighbor), id, 2, 4);
        auto raw = std::move(partition).triangulate();
        check(raw.has_value(), "expected a valid thin wedge");
        auto labels = raw->labels;
        check(color_areas(*raw)[6] > 0, "missing thin wedge color");
        paint::absorb_thin_colors(*raw);
        for (std::size_t i = 0; i < labels.size(); ++i) {
            check(raw->labels[i] == (labels[i] == 6 ? expected : labels[i]),
                  "wrong total shared length winner for a thin wedge");
        }
    };
    for (int k = 0; k < 64; ++k) {
        check_wedge({.25, .25}, k / 64., 4);
    }
    // A one-ULP move of the tip makes 12's side truly longer, although
    // the difference is much smaller than an ULP of the side lengths.
    check_wedge({.25, .25 + 0x1p-54}, 0, 12);
}
void bent_shared_boundaries() {
    const auto check_wedge = [](double t, std::uint8_t straight,
                                std::uint8_t bent, bool longer) {
        constexpr double e = 0x1p-44;
        const UV a{.25, .25}, s{.25 + e, .25 - e}, sp{s.y, s.x};
        const UV low{a.x + s.x, a.y + s.y};
        UV knot{a.x + t * sp.x, a.y + t * sp.y};
        const UV high{knot.x + (1 - t) * s.x, knot.y + (1 - t) * s.y};
        // The shared paths have vectors S and (t S', (1-t) S).
        // Since |S'|=|S|, their lengths are equal despite the bend.
        if (longer) {
            // The derivative of the bent length with respect to knot.y is
            // (S'.y-S.y)/|S| > 0. A one-ULP move makes it strictly longer,
            // by far less than one ULP of the total length.
            knot.y = std::nextafter(knot.y, 1.);
        }
        Partition partition;
        const auto id = unit_parent(partition);
        partition.add({{0, 0}, {1, 0}, low, a}, id, 0, straight);
        partition.add({a, low, high, knot}, id, 1, 6);
        partition.add({{0, 0}, a, knot, high, {0, 1}}, id, 2, bent);
        auto raw = std::move(partition).triangulate();
        check(raw.has_value(), "expected a valid thin wedge with a bent side");
        check_domain(*raw);
        check(color_areas(*raw)[6] > 0, "missing thin bent wedge color");
        const auto labels = raw->labels;
        paint::absorb_thin_colors(*raw);
        const auto expected = longer ? bent : std::min(straight, bent);
        for (std::size_t i = 0; i < labels.size(); ++i) {
            check(raw->labels[i] == (labels[i] == 6 ? expected : labels[i]),
                  "wrong total shared length winner for a bent boundary");
        }
    };
    for (int k = 1; k < 64; ++k) {
        check_wedge(k / 64., 4, 12, false);
        check_wedge(k / 64., 12, 4, false);
    }
    check_wedge(1. / 64, 4, 12, true);
}
void tilted_close_knots(const std::filesystem::path& dir) {
    const P target{{{2, -3, 1}, {4, -2, 2}, {3, 0, 0}}};
    // Translate along the exact plane normal. The fourth source vertex
    // projects onto the midpoint of the tilted target's diagonal side.
    P offset = target;
    for (auto& p : offset) {
        p.x -= .5;
        p.y += .375;
        p.z += .625;
    }
    constexpr double a = .25, b = a + 0x1p-42;
    FacetProject source{
        "tilted shared cuts",
        {{offset[0], offset[1], offset[2], eval(offset, {0, .5, .5})},
         {{0, 1, 3}, {0, 3, 2}},
         {palette_size, palette_size + 1}},
        {tip(a, 6, 2), tip(b, 7, 3)}};
    Mesh m{{target[0], target[1], target[2]}, {{0, 1, 2}}, {}, {0}};
    PaintTransferStats stats;
    auto lod = reproject_paint(source, std::move(m), &stats);
    check(stats.projected_faces == 1 && stats.sampled_faces == 0,
          "nearby mismatched knots on a tilted face should project");
    const auto path = (dir / "tilted.facet.json").string();
    write_facet(path, lod);
    lod = read_facet(path);
    const auto& s = mixed_face(lod, 0);
    check_domain(s);
    const auto areas = color_areas(s);
    check(std::abs(areas[6] - a * a / 2) < 1e-15 &&
              std::abs(areas[7] - b * b / 2) < 1e-15 &&
              std::abs(areas[2] - (1 - a * a) / 2) < 1e-15 &&
              std::abs(areas[3] - (1 - b * b) / 2) < 1e-15,
          "changed colors across the tilted common source edge");
    for (double t : {a, b}) {
        check(std::any_of(s.uvs.begin(), s.uvs.end(),
                          [&](const auto& w) {
                              return w[1] == t / 2 && w[2] == t / 2;
                          }),
              "a shared-edge knot was welded to its near neighbor");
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
    // A shared edge (or just a shared corner) gives no area coverage, even
    // though the rim alone bounds a valid geometric triangle.
    for (bool corner_only : {false, true}) {
        auto m = unit_target();
        m.vertices[1] = corner_only ? Vec3{-1, 0, .009} : Vec3{0, -1, .009};
        m.vertices[2] = corner_only ? Vec3{0, -1, .009} : Vec3{1, 0, .009};
        PaintTransferStats stats;
        auto lod = reproject_paint(p, std::move(m), &stats);
        check(stats.projected_faces == 0 && stats.sampled_faces == 1,
              "rim-only source contact should fall back");
        if (corner_only) {
            check(lod.mesh.face_paint[0] == 1,
                  "corner-only sampling should pick the shared source corner's "
                  "color");
        } else {
            mixed_face(lod, 0);
        }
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
        enclosing_source(argv[1]);
        translated_distant_constraints();
        rounded_same_color_diagonal();
        coplanar_nonbinary_depth_tie();
        rounded_coplanar_parent_diagonal();
        rounded_overlap_multiplicity();
        crossing_overlap(argv[1]);
        exterior_crossing(argv[1]);
        tied_depth_and_patch_isolation();
        sloped_depth_tie();
        coplanar_narrow_wedge();
        distinct_depth_after_cancellation();
        rounded_gap_centroid();
        rounded_projection_gaps();
        narrow_rim_band();
        unrepresentable_rim_intersections();
        thin_component_neighbors();
        bent_shared_boundaries();
        tilted_close_knots(argv[1]);
        sheets_and_fallback(argv[1]);
        topology(argv[1]);
        std::cout << "geometry-first paint transfer, side identity and "
                     "fallback passed\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
