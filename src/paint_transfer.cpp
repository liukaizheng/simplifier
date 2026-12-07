#include "paint_partition.hpp"
#include "geometry.hpp"
#include "mesh_edges.hpp"
#include "strict_internal.hpp"
#include <limits>
#include <numeric>
#include <optional>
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

struct Surface {
    const FacetProject& src;
    std::vector<Triangle> adj;
    std::vector<std::size_t> seen;
    // A painter subdivision is conforming INSIDE a parent, but two parent
    // faces can have completely different paint knots along their shared edge.
    std::unordered_map<EdgeKey, std::vector<double>, EdgeKeyHash> knots;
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
        for (std::size_t f = 0; f < adj.size(); ++f) {
            std::size_t id = m.face_paint[f];
            if (id < palette_size) {
                continue;
            }
            const auto t = m.faces[f];
            for (const auto& w : src.details[id - palette_size].uvs) {
                for (int i = 0; i < 3; ++i) {
                    int a = (i + 1) % 3, b = (i + 2) % 3;
                    if (std::abs(w[i]) <= uv_eps && w[a] > uv_eps &&
                        w[b] > uv_eps) {
                        knots[edge_key(t[a], t[b])].push_back(
                            w[t[a] < t[b] ? b : a]);
                    }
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
    void piece(Partition& out, const std::array<UV, 3>& p, Triangle t,
               const std::array<Weights, 3>& w, std::size_t parent,
               std::size_t subtriangle, std::uint8_t label) const {
        Polygon poly;
        for (int i = 0; i < 3; ++i) {
            const auto &u = w[i], &v = w[(i + 1) % 3];
            poly.push_back(evaluate(p, u));
            for (int j = 0; j < 3; ++j) {
                if (std::abs(u[j]) > uv_eps || std::abs(v[j]) > uv_eps) {
                    continue;
                }
                int a = (j + 1) % 3, b = (j + 2) % 3;
                if (t[a] > t[b]) {
                    std::swap(a, b);
                }
                auto it = knots.find(edge_key(t[a], t[b]));
                if (it == knots.end()) {
                    continue;
                }
                const auto& vals = it->second;
                double start = u[b], end = v[b];
                if (std::abs(end - start) <= 2 * uv_eps) {
                    continue;
                }
                auto first = std::upper_bound(vals.begin(), vals.end(),
                                              std::min(start, end) + uv_eps);
                auto last = std::lower_bound(first, vals.end(),
                                             std::max(start, end) - uv_eps);
                if (end > start) {
                    for (; first != last; ++first) {
                        poly.push_back(mix(p[a], p[b], *first));
                    }
                } else {
                    while (last != first) {
                        poly.push_back(mix(p[a], p[b], *--last));
                    }
                }
            }
        }
        out.add(std::move(poly), parent, subtriangle, label);
    }
    void overlay(Partition& out, const Basis& dst, std::size_t f) const {
        const auto t = src.mesh.faces[f];
        std::array<UV, 3> p;
        std::array<double, 3> heights;
        for (int i = 0; i < 3; ++i) {
            const auto v = src.mesh.vertices[t[i]];
            p[i] = dst.project(v);
            heights[i] = dot(v - dst.p[0], dst.normal);
        }
        auto parent = out.add_parent(f, p, heights);
        if (!parent) {
            return;
        }
        std::size_t id = src.mesh.face_paint[f];
        if (id < palette_size) {
            if (knots.empty()) {
                out.add({p[0], p[1], p[2]}, *parent, 0,
                        static_cast<std::uint8_t>(id));
            } else {
                piece(out, p, t, corners, *parent, 0,
                      static_cast<std::uint8_t>(id));
            }
        } else {
            const auto& s = src.details[id - palette_size];
            for (std::size_t i = 0; i < s.triangles.size(); ++i) {
                auto v = s.triangles[i];
                piece(out, p, t, {s.uvs[v[0]], s.uvs[v[1]], s.uvs[v[2]]},
                      *parent, i, s.labels[i]);
            }
        }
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

// Clipping retains old grid edges even where they carry no paint information.
// Simplify the *2D artwork*, not the parent geometry. Here the palette seams
// really are features: zero deviation permits only redundant straight knots.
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
        compact.uvs.push_back(weights({p.x, p.y}));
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
        Partition out;
        for (auto k : patch) {
            surface->overlay(out, dst, k);
        }
        if (auto cut = std::move(out).triangulate()) {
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
