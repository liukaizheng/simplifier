#include "topology_detail.hpp"
#include "strict_internal.hpp"

namespace fm::cli {
namespace {
using namespace prep;
struct Range {
    std::size_t start, end;
};

// A mate must have opposite winding and a path through already paired faces at
// at least one endpoint. Never use angle/position to break a tie between
// sheets.
bool pair_unique(const Mesh& m, Sets& fans, std::vector<std::size_t>& loose,
                 const std::vector<Range>& groups) {
    auto partner = [&](std::size_t h, Range g) {
        std::size_t match = nil;
        for (auto i = g.start; i < g.end; ++i) {
            std::size_t k = loose[i];
            if (k == nil || to(m, k) != from(m, h)) {
                continue;
            }
            if (fans.root(h) != fans.root(next(k)) &&
                fans.root(next(h)) != fans.root(k)) {
                continue;
            }
            if (match != nil) {
                return nil;
            }
            match = k;
        }
        return match;
    };
    std::size_t remaining = loose.size();
    for (int pass = 0; remaining && pass < 32; ++pass) {
        auto previous = remaining;
        for (auto g : groups) {
            for (auto i = g.start; i < g.end; ++i) {
                std::size_t h = loose[i];
                if (h == nil) {
                    continue;
                }
                std::size_t k = partner(h, g);
                if (k == nil || partner(k, g) != h) {
                    continue;
                }
                fans.pair_sides(h, k);
                for (auto j = g.start; j < g.end; ++j) {
                    if (loose[j] == k) {
                        loose[j] = nil;
                        break;
                    }
                }
                loose[i] = nil;
                remaining -= 2;
            }
        }
        if (previous == remaining) {
            break;
        }
    }
    return remaining == 0;
}

bool subdivide_side(Mesh& m, std::size_t f, const Frame& frame) {
    // A reversed duplicate remaining after fan splitting is a two-sided sheet.
    // Give ONE side an interior vertex; removing either side loses its
    // orientation.
    auto t = m.faces[f];
    auto a = m.vertices[t[0]], b = m.vertices[t[1]], c = m.vertices[t[2]];
    Vec3 p = a + (b - a) * .25 + (c - a) * .25;
    if (!finite(p)) {
        return false;
    }
    // Check planarity in a local frame. Subtracting separately bbox-normalized
    // positions loses low bits on a tiny triangle far from the bbox center.
    Vec3 ab = b - a, ac = c - a;
    double span = std::max({std::abs(ab.x), std::abs(ab.y), std::abs(ab.z),
                            std::abs(ac.x), std::abs(ac.y), std::abs(ac.z)});
    Vec3 local_n = cross(ab / span, ac / span);
    double length = std::sqrt(norm2(local_n));
    if (!(length > 0) || std::abs(dot(local_n / length, (p - a) / span)) >
                             64 * std::numeric_limits<double>::epsilon()) {
        return false;
    }
    // In addition check the same area/winding representation the strict kernel
    // uses.
    Vec3 n = frame.normal(m, t), u = frame.point(a), v = frame.point(b),
         w = frame.point(c), q = frame.point(p);
    for (Vec3 normal :
         {cross(v - u, q - u), cross(w - v, q - v), cross(u - w, q - w)}) {
        if (!(norm2(normal) > 0 && dot(n, normal) > 0)) {
            return false;
        }
    }
    if (m.faces.size() + 2 >= nil / 3) {
        throw std::length_error(
            "topology preprocessing exceeds face index capacity");
    }
    std::size_t k = append_vertex(m, p);
    m.faces[f] = {t[0], t[1], k};
    m.faces.push_back({t[1], t[2], k});
    m.faces.push_back({t[2], t[0], k});
    if (!m.face_paint.empty()) {
        // manifold_copy only selects a uniform side for retriangulation.
        const auto color = m.face_paint[f];
        m.face_paint.insert(m.face_paint.end(), 2, color);
    }
    if (!m.face_sources.empty()) {
        const auto source = m.face_sources[f];
        m.face_sources.insert(m.face_sources.end(), 2, source);
    }
    return true;
}

// Empty reason means success. The original is never modified by a speculative
// pairing.
std::string manifold_copy(const Mesh& src, Mesh& dst, Report& report) {
    const auto H = 3 * src.faces.size();
    Sets fans(H);
    std::size_t rims = 0;
    {
        Edges edges(src);
        std::vector<std::size_t> loose;
        std::vector<Range> groups;
        bool unbalanced = false, large_group = false;
        edges.groups([&](const Side* sides, std::size_t n) {
            if (n == 1) {
                ++rims;
                return;
            }
            std::size_t h = sides[0].h, k = sides[1].h;
            if (n == 2) {
                if (tip(src, h) == tip(src, k)) {
                    ++report.duplicate_adjacencies;
                }
                if (from(src, h) == from(src, k)) {
                    ++report.winding_conflicts;
                    return;
                }
                fans.pair_sides(h, k);
                return;
            }
            ++report.nonmanifold_edges;
            if (n > 32) {
                large_group = true;
                return;
            } // bound local matching work on pathological soups
            std::size_t positive = 0, first = loose.size();
            for (std::size_t i = 0; i < n; ++i) {
                h = sides[i].h;
                loose.push_back(h);
                positive += from(src, h) == sides[i].lo;
            }
            unbalanced |= positive * 2 != n;
            groups.push_back({first, loose.size()});
        });
        if (report.winding_conflicts) {
            return "inconsistent winding";
        }
        if (unbalanced) {
            return "unbalanced edge incidences";
        }
        if (large_group) {
            return "high-valence ambiguous edge";
        }
        if (!pair_unique(src, fans, loose, groups)) {
            return "edge pairing not determined by vertex fans";
        }
    }
    dst = src;
    {
        std::vector<std::size_t> id(H, nil);
        std::vector<unsigned char> used(src.vertices.size(), 0);
        for (std::size_t h = 0; h < H; ++h) {
            std::size_t v = from(src, h);
            std::size_t& out = id[fans.root(h)];
            if (out == nil) {
                out = used[v] ? append_vertex(dst, src.vertices[v]) : v;
                used[v] = 1;
            }
            dst.faces[h / 3][h % 3] = out;
        }
    }
    std::vector<unsigned char> divide(src.faces.size(), 0);
    {
        Edges check(dst);
        std::size_t new_rims = 0;
        bool valid = true, mixed_duplicate = false;
        check.groups([&](const Side* sides, std::size_t n) {
            if (n == 1) {
                ++new_rims;
                return;
            }
            if (n != 2) {
                valid = false;
                return;
            }
            std::size_t h = sides[0].h, k = sides[1].h;
            if (from(dst, h) == from(dst, k)) {
                valid = false;
            }
            if (tip(dst, h) == tip(dst, k)) {
                std::size_t f = std::max(h / 3, k / 3);
                if (!src.face_paint.empty() &&
                    src.face_paint[f] >= palette_size) {
                    f = std::min(h / 3, k / 3);
                    if (src.face_paint[f] >= palette_size) {
                        mixed_duplicate = true;
                        return;
                    }
                }
                divide[f] = 1;
            }
        });
        if (mixed_duplicate) {
            return "neither side of duplicate can be subdivided without "
                   "changing paint";
        }
        if (!valid || rims != new_rims) {
            return "paired fans do not give distinct manifold edges";
        }
    }
    std::size_t copies = dst.vertices.size() - src.vertices.size(), divided = 0;
    if (std::find(divide.begin(), divide.end(), 1) != divide.end()) {
        Frame frame(dst);
        for (std::size_t f = 0; f < divide.size(); ++f) {
            if (divide[f]) {
                if (!subdivide_side(dst, f, frame)) {
                    return "duplicate face cannot be subdivided at this "
                           "precision";
                }
                ++divided;
            }
        }
    }
    report.fan_copies = copies;
    report.subdivided_faces = divided;
    return {};
}
} // namespace

Report process(Mesh& mesh, std::size_t target, const Options& opt, Mode mode) {
    Report r;
    r.input_faces = mesh.faces.size();
    for (;;) {
        try {
            r.work = simplify(mesh, target, opt);
            r.output_faces = mesh.faces.size();
            return r;
        } catch (const detail::MeshIssue& e) {
            if (mode == Mode::strict) {
                throw;
            }
            if (!opt.pinned_vertices.empty() || !opt.crease_edges.empty()) {
                throw std::invalid_argument("CLI topology recovery does not "
                                            "remap external index constraints");
            }
            if (e.kind != detail::Issue::zero_area) {
                break;
            }
            // Painter forbids degenerate parents. Never change a painted
            // triangle's frame to recover a zero-area face.
            if (r.collinear_flips || !mesh.face_paint.empty()) {
                throw;
            }
            r.collinear_flips = prep::flip_collinear(mesh);
            if (!r.collinear_flips) {
                throw;
            }
            r.path = Path::repaired;
        }
    }
    {
        Mesh candidate;
        r.freeze_reason = manifold_copy(mesh, candidate, r);
        if (r.freeze_reason.empty()) {
            try {
                r.work = simplify(candidate, target, opt);
                mesh = std::move(candidate);
                r.path = Path::repaired;
                r.output_faces = mesh.faces.size();
                return r;
            } catch (const detail::MeshIssue& e) {
                r.freeze_reason = e.what();
            }
        }
    } // discard speculative copy before allocating the frozen working set
    r.fan_copies = r.subdivided_faces = 0;
    if (mode == Mode::repair_only) {
        throw std::invalid_argument("cannot establish a manifold repair: " +
                                    r.freeze_reason);
    }
    r.path = Path::frozen;
    prep::frozen_lod(mesh, target, opt, r);
    r.output_faces = mesh.faces.size();
    return r;
}
} // namespace fm::cli
