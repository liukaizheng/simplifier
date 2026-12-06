#include "topology_detail.hpp"
#include "strict_internal.hpp"
#include <cstdint>

namespace fm::cli::prep {
namespace {
void verify(bool ok, const char* what) {
    if (!ok) {
        throw std::runtime_error(
            std::string("frozen topology verification failed: ") + what);
    }
}
struct Audit {
    // In ORIGINAL IDs: each anomalous edge, opposite vertex and winding of
    // every incident side (including multiplicity). Also preserve original
    // directed rims.
    std::vector<std::array<std::size_t, 4>> defects;
    std::vector<std::array<std::size_t, 2>> rim;
    std::size_t components = 0;
    std::int64_t chi = 0;
};
struct Marks {
    std::vector<unsigned char> seed, lock;
    explicit Marks(std::size_t n) : seed(n), lock(n) {}
};
Audit audit(const Mesh& m, const Edges& edges,
            const std::vector<std::size_t>* provenance, Marks* marks) {
    auto old = [&](std::size_t v) {
        if (!provenance) {
            return v;
        }
        std::size_t id = provenance->at(v);
        verify(id != nil,
               "unexpected boundary or defective edge outside protected patch");
        return id;
    };
    Audit a;
    Sets shells(m.vertices.size());
    std::vector<unsigned char> used(m.vertices.size());
    std::size_t ne = 0;
    edges.groups([&](const Side* sides, std::size_t n) {
        std::size_t u = sides[0].lo, v = sides[0].hi, h = sides[0].h;
        ++ne;
        used[u] = used[v] = 1;
        shells.join(u, v);
        if (n == 1) {
            a.rim.push_back({old(from(m, h)), old(to(m, h))});
            if (marks) {
                marks->lock[u] = marks->lock[v] = 1;
            }
            return;
        }
        bool duplicate = n == 2 && tip(m, h) == tip(m, sides[1].h);
        if (n == 2 && !duplicate && from(m, h) != from(m, sides[1].h)) {
            return;
        }
        if (marks) {
            marks->seed[u] = marks->seed[v] = 1;
            if (duplicate) {
                marks->seed[tip(m, h)] = 1;
            }
        }
        std::size_t lo = old(u), hi = old(v);
        if (hi < lo) {
            std::swap(lo, hi);
        }
        for (std::size_t j = 0; j < n; ++j) {
            std::size_t e = sides[j].h;
            a.defects.push_back(
                {lo, hi, old(tip(m, e)), std::size_t(old(from(m, e)) == lo)});
        }
    });
    std::size_t nv = 0;
    for (std::size_t v = 0; v < used.size(); ++v) {
        if (used[v]) {
            ++nv;
            a.components += shells.root(v) == v;
        }
    }
    a.chi = std::int64_t(nv) - std::int64_t(ne) + std::int64_t(m.faces.size());
    std::sort(a.rim.begin(), a.rim.end());
    std::sort(a.defects.begin(), a.defects.end());
    return a;
}
struct Patch {
    Audit before;
    Mesh work;
    std::vector<std::size_t> pins; // pins are the first work-input vertices;
                                   // each maps to an original ID
    std::vector<std::size_t> frozen;
};
Patch partition(const Mesh& m) {
    Patch p;
    const auto F = m.faces.size(), V = m.vertices.size();
    Edges edges(m);
    Marks marks(V);
    p.before = audit(m, edges, nullptr, &marks);
    std::vector<unsigned char> hold(F);
    for (std::size_t f = 0; f < F; ++f) {
        auto t = m.faces[f];
        if (marks.seed[t[0]] || marks.seed[t[1]] || marks.seed[t[2]]) {
            p.frozen.push_back(f);
            hold[f] = 1;
            for (std::size_t v : t) {
                marks.lock[v] = 1;
            }
        }
    }
    verify(!p.frozen.empty(), "no identifiable defect patch");
    if (p.frozen.size() == F) {
        return p;
    }
    // Cutting the patch can separate multiple face fans at one vertex. Split
    // them in the working mesh only, then pin ALL copies so their identities
    // survive stitching.
    Sets fans(3 * F);
    edges.groups([&](const Side* sides, std::size_t n) {
        std::size_t a = nil, b = nil;
        for (std::size_t j = 0; j < n; ++j) {
            std::size_t h = sides[j].h;
            if (hold[h / 3]) {
                continue;
            }
            if (a == nil) {
                a = h;
            } else {
                verify(b == nil, "non-manifold working edge");
                b = h;
            }
        }
        if (b != nil) {
            verify(from(m, a) == to(m, b), "inconsistent working edge");
            fans.pair_sides(a, b);
        }
    });
    std::vector<std::size_t> first(V, nil), id(3 * F, nil);
    for (std::size_t h = 0; h < 3 * F; ++h) {
        if (!hold[h / 3]) {
            std::size_t v = from(m, h), r = fans.root(h);
            if (first[v] == nil) {
                first[v] = r;
            } else if (first[v] != r) {
                marks.lock[v] = 1;
            }
        }
    }
    // One pinned collar protects the complete star of each seam vertex: no
    // collapse can introduce a new edge between two copies that will later be
    // identified.
    const auto seam = marks.lock;
    for (std::size_t f = 0; f < F; ++f) {
        if (!hold[f]) {
            auto t = m.faces[f];
            if (seam[t[0]] || seam[t[1]] || seam[t[2]]) {
                for (auto v : t) {
                    marks.lock[v] = 1;
                }
            }
        }
    }
    p.work.vertices.reserve(V);
    p.work.faces.reserve(F - p.frozen.size());
    for (std::size_t h = 0; h < 3 * F; ++h) {
        if (!hold[h / 3] && marks.lock[from(m, h)]) {
            std::size_t& i = id[fans.root(h)];
            if (i == nil) {
                std::size_t v = from(m, h);
                i = append_vertex(p.work, m.vertices[v]);
                p.pins.push_back(v);
            }
        }
    }
    for (std::size_t f = 0; f < F; ++f) {
        if (!hold[f]) {
            Triangle t;
            for (std::size_t j = 0; j < 3; ++j) {
                std::size_t h = 3 * f + j;
                std::size_t& i = id[fans.root(h)];
                if (i == nil) {
                    i = append_vertex(p.work, m.vertices[from(m, h)]);
                }
                t[j] = i;
            }
            p.work.faces.push_back(t);
            if (!m.face_paint.empty()) {
                p.work.face_paint.push_back(m.face_paint[f]);
            }
            if (!m.face_sources.empty()) {
                p.work.face_sources.push_back(m.face_sources[f]);
            }
        }
    }
    return p;
}
Mesh stitch(const Mesh& src, Patch& p, std::vector<std::size_t>& survivors) {
    Mesh lod;
    std::vector<std::size_t> old_to_lod(src.vertices.size(), nil), provenance;
    std::vector<unsigned char> saw_pin(p.pins.size());
    auto insert = [&](Vec3 pos, std::size_t old) {
        provenance.push_back(old);
        return append_vertex(lod, pos);
    };
    auto original = [&](std::size_t old) {
        auto& i = old_to_lod[old];
        if (i == nil) {
            i = insert(src.vertices[old], old);
        }
        return i;
    };
    for (std::size_t i = 0; i < p.work.vertices.size(); ++i) {
        std::size_t work_id = survivors.at(i);
        auto point = p.work.vertices[i];
        if (work_id < p.pins.size()) {
            std::size_t old = p.pins[work_id];
            verify(same(point, src.vertices[old]), "a seam pin moved");
            saw_pin[work_id] = 1;
            survivors[i] = original(old);
        } else {
            survivors[i] = insert(point, nil);
        }
    }
    verify(std::find(saw_pin.begin(), saw_pin.end(), 0) == saw_pin.end(),
           "lost a seam pin");
    lod.faces = std::move(p.work.faces);
    lod.face_paint = std::move(p.work.face_paint);
    lod.face_sources = std::move(p.work.face_sources);
    lod.faces.reserve(lod.faces.size() + p.frozen.size());
    for (auto& t : lod.faces) {
        for (auto& i : t) {
            i = survivors[i];
        }
    }
    for (auto f : p.frozen) {
        auto t = src.faces[f];
        for (auto& v : t) {
            v = original(v);
        }
        lod.faces.push_back(t);
        if (!src.face_paint.empty()) {
            lod.face_paint.push_back(src.face_paint[f]);
        }
        if (!src.face_sources.empty()) {
            lod.face_sources.push_back(src.face_sources[f]);
        }
    }
    Frame frame(lod);
    for (auto t : lod.faces) {
        verify(norm2(frame.normal(lod, t)) > 0, "degenerate stitched face");
    }
    Audit after = audit(lod, Edges(lod), &provenance, nullptr);
    verify(after.defects == p.before.defects,
           "changed defective-edge incidence or winding");
    verify(after.rim == p.before.rim,
           "changed original boundary or introduced a crack");
    verify(after.components == p.before.components && after.chi == p.before.chi,
           "changed components or Euler characteristic");
    return lod;
}
} // namespace
void frozen_lod(Mesh& mesh, std::size_t target, const Options& opt,
                Report& report) {
    Patch p = partition(mesh);
    report.frozen_faces = p.frozen.size();
    report.collar_pins = p.pins.size();
    if (p.work.faces.empty()) {
        return; // fully protected: keep the original, including its defects
    }
    Options constrained = opt;
    constrained.pinned_vertices.resize(p.pins.size());
    std::iota(constrained.pinned_vertices.begin(),
              constrained.pinned_vertices.end(), std::size_t{0});
    std::vector<std::size_t> survivors;
    // Unchanged relative tolerance on a smaller bbox is at least as
    // conservative. Report the resulting absolute bound relative to the
    // ORIGINAL bbox for CLI comparability.
    double relative_scale = Frame(p.work).scale / Frame(mesh).scale;
    std::size_t work_target =
        target > p.frozen.size() ? target - p.frozen.size() : 0;
    report.work =
        simplify_with_survivors(p.work, work_target, constrained, survivors);
    report.work.max_feature_bound *= relative_scale;
    mesh = stitch(mesh, p, survivors);
}
} // namespace fm::cli::prep
