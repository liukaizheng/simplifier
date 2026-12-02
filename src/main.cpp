#include "facet_paint.hpp"
#include "topology.hpp"
#include <charconv>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace {
void usage() {
    std::cerr
        << "Usage: mesh_simplify INPUT OUTPUT (--faces N | --ratio R) "
           "[options]\n"
           "  --ratio R           retained fraction of ORIGINAL faces, 0 < R "
           "<= 1\n"
           "  --topology MODE     auto (default), repair-only (require "
           "manifold output), or strict\n"
           "  --paint-mode MODE   .facet.json only: reproject (default, "
           "geometry first)\n"
           "                      or protect (keep paint seams and detailed "
           "parents)\n"
           "  --sharp-angle D     dihedral threshold in degrees (default 40)\n"
           "  --corner-angle D    chain turn lock threshold in degrees "
           "(default 35)\n"
           "  --feature-tol T     chain deviation / longest bbox side (default "
           "0.001)\n"
           "  --normal-angle D    max per-step normal change, 0 < D <= 90 "
           "(default 65)\n"
           "Auto can preserve unresolved defects in frozen patches; inspect "
           "output_topology.\n"
           "Formats: geometry-only triangle OBJ, or painter V1 .facet.json "
           "with preserved paint. Use the same format for input and output.\n"
           "Targets count parent triangles, not paint subtriangles.\n"
           "Exit: 0 target met, 2 constrained "
           "result, 1 error.\n";
}
template <class T> T parse(std::string_view s) {
    T x{};
    auto r = std::from_chars(s.data(), s.data() + s.size(), x);
    if (r.ec != std::errc{} || r.ptr != s.data() + s.size()) {
        throw std::invalid_argument("bad number: " + std::string(s));
    }
    return x;
}
bool facet_path(const std::filesystem::path& path) {
    auto ext = path.extension().string();
    for (char& c : ext) {
        if (c >= 'A' && c <= 'Z') {
            c = static_cast<char>(c - 'A' + 'a');
        }
    }
    return ext == ".json";
}
} // namespace
int main(int argc, char** argv) {
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        usage();
        return 0;
    }
    if (argc < 5 || (argc - 3) % 2) {
        usage();
        return 1;
    }
    try {
        fm::cli::Mode mode = fm::cli::Mode::automatic;
        bool has_mode = false;
        std::string_view paint_mode = "reproject";
        bool has_paint_mode = false;
        fm::Options opt;
        bool has_target = false;
        std::size_t target = 0;
        double ratio = 0;
        for (int i = 3; i < argc; i += 2) {
            std::string_view k = argv[i], v = argv[i + 1];
            if (k == "--faces" || k == "--ratio") {
                if (has_target) {
                    throw std::invalid_argument("supply exactly one target");
                }
                has_target = true;
                if (k == "--faces") {
                    target = parse<std::size_t>(v);
                } else {
                    ratio = parse<double>(v);
                    if (!(ratio > 0 && ratio <= 1)) {
                        throw std::invalid_argument("ratio must be in (0,1]");
                    }
                }
            } else if (k == "--topology") {
                if (has_mode) {
                    throw std::invalid_argument("supply --topology only once");
                }
                has_mode = true;
                if (v == "auto") {
                    mode = fm::cli::Mode::automatic;
                } else if (v == "repair-only") {
                    mode = fm::cli::Mode::repair_only;
                } else if (v == "strict") {
                    mode = fm::cli::Mode::strict;
                } else {
                    throw std::invalid_argument(
                        "expected --topology auto, repair-only, or strict");
                }
            } else if (k == "--paint-mode") {
                if (has_paint_mode || (v != "reproject" && v != "protect")) {
                    throw std::invalid_argument(
                        "supply --paint-mode reproject or protect only once");
                }
                has_paint_mode = true;
                paint_mode = v;
            } else if (k == "--sharp-angle") {
                opt.sharp_angle_deg = parse<double>(v);
            } else if (k == "--corner-angle") {
                opt.corner_angle_deg = parse<double>(v);
            } else if (k == "--feature-tol") {
                opt.feature_tolerance = parse<double>(v);
            } else if (k == "--normal-angle") {
                opt.max_normal_change_deg = parse<double>(v);
            } else {
                throw std::invalid_argument("unknown option: " +
                                            std::string(k));
            }
        }
        if (!has_target) {
            throw std::invalid_argument("expected --faces or --ratio");
        }
        if (std::filesystem::exists(argv[2]) &&
            std::filesystem::equivalent(argv[1], argv[2])) {
            throw std::invalid_argument("output must differ from input");
        }
        const bool facet = facet_path(argv[1]);
        if (facet != facet_path(argv[2])) {
            throw std::invalid_argument(
                "use OBJ -> OBJ or .facet.json -> .facet.json; OBJ cannot "
                "store painter paint");
        }
        if (has_paint_mode && !facet) {
            throw std::invalid_argument(
                "--paint-mode is only valid for painter projects");
        }
        fm::FacetProject project;
        if (facet) {
            project = fm::read_facet(argv[1]);
        } else {
            project.mesh = fm::read_obj(argv[1]);
        }
        auto& mesh = project.mesh;
        if (ratio) {
            target =
                static_cast<std::size_t>(std::ceil(ratio * mesh.faces.size()));
        }
        const bool transfer = facet && paint_mode == "reproject";
        fm::Mesh lod;
        if (transfer) {
            lod = fm::make_transfer_mesh(project);
        }
        auto t = std::chrono::steady_clock::now();
        auto r = fm::cli::process(transfer ? lod : mesh, target, opt, mode);
        double sec =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t)
                .count();
        if (facet) {
            fm::PaintTransferStats paint;
            double transfer_sec = 0;
            if (transfer) {
                const auto start = std::chrono::steady_clock::now();
                project = fm::reproject_paint(project, std::move(lod), &paint);
                transfer_sec = std::chrono::duration<double>(
                                   std::chrono::steady_clock::now() - start)
                                   .count();
            }
            fm::write_facet(argv[2], project);
            std::cout << "paint_format=facet-paint-v1 paint_mode="
                      << paint_mode;
            if (transfer) {
                std::cout << " copied_faces=" << paint.copied_faces
                          << " projected_faces=" << paint.projected_faces
                          << " sampled_faces=" << paint.sampled_faces
                          << " mixed_faces_out=" << project.details.size()
                          << " paint_transfer_seconds=" << transfer_sec;
                if (paint.sampled_faces) {
                    std::cerr
                        << "WARNING: paint used nearest-surface sampling on "
                        << paint.sampled_faces
                        << " parents without a complete projected partition; "
                           "fine strokes there may change.\n";
                }
            } else {
                std::cout << " mixed_faces_preserved="
                          << project.details.size();
            }
            std::size_t cells = 0;
            for (auto id : project.mesh.face_paint) {
                cells +=
                    id < fm::palette_size
                        ? 1
                        : project.details[id - fm::palette_size].labels.size();
            }
            std::cout << " paint_subtriangles_out=" << cells << '\n';
        } else {
            fm::write_obj(argv[2], mesh);
        }
        using fm::cli::Path;
        const bool frozen = r.path == Path::frozen,
                   reached = r.output_faces <= target;
        std::cout
            << "faces=" << r.input_faces << " -> " << r.output_faces
            << " target=" << target
            << " status=" << (reached ? "target_met" : "constraint_limited")
            << "\ntopology_path="
            << (frozen                   ? "frozen"
                : r.path == Path::direct ? "direct"
                                         : "repaired")
            << " output_topology=" << (frozen ? "defects_retained" : "manifold")
            << " nonmanifold_edges_in=" << r.nonmanifold_edges
            << " winding_conflicts_in=" << r.winding_conflicts
            << " duplicate_adjacencies_in=" << r.duplicate_adjacencies
            << "\ncollinear_flips=" << r.collinear_flips
            << " fan_copies=" << r.fan_copies
            << " subdivided_faces=" << r.subdivided_faces
            << " frozen_faces=" << r.frozen_faces
            << " collar_pins=" << r.collar_pins
            << " work_input_faces=" << r.work.input_faces
            << (frozen ? "\nwork_boundary_edges=" : "\ninput_boundary_edges=")
            << r.work.boundary_edges
            << (frozen ? " work_crease_edges=" : " input_crease_edges=")
            << r.work.crease_edges
            << " locked_vertices=" << r.work.locked_vertices
            << " max_chain_bound_rel=" << r.work.max_feature_bound
            << "\ncollapses=" << r.work.collapses << " passes=" << r.work.passes
            << " simplify_seconds=" << sec << '\n';
        if (frozen) {
            std::cerr << "WARNING: original topology defects were preserved, "
                         "not repaired ("
                      << r.freeze_reason << ").\n";
        }
        return reached ? 0 : 2;
    } catch (const std::exception& e) {
        std::cerr << "mesh_simplify: " << e.what() << '\n';
        return 1;
    }
}
