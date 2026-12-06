#include "feature_mesh.hpp"
#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string_view>
#if defined(_WIN32)
#define NOMINMAX
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <psapi.h>
#elif defined(__APPLE__) || defined(__linux__)
#include <sys/resource.h>
#endif

namespace {
double peak_mib() {
#if defined(_WIN32)
    PROCESS_MEMORY_COUNTERS c{};
    if (GetProcessMemoryInfo(GetCurrentProcess(), &c, sizeof(c))) {
        return c.PeakWorkingSetSize / 1048576.0;
    }
#elif defined(__APPLE__) || defined(__linux__)
    struct rusage u{};
    if (!getrusage(RUSAGE_SELF, &u)) {
#ifdef __APPLE__
        return u.ru_maxrss / 1048576.0;
#else
        return u.ru_maxrss / 1024.0;
#endif
    }
#endif
    return -1; // not available on this platform
}
double surface(double x, double y) {
    constexpr double tau = 6.283185307179586;
    return .65 * std::abs(x - .5) + .04 * std::sin(tau * x) * std::sin(tau * y);
}
template <class T> T number(std::string_view s) {
    T x{};
    auto r = std::from_chars(s.data(), s.data() + s.size(), x);
    if (r.ec != std::errc{} || r.ptr != s.data() + s.size()) {
        throw std::invalid_argument("bad benchmark argument");
    }
    return x;
}
} // namespace
int main(int argc, char** argv) {
    try {
        std::size_t n = argc > 1 ? number<std::size_t>(argv[1]) : 1024;
        double ratio = argc > 2 ? number<double>(argv[2]) : 0.25;
        if (argc > 3 || n < 2 || n % 2 || !(ratio > 0 && ratio <= 1)) {
            throw std::invalid_argument("usage: grid_bench [even grid side >= "
                                        "2] [retained fraction: (0,1]]");
        }
        // Two triangles per cell, at most six halfedges per triangle. The
        // grid has fewer than 3 * n * n vertices for n >= 2.
        if (n > std::numeric_limits<std::size_t>::max() / 12 / n) {
            throw std::length_error("grid exceeds index capacity");
        }
        fm::Mesh m;
        m.vertices.reserve((n + 1) * (n + 1));
        m.faces.reserve(2 * n * n);
        for (std::size_t j = 0; j <= n; ++j) {
            for (std::size_t i = 0; i <= n; ++i) {
                double x = double(i) / n, y = double(j) / n;
                m.vertices.push_back({x, y, surface(x, y)});
            }
        }
        for (std::size_t j = 0; j < n; ++j) {
            for (std::size_t i = 0; i < n; ++i) {
                auto a = j * (n + 1) + i, b = a + 1, c = a + n + 1, d = c + 1;
                m.faces.push_back({a, b, d});
                m.faces.push_back({a, d, c});
            }
        }
        auto target =
            static_cast<std::size_t>(std::ceil(m.faces.size() * ratio));
        auto t = std::chrono::steady_clock::now();
        auto s = fm::simplify(m, target);
        double seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t)
                .count();
        // Vertical residual against the analytic surface, at output vertices
        // and face barycenters. This is a sampled diagnostic, NOT a Hausdorff
        // bound on the mesh.
        double dz = 0;
        auto sample = [&](double x, double y, double z) {
            dz = std::max(dz, std::abs(z - surface(x, y)));
        };
        for (auto p : m.vertices) {
            sample(p.x, p.y, p.z);
        }
        for (auto f : m.faces) {
            auto a = m.vertices[f[0]], b = m.vertices[f[1]],
                 c = m.vertices[f[2]];
            sample((a.x + b.x + c.x) / 3, (a.y + b.y + c.y) / 3,
                   (a.z + b.z + c.z) / 3);
        }
        std::cout << "grid=" << n << " input_faces=" << s.input_faces
                  << " output_faces=" << s.output_faces
                  << " vertices=" << m.vertices.size() << " passes=" << s.passes
                  << " collapses=" << s.collapses << "\nseconds=" << seconds
                  << " peak_process_MiB=" << peak_mib()
                  << " sampled_max_abs_dz=" << dz
                  << " max_feature_bound_rel=" << s.max_feature_bound
                  << " initial_creases=" << s.crease_edges
                  << " locked=" << s.locked_vertices << '\n';
        return s.target_reached ? 0 : 2;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
