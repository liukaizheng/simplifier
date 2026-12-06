#include "feature_mesh.hpp"
#include <charconv>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <string_view>

namespace fm {
namespace {
std::string_view token(std::string_view& s) {
    constexpr std::string_view ws = " \t\r\n";
    auto start = s.find_first_not_of(ws);
    if (start == s.npos) {
        s = {};
        return {};
    }
    s.remove_prefix(start);
    auto end = s.find_first_of(ws);
    if (end == s.npos) {
        auto word = s;
        s = {};
        return word;
    }
    auto word = s.substr(0, end);
    s.remove_prefix(end);
    return word;
}
template <class T> bool number(std::string_view s, T& value) {
    if (!s.empty() && s.front() == '+') {
        s.remove_prefix(1);
        if (!s.empty() && s.front() == '-') {
            return false;
        }
    }
    if (s.empty()) {
        return false;
    }
    auto r = std::from_chars(s.data(), s.data() + s.size(), value);
    return r.ec == std::errc{} && r.ptr == s.data() + s.size();
}
template <class T> void append(std::string& s, T n) {
    char buf[64];
    auto r = std::to_chars(buf, buf + sizeof(buf),
                           n); // shortest round-trip for double
    if (r.ec != std::errc{}) {
        throw std::runtime_error("cannot format OBJ number");
    }
    s.append(buf, r.ptr);
}
} // namespace
Mesh read_obj(const std::string& path) {
    std::ifstream file(path, std::ios::binary);
    if (!file) {
        throw std::runtime_error("cannot open OBJ: " + path);
    }
    Mesh mesh;
    std::string line;
    std::size_t line_no = 0;
    auto error = [&](const char* msg) {
        return std::runtime_error(path + ":" + std::to_string(line_no) + ": " +
                                  msg);
    };
    while (std::getline(file, line)) {
        ++line_no;
        std::string_view s(line);
        s = s.substr(0, s.find('#'));
        auto tag = token(s);
        if (tag == "v") {
            Vec3 p;
            if (!number(token(s), p.x) || !number(token(s), p.y) ||
                !number(token(s), p.z) || !std::isfinite(p.x) ||
                !std::isfinite(p.y) || !std::isfinite(p.z) ||
                !token(s).empty()) {
                throw error(
                    "expected exactly three finite vertex coordinates (x y z)");
            }
            mesh.vertices.push_back(p);
        } else if (tag == "f") {
            Triangle t;
            const auto n = mesh.vertices.size();
            for (std::size_t& v : t) {
                auto w = token(s);
                w = w.substr(0, w.find('/'));
                const bool relative = !w.empty() && w.front() == '-';
                if (!w.empty() && (relative || w.front() == '+')) {
                    w.remove_prefix(1);
                }
                if (!w.empty()) {
                    const auto end = w.data() + w.size();
                    std::size_t i;
                    const auto r = std::from_chars(w.data(), end, i);
                    if (r.ec == std::errc{} && r.ptr == end && i > 0 &&
                        i <= n) {
                        v = relative ? n - i : i - 1;
                        continue;
                    }
                }
                throw error("invalid face index (must refer to a preceding "
                            "vertex)");
            }
            if (!token(s).empty()) {
                throw error(
                    "non-triangular face; triangulate before simplifying");
            }
            mesh.faces.push_back(t);
        }
    }
    if (file.bad()) {
        throw std::runtime_error("error reading OBJ: " + path);
    }
    return mesh;
}
void write_obj(const std::string& path, const Mesh& mesh) {
    if (!mesh.face_paint.empty()) {
        throw std::invalid_argument(
            "OBJ cannot store face paint; use write_facet");
    }
    std::ofstream file(path, std::ios::binary);
    if (!file) {
        throw std::runtime_error("cannot open output OBJ: " + path);
    }
    std::string buf;
    constexpr std::size_t chunk = 1 << 20;
    buf.reserve(chunk + 256);
    auto flush = [&]() {
        file.write(buf.data(), static_cast<std::streamsize>(buf.size()));
        buf.clear();
    };
    for (auto p : mesh.vertices) {
        buf += "v ";
        append(buf, p.x);
        buf += ' ';
        append(buf, p.y);
        buf += ' ';
        append(buf, p.z);
        buf += '\n';
        if (buf.size() >= chunk) {
            flush();
        }
    }
    for (auto t : mesh.faces) {
        buf += "f ";
        append(buf, t[0] + 1);
        buf += ' ';
        append(buf, t[1] + 1);
        buf += ' ';
        append(buf, t[2] + 1);
        buf += '\n';
        if (buf.size() >= chunk) {
            flush();
        }
    }
    flush();
    file.close();
    if (!file) {
        throw std::runtime_error("error writing OBJ: " + path);
    }
}
} // namespace fm
