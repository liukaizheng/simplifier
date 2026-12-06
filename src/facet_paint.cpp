#include "facet_internal.hpp"
#include "geometry.hpp"
#include "json_reader.hpp"
#include "mesh_edges.hpp"
#include <algorithm>
#include <fstream>
#include <limits>
#include <unordered_map>

namespace fm {
namespace paint {
using detail::edge_key;
using detail::EdgeKey;
using detail::EdgeKeyHash;
constexpr std::size_t limit = std::numeric_limits<std::size_t>::max();

// Same barycentric partition checks/tolerances as painter's validateFace.
const char* subdivision_error(const Subdivision& s) {
    if (s.uvs.size() < 3 ||
        !std::equal(corners.begin(), corners.end(), s.uvs.begin())) {
        return "first three UVs must be the ordered parent corners";
    }
    if (s.triangles.empty() || s.triangles.size() != s.labels.size() ||
        std::any_of(s.labels.begin(), s.labels.end(),
                    [](auto l) { return l >= palette_size; })) {
        return "expected a palette label (0..15) per subtriangle";
    }
    if (s.uvs.size() == 3 && s.triangles.size() == 1 &&
        s.triangles[0] == Triangle{0, 1, 2}) {
        return nullptr; // painter's blankFace(label), by far the most common
                        // case
    }
    constexpr double eps = 1e-10;
    for (const auto& w : s.uvs) {
        for (double n : w) {
            if (!(n >= -eps && n <= 1 + eps)) {
                return "weight outside parent triangle";
            }
        }
        if (std::abs(w[0] + w[1] + w[2] - 1) > eps) {
            return "weights must sum to one";
        }
    }
    std::unordered_map<EdgeKey, int, EdgeKeyHash>
        edges; // +/-1: unpaired direction, 0: closed
    std::vector<bool> used(s.uvs.size());
    double area = 0;
    for (auto t : s.triangles) {
        for (std::size_t v : t) {
            if (v >= s.uvs.size()) {
                return "subtriangle index out of range";
            }
            used[v] = true;
        }
        const auto &a = s.uvs[t[0]], &b = s.uvs[t[1]], &c = s.uvs[t[2]];
        double d =
            (b[1] - a[1]) * (c[2] - a[2]) - (b[2] - a[2]) * (c[1] - a[1]);
        if (!(d > 0)) {
            return "subtriangle is degenerate or reversed";
        }
        area += d;
        for (int j = 0; j < 3; ++j) {
            std::size_t u = t[j], v = t[(j + 1) % 3];
            const int dir = u < v ? 1 : -1;
            auto [it, inserted] = edges.emplace(edge_key(u, v), dir);
            if (!inserted) {
                if (it->second != -dir) {
                    return "overlapping or unpaired subtriangle edges";
                }
                it->second = 0;
            }
        }
    }
    for (const auto& [key, dir] : edges) {
        if (dir) {
            const auto &a = s.uvs[key.first], &b = s.uvs[key.second];
            bool rim = false;
            for (int j = 0; j < 3; ++j) {
                rim |= std::abs(a[j]) < eps && std::abs(b[j]) < eps;
            }
            if (!rim) {
                return "hole in paint subdivision";
            }
        }
    }
    if (std::find(used.begin(), used.end(), false) != used.end() ||
        !(std::abs(area - 1) < 1e-8)) {
        return "subdivision does not cover the parent";
    }
    return nullptr;
}
void validate_project(const FacetProject& p) {
    using namespace detail;
    const auto& m = p.mesh;
    if (json::utf16_length(p.name) > 256) {
        throw std::invalid_argument("mesh.name exceeds 256 UTF-16 units");
    }
    if (m.vertices.size() < 3 || m.vertices.size() >= limit ||
        m.faces.empty() || m.faces.size() >= limit / 3 ||
        m.face_paint.size() != m.faces.size()) {
        throw std::invalid_argument("invalid mesh size or subdivision count");
    }
    for (auto v : m.vertices) {
        if (!finite(v) ||
            std::max({std::abs(v.x), std::abs(v.y), std::abs(v.z)}) > 1e30) {
            throw std::invalid_argument("invalid facet vertex coordinate");
        }
    }
    for (std::size_t f = 0; f < m.faces.size(); ++f) {
        auto t = m.faces[f];
        if (*std::max_element(t.begin(), t.end()) >= m.vertices.size()) {
            throw std::invalid_argument("vertex index out of range at face " +
                                        std::to_string(f));
        }
        auto a = m.vertices[t[0]];
        if (same(cross(m.vertices[t[1]] - a, m.vertices[t[2]] - a),
                 {0, 0, 0})) {
            throw std::invalid_argument("degenerate facet parent at face " +
                                        std::to_string(f));
        }
        std::size_t id = m.face_paint[f];
        if (id >= palette_size && id - palette_size >= p.details.size()) {
            throw std::invalid_argument("missing paint subdivision at face " +
                                        std::to_string(f));
        }
    }
}

} // namespace paint
namespace {
using namespace paint;
using detail::json::Reader;
void validate_face(const Subdivision& s, std::size_t f) {
    if (auto err = subdivision_error(s)) {
        throw std::invalid_argument("subdivisions[" + std::to_string(f) +
                                    "]: " + err);
    }
}

template <std::size_t N, class Fn>
void fields(Reader& r, const char* const (&keys)[N], Fn fn) {
    unsigned seen = 0;
    r.object([&](const std::string& key) {
        for (unsigned k = 0; k < N; ++k) {
            if (key == keys[k]) {
                if (seen & (1u << k)) {
                    r.fail("duplicate field " + key);
                }
                seen |= 1u << k;
                fn(k);
                return;
            }
        }
        r.skip();
    });
    for (unsigned k = 0; k < N; ++k) {
        if (!(seen & (1u << k))) {
            r.fail(std::string("missing field ") + keys[k]);
        }
    }
}
std::size_t index(Reader& r) {
    const std::size_t n = r.unsigned_integer();
    if (n == limit) {
        r.fail("index exceeds capacity");
    }
    return n;
}
template <class Fn> auto triple(Reader& r, Fn item) {
    std::array<decltype(item()), 3> t;
    r.expect('[');
    t[0] = item();
    r.expect(',');
    t[1] = item();
    r.expect(',');
    t[2] = item();
    r.expect(']');
    return t;
}
Triangle triangle(Reader& r) {
    return triple(r, [&] { return index(r); });
}
Weights numbers(Reader& r) {
    return triple(r, [&] { return r.number(); });
}
void read_mesh(Reader& r, FacetProject& p) {
    fields(r, {"name", "positions", "triangles"}, [&](unsigned k) {
        if (k == 0) {
            p.name = r.string();
        } else if (k == 1) {
            r.array([&] {
                auto [x, y, z] = numbers(r);
                p.mesh.vertices.push_back({x, y, z});
            });
        } else {
            r.array([&] { p.mesh.faces.push_back(triangle(r)); });
        }
    });
}
void read_paint(Reader& r, FacetProject& p) {
    Subdivision s; // reuse storage between uniform faces
    r.array([&] {
        s.uvs.clear();
        s.triangles.clear();
        s.labels.clear();
        fields(r, {"uvs", "triangles", "labels"}, [&](unsigned k) {
            if (k == 0) {
                r.array([&] { s.uvs.push_back(numbers(r)); });
            } else if (k == 1) {
                r.array([&] { s.triangles.push_back(triangle(r)); });
            } else {
                r.array([&] {
                    auto l = index(r);
                    if (l >= palette_size) {
                        r.fail("palette label out of range (expected 0..15)");
                    }
                    s.labels.push_back(static_cast<std::uint8_t>(l));
                });
            }
        });
        validate_face(s, p.mesh.face_paint.size());
        std::size_t id = s.labels.front();
        if (!std::all_of(s.labels.begin(), s.labels.end(),
                         [id](auto l) { return l == id; })) {
            if (p.details.size() >= limit - palette_size) {
                r.fail("too many paint subdivisions");
            }
            id = palette_size + p.details.size();
            p.details.push_back(std::move(s));
        }
        p.mesh.face_paint.push_back(id);
    });
}

void quoted(std::ostream& out, const std::string& s) {
    constexpr char hex[] = "0123456789abcdef";
    out.put('"');
    for (unsigned char c : s) {
        if (c < 32) {
            out << "\\u00" << hex[c >> 4] << hex[c & 15];
        } else {
            if (c == '"' || c == '\\') {
                out.put('\\');
            }
            out.put(static_cast<char>(c));
        }
    }
    out.put('"');
}
template <class T> void put_number(std::ostream& out, T n) {
    char buf[64];
    auto r = std::to_chars(buf, buf + sizeof(buf), n);
    if (r.ec != std::errc{}) {
        throw std::runtime_error("cannot format JSON number");
    }
    out.write(buf, r.ptr - buf);
}
template <class Range, class Fn>
void put_array(std::ostream& out, const Range& values, Fn put) {
    out.put('[');
    bool first = true;
    for (const auto& v : values) {
        if (!first) {
            out.put(',');
        }
        put(v);
        first = false;
    }
    out.put(']');
}
} // namespace

FacetProject read_facet(const std::string& path) {
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    const std::streamoff size = in.tellg();
    if (size < 0) {
        throw std::runtime_error("cannot open facet project: " + path);
    }
    std::string text(static_cast<std::size_t>(size), '\0');
    if (!in.seekg(0).read(text.data(), size)) {
        throw std::runtime_error("error reading facet project: " + path);
    }
    Reader r(text);
    FacetProject p;
    fields(r, {"format", "version", "mesh", "subdivisions"}, [&](unsigned k) {
        switch (k) {
        case 0:
            if (r.string() != "facet-paint") {
                r.fail("expected facet-paint project");
            }
            break;
        case 1:
            if (r.number() != 1) {
                r.fail("unsupported facet-paint version (expected 1)");
            }
            break;
        case 2:
            read_mesh(r, p);
            break;
        case 3:
            read_paint(r, p);
            break;
        }
    });
    r.finish();
    validate_project(p);
    return p;
}
void write_facet(const std::string& path, const FacetProject& p) {
    validate_project(p);
    for (std::size_t f = 0; f < p.mesh.face_paint.size(); ++f) {
        std::size_t id = p.mesh.face_paint[f];
        if (id >= palette_size) {
            validate_face(p.details[id - palette_size], f);
        }
    }
    std::ofstream out(path, std::ios::binary);
    if (!out) {
        throw std::runtime_error("cannot open output facet project: " + path);
    }
    auto number = [&](auto n) { put_number(out, n); };
    auto row = [&](const auto& t) { put_array(out, t, number); };
    out << R"({"format":"facet-paint","version":1,"mesh":{"name":)";
    quoted(out, p.name);
    out << R"(,"positions":)";
    put_array(out, p.mesh.vertices,
              [&](Vec3 v) { row(Weights{v.x, v.y, v.z}); });
    out << R"(,"triangles":)";
    put_array(out, p.mesh.faces, row);
    out << R"(},"subdivisions":)";
    put_array(out, p.mesh.face_paint, [&](std::size_t id) {
        if (id < palette_size) {
            out << R"({"uvs":[[1,0,0],[0,1,0],[0,0,1]],"triangles":[[0,1,2]],"labels":[)";
            number(id);
            out << "]}";
        } else {
            const auto& s = p.details[id - palette_size];
            out << R"({"uvs":)";
            put_array(out, s.uvs, row);
            out << R"(,"triangles":)";
            put_array(out, s.triangles, row);
            out << R"(,"labels":)";
            put_array(out, s.labels, number);
            out.put('}');
        }
    });
    out << "}\n";
    out.close();
    if (!out) {
        throw std::runtime_error("error writing facet project: " + path);
    }
}
} // namespace fm
