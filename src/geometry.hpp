#pragma once
#include "feature_mesh.hpp"
#include <algorithm>
#include <cmath>

namespace fm::detail {
inline Vec3 operator+(Vec3 a, Vec3 b) {
    return {a.x + b.x, a.y + b.y, a.z + b.z};
}
inline Vec3 operator-(Vec3 a, Vec3 b) {
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}
inline Vec3 operator*(Vec3 a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline Vec3 operator/(Vec3 a, double s) { return {a.x / s, a.y / s, a.z / s}; }
inline double dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(Vec3 a, Vec3 b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z,
            a.x * b.y - a.y * b.x};
}
inline double norm2(Vec3 a) { return dot(a, a); }
inline bool same(Vec3 a, Vec3 b) {
    return a.x == b.x && a.y == b.y && a.z == b.z;
}
inline bool finite(Vec3 a) {
    return std::isfinite(a.x) && std::isfinite(a.y) && std::isfinite(a.z);
}
inline double cos_deg(double d) { return std::cos(d * 0.01745329251994329577); }
inline double point_segment_distance(Vec3 p, Vec3 a, Vec3 b) {
    const Vec3 d = b - a;
    const double s = norm2(d);
    const double t = s > 0 ? std::clamp(dot(p - a, d) / s, 0.0, 1.0) : 0;
    return std::sqrt(norm2((p - a) - d * t));
}

// E(x) = x^T A x + 2 b^T x + c, ten independent coefficients.
struct Quadric {
    double xx = 0, xy = 0, xz = 0, yy = 0, yz = 0, zz = 0;
    Vec3 b{};
    double c = 0;
    void plane(Vec3 n, double d, double w) {
        const Vec3 v = n * w;
        xx += v.x * n.x;
        xy += v.x * n.y;
        xz += v.x * n.z;
        yy += v.y * n.y;
        yz += v.y * n.z;
        zz += v.z * n.z;
        b = b + v * d;
        c += w * d * d;
    }
    void anchor(Vec3 p, double w) {
        xx += w;
        yy += w;
        zz += w;
        b = b - p * w;
        c += w * norm2(p);
    }
    Quadric operator+(const Quadric& q) const {
        return {xx + q.xx, xy + q.xy, xz + q.xz, yy + q.yy,
                yz + q.yz, zz + q.zz, b + q.b,   c + q.c};
    }
    Vec3 mul(Vec3 v) const {
        return {xx * v.x + xy * v.y + xz * v.z, xy * v.x + yy * v.y + yz * v.z,
                xz * v.x + yz * v.y + zz * v.z};
    }
    double cost(Vec3 p) const {
        return std::max(0.0, dot(p, mul(p) + b * 2.0) + c);
    }
    struct SegmentMinimum {
        Vec3 point;
        bool solved; // false when using the midpoint fallback
    };
    SegmentMinimum segment_min(Vec3 u, Vec3 v) const {
        const Vec3 d = v - u;
        const double den = dot(d, mul(d));
        const bool solved = den > 0;
        const double t =
            solved ? std::clamp(-dot(d, mul(u) + b) / den, 0.0, 1.0) : 0.5;
        return {t == 0 ? u : t == 1 ? v : u + d * t, solved};
    }
    // Cholesky with relative pivot test; don't invert a near-singular matrix.
    bool minimizer(Vec3& x) const {
        const double eps = 1e-12 * std::max({xx, yy, zz});
        if (!(xx > eps)) {
            return false;
        }
        const double l00 = std::sqrt(xx), l10 = xy / l00, l20 = xz / l00;
        const double d1 = yy - l10 * l10;
        if (!(d1 > eps)) {
            return false;
        }
        const double l11 = std::sqrt(d1), l21 = (yz - l20 * l10) / l11;
        const double d2 = zz - l20 * l20 - l21 * l21;
        if (!(d2 > eps)) {
            return false;
        }
        const double y0 = -b.x / l00, y1 = (-b.y - l10 * y0) / l11;
        x.z = (-b.z - l20 * y0 - l21 * y1) / d2;
        x.y = (y1 - l21 * x.z) / l11;
        x.x = (y0 - l10 * x.y - l20 * x.z) / l00;
        return finite(x);
    }
};
} // namespace fm::detail
