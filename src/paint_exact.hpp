#pragma once
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <ostream> // required by predicates/natural_number.hpp

#include <predicates/float_number.hpp>

namespace fm::paint {
using Exact = predicates::FloatNumber;

// An affine normal distance in unit UV, divided by denominator. The scale
// of distance is common to all sources of the same destination face.
struct DepthPlane {
    Exact denominator, du, dv, intercept;

    Exact at(const Exact& x, const Exact& y, const Exact& w) const {
        return du * x + dv * y + intercept * w;
    }
    Exact magnitude_at(const Exact& x, const Exact& y, const Exact& w) const {
        auto n = at(x, y, w);
        if (n.sgn() < 0) {
            n.negate();
        }
        return n;
    }
};

inline Exact dyadic(double x) {
    // Use an explicit significand so even subnormal inputs convert exactly.
    int exponent;
    const double fraction = std::frexp(x, &exponent);
    constexpr int bits = std::numeric_limits<double>::digits;
    const auto mantissa =
        static_cast<std::uint64_t>(std::ldexp(std::abs(fraction), bits));
    return {predicates::NaturalNumber(mantissa), exponent - bits,
            x < 0 ? -1 : 1};
}

// Convert an exact ratio with a positive denominator. Scaling the operands
// keeps the estimate finite even when the homogeneous coordinates are huge
// or tiny. Check exact midpoints to round instead of rounding each operand
// and hoping very close intersections stay distinct.
inline double rounded_ratio(const Exact& n, const Exact& d) {
    if (n.is_zero()) {
        return 0;
    }
    const auto significand = [](const Exact& x) {
        return Exact{x.get_mantissa(), x.get_exponent() - x.log2(), x.sgn()}
            .to_double();
    };
    double q = std::ldexp(significand(n) / significand(d), n.log2() - d.log2());
    const auto inf = std::numeric_limits<double>::infinity();
    while (std::isfinite(q)) {
        const auto base = dyadic(q);
        const auto residual = n - base * d;
        const int sign = residual.sgn();
        if (sign == 0) {
            break;
        }
        const double next = std::nextafter(q, sign > 0 ? inf : -inf);
        if (!std::isfinite(next)) {
            break;
        }
        const auto step = (dyadic(next) - base) * d;
        const int past_midpoint = sign * (residual + residual - step).sgn();
        if (past_midpoint < 0 ||
            (past_midpoint == 0 && !(std::bit_cast<std::uint64_t>(q) & 1))) {
            break;
        }
        q = next;
    }
    return q;
}
} // namespace fm::paint
