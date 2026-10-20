#pragma once

// Double-double elementary phases for large Kerr exponents.

#include "numeric_types.hpp"

// Private implementation: these definitions have translation-unit linkage.
namespace {

// Guard elementary phases with self-contained double-double arithmetic.
// Apple's arm64 long double has only 53 significand bits.
// Each number represents high + low. The error-free transforms below depend on
// the written operation order; do not compile this code with -ffast-math.
struct DoubleDouble {
    double high, low;

    DoubleDouble(double a = 0, double b = 0) : high(a), low(b) {
    }
};

DoubleDouble normalize_double_double(double a, double b) {
    double h = a + b;
    return {h, b - (h - a)};
}

DoubleDouble operator+(DoubleDouble a, DoubleDouble b) {
    double h = a.high + b.high, z = h - a.high;
    double l = (a.high - (h - z)) + (b.high - z) + a.low + b.low;
    return normalize_double_double(h, l);
}

DoubleDouble operator-(DoubleDouble a) {
    return {-a.high, -a.low};
}

DoubleDouble operator-(DoubleDouble a, DoubleDouble b) {
    return a + -b;
}

DoubleDouble operator*(DoubleDouble a, DoubleDouble b) {
    double h = a.high * b.high,
           l = std::fma(a.high, b.high, -h) + a.high * b.low + a.low * b.high + a.low * b.low;
    return normalize_double_double(h, l);
}

DoubleDouble operator/(DoubleDouble a, DoubleDouble b) {
    double q = a.high / b.high;
    DoubleDouble r = a - b * DoubleDouble(q);
    double q2 = (r.high + r.low) / b.high;
    DoubleDouble out = DoubleDouble(q) + DoubleDouble(q2);
    r = a - b * out;
    return out + DoubleDouble((r.high + r.low) / b.high);
}

DoubleDouble sqrt_double_double(DoubleDouble a) {
    double h = std::sqrt(a.high);
    return DoubleDouble(h) + (a - DoubleDouble(h) * DoubleDouble(h)) / DoubleDouble(2 * h);
}

// Fixed reciprocal coefficients avoid three full double-double divisions per
// series term. Each high/low pair rounds 1/k to about 106 significant bits;
// its absolute error is at most 2^-106/k. For the logarithm |t| <= 0.172,
// their accumulated contribution is below 2^-106 |t|^3/(3(1-|t|^2)).
// No parameter-dependent values are cached here.
const std::array<DoubleDouble, 21> odd_reciprocals{
    {DoubleDouble(0x1.5555555555555p-2, 0x1.5555555555555p-56),
     DoubleDouble(0x1.999999999999ap-3, -0x1.999999999999ap-57),
     DoubleDouble(0x1.2492492492492p-3, 0x1.2492492492492p-57),
     DoubleDouble(0x1.c71c71c71c71cp-4, 0x1.c71c71c71c71cp-58),
     DoubleDouble(0x1.745d1745d1746p-4, -0x1.745d1745d1746p-59),
     DoubleDouble(0x1.3b13b13b13b14p-4, -0x1.3b13b13b13b14p-58),
     DoubleDouble(0x1.1111111111111p-4, 0x1.1111111111111p-60),
     DoubleDouble(0x1.e1e1e1e1e1e1ep-5, 0x1.e1e1e1e1e1e1ep-61),
     DoubleDouble(0x1.af286bca1af28p-5, 0x1.af286bca1af28p-59),
     DoubleDouble(0x1.8618618618618p-5, 0x1.8618618618618p-59),
     DoubleDouble(0x1.642c8590b2164p-5, 0x1.642c8590b2164p-60),
     DoubleDouble(0x1.47ae147ae147bp-5, -0x1.eb851eb851eb8p-61),
     DoubleDouble(0x1.2f684bda12f68p-5, 0x1.2f684bda12f68p-59),
     DoubleDouble(0x1.1a7b9611a7b96p-5, 0x1.1a7b9611a7b96p-61),
     DoubleDouble(0x1.0842108421084p-5, 0x1.0842108421084p-60),
     DoubleDouble(0x1.f07c1f07c1f08p-6, -0x1.f07c1f07c1f08p-61),
     DoubleDouble(0x1.d41d41d41d41dp-6, 0x1.0750750750750p-60),
     DoubleDouble(0x1.bacf914c1bad0p-6, -0x1.bacf914c1bad0p-60),
     DoubleDouble(0x1.a41a41a41a41ap-6, 0x1.0690690690690p-60),
     DoubleDouble(0x1.8f9c18f9c18fap-6, -0x1.f3831f3831f38p-61),
     DoubleDouble(0x1.7d05f417d05f4p-6, 0x1.7d05f417d05f4p-62)}};

#include "phase_log_centers.hpp"

DoubleDouble log_double_double(DoubleDouble a) {
    require_condition(a.high > 0 && std::isfinite(a.high),
                      "guard phase logarithm outside finite range");
    int exponent;
    std::frexp(a.high, &exponent);
    --exponent;
    DoubleDouble m(std::ldexp(a.high, -exponent), std::ldexp(a.low, -exponent));
    int index = std::clamp(int(std::round((m.high - 1) * 128)), 0, 128);
    DoubleDouble center(1 + double(index) / 128), t = (m - center) / (m + center), t2 = t * t;
    // The nearest exact binary center gives |t| < 1/512. Seven odd terms
    // have absolute remainder <= 2|t|^15/(15(1-|t|²)) < 4e-42.
    // The table and arithmetic retain about 106 bits, as before reduction.
    DoubleDouble sum = odd_reciprocals[5]; // 1/13
    for (int k = 4; k >= 0; --k) {
        sum = sum * t2 + odd_reciprocals[k];
    }
    sum = sum * t2 + DoubleDouble(1);
    return sum * t * DoubleDouble(2) + phase_log_centers[index] +
           DoubleDouble(exponent) * DoubleDouble(.69314718055994530942, 2.3190468138462995584e-17);
}

DoubleDouble atan_positive_double_double(DoubleDouble x) {
    bool reciprocal = x.high > 1;
    if (reciprocal) {
        x = DoubleDouble(1) / x;
    }
    for (int k = 0; k < 3; ++k) {
        x = x / (DoubleDouble(1) + sqrt_double_double(DoubleDouble(1) + x * x));
    }
    DoubleDouble x2 = x * x, p = x, sum = x;
    for (int k = 3; k <= 43; k += 2) {
        p = -p * x2;
        sum = sum + p * odd_reciprocals[(k - 3) / 2];
    }
    sum = sum * DoubleDouble(8);
    return reciprocal ? DoubleDouble(1.57079632679489661923, 6.1232339957367660359e-17) - sum : sum;
}

struct ComplexDoubleDouble {
    DoubleDouble real, imag;

    ComplexDoubleDouble(DoubleDouble a = {}, DoubleDouble b = {}) : real(a), imag(b) {
    }

    ComplexDoubleDouble(Complex z) : real(z.real()), imag(z.imag()) {
    }
};

ComplexDoubleDouble operator+(ComplexDoubleDouble a, ComplexDoubleDouble b) {
    return {a.real + b.real, a.imag + b.imag};
}

ComplexDoubleDouble operator-(ComplexDoubleDouble a) {
    return {-a.real, -a.imag};
}

ComplexDoubleDouble operator-(ComplexDoubleDouble a, ComplexDoubleDouble b) {
    return a + -b;
}

ComplexDoubleDouble operator*(ComplexDoubleDouble a, ComplexDoubleDouble b) {
    return {a.real * b.real - a.imag * b.imag, a.real * b.imag + a.imag * b.real};
}

ComplexDoubleDouble log_complex_double_double(ComplexDoubleDouble z) {
    if (z.imag.high == 0 && z.imag.low == 0 && z.real.high > 0) {
        return {log_double_double(z.real), DoubleDouble(0)};
    }
    DoubleDouble re = log_double_double(z.real * z.real + z.imag * z.imag) / DoubleDouble(2);
    DoubleDouble ar = std::abs(z.real.high) == 0
                          ? DoubleDouble(1.57079632679489661923, 6.1232339957367660359e-17)
                          : atan_positive_double_double((z.imag.high < 0 ? -z.imag : z.imag) /
                                                        (z.real.high < 0 ? -z.real : z.real));
    if (z.real.high < 0) {
        ar = DoubleDouble(3.14159265358979323846, 1.2246467991473532072e-16) - ar;
    }
    if (z.imag.high < 0) {
        ar = -ar;
    }
    return {re, ar};
}

Complex guarded_phase_prefactor(Complex sigma, Complex rho, Complex eta, Complex x) {
    bool real = x.imag() == 0 && x.real() < 0;
    Complex a = sigma * x, b = real ? rho * std::log(-x.real()) : rho * std::log(-x),
            c = real ? eta * std::log(1 - x.real()) : eta * std::log(Complex(1) - x);
    if (std::max({std::abs(a), std::abs(b), std::abs(c)}) <= 128) {
        return std::exp(a + b + c);
    }
    // Computing each large term in double precision before cancellation would
    // corrupt the CR stencil. Guard the complete phase, including both logs.
    ComplexDoubleDouble z(x), wide = ComplexDoubleDouble(sigma) * z +
                                     ComplexDoubleDouble(rho) * log_complex_double_double(-z);
    if (eta != Complex{}) {
        wide = wide + ComplexDoubleDouble(eta) *
                          log_complex_double_double(ComplexDoubleDouble(DoubleDouble(1)) - z);
    }
    // Keep the low phase through exponentiation; rounding high + low first
    // would discard exactly the phase information this path protects.
    return std::exp(Complex(wide.real.high, wide.imag.high)) *
           std::exp(Complex(wide.real.low, wide.imag.low));
}

} // namespace
