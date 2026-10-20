#pragma once

// Mandatory independent Cauchy-Riemann and derivative acceptance checks.

#include "polynomials.hpp"

// Private implementation: these definitions have translation-unit linkage.
namespace {

struct AnalyticityCheck {
    bool pass;
    double residual, ratio;
};

// For a holomorphic f, dx = f'(z), dy = i f'(z), so dx + i*dy = 0.
// Independent real/imaginary probes test both CR identities; a separate
// derivative comparison also rejects a supplied derivative with the wrong sign.
template <class F>
AnalyticityCheck check_cauchy_riemann(F f, Complex z, Complex derivative, double radius) {
    double bound = std::min({radius, std::abs(z), std::abs(1. - z)}) / 4.;
    require_condition(bound > 0 && std::isfinite(bound), "invalid CR radius");
    Complex f0 = f(z);
    double scale = bound;
    if (std::abs(derivative) > 0 && std::abs(f0) > 0) {
        scale = std::min(scale, std::abs(f0 / derivative));
    }
    double h = std::min(bound / 8, std::pow(machine_epsilon, 1. / 7) * scale);
    auto spacing = [](double v) {
        v = std::abs(v);
        return std::nextafter(v, INFINITY) - v;
    };
    // Quantize offsets to representable coordinate spacings. Otherwise the
    // subtraction z +/- h itself can mimic a CR violation at large |z|.
    double grid = 4 * std::max(spacing(z.real()), spacing(z.imag()));
    h = grid * std::nearbyint(h / grid);
    if (!(h > 8 * machine_epsilon * std::max(std::abs(z), minimum_normal))) {
        return {false, INFINITY, INFINITY};
    }
    double size = std::abs(f0);
    auto stencil = [&](Complex direction) {
        Complex fp = f(z + direction * h), fm = f(z - direction * h),
                fpp = f(z + direction * (2 * h)), fmm = f(z - direction * (2 * h)),
                fph = f(z + direction * (h / 2)), fmh = f(z - direction * (h / 2));
        size = std::max({size, std::abs(fp), std::abs(fm), std::abs(fpp), std::abs(fmm),
                         std::abs(fph), std::abs(fmh)});
        Complex coarse = (8. * (fp - fm) - (fpp - fmm)) / (12 * h),
                fine = (8. * (fph - fmh) - (fp - fm)) / (6 * h);
        return (16. * fine - coarse) / 15.;
    };
    Complex dx = stencil(1.), dy = stencil(I), cr = dx + I * dy;
    double mag = std::max({std::abs(dx), std::abs(dy), std::abs(derivative), minimum_normal}),
           mis = std::max(std::abs(dx - derivative), std::abs(dy - I * derivative));
    // Same explicit roundoff allowance as Julia. Failure triggers a smaller
    // continuation step; it never disables the analyticity check.
    double ratio =
        std::max(std::abs(cr), mis) / (cr_tolerance * mag + 64 * machine_epsilon * size / h);
    return {is_finite_complex(dx) && is_finite_complex(dy) && std::isfinite(ratio) && ratio <= 1,
            std::abs(cr) / mag, ratio};
}

AnalyticityCheck check_polynomial_cauchy_riemann(const Polynomial &coefficients, Complex center,
                                                 Complex z, Complex derivative, double radius) {
    // Evaluate the twelve *independent* directional probes together. The Horner
    // order at each point is unchanged; only independent points are vectorized.
    double bound = std::min({radius, std::abs(z), std::abs(1. - z)}) / 4.;
    require_condition(bound > 0 && std::isfinite(bound), "invalid CR radius");
    Complex f0 = evaluate_polynomial_value(coefficients, z - center);
    double scale = bound;
    if (std::abs(derivative) > 0 && std::abs(f0) > 0) {
        scale = std::min(scale, std::abs(f0 / derivative));
    }
    double h = std::min(bound / 8, std::pow(machine_epsilon, 1. / 7) * scale);
    auto spacing = [](double v) {
        v = std::abs(v);
        return std::nextafter(v, INFINITY) - v;
    };
    double grid = 4 * std::max(spacing(z.real()), spacing(z.imag()));
    h = grid * std::nearbyint(h / grid);
    if (!(h > 8 * machine_epsilon * std::max(std::abs(z), minimum_normal))) {
        return {false, INFINITY, INFINITY};
    }
    alignas(32) double xr[12], xi[12], re[12]{}, im[12]{};
    double steps[6]{h, -h, 2 * h, -2 * h, h / 2, -h / 2};
    for (int axis = 0; axis < 2; ++axis) {
        for (int j = 0; j < 6; ++j) {
            Complex q = z + (axis ? I : Complex(1)) * steps[j] - center;
            xr[6 * axis + j] = q.real();
            xi[6 * axis + j] = q.imag();
        }
    }
    for (auto c = coefficients.rbegin(); c != coefficients.rend(); ++c) {
        double cr = c->real(), ci = c->imag();
        for (int j = 0; j < 12; ++j) {
            double real = re[j] * xr[j] - im[j] * xi[j] + cr,
                   imag = re[j] * xi[j] + im[j] * xr[j] + ci;
            re[j] = real;
            im[j] = imag;
        }
    }
    Complex values[12];
    double size = std::abs(f0);
    for (int j = 0; j < 12; ++j) {
        values[j] = Complex(re[j], im[j]);
        size = std::max(size, std::abs(values[j]));
    }
    auto stencil = [&](int j) {
        Complex coarse =
                    (8. * (values[j] - values[j + 1]) - (values[j + 2] - values[j + 3])) / (12 * h),
                fine =
                    (8. * (values[j + 4] - values[j + 5]) - (values[j] - values[j + 1])) / (6 * h);
        return (16. * fine - coarse) / 15.;
    };
    Complex dx = stencil(0), dy = stencil(6), cr = dx + I * dy;
    double mag = std::max({std::abs(dx), std::abs(dy), std::abs(derivative), minimum_normal}),
           mis = std::max(std::abs(dx - derivative), std::abs(dy - I * derivative));
    double ratio =
        std::max(std::abs(cr), mis) / (cr_tolerance * mag + 64 * machine_epsilon * size / h);
    return {is_finite_complex(dx) && is_finite_complex(dy) && std::isfinite(ratio) && ratio <= 1,
            std::abs(cr) / mag, ratio};
}

} // namespace
