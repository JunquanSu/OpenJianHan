#pragma once

// Kerr mode conventions, polynomial ODE and physical transformations.

#include "polynomials.hpp"
#include "guarded_phase.hpp"

// Private implementation: these definitions have translation-unit linkage.
namespace {

// Units G = c = M = 1. The exterior coordinate is
// x = (r_plus - r)/(2 kappa) < 0, with regular singularities at x = 0 and 1.
// P satisfies x(1-x) P'' + ode_b(x) P' + ode_c(x) P = 0; physical R = T P.
struct TeukolskyMode {
    int s, l, m;
    double a, kappa, r_plus;
    Complex omega, lambda, epsilon, tau;
    Polynomial ode_b, ode_c, normal_numerator;
    std::array<Complex, 4> roots;
    bool roots_valid = false;

    TeukolskyMode(int s_, int l_, int m_, double a_, Complex omega_, Complex lambda_)
        : s(s_), l(l_), m(m_), a(a_), omega(omega_), lambda(lambda_) {
        require_condition(l >= std::max(std::abs(s), std::abs(m)), "invalid spherical indices");
        require_condition(std::isfinite(a) && std::abs(a) < 1, "requires finite |a| < 1");
        require_condition(is_finite_complex(omega) && std::abs(omega) > 0 &&
                              is_finite_complex(lambda),
                          "nonfinite mode or zero frequency");
        kappa = std::sqrt((1 - a) * (1 + a));
        r_plus = 1 + kappa;
        epsilon = 2. * omega;
        tau = (epsilon - double(m) * a) / kappa;
        require_condition(std::abs(epsilon + tau) >
                              32 * machine_epsilon *
                                  std::max({1., std::abs(epsilon), std::abs(tau)}),
                          "synchronous frequency needs logarithmic basis");
        ode_b = {1. - s - I * (epsilon + tau), -2. * (1. - I * epsilon * kappa - I * tau),
                 -2. * I * epsilon * kappa};
        ode_c = {lambda - epsilon * epsilon + I * epsilon * kappa * double(1 - 2 * s) +
                     double(s * (s + 1)) + tau * (I + tau),
                 2. * epsilon * kappa * (-I + I * double(s) + epsilon - tau)};
        Polynomial D{a * a, -2., 1.}, K{a * a * omega - double(m) * a, 0., omega};
        Polynomial C = add_polynomials(
            add_polynomials(
                scale_polynomial(multiply_polynomials({lambda, -4. * I * double(s) * omega}, D, 4),
                                 -1.),
                multiply_polynomials(K, K, 4)),
            scale_polynomial(multiply_polynomials({-1., 1.}, K, 4), -2. * I * double(s)));
        normal_numerator = shift_polynomial(C, r_plus);
        double fac = -1 / (4 * kappa * kappa);
        for (auto &n : normal_numerator) {
            n *= fac;
            fac *= -2 * kappa;
        }
        normal_numerator = add_polynomials(
            normal_numerator,
            add_polynomials(scale_polynomial({1., -2., 2.}, -(s + 1) / 2.),
                            scale_polynomial({1., -4., 4.}, (s + 1.) * (s + 1.) / 4.)));
        // Scale the quartic before simultaneous Durand-Kerner iteration. Turning
        // roots are computed once; a failed solve disables WKB candidates.
        if (std::abs(omega) < 5) {
            return;
        }
        double scale = 1.;
        for (int j = 0; j < 4; ++j) {
            scale = std::max(
                scale, std::pow(std::abs(normal_numerator[j] / normal_numerator[4]), 1. / (4 - j)));
        }
        Polynomial poly(5);
        for (int j = 0; j <= 4; ++j) {
            poly[j] = normal_numerator[j] / normal_numerator[4] * std::pow(scale, j - 4);
        }
        for (int j = 0; j < 4; ++j) {
            roots[j] = std::polar(1., 2 * 3.14159265358979323846 * (j + .137) / 4);
        }
        for (int iter = 0; iter < 200; ++iter) {
            double change = 0;
            auto previous = roots;
            for (int j = 0; j < 4; ++j) {
                Complex den = 1.;
                for (int other_root = 0; other_root < 4; ++other_root) {
                    if (j != other_root) {
                        den *= previous[j] - previous[other_root];
                    }
                }
                Complex delta = evaluate_polynomial_value(poly, previous[j]) / den;
                roots[j] -= delta;
                change = std::max(change, std::abs(delta));
            }
            if (change < 64 * machine_epsilon) {
                roots_valid = true;
                break;
            }
        }
        if (!roots_valid) {
            roots_valid = true;
            for (Complex z : roots) {
                double bound = 0, power = 1;
                for (Complex a : poly) {
                    bound += std::abs(a) * power;
                    power *= std::abs(z);
                }
                if (!is_finite_complex(z) ||
                    std::abs(evaluate_polynomial_value(poly, z)) > 128 * machine_epsilon * bound) {
                    roots_valid = false;
                }
            }
        }
        for (auto &r : roots) {
            r *= scale;
        }
    }

    std::array<Complex, 4> normalization_factors() const {
        // Physical amplitudes of the unit-leading-coefficient local P bases,
        // ordered horizon-in, horizon-out, infinity-in, infinity-out.
        Complex q = omega - double(m) * a / (2 * r_plus);
        return {
            std::exp(double(s) * std::log(4 * kappa * kappa) + 2. * I * q * std::log(kappa) +
                     I * q * r_plus),
            std::exp(-2. * I * q * std::log(kappa) - I * q * r_plus),
            std::exp(std::log(2 * kappa) + 2. * I * omega * std::log(kappa) + I * omega * r_plus),
            std::exp(double(2 * s + 1) * std::log(2 * kappa) - 2. * I * omega * std::log(kappa) -
                     I * omega * r_plus)};
    }
};

std::array<Complex, 3> radial_transformation(const TeukolskyMode &p, Complex x) {
    // Return {T, d(log T)/dx, d²(log T)/dx²}; log(-x) and log(1-x)
    // take their principal branches, analytic in the checked exterior discs.
    Complex a = -double(p.s) - I * (p.epsilon + p.tau) / 2., b = I * (p.epsilon - p.tau) / 2.;
    return {guarded_phase_prefactor(I * p.epsilon * p.kappa, a, b, x),
            I * p.epsilon * p.kappa + a / x - b / (1. - x),
            -a / (x * x) - b / ((1. - x) * (1. - x))};
}

SolutionState transformed_to_radial(const TeukolskyMode &p, Complex x, SolutionState a) {
    // dx/dr = -1/(2 kappa), hence the derivative signs and scale factors.
    auto [f, l, lp] = radial_transformation(p, x);
    return {f * a[0], -f * (a[1] + l * a[0]) / (2 * p.kappa),
            f * (a[2] + 2. * l * a[1] + (l * l + lp) * a[0]) / (4 * p.kappa * p.kappa)};
}

SolutionState normal_to_transformed(const TeukolskyMode &p, Complex x, SolutionState a) {
    double q = -(p.s + 1) / 2.;
    Complex E = std::exp(q * (std::log(-x) + std::log(1. - x))), L = q * (1. / x - 1. / (1. - x)),
            Lp = q * (-1. / (x * x) - 1. / ((1. - x) * (1. - x)));
    auto [F, lt, ltp] = radial_transformation(p, x);
    Complex g = E / F;
    L -= lt;
    return {g * a[0], g * (a[1] + L * a[0]),
            g * (a[2] + 2. * L * a[1] + (L * L + Lp - ltp) * a[0])};
}

Complex normal_to_transformed_prefactor(const TeukolskyMode &p, Complex x) {
    double q = -(p.s + 1) / 2.;
    Complex E = std::exp(q * (std::log(-x) + std::log(1. - x))),
            a = -double(p.s) - I * (p.epsilon + p.tau) / 2., b = I * (p.epsilon - p.tau) / 2.,
            F = guarded_phase_prefactor(I * p.epsilon * p.kappa, a, b, x);
    return E / F;
}

SolutionState normal_to_radial(const TeukolskyMode &p, Complex x, SolutionState a) {
    if (x.imag() == 0 && x.real() < 0) {
        double z = x.real(), q = -(p.s + 1) / 2.,
               E = std::exp(q * (std::log(-z) + std::log(1 - z))), L = q * (1 / z - 1 / (1 - z)),
               Lp = q * (-1 / (z * z) - 1 / ((1 - z) * (1 - z)));
        return {E * a[0], -E * (a[1] + L * a[0]) / (2 * p.kappa),
                E * (a[2] + 2 * L * a[1] + (L * L + Lp) * a[0]) / (4 * p.kappa * p.kappa)};
    }
    double q = -(p.s + 1) / 2.;
    Complex E = std::exp(q * (std::log(-x) + std::log(1. - x))), L = q * (1. / x - 1. / (1. - x)),
            Lp = q * (-1. / (x * x) - 1. / ((1. - x) * (1. - x)));
    return {E * a[0], -E * (a[1] + L * a[0]) / (2 * p.kappa),
            E * (a[2] + 2. * L * a[1] + (L * L + Lp) * a[0]) / (4 * p.kappa * p.kappa)};
}

Polynomial ordinary_series_coefficients(const TeukolskyMode &p, Complex x, Complex y, Complex dy,
                                        int n) {
    // Ordinary-point recurrence in z = x_query - x. It propagates y and y'
    // directly and therefore remains valid at zeros of y.
    Polynomial a(n + 1);
    a[0] = y;
    a[1] = dy;
    Complex A0 = x * (1. - x), A1 = 1. - 2. * x;
    Complex B0 = evaluate_polynomial_value(p.ode_b, x), B1 = p.ode_b[1] + 2. * p.ode_b[2] * x,
            C0 = evaluate_polynomial_value(p.ode_c, x);
    for (int i = 0; i <= n - 2; ++i) {
        Complex v = (A1 * double(i * (i + 1)) + B0 * double(i + 1)) * a[i + 1] +
                    (-double(i * (i - 1)) + B1 * double(i) + C0) * a[i];
        if (i > 0) {
            v += (p.ode_b[2] * double(i - 1) + p.ode_c[1]) * a[i - 1];
        }
        a[i + 2] = -v / (A0 * double((i + 2) * (i + 1)));
    }
    return a;
}

} // namespace
