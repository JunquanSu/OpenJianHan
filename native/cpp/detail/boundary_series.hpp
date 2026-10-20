#pragma once

// Frobenius and inverse-power boundary bases and stable infinity queries.

#include "radial_equation.hpp"

// Private implementation: these definitions have translation-unit linkage.
namespace {

struct BoundarySeries {
    // Horizon: (-x)^rho times a polynomial in x.
    // Infinity: exp(sigma*x) (-x)^rho times a polynomial in 1/x.
    bool is_horizon;
    Polynomial coefficients;
    Complex rho, sigma;
    double radius;
    std::array<int, 32> prefix_degrees{};

    void build_prefix() {
        // Bin k covers |x| >= radius * 2^k. Bound the discarded value and both
        // derivatives at the lower endpoint; every larger radius is then safe.
        // This only accelerates queries. Boundary CR uses every coefficient.
        double r = radius;
        std::vector<double> magnitudes(coefficients.size()), weights(coefficients.size());
        for (size_t n = 0; n < coefficients.size(); ++n) {
            magnitudes[n] = std::abs(coefficients[n]);
        }
        for (int bin = 0; bin < 32; ++bin, r *= 2) {
            double power = 1;
            for (size_t n = 0; n < coefficients.size(); ++n) {
                weights[n] = magnitudes[n] * power * std::max(1., double(n * (n + 1)));
                power /= r;
            }
            double tail = 0;
            int n = int(coefficients.size()) - 1;
            for (; n > 0; --n) {
                double trial = tail + weights[n];
                if (trial > machine_epsilon / 4) {
                    break;
                }
                tail = trial;
            }
            prefix_degrees[bin] = n;
        }
    }

    SolutionState value(Complex x) const {
        SolutionState a = evaluate_polynomial(coefficients, is_horizon ? x : 1. / x);
        if (!is_horizon) {
            a[2] = a[2] / std::pow(x, 4) + 2. * a[1] / std::pow(x, 3);
            a[1] = -a[1] / (x * x);
        }
        Complex f = guarded_phase_prefactor(sigma, rho, 0., x), l = sigma + rho / x;
        return {f * a[0], f * (a[1] + l * a[0]),
                f * (a[2] + 2. * l * a[1] + (l * l - rho / (x * x)) * a[0])};
    }

    Complex value_only(Complex x) const {
        return guarded_phase_prefactor(sigma, rho, 0., x) *
               evaluate_polynomial_value(coefficients, is_horizon ? x : 1. / x);
    }

    SolutionState physical_infinity_prefactor(const TeukolskyMode &p, double x, Complex F) const {
        require_condition(!is_horizon && x < 0, "physical infinity requires real exterior");
        int exponent = 0;
        std::frexp(-x / radius, &exponent);
        int bin = std::max(0, std::min(31, exponent - 1));
        SolutionState a = evaluate_polynomial_prefix(coefficients, 1 / x, prefix_degrees[bin]);
        double x2 = x * x;
        a[2] = a[2] / (x2 * x2) + 2. * a[1] / (x2 * x);
        a[1] = -a[1] / x2;
        bool outgoing = std::abs(sigma) > 0;
        Complex sig = (outgoing ? -I : I) * p.epsilon * p.kappa,
                alpha =
                    outgoing ? Complex(-2 * p.s - 1) + I * p.epsilon : Complex(-1) - I * p.epsilon,
                eta = I * (p.epsilon - p.tau) / 2.;
        Complex L = sig + alpha / x + eta / (x * (x - 1)),
                Lp = -alpha / x2 - eta * (2 * x - 1) / (x2 * (x - 1) * (x - 1));
        return {F * a[0], -F * (a[1] + L * a[0]) / (2 * p.kappa),
                F * (a[2] + 2. * L * a[1] + (L * L + Lp) * a[0]) / (4 * p.kappa * p.kappa)};
    }

    SolutionState physical_infinity(const TeukolskyMode &p, double x) const {
        // Combine R = T P before exponentiating. The exact identity
        // log(1-x) - log(-x) = log1p(-1/x) avoids cancellation of large tau terms.
        bool outgoing = std::abs(sigma) > 0;
        Complex sig = (outgoing ? -I : I) * p.epsilon * p.kappa,
                alpha =
                    outgoing ? Complex(-2 * p.s - 1) + I * p.epsilon : Complex(-1) - I * p.epsilon,
                eta = I * (p.epsilon - p.tau) / 2., linear = sig * x, power = alpha * std::log(-x),
                rest = eta * std::log1p(-1 / x), F;
        if (std::max({std::abs(linear), std::abs(power), std::abs(rest)}) <= 128) {
            F = std::exp(linear + power + rest);
        } else {
            ComplexDoubleDouble wide =
                ComplexDoubleDouble(sig) * ComplexDoubleDouble(DoubleDouble(x)) +
                ComplexDoubleDouble(alpha) *
                    ComplexDoubleDouble(log_double_double(DoubleDouble(-x))) +
                ComplexDoubleDouble(eta) *
                    ComplexDoubleDouble(
                        log_double_double(DoubleDouble(1) - DoubleDouble(1) / DoubleDouble(x)));
            F = std::exp(Complex(wide.real.high, wide.imag.high)) *
                std::exp(Complex(wide.real.low, wide.imag.low));
        }
        return physical_infinity_prefactor(p, x, F);
    }
};

std::array<Complex, 2> infinity_phases(const TeukolskyMode &p, double x) {
    // Incoming/outgoing physical waves share the log1p term and have opposite
    // oscillatory phases. Reuse these terms when returning all six quantities.
    double lx = std::log(-x), lp = std::log1p(-1 / x);
    Complex linear = I * p.epsilon * p.kappa * x, power = I * p.epsilon * lx,
            common = I * (p.epsilon - p.tau) / 2. * lp, base = linear - power;
    if (std::max({std::abs(linear), std::abs(power), std::abs(common),
                  double(std::abs(2 * p.s + 1)) * std::abs(lx)}) <= 128) {
        return {std::exp(base + common - lx), std::exp(-base + common - double(2 * p.s + 1) * lx)};
    }
    DoubleDouble L = log_double_double(DoubleDouble(-x)),
                 P = log_double_double(DoubleDouble(1) - DoubleDouble(1) / DoubleDouble(x));
    ComplexDoubleDouble B = ComplexDoubleDouble(I * p.epsilon * p.kappa) *
                                ComplexDoubleDouble(DoubleDouble(x)) -
                            ComplexDoubleDouble(I * p.epsilon) * ComplexDoubleDouble(L),
                        C = ComplexDoubleDouble(I * (p.epsilon - p.tau) / 2.) *
                            ComplexDoubleDouble(P);
    ComplexDoubleDouble a = B + C - ComplexDoubleDouble(L),
                        b = -B + C - ComplexDoubleDouble(DoubleDouble(2 * p.s + 1) * L);
    return {std::exp(Complex(a.real.high, a.imag.high)) * std::exp(Complex(a.real.low, a.imag.low)),
            std::exp(Complex(b.real.high, b.imag.high)) *
                std::exp(Complex(b.real.low, b.imag.low))};
}

BoundarySeries make_horizon_series(const TeukolskyMode &p, bool out, int order, double tol) {
    // The two Frobenius exponents are 0 and 1 - ode_b[0]. A zero recurrence
    // denominator is a resonance requiring a different logarithmic basis.
    BoundarySeries q{true, Polynomial(order + 1), out ? 1. - p.ode_b[0] : Complex{}, 0., .6};
    q.coefficients[0] = 1;
    for (int n = 1; n <= order; ++n) {
        Complex u = double(n - 1) + q.rho,
                v = (-u * (u - 1.) + p.ode_b[1] * u + p.ode_c[0]) * q.coefficients[n - 1];
        if (n >= 2) {
            v += (p.ode_b[2] * (u - 1.) + p.ode_c[1]) * q.coefficients[n - 2];
        }
        Complex d = (double(n) + q.rho) * (double(n - 1) + q.rho + p.ode_b[0]);
        require_condition(std::abs(d) > 0, "resonant horizon recurrence");
        q.coefficients[n] = -v / d;
    }
    for (int n = order - 3; n <= order; ++n) {
        if (std::abs(q.coefficients[n]) > 0) {
            q.radius = std::min(q.radius, std::pow(tol / std::abs(q.coefficients[n]), 1. / n));
        }
    }
    q.radius *= .8;
    return q;
}

BoundarySeries make_infinity_series(const TeukolskyMode &p, bool out, double tol) {
    // This asymptotic series need not converge as order -> infinity. Choose the
    // truncation that permits the smallest valid radius, then independently
    // verify its differential-equation residual before accepting the seed.
    constexpr int order = 180;
    BoundarySeries q{false, Polynomial(order + 1),
                     out ? I * p.epsilon - double(p.s) + I * p.tau - 1.
                         : -I * p.epsilon + double(p.s) + I * p.tau - 1.,
                     out ? -2. * I * p.epsilon * p.kappa : Complex{}, 0};
    Complex B2 = p.ode_b[2] - 2. * q.sigma, B1 = p.ode_b[1] + 2. * q.sigma - 2. * q.rho,
            B0 = p.ode_b[0] + 2. * q.rho,
            C0 = 2. * q.sigma * q.rho - q.rho * (q.rho - 1.) + p.ode_b[0] * q.sigma +
                 p.ode_b[1] * q.rho + p.ode_c[0],
            Cm = q.rho * (q.rho - 1. + p.ode_b[0]);
    q.coefficients[0] = 1;
    double best = INFINITY;
    int N = 12;
    for (int n = 1; n <= order; ++n) {
        Complex v = (-double((n - 1) * n) - double(n - 1) * B1 + C0) * q.coefficients[n - 1];
        if (n >= 2) {
            v += (double((n - 2) * (n - 1)) - double(n - 2) * B0 + Cm) * q.coefficients[n - 2];
        }
        q.coefficients[n] = v / (double(n) * B2);
        double an = std::abs(q.coefficients[n]);
        if (!std::isfinite(an)) {
            break;
        }
        if (n >= 12 && an > 0) {
            double r = std::exp((std::log(an) - std::log(tol)) / n);
            if (r < best) {
                best = r;
                N = n;
            }
        }
    }
    require_condition(std::isfinite(best), "no finite infinity expansion");
    q.coefficients.resize(N + 1);
    q.radius = std::max(2., 1.15 * best);
    for (int tries = 0; tries < 100; ++tries) {
        Complex x = -q.radius;
        auto [v, d, d2] = evaluate_polynomial(q.coefficients, 1. / x);
        d2 = d2 / std::pow(x, 4) + 2. * d / std::pow(x, 3);
        d = -d / (x * x);
        Complex a = x * (1. - x) * d2, b = (B0 + B1 * x + B2 * x * x) * d, c = (C0 + Cm / x) * v;
        if (std::abs(a + b + c) <
            std::max(tol, 50 * machine_epsilon) *
                std::max({std::abs(a), std::abs(b), std::abs(c), minimum_normal})) {
            q.build_prefix();
            return q;
        }
        q.radius *= 1.1;
    }
    throw std::runtime_error("infinity residual check failed");
}

} // namespace
