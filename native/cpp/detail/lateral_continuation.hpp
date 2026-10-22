#pragma once

// Complex-frequency boundary germs and scaled, direction-aware continuation.
// Local CR checks do not detect a wrong homogeneous admixture. The caller must
// therefore choose a boundary and propagation direction appropriate to its wave.

#include "boundary_series.hpp"
#include "analyticity.hpp"
#include <boost/multiprecision/cpp_complex.hpp>

namespace {

template <class WideComplex>
Complex checked_lateral_output(const WideComplex &value, double tolerance) {
    Complex result(static_cast<double>(value.real()), static_cast<double>(value.imag()));
    require_condition(is_finite_complex(result), "lateral result exceeds Float64 range");
    require_condition(value == 0 || result != Complex{}, "lateral result underflows Float64 range");
    // A nonzero subnormal may be representable while losing relative digits.
    // Check the actual conversion instead of treating 'finite' as accuracy.
    const WideComplex restored(result.real(), result.imag());
    require_condition(abs(restored - value) <= tolerance * abs(value),
                      "lateral result cannot retain requested Float64 relative precision");
    return result;
}

struct HorizonGerm {
    using Real = boost::multiprecision::number<
        boost::multiprecision::cpp_bin_float<512, boost::multiprecision::digit_base_2>,
        boost::multiprecision::et_off>;
    using Wide = boost::multiprecision::number<
        boost::multiprecision::complex_adaptor<
            boost::multiprecision::cpp_bin_float<512, boost::multiprecision::digit_base_2>>,
        boost::multiprecision::et_off>;
    std::vector<Wide> coefficients;
    std::vector<double> coefficient_errors;
    Wide rho;

    static Complex narrow(const Wide &z) {
        return {static_cast<double>(z.real()), static_cast<double>(z.imag())};
    }

    double tolerance;

    HorizonGerm(const TeukolskyMode &mode, bool outgoing, double tol) : tolerance(tol) {
        using W = Wide;
        auto real = [](double value) {
            return W(value);
        };
        W one = 1, imaginary(0, 1), epsilon = W(mode.omega.real(), mode.omega.imag()) * 2;
        Real spin(mode.a), kappa = sqrt((1 - spin) * (1 + spin));
        W k(kappa), tau = (epsilon - real(mode.m) * W(spin)) / k;
        W b0 = real(1 - mode.s) - imaginary * (epsilon + tau),
          b1 = -real(2) * (one - imaginary * epsilon * k - imaginary * tau),
          b2 = -real(2) * imaginary * epsilon * k,
          c0 = W(mode.lambda.real(), mode.lambda.imag()) - epsilon * epsilon +
               imaginary * epsilon * k * real(1 - 2 * mode.s) + real(mode.s * (mode.s + 1)) +
               tau * (imaginary + tau),
          c1 = real(2) * epsilon * k * (-imaginary + imaginary * real(mode.s) + epsilon - tau);
        rho = outgoing ? one - b0 : W{};

        // Recompute the equation from the original binary64 parameters in
        // 512-bit arithmetic. Promoting rounded Float64 ODE coefficients would
        // preserve the recurrence error that this germ is intended to remove.
        constexpr int degree = 2048;
        constexpr double rounding = 0x1p-502; // conservative arithmetic allowance
        coefficients.resize(degree + 1);
        coefficient_errors.resize(degree + 1);
        coefficients[0] = one;
        double b0_size = 1 + std::abs(mode.s) + std::abs(narrow(epsilon)) + std::abs(narrow(tau)),
               b1_size = 2 * (1 + std::abs(narrow(epsilon * k)) + std::abs(narrow(tau))),
               b2_size = 2 * std::abs(narrow(epsilon * k)),
               c0_size = std::abs(mode.lambda) + std::norm(narrow(epsilon)) +
                         std::abs(narrow(epsilon * k)) * (1 + 2 * std::abs(mode.s)) +
                         std::abs(mode.s * (mode.s + 1)) + std::abs(narrow(tau)) +
                         std::norm(narrow(tau)),
               c1_size = 2 * std::abs(narrow(epsilon * k)) *
                         (1 + std::abs(mode.s) + std::abs(narrow(epsilon)) + std::abs(narrow(tau)));
        for (int n = 1; n <= degree; ++n) {
            W u = real(n - 1) + rho, A = -u * (u - one) + b1 * u + c0, B = b2 * (u - one) + c1,
              D = (real(n) + rho) * (real(n - 1) + rho + b0), previous = coefficients[n - 1],
              earlier = n > 1 ? coefficients[n - 2] : W{};
            coefficients[n] = -(A * previous + B * earlier) / D;
            double aa = std::abs(narrow(A)), bb = std::abs(narrow(B)), dd = std::abs(narrow(D)),
                   uu = std::abs(narrow(u)), pp = std::abs(narrow(previous)),
                   ee = std::abs(narrow(earlier));
            double rho_error = outgoing ? b0_size : 0;
            double da = rounding * (uu * (uu + 1) + b1_size * uu + c0_size +
                                    rho_error * (2 * uu + 1 + b1_size)),
                   db = rounding * (b2_size * (uu + 1 + rho_error) + c1_size),
                   dD = rounding *
                        (dd + (2 * n + 2 * uu + b0_size) * rho_error + (n + uu) * b0_size);
            coefficient_errors[n] =
                (aa * coefficient_errors[n - 1] + (n > 1 ? bb * coefficient_errors[n - 2] : 0) +
                 da * pp + db * ee + rounding * (aa * pp + bb * ee) +
                 dD * std::abs(narrow(coefficients[n]))) /
                dd;
            require_condition(is_finite_complex(narrow(coefficients[n])) &&
                                  std::isfinite(coefficient_errors[n]),
                              "horizon germ exceeds wide-arithmetic dynamic range");
        }
    }

    SolutionState value(Complex x, bool certify = true) const {
        require_condition(std::abs(x) < .91, "horizon germ requires |x| < 0.91");
        using W = Wide;
        W z(x.real(), x.imag()), value, first, second;
        for (auto c = coefficients.rbegin(); c != coefficients.rend(); ++c) {
            second = second * z + first * W(2);
            first = first * z + value;
            value = value * z + *c;
        }
        Complex exponent = narrow(rho), multiplier = guarded_phase_prefactor(0., exponent, 0., x),
                v = narrow(value), d = narrow(first), d2 = narrow(second), L = exponent / x;
        if (certify) {
            double error = 0, absolute_sum = 0, tail = 0, power = 1;
            for (size_t n = 0; n < coefficients.size(); ++n) {
                double weight = power * std::max(1., double(n * (n + 1))),
                       term = std::abs(narrow(coefficients[n])) * weight;
                absolute_sum += term;
                error += coefficient_errors[n] * weight;
                if (n + 16 >= coefficients.size()) {
                    tail += term;
                }
                power *= std::abs(x);
            }
            double size =
                std::max({std::abs(v), std::abs(x * d), std::abs(x * x * d2), minimum_normal});
            require_condition(tail < tolerance * size / 16 &&
                                  error + 0x1p-502 * absolute_sum < tolerance * size / 4,
                              "horizon germ cannot certify recurrence/truncation accuracy");
        }
        return {multiplier * v, multiplier * (d + L * v),
                multiplier * (d2 + 2. * L * d + (L * L - exponent / (x * x)) * v)};
    }
};

struct ScaledState {
    SolutionState value;
    Complex log_scale;
};

Complex balanced_infinity_position(const TeukolskyMode &mode, Complex ray_position) {
    // An exponential-only anti-Stokes ray leaves the Coulomb powers unbalanced:
    // at omega=-30i their wave-amplitude ratio contains |x|^124. Remove the
    // real part of the *full* incoming/outgoing prefactor log ratio instead.
    // Keeping Im(x) fixed retains the chosen lateral sheet and avoids x=0,1.
    Complex linear = -2. * I * mode.epsilon * mode.kappa,
            power = Complex(-2 * mode.s) + 2. * I * mode.epsilon;
    Complex x = ray_position;
    for (int iteration = 0; iteration < 60; ++iteration) {
        double residual = (linear * x + power * std::log(-x)).real(),
               derivative = (linear + power / x).real();
        require_condition(std::isfinite(residual) && std::isfinite(derivative) && derivative != 0,
                          "cannot balance complex infinity seed");
        if (std::abs(residual) <=
            64 * machine_epsilon *
                std::max({1., std::abs(linear * x), std::abs(power * std::log(-x))})) {
            return x;
        }
        double step = std::clamp(residual / derivative, -2 * std::abs(x), 2 * std::abs(x));
        x -= step;
    }
    throw std::runtime_error("complex infinity seed balance did not converge");
}

ScaledState scaled_infinity_seed(const BoundarySeries &boundary, Complex x,
                                 AnalyticityCheck *report = nullptr) {
    Complex shift = boundary.sigma * x + boundary.rho * std::log(-x);
    auto sample = [&](Complex z) {
        auto a = evaluate_polynomial(boundary.coefficients, 1. / z);
        a[2] = a[2] / std::pow(z, 4) + 2. * a[1] / std::pow(z, 3);
        a[1] = -a[1] / (z * z);
        // log(z/x) is the local log difference; the CR disc never crosses its cut.
        Complex f = std::exp(boundary.sigma * (z - x) + boundary.rho * std::log(z / x)),
                L = boundary.sigma + boundary.rho / z;
        return SolutionState{f * a[0], f * (a[1] + L * a[0]),
                             f * (a[2] + 2. * L * a[1] + (L * L - boundary.rho / (z * z)) * a[0])};
    };
    SolutionState initial = sample(x);
    auto cr = check_cauchy_riemann(
        [&](Complex z) {
            return sample(z)[0];
        },
        x, initial[1], std::min(std::abs(x), std::abs(1. - x)) / 2);
    require_condition(cr.pass, "scaled infinity seed failed Cauchy-Riemann check");
    if (report) {
        *report = cr;
    }
    return {initial, shift};
}

ScaledState continue_scaled_taylor(const TeukolskyMode &mode, Complex x, ScaledState state,
                                   Complex target, int order, double tolerance,
                                   std::vector<AnalyticityCheck> *reports = nullptr) {
    for (int step = 0; step < 100000; ++step) {
        if (std::abs(target - x) <= 8 * machine_epsilon * std::max(1., std::abs(target))) {
            return state;
        }
        double magnitude = state_magnitude(state.value);
        require_condition(magnitude > minimum_normal && std::isfinite(magnitude),
                          "scaled continuation lost its boundary normalization");
        if (magnitude > 1e40 || magnitude < 1e-40) {
            for (auto &value : state.value) {
                value /= magnitude;
            }
            state.log_scale += std::log(magnitude);
        }
        Complex direction = (target - x) / std::abs(target - x),
                h = direction *
                    std::min(std::abs(target - x), .4 * std::min(std::abs(x), std::abs(1. - x)));
        auto coefficients =
            ordinary_series_coefficients(mode, x, state.value[0], state.value[1], order);
        bool accepted = false;
        SolutionState trial{};
        for (int retry = 0; retry < 100; ++retry) {
            trial = evaluate_polynomial(coefficients, h);
            double tail = 0, power = std::pow(std::abs(h), order - 3),
                   size = std::max({std::abs(trial[0]), std::abs(h * trial[1]),
                                    std::abs(state.value[0]),
                                    machine_epsilon * std::abs(state.value[1]), minimum_normal});
            for (int n = order - 3; n <= order; ++n) {
                tail += std::abs(coefficients[n]) * power * n;
                power *= std::abs(h);
            }
            if (std::isfinite(tail) && tail < tolerance * size && is_finite_complex(trial[0]) &&
                is_finite_complex(trial[1]) && is_finite_complex(trial[2])) {
                Complex mid = x + h / 2.,
                        probe = mid + I * direction *
                                          std::min(std::abs(h) / 16,
                                                   1. / (1 + std::abs(mode.epsilon * mode.kappa) +
                                                         std::abs(mode.tau) / std::abs(mid)));
                auto cr = check_polynomial_cauchy_riemann(
                    coefficients, x, probe, evaluate_polynomial(coefficients, probe - x)[1],
                    std::abs(h) / 4);
                if (cr.pass) {
                    accepted = true;
                    if (reports) {
                        reports->push_back(cr);
                    }
                    break;
                }
            }
            h /= 2.;
            require_condition(std::abs(h) > machine_epsilon * std::max(1., std::abs(x)),
                              "scaled continuation step underflow");
        }
        require_condition(accepted, "scaled continuation failed tolerance or CR");
        x += h;
        state.value = trial;
    }
    throw std::runtime_error("scaled continuation exceeded step limit");
}

SolutionState scaled_to_physical(const TeukolskyMode &mode, Complex x, ScaledState state) {
    Complex a = -double(mode.s) - I * (mode.epsilon + mode.tau) / 2.,
            b = I * (mode.epsilon - mode.tau) / 2.,
            exponent = I * mode.epsilon * mode.kappa * x + a * std::log(-x) + b * std::log(1. - x) +
                       state.log_scale,
            F = std::exp(exponent), L = I * mode.epsilon * mode.kappa + a / x - b / (1. - x),
            Lp = -a / (x * x) - b / ((1. - x) * (1. - x));
    auto v = state.value;
    SolutionState result{F * v[0], -F * (v[1] + L * v[0]) / (2 * mode.kappa),
                         F * (v[2] + 2. * L * v[1] + (L * L + Lp) * v[0]) /
                             (4 * mode.kappa * mode.kappa)};
    for (Complex value : result) {
        require_condition(is_finite_complex(value), "scaled physical output exceeds Float64 range");
    }
    require_condition(state_magnitude(result) > minimum_normal,
                      "physical solution underflows Float64 range");
    return result;
}

} // namespace
