#pragma once

// Native multiprecision fallback for ill-conditioned lateral frequency limits.
// Only Boost header-only arithmetic is used: no Julia/Python solver is called.
// Both the boundary recurrence and the entire continuation/matching retain the
// guard digits; narrowing an accurate germ before an unstable step is unsafe.

#include "lateral_continuation.hpp"

namespace {

struct WideLateralBase {
    int cr_checks = 0, patches = 0;
    double max_cr_residual = 0, max_cr_ratio = 0;
    virtual ~WideLateralBase() = default;
    virtual SolutionState evaluate(int branch, double r, bool unit) const = 0;
    virtual std::array<Complex, 4> connections() const = 0;
    virtual std::array<double, 4> conditions() const = 0;
    virtual std::array<Complex, 6> amplitudes(bool unit) const = 0;
    virtual Complex boundary_determinant(Complex horizon, Complex infinity) const = 0;
    virtual Complex green_function(double r, double source_radius) const = 0;
};

template <unsigned Bits> class WideLateralSolver final : public WideLateralBase {
    using Backend = boost::multiprecision::cpp_bin_float<Bits, boost::multiprecision::digit_base_2>;
    using Real = boost::multiprecision::number<Backend, boost::multiprecision::et_off>;
    using W = boost::multiprecision::number<boost::multiprecision::complex_adaptor<Backend>,
                                            boost::multiprecision::et_off>;
    using State = std::array<W, 3>;
    using Poly = std::vector<W>;

    struct Boundary {
        Poly coefficients;
        W rho, sigma;
        Real radius;
        bool horizon;
    };

    struct Scaled {
        State value;
        W offset;
    };

    int spin, degree;
    double output_tolerance, query_seed_factor;
    Real a, kappa, r_plus, tolerance;
    W omega, lambda, epsilon, tau, imaginary{0, 1};
    std::array<W, 3> equation_b;
    std::array<W, 2> equation_c;
    std::array<Boundary, 4> boundaries;
    std::array<W, 4> seed_positions, normalization, connection_values;
    std::array<Scaled, 4> seeds;
    std::array<State, 4> matched;
    W matching{-0.5};

    static int continuation_order(const TeukolskyMode &mode) {
        double frequency = std::abs(mode.omega.imag());
        require_condition(frequency <= 2000,
                          "lateral frequency exceeds supported precision/work budget");
        return std::max(80, 32 + int(std::ceil(frequency)));
    }

    static W wide(Complex z) {
        return W(z.real(), z.imag());
    }

    static Complex approximate(const W &z) {
        return {static_cast<double>(z.real()), static_cast<double>(z.imag())};
    }

    Complex output(const W &z) const {
        return checked_lateral_output(z, output_tolerance);
    }

    static Real magnitude(const State &state) {
        return std::max({Real(abs(state[0])), Real(abs(state[1])), Real(abs(state[2]))});
    }

    static State polynomial(const Poly &coefficients, const W &z) {
        State result{};
        for (auto it = coefficients.rbegin(); it != coefficients.rend(); ++it) {
            result[2] = result[2] * z + 2 * result[1];
            result[1] = result[1] * z + result[0];
            result[0] = result[0] * z + *it;
        }
        return result;
    }

    static W polynomial_value(const Poly &coefficients, const W &z) {
        W result = 0;
        for (auto it = coefficients.rbegin(); it != coefficients.rend(); ++it) {
            result = result * z + *it;
        }
        return result;
    }

    void record(AnalyticityCheck check) {
        ++cr_checks;
        max_cr_residual = std::max(max_cr_residual, check.residual);
        max_cr_ratio = std::max(max_cr_ratio, check.ratio);
    }

    template <class Function>
    AnalyticityCheck check_analyticity(Function function, const W &position, double radius) const {
        // Use exactly the Float64 solver's independent directional stencil and
        // acceptance threshold. Evaluate each probe from the wide local model;
        // its separate analytic derivative is never obtained from the ODE.
        Complex point = approximate(position);
        State value = function(wide(point));
        Real scale = magnitude(value);
        require_condition(scale > 0, "wide CR probe has zero boundary normalization");
        return check_cauchy_riemann(
            [&](Complex z) {
                return approximate(function(wide(z))[0] / scale);
            },
            point, approximate(value[1] / scale), radius);
    }

    State boundary_value(const Boundary &boundary, const W &x, const W &offset = W(0)) const {
        State value = polynomial(boundary.coefficients, boundary.horizon ? x : W(1) / x);
        if (!boundary.horizon) {
            W x2 = x * x;
            value[2] = value[2] / (x2 * x2) + 2 * value[1] / (x2 * x);
            value[1] = -value[1] / x2;
        }
        W factor = exp(boundary.sigma * x + boundary.rho * log(-x) - offset),
          L = boundary.sigma + boundary.rho / x;
        return {factor * value[0], factor * (value[1] + L * value[0]),
                factor *
                    (value[2] + 2 * L * value[1] + (L * L - boundary.rho / (x * x)) * value[0])};
    }

    Boundary horizon(bool outgoing) const {
        Real requested = std::max(
            {Real(1024), Real(16 * abs(omega) + 256), Real(2 * abs(1 - equation_b[0]) + 64)});
        require_condition(requested <= 8192, "lateral horizon degree exceeds supported work limit");
        int count = static_cast<int>(ceil(requested));
        Boundary result{Poly(count + 1), outgoing ? W(1) - equation_b[0] : W(0), W(0), Real(.5),
                        true};
        result.coefficients[0] = 1;
        for (int n = 1; n <= count; ++n) {
            W u = n - 1 + result.rho,
              v = (-u * (u - 1) + equation_b[1] * u + equation_c[0]) * result.coefficients[n - 1];
            if (n > 1) {
                v += (equation_b[2] * (u - 1) + equation_c[1]) * result.coefficients[n - 2];
            }
            W divisor = (n + result.rho) * (n - 1 + result.rho + equation_b[0]);
            require_condition(divisor != 0, "resonant wide horizon recurrence");
            result.coefficients[n] = -v / divisor;
        }
        // The degree is deliberately beyond the Frobenius-index turnover.
        // A short decreasing tail before that turnover is a false convergence.
        Real tail = 0, power = 1;
        for (int n = 0; n <= count; ++n) {
            if (n > count - 16) {
                tail += abs(result.coefficients[n]) * power * n * n;
            }
            power *= result.radius;
        }
        State test = polynomial(result.coefficients, W(-result.radius));
        require_condition(tail < tolerance * magnitude(test),
                          "wide horizon tail has not converged");
        return result;
    }

    Boundary infinity(bool outgoing, const Real &boundary_tolerance) const {
        int maximum = std::max(400, int(8 * static_cast<double>(abs(omega))) + 128);
        Boundary result{Poly(maximum + 1),
                        outgoing ? imaginary * epsilon - spin + imaginary * tau - 1
                                 : -imaginary * epsilon + spin + imaginary * tau - 1,
                        outgoing ? -2 * imaginary * epsilon * kappa : W(0), Real(0), false};
        W B2 = equation_b[2] - 2 * result.sigma,
          B1 = equation_b[1] + 2 * result.sigma - 2 * result.rho,
          B0 = equation_b[0] + 2 * result.rho,
          C0 = 2 * result.sigma * result.rho - result.rho * (result.rho - 1) +
               equation_b[0] * result.sigma + equation_b[1] * result.rho + equation_c[0],
          Cm = result.rho * (result.rho - 1 + equation_b[0]);
        result.coefficients[0] = 1;
        Real best = std::numeric_limits<Real>::max();
        int selected = 12;
        for (int n = 1; n <= maximum; ++n) {
            W v = (-W((n - 1) * n) - (n - 1) * B1 + C0) * result.coefficients[n - 1];
            if (n > 1) {
                v += (W((n - 2) * (n - 1)) - (n - 2) * B0 + Cm) * result.coefficients[n - 2];
            }
            result.coefficients[n] = v / (n * B2);
            Real coefficient = abs(result.coefficients[n]);
            if (n >= 12 && coefficient > 0) {
                Real radius = exp((log(coefficient) - log(boundary_tolerance)) / n);
                if (radius < best) {
                    best = radius;
                    selected = n;
                }
            }
        }
        result.coefficients.resize(selected + 1);
        result.radius = std::max(Real(2), Real("1.15") * best);
        // Check the asymptotic polynomial's own differential equation before
        // using the prefactor, so exponential scaling cannot hide the residual.
        for (int retry = 0; retry < 100; ++retry) {
            W x = -result.radius, x2 = x * x;
            State value = polynomial(result.coefficients, W(1) / x);
            W second = value[2] / (x2 * x2) + 2 * value[1] / (x2 * x), first = -value[1] / x2,
              t0 = x * (1 - x) * second, t1 = (B0 + B1 * x + B2 * x2) * first,
              t2 = (C0 + Cm / x) * value[0];
            if (abs(t0 + t1 + t2) <
                boundary_tolerance * std::max({Real(abs(t0)), Real(abs(t1)), Real(abs(t2))})) {
                return result;
            }
            result.radius *= Real("1.1");
        }
        throw std::runtime_error("wide infinity residual did not converge");
    }

    W balanced_seed(W x) const {
        W linear = -2 * imaginary * epsilon * kappa, power = -2 * spin + 2 * imaginary * epsilon;
        for (int iteration = 0; iteration < 100; ++iteration) {
            Real residual = (linear * x + power * log(-x)).real(),
                 derivative = (linear + power / x).real();
            require_condition(derivative != 0, "wide balanced seed derivative vanishes");
            if (abs(residual) < tolerance) {
                return x;
            }
            Real step = residual / derivative, bound = 2 * abs(x);
            step = std::max(-bound, std::min(bound, step));
            x -= step;
        }
        throw std::runtime_error("wide infinity seed balance did not converge");
    }

    Poly ordinary(const W &x, const State &state) const {
        Poly coefficients(degree + 1);
        coefficients[0] = state[0];
        coefficients[1] = state[1];
        W A0 = x * (1 - x), A1 = 1 - 2 * x,
          B0 = equation_b[0] + equation_b[1] * x + equation_b[2] * x * x,
          B1 = equation_b[1] + 2 * equation_b[2] * x, C0 = equation_c[0] + equation_c[1] * x;
        for (int n = 0; n <= degree - 2; ++n) {
            W v = (A1 * (n * (n + 1)) + B0 * (n + 1)) * coefficients[n + 1] +
                  (-W(n * (n - 1)) + B1 * n + C0) * coefficients[n];
            if (n > 0) {
                v += (equation_b[2] * (n - 1) + equation_c[1]) * coefficients[n - 1];
            }
            coefficients[n + 2] = -v / (A0 * ((n + 2) * (n + 1)));
        }
        return coefficients;
    }

    Scaled propagate(W x, Scaled state, const W &target, bool construction) const {
        for (int step = 0; step < 100000; ++step) {
            if (abs(target - x) < tolerance * std::max(Real(1), Real(abs(target)))) {
                return state;
            }
            Real scale = magnitude(state.value);
            require_condition(scale > 0, "wide continuation lost boundary normalization");
            for (W &value : state.value) {
                value /= scale;
            }
            state.offset += log(scale);
            W direction = (target - x) / abs(target - x);
            Real distance = std::min(Real(abs(target - x)),
                                     Real("0.4") * std::min(Real(abs(x)), Real(abs(1 - x))));
            W h = direction * distance;
            Poly coefficients = ordinary(x, state.value);
            bool accepted = false;
            State trial{};
            for (int retry = 0; retry < 150; ++retry) {
                trial = polynomial(coefficients, h);
                Real tail = 0, power = pow(Real(abs(h)), degree - 3),
                     size = std::max(
                         {Real(abs(trial[0])), Real(abs(h * trial[1])), Real(abs(state.value[0]))});
                for (int n = degree - 3; n <= degree; ++n) {
                    tail += abs(coefficients[n]) * power * n;
                    power *= abs(h);
                }
                if (tail < tolerance * size) {
                    W mid = x + h / 2;
                    Real offset = std::min(Real(abs(h) / 16), Real(1) / (1 + abs(epsilon * kappa) +
                                                                         abs(tau) / abs(mid)));
                    W probe = mid + imaginary * direction * offset;
                    auto cr = check_analyticity(
                        [&](const W &z) {
                            return polynomial(coefficients, z - x);
                        },
                        probe, static_cast<double>(abs(h) / 4));
                    if (cr.pass) {
                        if (construction) {
                            auto *self = const_cast<WideLateralSolver *>(this);
                            self->record(cr);
                            ++self->patches;
                        }
                        accepted = true;
                        break;
                    }
                }
                h /= 2;
                require_condition(abs(h) > tolerance * tolerance,
                                  "wide continuation step underflow");
            }
            require_condition(accepted, "wide continuation failed truncation or original CR check");
            x += h;
            state.value = trial;
        }
        throw std::runtime_error("wide continuation work limit exceeded");
    }

    W determinant(const State &left, const State &right) const {
        return left[0] * right[1] - left[1] * right[0];
    }

    W matching_factor() const {
        return exp(2 * imaginary * kappa * epsilon * matching +
                   (spin + 1 - imaginary * tau + imaginary * epsilon) * log(1 - matching) +
                   (1 - spin - imaginary * tau - imaginary * epsilon) * log(-matching));
    }

    State physical(const W &x, const Scaled &state) const {
        W alpha = -spin - imaginary * (epsilon + tau) / 2, beta = imaginary * (epsilon - tau) / 2,
          factor = exp(imaginary * epsilon * kappa * x + alpha * log(-x) + beta * log(1 - x) +
                       state.offset),
          L = imaginary * epsilon * kappa + alpha / x - beta / (1 - x),
          Lp = -alpha / (x * x) - beta / ((1 - x) * (1 - x));
        const auto &v = state.value;
        return {factor * v[0], -factor * (v[1] + L * v[0]) / (2 * kappa),
                factor * (v[2] + 2 * L * v[1] + (L * L + Lp) * v[0]) / (4 * kappa * kappa)};
    }

    State physical_query(int branch, double radius) const {
        require_condition(std::isfinite(radius) && Real(radius) > r_plus,
                          "r must be finite and outside horizon");
        W x = (r_plus - Real(radius)) / (2 * kappa);
        int basis = branch ? 3 : 0;
        Scaled state;
        if (branch == 0 && abs(x) <= Real(.5)) {
            state = {boundary_value(boundaries[0], x), W(0)};
        } else {
            state = propagate(seed_positions[basis], seeds[basis], x, false);
        }
        return physical(x, state);
    }

    State green_factor(int branch, double radius) const {
        W x = (r_plus - Real(radius)) / (2 * kappa);
        if (branch == 1 && omega.imag() > 0 && x.real() < seed_positions[3].real()) {
            // A query beyond the original infinity seed must not propagate a
            // recessive wave outward. Move its asymptotic seed farther out,
            // recheck the original CR stencil, and continue stably inward.
            // The two verification solvers retain different seed factors.
            const Boundary &boundary = boundaries[3];
            W start = x * query_seed_factor,
              offset = boundary.sigma * start + boundary.rho * log(-start);
            Scaled state{boundary_value(boundary, start, offset), offset};
            auto cr = check_analyticity(
                [&](const W &z) {
                    return boundary_value(boundary, z, offset);
                },
                start, static_cast<double>(std::min(Real(abs(start)), Real(abs(1 - start))) / 2));
            require_condition(cr.pass, "wide Green infinity seed failed original CR check");
            return physical(x, propagate(start, state, x, false));
        }
        return physical_query(branch, radius);
    }

  public:
    WideLateralSolver(const TeukolskyMode &mode, double seed_factor = 1.15, int extra_digits = 0,
                      double requested_tolerance = 1e-13)
        : spin(mode.s), degree(continuation_order(mode)), output_tolerance(requested_tolerance),
          query_seed_factor(seed_factor), a(mode.a), kappa(sqrt((1 - a) * (1 + a))),
          r_plus(1 + kappa), omega(wide(mode.omega)), lambda(wide(mode.lambda)), epsilon(2 * omega),
          tau((epsilon - mode.m * a) / kappa) {
        int digits =
            40 + int(std::ceil(std::max(0., std::abs(mode.omega.imag()) - 20))) + extra_digits;
        require_condition(digits * 3.322 + 64 < Bits,
                          "wide precision budget cannot meet requested lateral tolerance");
        tolerance = pow(Real(10), -digits - 2);
        equation_b = {1 - spin - imaginary * (epsilon + tau),
                      -2 * (1 - imaginary * epsilon * kappa - imaginary * tau),
                      -2 * imaginary * epsilon * kappa};
        equation_c = {lambda - epsilon * epsilon + imaginary * epsilon * kappa * (1 - 2 * spin) +
                          spin * (spin + 1) + tau * (imaginary + tau),
                      2 * epsilon * kappa * (-imaginary + imaginary * spin + epsilon - tau)};
        boundaries = {horizon(false), horizon(true), infinity(false, tolerance),
                      infinity(true, tolerance)};
        W q = omega - mode.m * a / (2 * r_plus);
        normalization = {
            exp(spin * log(4 * kappa * kappa) + 2 * imaginary * q * log(kappa) +
                imaginary * q * r_plus),
            exp(-2 * imaginary * q * log(kappa) - imaginary * q * r_plus),
            exp(log(2 * kappa) + 2 * imaginary * omega * log(kappa) + imaginary * omega * r_plus),
            exp((2 * spin + 1) * log(2 * kappa) - 2 * imaginary * omega * log(kappa) -
                imaginary * omega * r_plus)};
        for (int branch = 0; branch < 4; ++branch) {
            const auto &boundary = boundaries[branch];
            W start = branch < 2 ? matching : W(-Real(seed_factor) * boundary.radius);
            if (branch >= 2) {
                bool recessive = branch == 3 ? mode.omega.imag() > 0 : mode.omega.imag() < 0;
                if (!recessive) {
                    Real angle = atan2(omega.imag(), abs(omega.real()));
                    start *= exp(-imaginary * (mode.omega.real() < 0 ? -1 : 1) * angle);
                    start = balanced_seed(start);
                }
            }
            W offset = boundary.sigma * start + boundary.rho * log(-start);
            Scaled initial{boundary_value(boundary, start, offset), offset};
            auto cr = check_analyticity(
                [&](const W &z) {
                    return boundary_value(boundary, z, offset);
                },
                start, static_cast<double>(std::min(Real(abs(start)), Real(abs(1 - start))) / 2));
            require_condition(cr.pass, "wide boundary failed original Cauchy-Riemann check");
            record(cr);
            seed_positions[branch] = start;
            seeds[branch] = initial;
            Scaled end = branch < 2 ? initial : propagate(start, initial, matching, true);
            W factor = exp(end.offset);
            for (int component = 0; component < 3; ++component) {
                matched[branch][component] = factor * end.value[component];
            }
        }
        W factor = matching_factor(), wh = -(spin + imaginary * (epsilon + tau)),
          wi = -2 * imaginary * epsilon * kappa;
        require_condition(wh != 0 && wi != 0, "resonant wide matching basis");
        connection_values = {factor * determinant(matched[0], matched[3]) / wi,
                             -factor * determinant(matched[0], matched[2]) / wi,
                             factor * determinant(matched[3], matched[1]) / wh,
                             -factor * determinant(matched[3], matched[0]) / wh};
    }

    SolutionState evaluate(int branch, double radius, bool unit) const override {
        int basis = branch ? 3 : 0;
        State result = physical_query(branch, radius);
        SolutionState narrowed;
        for (int component = 0; component < 3; ++component) {
            narrowed[component] =
                output(unit ? result[component] / normalization[basis] : result[component]);
        }
        return narrowed;
    }

    std::array<Complex, 4> connections() const override {
        std::array<Complex, 4> result;
        for (int i = 0; i < 4; ++i) {
            result[i] = output(connection_values[i]);
        }
        return result;
    }

    std::array<double, 4> conditions() const override {
        std::array<int, 4> left{0, 0, 3, 3}, right{3, 2, 1, 0};
        std::array<double, 4> result;
        for (int i = 0; i < 4; ++i) {
            const State &a = matched[left[i]], &b = matched[right[i]];
            Real denominator = abs(determinant(a, b));
            result[i] =
                denominator == 0
                    ? INFINITY
                    : static_cast<double>((abs(a[0] * b[1]) + abs(a[1] * b[0])) / denominator);
        }
        return result;
    }

    std::array<Complex, 6> amplitudes(bool unit) const override {
        W binc = connection_values[0] * normalization[2],
          bref = connection_values[1] * normalization[3], ctrans = normalization[3],
          cinc = connection_values[3] * normalization[1],
          cref = connection_values[2] * normalization[0], btrans = normalization[0];
        if (unit) {
            binc /= btrans;
            bref /= btrans;
            cinc /= ctrans;
            cref /= ctrans;
            btrans = 1;
            ctrans = 1;
        }
        return {output(binc), output(bref), output(btrans),
                output(cinc), output(cref), output(ctrans)};
    }

    Complex boundary_determinant(Complex horizon, Complex infinity) const override {
        State left, right;
        for (int i = 0; i < 3; ++i) {
            left[i] =
                matched[0][i] / normalization[0] + wide(horizon) * matched[1][i] / normalization[1];
            right[i] = matched[3][i] / normalization[3] +
                       wide(infinity) * matched[2][i] / normalization[2];
        }
        return output(matching_factor() * determinant(left, right));
    }

    Complex green_function(double r, double source_radius) const override {
        // Keep both boundary solutions wide until their product and the Abel
        // Wronskian cancel the large exponential factors. Either individual
        // state may lie outside Float64 even when this Green value is ordinary.
        State inward = green_factor(0, std::min(r, source_radius)),
              upward = green_factor(1, std::max(r, source_radius));
        W wronskian =
            -pow(2 * kappa, 2 * spin + 1) * matching_factor() * determinant(matched[0], matched[3]);
        require_condition(wronskian != 0, "Green function pole");
        Real source(source_radius), delta = (source - r_plus) * (source - 1 + kappa);
        return output(pow(delta, spin) * inward[0] * upward[0] / wronskian);
    }
};

} // namespace
