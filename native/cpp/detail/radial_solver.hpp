#pragma once

// Boundary initialization, checked continuation, matching and cached queries.

#include "boundary_series.hpp"
#include "analyticity.hpp"
#include "patches.hpp"

// Private implementation: these definitions have translation-unit linkage.
namespace {

struct RadialSolver {
    TeukolskyMode mode;
    double tolerance, local_tolerance;
    int order, cr_checks = 0, taylor_patches = 0, wkb_patches = 0;
    double max_cr_residual = 0, max_cr_acceptance_ratio = 0;
    // Every four-element array uses the same basis order:
    // 0 horizon-in, 1 horizon-out, 2 infinity-in, 3 infinity-out.
    // Connections are {infinity-in, infinity-out, horizon-in, horizon-out}.
    std::array<BoundarySeries, 4> boundary_series;
    std::array<std::vector<ContinuationPatch>, 4> paths;
    std::array<RealPatchIndex, 4> indices;
    std::array<Complex, 4> seed_positions, connections, normalizations;
    std::array<SolutionState, 4> seeds, matched;

    RadialSolver(int s, int l, int m, double a, Complex w, Complex lambda, double tolerance_,
                 int order_)
        : mode(s, l, m, a, w, lambda), tolerance(tolerance_),
          local_tolerance(std::max(tolerance_ / 100, 10 * machine_epsilon)), order(order_) {
        require_condition(tolerance >= 10 * machine_epsilon && tolerance < 1 &&
                              std::isfinite(tolerance),
                          "invalid Float64 tolerance");
        require_condition(order >= 12 && order <= 200, "order must be 12...200");
        normalizations = mode.normalization_factors();
        boundary_series = {make_horizon_series(mode, false, order, local_tolerance),
                           make_horizon_series(mode, true, order, local_tolerance),
                           make_infinity_series(mode, false, local_tolerance),
                           make_infinity_series(mode, true, local_tolerance)};
        // Start each basis inside its checked local domain, then propagate to
        // the common point x=-1. Complex infinity seeds use an oscillatory ray.
        for (int j = 0; j < 4; ++j) {
            Complex x = -boundary_series[j].radius;
            if (j > 1 && mode.omega.imag() != 0) {
                double angle = std::atan2(mode.omega.imag(), std::abs(mode.omega.real()));
                x *= std::exp(-I * (mode.omega.real() < 0 ? -1. : 1.) * angle);
            }
            SolutionState st{};
            AnalyticityCheck cr{false, 0, 0};
            for (int i = 0; i <= 24; ++i) {
                st = boundary_series[j].value(x);
                require_condition(is_finite_complex(st[0]) && is_finite_complex(st[1]) &&
                                      is_finite_complex(st[2]),
                                  "boundary seed overflow");
                cr = check_cauchy_riemann(
                    [&](Complex z) {
                        return boundary_series[j].value_only(z);
                    },
                    x, st[1], std::min(std::abs(x), std::abs(1. - x)) / 2);
                if (cr.pass) {
                    break;
                }
                x *= j < 2 ? .8 : 1.2;
            }
            require_condition(cr.pass, "boundary failed Cauchy-Riemann test");
            record_analyticity_check(cr);
            seed_positions[j] = x;
            seeds[j] = st;
            matched[j] = continue_path(x, st, -1., paths[j]);
        }
        // Use analytic Wronskian constants for matching. The minus signs below
        // follow d(log(-x))/dx = 1/x; see docs/numerical_conventions.md.
        Complex x = -1.,
                factor = std::exp(
                    2. * I * mode.kappa * mode.epsilon * x +
                    (double(mode.s + 1) - I * mode.tau + I * mode.epsilon) * std::log(1. - x) +
                    (double(1 - mode.s) - I * mode.tau - I * mode.epsilon) * std::log(-x));
        auto wr = [](SolutionState a, SolutionState b) {
            return a[0] * b[1] - a[1] * b[0];
        };
        Complex Wh = -(double(mode.s) + I * (mode.epsilon + mode.tau)),
                Wi = -2. * I * mode.epsilon * mode.kappa;
        connections = {
            factor * wr(matched[0], matched[3]) / Wi, -factor * wr(matched[0], matched[2]) / Wi,
            factor * wr(matched[3], matched[1]) / Wh, -factor * wr(matched[3], matched[0]) / Wh};
        for (Complex c : connections) {
            require_condition(is_finite_complex(c), "nonfinite connection coefficients");
        }
        // Direct caches for Rin and Rup cross the overlap. At low frequency,
        // recombining nearly cancelling boundary bases would lose accuracy.
        continue_path(-1., matched[0],
                      std::min({seed_positions[2].real(), seed_positions[3].real(), -1.}),
                      paths[0]);
        continue_path(-1., matched[3],
                      std::max({seed_positions[0].real(), seed_positions[1].real(), -1.}),
                      paths[3]);
        for (int j = 0; j < 4; ++j) {
            indices[j].build(paths[j]);
        }
    }

    void record_analyticity_check(AnalyticityCheck cr) {
        // Diagnostics count construction checks; uncached query continuations
        // remain immutable and run their own mandatory checks without recording.
        ++cr_checks;
        max_cr_residual = std::max(max_cr_residual, cr.residual);
        max_cr_acceptance_ratio = std::max(max_cr_acceptance_ratio, cr.ratio);
    }

    SolutionState continue_path(Complex x, SolutionState st, Complex target,
                                std::vector<ContinuationPatch> &path) {
        for (int n = 0; n < 100000; ++n) {
            if (std::abs(target - x) <= 8 * machine_epsilon * std::max(1., std::abs(target))) {
                return st;
            }
            Complex dir = (target - x) / std::abs(target - x),
                    h = dir * std::min(std::abs(target - x),
                                       .4 * std::min(std::abs(x), std::abs(1. - x)));
            auto probe = [&]() {
                Complex mid = x + h / 2.;
                double offset =
                    std::min(std::abs(h) / 16, 1. / (1 + std::abs(mode.epsilon * mode.kappa) +
                                                     std::abs(mode.tau) / std::abs(mid)));
                return mid + I * dir * offset;
            };
            bool accepted = false;
            ContinuationPatch p{x, std::abs(h), {}, nullptr, {}};
            SolutionState trial{};
            Complex f =
                evaluate_polynomial_value(mode.normal_numerator, x) / (x * x * (1. - x) * (1. - x));
            if (mode.roots_valid && std::abs(mode.omega) >= 5 && std::abs(std::sqrt(f) * h) > 8) {
                double rad = .45 * std::min(std::abs(x), std::abs(1. - x));
                for (Complex root : mode.roots) {
                    rad = std::min(rad, .45 * std::abs(x - root));
                }
                h = dir * std::min(std::abs(h), rad);
                p.radius = std::abs(h);
                p.wkb_expansion = std::make_unique<WKBExpansion>(make_wkb_expansion(mode, x));
                p.weights = solve_matching_system(
                    normal_to_transformed(mode, x, evaluate_wkb_basis(*p.wkb_expansion, 0., 1)),
                    normal_to_transformed(mode, x, evaluate_wkb_basis(*p.wkb_expansion, 0., -1)),
                    st);
                trial = p.value(mode, x + h);
                SolutionState low = p.value(mode, x + h, true),
                              diff = combine_states(trial, low, 1., -1.);
                if (state_magnitude(diff) <
                        local_tolerance * std::max(state_magnitude(trial), state_magnitude(low)) &&
                    transformed_ode_residual(mode, x + h, trial) < 10 * local_tolerance &&
                    transformed_ode_residual(mode, x + h / 2., p.value(mode, x + h / 2.)) <
                        10 * local_tolerance) {
                    Complex z = probe();
                    auto v = p.value(mode, z);
                    AnalyticityCheck cr = check_cauchy_riemann(
                        [&](Complex q) {
                            return p.value_only(mode, q);
                        },
                        z, v[1], std::abs(h) / 4);
                    if (cr.pass) {
                        accepted = true;
                        record_analyticity_check(cr);
                        ++wkb_patches;
                    }
                }
            }
            // Any failed WKB test falls back to Taylor. Retrying halves the
            // step; neither the truncation tolerance nor CR budget is relaxed.
            if (!accepted) {
                p.wkb_expansion.reset();
                p.coefficients = ordinary_series_coefficients(mode, x, st[0], st[1], order);
                for (int retry = 0; retry < 100; ++retry) {
                    trial = evaluate_polynomial(p.coefficients, h);
                    double size = std::max({std::abs(trial[0]), std::abs(h * trial[1]),
                                            std::abs(st[0]), machine_epsilon * std::abs(st[1]),
                                            minimum_normal}),
                           tail = 0;
                    double power = std::pow(std::abs(h), order - 3);
                    for (int k = order - 3; k <= order; ++k) {
                        tail += std::abs(p.coefficients[k]) * power * k;
                        power *= std::abs(h);
                    }
                    if (std::isfinite(tail) && tail <= local_tolerance * size &&
                        is_finite_complex(trial[0]) && is_finite_complex(trial[1]) &&
                        is_finite_complex(trial[2])) {
                        Complex z = probe();
                        AnalyticityCheck cr = check_polynomial_cauchy_riemann(
                            p.coefficients, x, z, evaluate_polynomial(p.coefficients, z - x)[1],
                            std::abs(h) / 4);
                        if (cr.pass) {
                            accepted = true;
                            record_analyticity_check(cr);
                            ++taylor_patches;
                            break;
                        }
                    }
                    h /= 2.;
                    require_condition(std::abs(h) > machine_epsilon * std::max(std::abs(x), 1.),
                                      "Taylor continuation step underflow");
                }
            }
            require_condition(accepted, "Taylor continuation failed tolerance");
            p.radius = std::abs(h);
            path.push_back(std::move(p));
            x += h;
            st = trial;
        }
        throw std::runtime_error("continuation exceeded 100000 patches");
    }

    int find_covering_patch(int j, double x) const {
        if (!indices[j].bounds.empty()) {
            int k = indices[j].lookup(x);
            if (k < 0) {
                // A populated index covers every patch/real-axis intersection. Its
                // intervals are rounded outward, so a miss is conclusive.
                return -1;
            }
            if (std::abs(Complex(x) - paths[j][k].center) <= paths[j][k].radius) {
                return k;
            }
            // An outward-rounded endpoint may yield a false positive. Retain
            // the general search for another overlapping patch in that case.
        }
        for (size_t k = 0; k < paths[j].size(); ++k) {
            if (std::abs(Complex(x) - paths[j][k].center) <= paths[j][k].radius) {
                return int(k);
            }
        }
        return -1;
    }

    SolutionState evaluate_boundary_basis(int j, double x) const {
        if ((j < 2 && std::abs(x) <= boundary_series[j].radius) ||
            (j > 1 && std::abs(x) >= boundary_series[j].radius)) {
            return boundary_series[j].value(x);
        }
        int k = find_covering_patch(j, x);
        if (k >= 0) {
            return paths[j][k].value(mode, x);
        }
        Complex start = seed_positions[j];
        SolutionState st = seeds[j];
        double distance = std::abs(start - x);
        for (const auto &p : paths[j]) {
            if (std::abs(p.center - x) < distance) {
                start = p.center;
                st = p.value(mode, start);
                distance = std::abs(start - x);
            }
        }
        // Query continuation is local and does not mutate the shared handle.
        // Its accepted patches use the same mandatory CR check.
        return continue_uncached_query(start, st, x);
    }

    SolutionState continue_uncached_query(Complex x, SolutionState st, Complex target) const {
        for (int n = 0; n < 100000; ++n) {
            if (std::abs(target - x) <= 8 * machine_epsilon * std::max(1., std::abs(target))) {
                return st;
            }
            Complex dir = (target - x) / std::abs(target - x),
                    h = dir * std::min(std::abs(target - x),
                                       .4 * std::min(std::abs(x), std::abs(1. - x)));
            Polynomial a = ordinary_series_coefficients(mode, x, st[0], st[1], order);
            bool accepted = false;
            SolutionState v{};
            for (int k = 0; k < 100; ++k) {
                v = evaluate_polynomial(a, h);
                double tail = 0,
                       scale = std::max({std::abs(v[0]), std::abs(h * v[1]), std::abs(st[0]),
                                         machine_epsilon * std::abs(st[1]), minimum_normal});
                double power = std::pow(std::abs(h), order - 3);
                for (int j = order - 3; j <= order; ++j) {
                    tail += std::abs(a[j]) * power * j;
                    power *= std::abs(h);
                }
                if (std::isfinite(tail) && tail < local_tolerance * scale) {
                    Complex z = x + h / 2. +
                                I * dir *
                                    std::min(std::abs(h) / 16,
                                             1. / (1 + std::abs(mode.epsilon * mode.kappa) +
                                                   std::abs(mode.tau) / std::abs(x + h / 2.)));
                    if (check_polynomial_cauchy_riemann(a, x, z, evaluate_polynomial(a, z - x)[1],
                                                        std::abs(h) / 4)
                            .pass) {
                        accepted = true;
                        break;
                    }
                }
                h /= 2.;
                require_condition(std::abs(h) > machine_epsilon * std::max(std::abs(x), 1.),
                                  "query continuation step underflow");
            }
            require_condition(accepted, "query continuation failed CR");
            x += h;
            st = v;
        }
        throw std::runtime_error("query continuation exceeded step limit");
    }

    SolutionState evaluate_physical(int branch, double r, bool unit) const {
        // Prefer a direct cached solution. If matching terms cancel strongly,
        // continue the desired basis itself instead of trusting the subtraction.
        require_condition(std::isfinite(r) && r > mode.r_plus,
                          "r must be finite and outside horizon");
        double x = (mode.r_plus - r) / (2 * mode.kappa);
        int j = branch ? 3 : 0, k = find_covering_patch(j, x);
        SolutionState result;
        if (k >= 0) {
            result = paths[j][k].evaluate_physical(mode, x);
        } else if (branch == 1 && -x >= boundary_series[3].radius) {
            result = boundary_series[3].physical_infinity(mode, x);
        } else if (branch == 0 &&
                   -x >= std::max(boundary_series[2].radius, boundary_series[3].radius)) {
            SolutionState a = boundary_series[2].physical_infinity(mode, x),
                          b = boundary_series[3].physical_infinity(mode, x);
            result = combine_states(a, b, connections[0], connections[1]);
            if (std::abs(connections[0] * a[0]) + std::abs(connections[1] * b[0]) >
                50 * std::abs(result[0])) {
                result = transformed_to_radial(mode, x, evaluate_boundary_basis(0, x));
            }
        } else if ((branch == 0 && x >= -1) || (branch == 1 && x <= -1)) {
            result = transformed_to_radial(mode, x, evaluate_boundary_basis(j, x));
        } else {
            int a = branch ? 0 : 2, b = branch ? 1 : 3, c = branch ? 2 : 0, d = branch ? 3 : 1;
            SolutionState u = evaluate_boundary_basis(a, x), v = evaluate_boundary_basis(b, x),
                          state = combine_states(u, v, connections[c], connections[d]);
            if (std::abs(connections[c] * u[0]) + std::abs(connections[d] * v[0]) >
                50 * std::abs(state[0])) {
                state = evaluate_boundary_basis(j, x);
            }
            result = transformed_to_radial(mode, x, state);
        }
        if (unit) {
            for (Complex &z : result) {
                z /= normalizations[j];
            }
        }
        require_condition(is_finite_complex(result[0]) && is_finite_complex(result[1]) &&
                              is_finite_complex(result[2]),
                          "nonfinite radial output");
        return result;
    }

    std::array<SolutionState, 2> evaluate(double r, bool unit) const {
        // Joint six-output query: share physical phases and transformations
        // between Rin and Rup while retaining the scalar query's acceptance rules.
        require_condition(std::isfinite(r) && r > mode.r_plus,
                          "r must be finite and outside horizon");
        double x = (mode.r_plus - r) / (2 * mode.kappa);
        std::array<SolutionState, 2> result;
        if (-x >= std::max(boundary_series[2].radius, boundary_series[3].radius) &&
            find_covering_patch(0, x) < 0 && find_covering_patch(3, x) < 0) {
            auto factors = infinity_phases(mode, x);
            SolutionState a = boundary_series[2].physical_infinity_prefactor(mode, x, factors[0]),
                          b = boundary_series[3].physical_infinity_prefactor(mode, x, factors[1]);
            result[0] = combine_states(a, b, connections[0], connections[1]);
            result[1] = b;
            if (std::abs(connections[0] * a[0]) + std::abs(connections[1] * b[0]) >
                50 * std::abs(result[0][0])) {
                result[0] = transformed_to_radial(mode, x, evaluate_boundary_basis(0, x));
            }
            for (int branch = 0; branch < 2; ++branch) {
                if (unit) {
                    for (Complex &z : result[branch]) {
                        z /= normalizations[branch ? 3 : 0];
                    }
                }
                for (Complex z : result[branch]) {
                    require_condition(is_finite_complex(z), "nonfinite radial output");
                }
            }
            return result;
        }
        bool transformed = false, normal = false;
        std::array<Complex, 3> tr;
        double E = 0, L = 0, Lp = 0;
        for (int b = 0; b < 2; ++b) {
            int j = b ? 3 : 0, k = find_covering_patch(j, x);
            if (k < 0) {
                result[b] = evaluate_physical(b, r, unit);
                continue;
            }
            const auto &p = paths[j][k];
            SolutionState v;
            if (p.wkb_expansion) {
                if (!normal) {
                    double q = -(mode.s + 1) / 2.;
                    E = std::exp(q * (std::log(-x) + std::log(1 - x)));
                    L = q * (1 / x - 1 / (1 - x));
                    Lp = q * (-1 / (x * x) - 1 / ((1 - x) * (1 - x)));
                    normal = true;
                }
                v = combine_states(evaluate_wkb_basis(*p.wkb_expansion, x - p.center, 1),
                                   evaluate_wkb_basis(*p.wkb_expansion, x - p.center, -1),
                                   p.weights[0], p.weights[1]);
                result[b] = {E * v[0], -E * (v[1] + L * v[0]) / (2 * mode.kappa),
                             E * (v[2] + 2 * L * v[1] + (L * L + Lp) * v[0]) /
                                 (4 * mode.kappa * mode.kappa)};
            } else {
                if (!transformed) {
                    tr = radial_transformation(mode, x);
                    transformed = true;
                }
                auto [F, lt, ltp] = tr;
                v = evaluate_polynomial(p.coefficients, x - p.center);
                result[b] = {F * v[0], -F * (v[1] + lt * v[0]) / (2 * mode.kappa),
                             F * (v[2] + 2. * lt * v[1] + (lt * lt + ltp) * v[0]) /
                                 (4 * mode.kappa * mode.kappa)};
            }
            if (unit) {
                for (Complex &z : result[b]) {
                    z /= normalizations[j];
                }
            }
            for (Complex z : result[b]) {
                require_condition(is_finite_complex(z), "nonfinite radial output");
            }
        }
        return result;
    }

    std::array<Complex, 6> scattering_amplitudes(bool unit) const {
        std::array<Complex, 6> a{connections[0] * normalizations[2],
                                 connections[1] * normalizations[3],
                                 normalizations[0],
                                 connections[3] * normalizations[1],
                                 connections[2] * normalizations[0],
                                 normalizations[3]};
        if (unit) {
            a[0] /= a[2];
            a[1] /= a[2];
            a[3] /= a[5];
            a[4] /= a[5];
            a[2] = a[5] = 1.;
        }
        return a;
    }
};

} // namespace
