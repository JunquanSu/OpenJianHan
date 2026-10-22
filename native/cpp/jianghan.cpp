// Public C ABI. Numerical algorithms live in detail/; no C++ types or
// exceptions cross this boundary. See ../include/jianghan.h for ownership.
#include "../include/jianghan.h"
#include "detail/radial_solver.hpp"
#include "detail/angular.hpp"

namespace {

thread_local std::string last_error_message;

// Complex data crosses the C ABI only as adjacent real/imaginary doubles.
void store_complex(double *output, Complex z) {
    output[0] = z.real();
    output[1] = z.imag();
}

const RadialSolver &checked_solver(const void *handle) {
    require_condition(handle, "null solver handle");
    return *static_cast<const RadialSolver *>(handle);
}

// Every status-returning entry point uses this boundary. Error text belongs to
// the calling thread and remains available until its next native API call.
template <class F> int translate_exceptions(F f) {
    try {
        f();
        last_error_message.clear();
        return 0;
    } catch (const std::exception &e) {
        last_error_message = e.what();
        return 1;
    } catch (...) {
        last_error_message = "unknown native exception";
        return 1;
    }
}

} // namespace

extern "C" {
void *jh_create(int s, int l, int m, double a, double omega_real, double omega_imag,
                double lambda_real, double lambda_imag, double tol, int order) {
    try {
        auto *p = new RadialSolver(s, l, m, a, Complex(omega_real, omega_imag),
                                   Complex(lambda_real, lambda_imag), tol, order);
        last_error_message.clear();
        return p;
    } catch (const std::exception &e) {
        last_error_message = e.what();
        return nullptr;
    } catch (...) {
        last_error_message = "unknown native exception";
        return nullptr;
    }
}

void jh_destroy(void *handle) {
    delete static_cast<RadialSolver *>(handle);
}

const char *jh_last_error() {
    return last_error_message.c_str();
}

const char *jh_version() {
    return "JiangHan C++ 0.3; independent Float64 and guarded multiprecision lateral solver; "
           "mandatory CR; "
           "native spectral angular LAPACK";
}

int jh_eval(const void *handle, double r, int unit_normalization, double *output) {
    return translate_exceptions([&] {
        require_condition(output, "null output");
        const auto &s = checked_solver(handle);
        require_condition(unit_normalization == 0 || unit_normalization == 1,
                          "unit must be 0 or 1");
        auto v = s.evaluate(r, unit_normalization);
        for (int b = 0; b < 2; ++b) {
            for (int j = 0; j < 3; ++j) {
                store_complex(output + 6 * b + 2 * j, v[b][j]);
            }
        }
    });
}

int jh_eval_batch(const void *handle, const double *r, size_t n, int unit_normalization,
                  double *output) {
    return translate_exceptions([&] {
        require_condition((r && output) || n == 0, "null batch buffer");
        const auto &s = checked_solver(handle);
        require_condition(unit_normalization == 0 || unit_normalization == 1,
                          "unit must be 0 or 1");
        for (size_t i = 0; i < n; ++i) {
            auto v = s.evaluate(r[i], unit_normalization);
            for (int b = 0; b < 2; ++b) {
                for (int j = 0; j < 3; ++j) {
                    store_complex(output + 12 * i + 6 * b + 2 * j, v[b][j]);
                }
            }
        }
    });
}

int jh_amplitudes(const void *handle, int unit_normalization, double *output) {
    return translate_exceptions([&] {
        require_condition(output, "null output");
        require_condition(unit_normalization == 0 || unit_normalization == 1,
                          "unit must be 0 or 1");
        auto a = checked_solver(handle).scattering_amplitudes(unit_normalization);
        for (int j = 0; j < 6; ++j) {
            require_condition(is_finite_complex(a[j]), "nonfinite amplitude");
            store_complex(output + 2 * j, a[j]);
        }
    });
}

int jh_diagnostics(const void *handle, double *output) {
    return translate_exceptions([&] {
        require_condition(output, "null output");
        auto &s = checked_solver(handle);
        output[0] = s.cr_checks;
        output[1] = s.max_cr_residual;
        output[2] = s.max_cr_acceptance_ratio;
        output[3] = s.taylor_patches;
        output[4] = s.wkb_patches;
        output[5] = cr_tolerance;
    });
}

int jh_separation_constant(int s, int l, int m, double cr, double ci, double tol, double *output) {
    return translate_exceptions([&] {
        require_condition(output, "null angular output");
        Complex value = compute_separation_constant(s, l, m, Complex(cr, ci), tol);
        require_condition(is_finite_complex(value), "nonfinite angular eigenvalue");
        store_complex(output, value);
    });
}

int jh_connections(const void *handle, double *output) {
    return translate_exceptions([&] {
        require_condition(output, "null output");
        auto &s = checked_solver(handle);
        auto coefficients = s.connection_coefficients();
        for (int j = 0; j < 4; ++j) {
            store_complex(output + 2 * j, coefficients[j]);
        }
    });
}

int jh_connection_condition(const void *handle, double *output) {
    return translate_exceptions([&] {
        // Sum-of-term magnitudes divided by the determinant magnitude measures
        // cancellation. A tiny reflection can be unresolved even when R is accurate.
        require_condition(output, "null output");
        auto &s = checked_solver(handle);
        if (s.wide_lateral) {
            auto conditions = s.wide_lateral->conditions();
            for (int j = 0; j < 4; ++j) {
                output[j] = conditions[j];
            }
            return;
        }
        std::array<int, 4> a{0, 0, 3, 3}, b{3, 2, 1, 0};
        for (int j = 0; j < 4; ++j) {
            SolutionState x = s.matched[a[j]], y = s.matched[b[j]];
            Complex t = x[0] * y[1], u = x[1] * y[0];
            output[j] = (std::abs(t) + std::abs(u)) / std::max(std::abs(t - u), minimum_normal);
        }
    });
}

int jh_boundary_determinant(const void *handle, double rho_h_real, double rho_h_imag,
                            double rho_inf_real, double rho_inf_imag, double *output) {
    return translate_exceptions([&] {
        require_condition(output, "null output");
        auto &s = checked_solver(handle);
        Complex rho_h(rho_h_real, rho_h_imag), rho_i(rho_inf_real, rho_inf_imag);
        require_condition(is_finite_complex(rho_h) && is_finite_complex(rho_i),
                          "nonfinite boundary reflection");
        if (s.wide_lateral) {
            auto value = s.checked_wide_result(
                std::array<Complex, 1>{s.wide_lateral->boundary_determinant(rho_h, rho_i)},
                std::array<Complex, 1>{s.wide_lateral_check->boundary_determinant(rho_h, rho_i)},
                "lateral boundary determinant unresolved under independent "
                "precision/seed/truncation check");
            store_complex(output, value[0]);
            return;
        }
        // Reflection coefficients multiply physical unit-transmission bases,
        // so normalize each P-basis state before combining the boundary data.
        SolutionState left = combine_states(s.matched[0], s.matched[1], 1. / s.normalizations[0],
                                            rho_h / s.normalizations[1]),
                      right = combine_states(s.matched[3], s.matched[2], 1. / s.normalizations[3],
                                             rho_i / s.normalizations[2]);
        auto &p = s.mode;
        double x = s.matching_position;
        Complex factor = std::exp(2. * I * p.kappa * p.epsilon * x +
                                  (double(p.s + 1) - I * p.tau + I * p.epsilon) * std::log(1. - x) +
                                  (double(1 - p.s) - I * p.tau - I * p.epsilon) * std::log(-x)),
                v = factor * (left[0] * right[1] - left[1] * right[0]);
        require_condition(is_finite_complex(v), "nonfinite boundary determinant");
        store_complex(output, v);
    });
}

int jh_green_function(const void *handle, double r, double source_radius, double *output) {
    return translate_exceptions([&] {
        require_condition(output, "null Green output");
        store_complex(output, checked_solver(handle).green_function(r, source_radius));
    });
}

int jh_derivatives(const void *handle, int branch, double r, int n, int unit_normalization,
                   double *output) {
    return translate_exceptions([&] {
        require_condition(output, "null output");
        require_condition(branch == 0 || branch == 1, "branch must be 0 or 1");
        require_condition(n >= 0 && n <= 100, "derivative order must be 0...100");
        require_condition(unit_normalization == 0 || unit_normalization == 1,
                          "unit must be 0 or 1");
        auto &s = checked_solver(handle);
        SolutionState st = s.evaluate_physical(branch, r, unit_normalization);
        if (n <= 2) {
            for (int j = 0; j <= n; ++j) {
                store_complex(output + 2 * j, st[j]);
            }
            return;
        }
        // Appendix C gives the ordinary-point recurrence of the physical radial
        // ODE. Its first two Taylor coefficients come from the evaluated R,R'.
        const auto &p = s.mode;
        Polynomial D{p.a * p.a, -2., 1.}, K{p.a * p.a * p.omega - double(p.m) * p.a, 0., p.omega};
        Polynomial
            A = shift_polynomial(multiply_polynomials(D, D, 4), r),
            B = shift_polynomial(
                scale_polynomial(multiply_polynomials({-1., 1.}, D, 3), double(2 * (p.s + 1))), r),
            C = shift_polynomial(
                add_polynomials(
                    add_polynomials(
                        scale_polynomial(
                            multiply_polynomials({p.lambda, -4. * I * double(p.s) * p.omega}, D, 4),
                            -1.),
                        multiply_polynomials(K, K, 4)),
                    scale_polynomial(multiply_polynomials({-1., 1.}, K, 4), -2. * I * double(p.s))),
                r);
        Polynomial a(n + 1);
        a[0] = st[0];
        a[1] = st[1];
        for (int i = 0; i <= n - 2; ++i) {
            Complex v{};
            for (int j = 1; j <= i && j < int(A.size()); ++j) {
                v += A[j] * double((i - j + 2) * (i - j + 1)) * a[i - j + 2];
            }
            for (int j = 0; j <= i && j < int(B.size()); ++j) {
                v += B[j] * double(i - j + 1) * a[i - j + 1];
            }
            for (int j = 0; j <= i && j < int(C.size()); ++j) {
                v += C[j] * a[i - j];
            }
            a[i + 2] = -v / (A[0] * double((i + 2) * (i + 1)));
        }
        // Convert Taylor coefficients to actual derivatives by multiplying n!.
        double f = 1;
        for (int j = 0; j <= n; ++j) {
            if (j) {
                f *= j;
            }
            Complex v = f * a[j];
            require_condition(is_finite_complex(v), "higher derivative overflow");
            store_complex(output + 2 * j, v);
        }
    });
}
}
