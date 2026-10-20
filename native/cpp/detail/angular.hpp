#pragma once

// Adaptive angular spectral eigenproblem using system LAPACK.

#include "numeric_types.hpp"

// Private implementation: these definitions have translation-unit linkage.
namespace {

// LAPACK's Fortran complex arrays have the same interleaved representation
// guaranteed by C++ for std::complex<double>. No complex values pass by value.
extern "C" {
void dsyev_(const char *, const char *, const int *, double *, const int *, double *, double *,
            const int *, int *);
void dsbevx_(const char *, const char *, const char *, const int *, const int *, double *,
             const int *, double *, const int *, const double *, const double *, const int *,
             const int *, const double *, int *, double *, double *, const int *, double *, int *,
             int *, int *);
void zgeev_(const char *, const char *, const int *, Complex *, const int *, Complex *, Complex *,
            const int *, Complex *, const int *, Complex *, const int *, double *, int *);
}

std::array<ComplexVector, 3> angular_matrix_bands(int s, int m, Complex c, int L) {
    // Column-major LAPACK storage. Multiplication by cos(theta) is tridiagonal
    // in the spherical basis, so H = diagonal + 2*s*c*X - c²*X² is pentadiagonal.
    // The extra off-diagonal element retains the last diagonal contribution of X².
    int first = std::max(std::abs(s), std::abs(m)), n = L - first + 1;
    std::vector<double> d(n + 1), off(n);
    std::array<ComplexVector, 3> bands{ComplexVector(n), ComplexVector(n), ComplexVector(n)};
    for (int i = 0; i <= n; ++i) {
        int j = first + i;
        d[i] = j == 0 ? 0. : -double(m * s) / (j * (j + 1));
        if (i < n) {
            double k = j + 1;
            off[i] = std::sqrt((k * k - m * m) * (k * k - s * s) / (k * k * (4 * k * k - 1)));
        }
    }
    for (int i = 0; i < n; ++i) {
        int j = first + i;
        double lower = i ? off[i - 1] * off[i - 1] : 0.;
        bands[0][i] = double(j * (j + 1) - s * (s + 1)) + double(2 * s) * c * d[i] -
                      c * c * (d[i] * d[i] + lower + off[i] * off[i]);
        if (i < n - 1) {
            bands[1][i] = off[i] * (double(2 * s) * c - c * c * (d[i] + d[i + 1]));
        }
        if (i < n - 2) {
            bands[2][i] = -c * c * off[i] * off[i + 1];
        }
    }
    return bands;
}

ComplexVector make_angular_matrix(int s, int m, Complex c, int L) {
    auto bands = angular_matrix_bands(s, m, c, L);
    int n = int(bands[0].size());
    ComplexVector H(n * n);
    for (int i = 0; i < n; ++i) {
        H[i + n * i] = bands[0][i];
        for (int offset = 1; offset <= 2 && i + offset < n; ++offset) {
            H[i + n * (i + offset)] = H[i + offset + n * i] = bands[offset][i];
        }
    }
    return H;
}

std::pair<Complex, ComplexVector> dense_real_angular_eigenpair(int s, int l, int m, Complex c,
                                                               int L) {
    int first = std::max(std::abs(s), std::abs(m)), n = L - first + 1, k = l - first, info = 0,
        worklen = -1;
    auto matrix = make_angular_matrix(s, m, c, L);
    std::vector<double> H(n * n), values(n);
    for (int j = 0; j < n * n; ++j) {
        H[j] = matrix[j].real();
    }
    double query = 0;
    const char yes = 'V', upper = 'U';
    dsyev_(&yes, &upper, &n, H.data(), &n, values.data(), &query, &worklen, &info);
    require_condition(info == 0 && std::isfinite(query), "LAPACK angular workspace query failed");
    worklen = int(query);
    std::vector<double> work(worklen);
    dsyev_(&yes, &upper, &n, H.data(), &n, values.data(), work.data(), &worklen, &info);
    require_condition(info == 0, "LAPACK dense real angular eigensolve failed");
    ComplexVector vector(n);
    for (int j = 0; j < n; ++j) {
        vector[j] = H[j + n * k];
    }
    return {values[k], std::move(vector)};
}

std::pair<Complex, ComplexVector> angular_eigenpair(int s, int l, int m, Complex c, int L) {
    int first = std::max(std::abs(s), std::abs(m)), n = L - first + 1, k = l - first, info = 0,
        worklen = -1;
    ComplexVector v(n);
    v[k] = 1;
    Complex val = double(l * (l + 1) - s * (s + 1));
    if (c.imag() == 0) {
        // Sturm-Liouville ordering identifies the requested mode on the real
        // axis without tracking individual eigenvectors along intermediate c.
        try {
            auto bands = angular_matrix_bands(s, m, c, L);
            constexpr int bandwidth = 2, leading_band = bandwidth + 1;
            std::vector<double> packed(leading_band * n), transform(n * n), values(n),
                eigenvector(n), work(7 * n);
            std::vector<int> integer_work(5 * n), failed(n);
            for (int column = 0; column < n; ++column) {
                for (int offset = 0; offset <= bandwidth && offset <= column; ++offset) {
                    packed[bandwidth - offset + leading_band * column] =
                        bands[offset][column - offset].real();
                }
            }
            const char yes = 'V', selected = 'I', upper = 'U';
            const int requested = k + 1;
            const double unused = 0, absolute_tolerance = 2 * minimum_normal;
            int found = 0;
            // DSBEVX reduces the symmetric pentadiagonal matrix directly and
            // returns only the requested ordered eigenvector. The adaptive tail
            // and truncation checks below still inspect that complete vector.
            dsbevx_(&yes, &selected, &upper, &n, &bandwidth, packed.data(), &leading_band,
                    transform.data(), &n, &unused, &unused, &requested, &requested,
                    &absolute_tolerance, &found, values.data(), eigenvector.data(), &n, work.data(),
                    integer_work.data(), failed.data(), &info);
            require_condition(info == 0 && found == 1, "LAPACK real angular eigensolve failed");
            val = values[0];
            double residual = 0, matrix_bound = 0;
            for (int row = 0; row < n; ++row) {
                double product = bands[0][row].real() * eigenvector[row],
                       row_bound = std::abs(bands[0][row]);
                for (int offset = 1; offset <= bandwidth; ++offset) {
                    if (row >= offset) {
                        product += bands[offset][row - offset].real() * eigenvector[row - offset];
                        row_bound += std::abs(bands[offset][row - offset]);
                    }
                    if (row + offset < n) {
                        product += bands[offset][row].real() * eigenvector[row + offset];
                        row_bound += std::abs(bands[offset][row]);
                    }
                }
                residual = std::max(residual, std::abs(product - val.real() * eigenvector[row]));
                matrix_bound = std::max(matrix_bound, row_bound);
                require_condition(std::isfinite(eigenvector[row]), "nonfinite angular eigenvector");
                v[row] = eigenvector[row];
            }
            require_condition(is_finite_complex(val) && std::isfinite(residual) &&
                                  residual <= 256 * machine_epsilon * std::max(1., matrix_bound),
                              "real angular eigenpair failed residual check");
        } catch (const std::runtime_error &) {
            // Preserve the previously supported domain if a particular LAPACK
            // implementation cannot resolve the selected banded eigenpair.
            auto fallback = dense_real_angular_eigenpair(s, l, m, c, L);
            val = fallback.first;
            v = std::move(fallback.second);
        }
    } else {
        // Complex eigenvalues have no natural ordering. Continue from c=0,
        // selecting the eigenvector with largest overlap at each step.
        int steps = std::max(1, int(std::ceil(4 * std::abs(c))));
        const char no = 'N', yes = 'V';
        int one = 1;
        ComplexVector matrix = make_angular_matrix(s, m, c, L), values(n), vectors(n * n);
        Complex query, dummy;
        std::vector<double> rwork(2 * n);
        zgeev_(&no, &yes, &n, matrix.data(), &n, values.data(), &dummy, &one, vectors.data(), &n,
               &query, &worklen, rwork.data(), &info);
        require_condition(info == 0 && is_finite_complex(query),
                          "LAPACK angular workspace query failed");
        worklen = int(query.real());
        ComplexVector work(worklen);
        for (int step = 1; step <= steps; ++step) {
            matrix = make_angular_matrix(s, m, c * (double(step) / steps), L);
            zgeev_(&no, &yes, &n, matrix.data(), &n, values.data(), &dummy, &one, vectors.data(),
                   &n, work.data(), &worklen, rwork.data(), &info);
            require_condition(info == 0, "LAPACK complex angular eigensolve failed");
            double best = -1;
            int chosen = 0;
            for (int col = 0; col < n; ++col) {
                Complex inner{};
                for (int row = 0; row < n; ++row) {
                    inner += std::conj(vectors[row + n * col]) * v[row];
                }
                if (std::abs(inner) > best) {
                    best = std::abs(inner);
                    chosen = col;
                }
            }
            for (int j = 0; j < n; ++j) {
                v[j] = vectors[j + n * chosen];
            }
            val = values[chosen];
        }
    }
    require_condition(is_finite_complex(val), "nonfinite angular eigenvalue");
    double norm = 0;
    for (Complex z : v) {
        require_condition(is_finite_complex(z), "nonfinite angular eigenvector");
        norm += std::norm(z);
    }
    require_condition(std::isfinite(norm) && norm > 0, "invalid angular eigenvector norm");
    norm = std::sqrt(norm);
    for (Complex &z : v) {
        z /= norm;
    }
    return {val, v};
}

Complex compute_separation_constant(int s, int l, int m, Complex c, double tol) {
    require_condition(l >= std::max(std::abs(s), std::abs(m)), "invalid angular indices");
    require_condition(is_finite_complex(c) && std::abs(c) < 245,
                      "angular c outside supported degree range");
    require_condition(tol > 0 && std::isfinite(tol), "invalid angular tolerance");
    tol = std::max(tol, 100 * machine_epsilon);
    int first = std::max(std::abs(s), std::abs(m)),
        L = std::max(l + 12, first + int(std::ceil(2 * std::abs(c))) + 12);
    Complex old(INFINITY, 0);
    for (; L <= 512; L += 8) {
        auto [A, v] = angular_eigenpair(s, l, m, c, L);
        double tail = 0;
        for (int j = std::max(0, int(v.size()) - 4); j < int(v.size()); ++j) {
            tail += std::norm(v[j]);
        }
        double err = std::abs(A - old) / std::max(1., std::abs(A));
        // Require both a small coefficient tail and a stable eigenvalue after
        // increasing the spherical truncation. Either condition alone is weak.
        if (std::sqrt(tail) < tol && err < tol) {
            return A + c * c - double(2 * m) * c;
        }
        old = A;
    }
    throw std::runtime_error("angular spectral truncation did not converge");
}

} // namespace
