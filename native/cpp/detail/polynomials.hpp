#pragma once

// Ascending power series and differentiated Horner evaluation.

#include "numeric_types.hpp"

// Private implementation: these definitions have translation-unit linkage.
namespace {

// Differentiated Horner updates the second derivative before overwriting the
// first. Preserve this order: evaluating y'' from the ODE would not independently
// test the stored series. Real-coordinate queries avoid complex multiplications.
SolutionState evaluate_polynomial(const Polynomial &a, Complex z) {
    SolutionState s{};
    if (z.imag() == 0) {
        double x = z.real();
        for (auto i = a.rbegin(); i != a.rend(); ++i) {
            s[2] = s[2] * x + 2. * s[1];
            s[1] = s[1] * x + s[0];
            s[0] = s[0] * x + *i;
        }
    } else {
        for (auto i = a.rbegin(); i != a.rend(); ++i) {
            s[2] = s[2] * z + 2. * s[1];
            s[1] = s[1] * z + s[0];
            s[0] = s[0] * z + *i;
        }
    }
    return s;
}

SolutionState evaluate_polynomial_prefix(const Polynomial &a, double x, int n) {
    SolutionState s{};
    for (int j = n; j >= 0; --j) {
        s[2] = s[2] * x + 2. * s[1];
        s[1] = s[1] * x + s[0];
        s[0] = s[0] * x + a[j];
    }
    return s;
}

Complex evaluate_polynomial_value(const Polynomial &a, Complex z) {
    Complex y{};
    if (z.imag() == 0) {
        double x = z.real();
        for (auto i = a.rbegin(); i != a.rend(); ++i) {
            y = y * x + *i;
        }
    } else {
        for (auto i = a.rbegin(); i != a.rend(); ++i) {
            y = y * z + *i;
        }
    }
    return y;
}

Polynomial add_polynomials(Polynomial a, const Polynomial &b) {
    a.resize(std::max(a.size(), b.size()));
    for (size_t j = 0; j < b.size(); ++j) {
        a[j] += b[j];
    }
    return a;
}

Polynomial scale_polynomial(Polynomial a, Complex k) {
    for (auto &v : a) {
        v *= k;
    }
    return a;
}

Polynomial multiply_polynomials(const Polynomial &a, const Polynomial &b, int n) {
    Polynomial c(n + 1);
    for (int j = 0; j <= n && j < int(b.size()); ++j) {
        for (int i = 0; i <= n - j && i < int(a.size()); ++i) {
            c[i + j] += a[i] * b[j];
        }
    }
    return c;
}

Polynomial divide_polynomials(const Polynomial &a, const Polynomial &b, int n) {
    Polynomial c(n + 1);
    require_condition(std::abs(b[0]) > 0, "singular power series division");
    for (int i = 0; i <= n; ++i) {
        Complex v = i < int(a.size()) ? a[i] : Complex{};
        for (int j = 1; j <= i && j < int(b.size()); ++j) {
            v -= b[j] * c[i - j];
        }
        c[i] = v / b[0];
    }
    return c;
}

Polynomial differentiate_polynomial(const Polynomial &a) {
    if (a.size() < 2) {
        return Polynomial{0};
    }
    Polynomial b(a.size() - 1);
    for (size_t j = 1; j < a.size(); ++j) {
        b[j - 1] = double(j) * a[j];
    }
    return b;
}

Polynomial integrate_polynomial(const Polynomial &a) {
    Polynomial b(a.size() + 1);
    for (size_t j = 0; j < a.size(); ++j) {
        b[j + 1] = a[j] / double(j + 1);
    }
    return b;
}

Polynomial power_series(const Polynomial &a, double p, int n) {
    Polynomial c(n + 1);
    c[0] = std::pow(a[0], p);
    for (int i = 1; i <= n; ++i) {
        for (int k = 1; k <= i && k < int(a.size()); ++k) {
            c[i] += ((p + 1) * k - i) * a[k] * c[i - k];
        }
        c[i] /= double(i) * a[0];
    }
    return c;
}

Polynomial shift_polynomial(const Polynomial &a, Complex x) {
    Polynomial c(a.size());
    for (int j = int(a.size()) - 1; j >= 0; --j) {
        for (int k = int(a.size()) - 1; k > 0; --k) {
            c[k] = c[k] * x + c[k - 1];
        }
        c[0] = c[0] * x + a[j];
    }
    return c;
}

} // namespace
