#pragma once

// Shared complex state, coefficient types, constants and checked arithmetic.

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

// Private implementation: these definitions have translation-unit linkage.
namespace {

using Complex = std::complex<double>;
using ComplexVector = std::vector<Complex>;

// Coefficients are always in ascending order: a[0] + a[1] z + a[2] z² + ...
using Polynomial = ComplexVector;

// {value, first derivative, second derivative}. Internal states differentiate
// with respect to x; physical-query results differentiate with respect to r.
using SolutionState = std::array<Complex, 3>;
const Complex I(0, 1);
constexpr double machine_epsilon = std::numeric_limits<double>::epsilon();
constexpr double minimum_normal = std::numeric_limits<double>::min();
const double cr_tolerance = 500 * std::pow(machine_epsilon, .8);

bool is_finite_complex(Complex z) {
    return std::isfinite(z.real()) && std::isfinite(z.imag());
}

void require_condition(bool yes, const char *s) {
    if (!yes) {
        throw std::runtime_error(s);
    }
}

SolutionState combine_states(SolutionState a, SolutionState b, Complex c, Complex d) {
    return {c * a[0] + d * b[0], c * a[1] + d * b[1], c * a[2] + d * b[2]};
}

double state_magnitude(SolutionState a) {
    return std::max({std::abs(a[0]), std::abs(a[1]), std::abs(a[2]), minimum_normal});
}

} // namespace
