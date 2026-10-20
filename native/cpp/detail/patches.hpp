#pragma once

// Taylor/WKB patches, two-basis matching and real interval lookup.

#include "wkb.hpp"
#include <queue>

// Private implementation: these definitions have translation-unit linkage.
namespace {

struct ContinuationPatch {
    Complex center;
    double radius;
    Polynomial coefficients;
    // Null selects a Taylor patch; otherwise weights combine the two WKB waves.
    std::unique_ptr<WKBExpansion> wkb_expansion;
    std::array<Complex, 2> weights;

    SolutionState value(const TeukolskyMode &p, Complex x, bool lower = false) const {
        if (!wkb_expansion) {
            return evaluate_polynomial(coefficients, x - center);
        }
        return normal_to_transformed(
            p, x,
            combine_states(evaluate_wkb_basis(*wkb_expansion, x - center, 1, lower),
                           evaluate_wkb_basis(*wkb_expansion, x - center, -1, lower), weights[0],
                           weights[1]));
    }

    Complex value_only(const TeukolskyMode &p, Complex x) const {
        if (!wkb_expansion) {
            return evaluate_polynomial_value(coefficients, x - center);
        }
        Complex wave = weights[0] * evaluate_wkb_basis_value(*wkb_expansion, x - center, 1) +
                       weights[1] * evaluate_wkb_basis_value(*wkb_expansion, x - center, -1);
        // Use the same prefactor and multiplication order as value(). The CR
        // stencil needs only values, so differentiating three series per wave
        // at every stencil point would be unused work.
        return normal_to_transformed_prefactor(p, x) * wave;
    }

    SolutionState evaluate_physical(const TeukolskyMode &p, Complex x) const {
        if (!wkb_expansion) {
            return transformed_to_radial(p, x, evaluate_polynomial(coefficients, x - center));
        }
        return normal_to_radial(p, x,
                                combine_states(evaluate_wkb_basis(*wkb_expansion, x - center, 1),
                                               evaluate_wkb_basis(*wkb_expansion, x - center, -1),
                                               weights[0], weights[1]));
    }
};

std::array<Complex, 2> solve_matching_system(SolutionState a, SolutionState b, SolutionState y) {
    Complex det = a[0] * b[1] - a[1] * b[0];
    require_condition(is_finite_complex(det) && std::abs(det) > 0, "singular matching");
    return {(y[0] * b[1] - y[1] * b[0]) / det, (a[0] * y[1] - a[1] * y[0]) / det};
}

double transformed_ode_residual(const TeukolskyMode &p, Complex x, SolutionState y) {
    Complex a = x * (1. - x) * y[2], b = evaluate_polynomial_value(p.ode_b, x) * y[1],
            c = evaluate_polynomial_value(p.ode_c, x) * y[0];
    return std::abs(a + b + c) / std::max({std::abs(a), std::abs(b), std::abs(c), minimum_normal});
}

struct RealPatchIndex {
    std::vector<double> bounds;
    std::vector<int> at, between;

    void build(const std::vector<ContinuationPatch> &path) {
        // Preserve "first covering patch" exactly, including overlapping discs.
        // A query lies on the real axis. Complex-centered discs contribute
        // their intersection with that axis, rounded outward at every stage.
        struct Event {
            double x;
            int n;
            bool start;
        };

        std::vector<Event> events;
        events.reserve(2 * path.size());
        for (size_t i = 0; i < path.size(); ++i) {
            const auto &p = path[i];
            double half_width = p.radius;
            if (p.center.imag() != 0) {
                double radius = std::nextafter(p.radius, INFINITY),
                       height = std::abs(p.center.imag());
                if (height > radius) {
                    continue;
                }
                // sqrt((r-y)(r+y)) avoids subtracting two nearly equal squares.
                // Round each positive operation upward. Taking square roots
                // before multiplying also avoids overflow in the radicand.
                double lower = std::nextafter(radius - height, INFINITY),
                       upper = std::nextafter(radius + height, INFINITY);
                half_width = std::nextafter(std::nextafter(std::sqrt(lower), INFINITY) *
                                                std::nextafter(std::sqrt(upper), INFINITY),
                                            INFINITY);
            }
            // Expand endpoints by one ULP, then recheck the actual circle in
            // query code. This avoids losing an exactly-on-boundary hit.
            events.push_back(
                {std::nextafter(p.center.real() - half_width, -INFINITY), int(i), true});
            events.push_back(
                {std::nextafter(p.center.real() + half_width, INFINITY), int(i), false});
        }
        std::sort(events.begin(), events.end(), [](auto &a, auto &b) {
            return a.x < b.x;
        });
        bounds.reserve(events.size());
        at.reserve(events.size());
        between.reserve(events.size());
        std::vector<bool> active(path.size());
        std::priority_queue<int, std::vector<int>, std::greater<int>> earliest;
        auto first = [&]() {
            // Remove expired intervals lazily. Each interval enters and leaves
            // the heap once; a long continuation no longer costs O(N²) here.
            while (!earliest.empty() && !active[earliest.top()]) {
                earliest.pop();
            }
            return earliest.empty() ? -1 : earliest.top();
        };
        for (size_t j = 0; j < events.size();) {
            size_t k = j + 1;
            while (k < events.size() && events[k].x == events[j].x) {
                ++k;
            }
            for (size_t n = j; n < k; ++n) {
                if (events[n].start) {
                    active[events[n].n] = true;
                    earliest.push(events[n].n);
                }
            }
            bounds.push_back(events[j].x);
            at.push_back(first());
            for (size_t n = j; n < k; ++n) {
                if (!events[n].start) {
                    active[events[n].n] = false;
                }
            }
            between.push_back(first());
            j = k;
        }
    }

    int lookup(double x) const {
        auto it = std::upper_bound(bounds.begin(), bounds.end(), x);
        if (it == bounds.begin()) {
            return -1;
        }
        size_t k = it - bounds.begin() - 1;
        return x == bounds[k] ? at[k] : between[k];
    }
};

} // namespace
