//! Ascending power-series algebra and differentiated Horner evaluation.
//! Coefficient index n represents the coefficient of z^n, not its nth derivative.

use crate::complex::{C, Z};

/// Value, first derivative, and second derivative, in that order.
///
/// Local series use derivatives with respect to x. Only physical conversion
/// routines and public solution evaluation return derivatives with respect to r.
pub(crate) type State = [C; 3];

/// Evaluate a polynomial and both derivatives in one descending Horner pass.
pub(crate) fn series(a: &[C], z: C) -> State {
    let (mut y, mut d, mut d2) = (Z, Z, Z);
    if z.im == 0. {
        let x = z.re;
        for &v in a.iter().rev() {
            d2 = d2 * x + d * 2.;
            d = d * x + y;
            y = y * x + v;
        }
    } else {
        for &v in a.iter().rev() {
            d2 = d2 * z + d * 2.;
            d = d * z + y;
            y = y * z + v;
        }
    }
    [y, d, d2]
}

pub(crate) fn scalar_series(a: &[C], z: C) -> C {
    if z.im == 0. {
        a.iter().rev().fold(Z, |v, &a| v * z.re + a)
    } else {
        a.iter().rev().fold(Z, |v, &a| v * z + a)
    }
}

pub(crate) fn combine(a: State, b: State, c: C, d: C) -> State {
    [
        a[0] * c + b[0] * d,
        a[1] * c + b[1] * d,
        a[2] * c + b[2] * d,
    ]
}

/// Coefficients through order n for A(z)y''+B(z)y'+C(z)y=0.
///
/// Inputs are already shifted to the expansion center. The summation order is
/// intentional: algebraic regrouping can amplify near-extremal roundoff.
pub(crate) fn ode_series(a: &[C], b: &[C], c: &[C], y: C, d: C, n: usize) -> Vec<C> {
    let mut v = vec![Z; n + 1];
    v[0] = y;
    v[1] = d;
    for k in 0..n - 1 {
        let mut t = Z;
        for j in 1..=k.min(a.len() - 1) {
            t = t + a[j] * v[k - j + 2] * ((k - j + 2) * (k - j + 1)) as f64;
        }
        for j in 0..=k.min(b.len() - 1) {
            t = t + b[j] * v[k - j + 1] * (k - j + 1) as f64;
        }
        for j in 0..=k.min(c.len() - 1) {
            t = t + c[j] * v[k - j];
        }
        v[k + 2] = -t / (a[0] * ((k + 2) * (k + 1)) as f64);
    }
    v
}

/// Specialized recurrence for the quadratic/quadratic/linear P equation.
/// Fixed coefficient degrees remove inner loop bounds without regrouping any
/// summation or replacing the scaled complex denominator by its reciprocal.
pub(crate) fn ordinary_series(a: [C; 3], b: [C; 3], c: [C; 2], y: C, d: C, n: usize) -> Vec<C> {
    let mut v = vec![Z; n + 1];
    v[0] = y;
    v[1] = d;
    for k in 0..n - 1 {
        let mut t = Z;
        if k >= 1 {
            t = t + a[1] * v[k + 1] * ((k + 1) * k) as f64;
        }
        if k >= 2 {
            t = t + a[2] * v[k] * (k * (k - 1)) as f64;
        }
        t = t + b[0] * v[k + 1] * (k + 1) as f64;
        if k >= 1 {
            t = t + b[1] * v[k] * k as f64;
        }
        if k >= 2 {
            t = t + b[2] * v[k - 1] * (k - 1) as f64;
        }
        t = t + c[0] * v[k];
        if k >= 1 {
            t = t + c[1] * v[k - 1];
        }
        v[k + 2] = -t / (a[0] * ((k + 2) * (k + 1)) as f64);
    }
    v
}

pub(crate) fn poly_mul(a: &[C], b: &[C]) -> Vec<C> {
    let mut c = vec![Z; a.len() + b.len() - 1];
    for (j, &bj) in b.iter().enumerate() {
        for (i, &ai) in a.iter().enumerate() {
            c[i + j] = c[i + j] + ai * bj;
        }
    }
    c
}

pub(crate) fn poly_shift(a: &[C], x: C) -> Vec<C> {
    let mut c = vec![Z; a.len()];
    for (j, &aj) in a.iter().enumerate() {
        let mut bin = 1.;
        for k in 0..=j {
            c[k] = c[k] + aj * x.powu(j - k) * bin;
            bin *= ((j - k) as f64) / ((k + 1) as f64);
        }
    }
    c
}

pub(crate) fn poly_add(a: &[C], b: &[C]) -> Vec<C> {
    let mut c = vec![Z; a.len().max(b.len())];
    for (j, &v) in a.iter().enumerate() {
        c[j] = c[j] + v;
    }
    for (j, &v) in b.iter().enumerate() {
        c[j] = c[j] + v;
    }
    c
}

pub(crate) fn poly_scale(a: &[C], b: f64) -> Vec<C> {
    a.iter().map(|&z| z * b).collect()
}

pub(crate) fn poly_mul_n(a: &[C], b: &[C], n: usize) -> Vec<C> {
    let mut c = vec![Z; n + 1];
    for (j, &bj) in b.iter().take(n + 1).enumerate() {
        for (i, &ai) in a.iter().take(n - j + 1).enumerate() {
            c[i + j] = c[i + j] + ai * bj;
        }
    }
    c
}

pub(crate) fn poly_div(a: &[C], b: &[C], n: usize) -> Vec<C> {
    let mut c = vec![Z; n + 1];
    for k in 0..=n {
        let mut v = if k < a.len() { a[k] } else { Z };
        for j in 1..=k.min(b.len() - 1) {
            v = v - b[j] * c[k - j];
        }
        c[k] = v / b[0];
    }
    c
}

pub(crate) fn poly_der(a: &[C]) -> Vec<C> {
    if a.len() == 1 {
        vec![Z]
    } else {
        a.iter()
            .enumerate()
            .skip(1)
            .map(|(j, &v)| v * j as f64)
            .collect()
    }
}

pub(crate) fn poly_int(a: &[C]) -> Vec<C> {
    let mut c = vec![Z];
    c.extend(a.iter().enumerate().map(|(j, &v)| v / (j + 1) as f64));
    c
}

pub(crate) fn poly_pow(a: &[C], p: f64, n: usize) -> Vec<C> {
    let mut c = vec![Z; n + 1];
    c[0] = (a[0].ln() * p).exp();
    for k in 1..=n {
        let mut v = Z;
        for j in 1..=k.min(a.len() - 1) {
            v = v + a[j] * c[k - j] * ((p + 1.) * j as f64 - k as f64);
        }
        c[k] = v / (a[0] * k as f64);
    }
    c
}

pub(crate) fn poly_roots(a: &[C]) -> Vec<C> {
    let n = a.len() - 1;
    let lead = a[n];
    let radius = 1. + a[..n].iter().map(|&v| (v / lead).abs()).fold(0., f64::max);
    let mut roots: Vec<C> = (0..n)
        .map(|j| {
            C::new(0., 2. * std::f64::consts::PI * (j as f64 + 0.17) / n as f64).exp() * radius
        })
        .collect();
    for _ in 0..300 {
        let mut maxdelta: f64 = 0.;
        for j in 0..n {
            let mut d = lead;
            for k in 0..n {
                if j != k {
                    d = d * (roots[j] - roots[k]);
                }
            }
            let step = scalar_series(a, roots[j]) / d;
            roots[j] = roots[j] - step;
            maxdelta = maxdelta.max(step.abs());
        }
        if maxdelta < 1e-13 {
            break;
        }
    }
    roots.into_iter().filter(|z| z.finite()).collect()
}
