//! Ordinary-point WKB series and shared evaluation of its two oscillatory branches.
//! Acceptance and fallback decisions live in continuation.rs.

use crate::complex::{real, C, O, Z};
use crate::mode::RadialMode;
use crate::polynomial::{
    poly_add, poly_der, poly_div, poly_int, poly_mul_n, poly_pow, poly_scale, poly_shift,
    scalar_series, series, State,
};

/// Normal-form WKB basis centered at x.
///
/// `eta` is the phase integral, `pref` the amplitude prefactor, and `sums` the
/// two signed correction sums. `lower` omits the last two correction orders for
/// an independent truncation comparison during continuation.
#[derive(Clone)]
pub(crate) struct WkbExpansion {
    x: C,
    beta: C,
    eta: Vec<C>,
    pref: Vec<C>,
    sums: [Vec<C>; 2],
    lower: [Vec<C>; 2],
    pub(crate) radius: f64,
}

impl WkbExpansion {
    pub(crate) fn new(p: &RadialMode, x: C) -> Self {
        let degree = 40;
        let order = 12;
        let den = poly_shift(&[Z, Z, O, real(-2.), O], x);
        let mut f = poly_div(&poly_shift(&p.normal, x), &den, degree);
        let f0 = f[0];
        let beta = f0.sqrt();
        for z in &mut f {
            *z = *z / f0;
        }
        let sq = poly_pow(&f, 0.5, degree);
        let invsq = poly_pow(&f, -0.5, degree);
        let df = poly_der(&f);
        let ddf = poly_der(&df);
        let num = poly_add(
            &poly_scale(&poly_mul_n(&f, &ddf, degree - 2), 4.),
            &poly_scale(&poly_mul_n(&df, &df, degree - 2), -5.),
        );
        let phi = poly_div(
            &num,
            &poly_scale(&poly_mul_n(&poly_mul_n(&f, &f, degree), &f, degree), 16.),
            degree - 2,
        );
        let kernel = poly_mul_n(&phi, &sq, degree - 2);
        let mut terms = vec![vec![O]];
        for n in 1..=order {
            let nn = degree - n;
            let an = poly_add(
                &poly_scale(
                    &poly_mul_n(&poly_der(terms.last().unwrap()), &invsq, nn),
                    -0.5,
                ),
                &poly_scale(
                    &poly_int(&poly_mul_n(&kernel, terms.last().unwrap(), nn - 1)),
                    0.5,
                ),
            );
            terms.push(an.into_iter().take(nn + 1).collect());
        }
        let mut sums = [vec![Z; degree], vec![Z; degree]];
        let mut lower = sums.clone();
        for s in 0..2 {
            let mut fac = O;
            for (n, t) in terms.iter().enumerate() {
                for (j, &z) in t.iter().enumerate() {
                    sums[s][j] = sums[s][j] + fac * z;
                    if n < terms.len() - 2 {
                        lower[s][j] = lower[s][j] + fac * z;
                    }
                }
                fac = fac * if s == 0 { O / beta } else { -O / beta };
            }
        }
        let mut radius = x.abs().min((O - x).abs());
        for &r in &p.roots {
            radius = radius.min((x - r).abs());
        }
        Self {
            x,
            beta,
            eta: poly_int(&sq),
            pref: poly_pow(&f, -0.25, degree),
            sums,
            lower,
            radius: 0.45 * radius,
        }
    }

    /// Return X, X', X'' in x, combining both signs before physical conversion.
    pub(crate) fn weighted(&self, x: C, weights: [C; 2], low: bool) -> State {
        let z = x - self.x;
        let [eta, de, dde] = series(&self.eta, z);
        let [h, dh, ddh] = series(&self.pref, z);
        let sums = if low { &self.lower } else { &self.sums };
        let [a, da, dda] = series(&sums[0], z);
        let [b, db, ddb] = series(&sums[1], z);
        let l = self.beta * de;
        let lp = self.beta * dde;
        let e1 = weights[0] * (self.beta * eta).exp();
        let e2 = weights[1] * (-self.beta * eta).exp();
        let v = e1 * a + e2 * b;
        let d = e1 * (da + l * a) + e2 * (db - l * b);
        let d2 = e1 * (dda + l * da * 2. + (l * l + lp) * a)
            + e2 * (ddb - l * db * 2. + (l * l - lp) * b);
        [h * v, dh * v + h * d, ddh * v + dh * d * 2. + h * d2]
    }

    /// Full-order value at an independent CR probe. Its Horner and phase
    /// arithmetic matches `weighted`; no derivative is needed at the probes.
    pub(crate) fn scalar(&self, x: C, weights: [C; 2]) -> C {
        let z = x - self.x;
        let eta = scalar_series(&self.eta, z);
        let h = scalar_series(&self.pref, z);
        let a = scalar_series(&self.sums[0], z);
        let b = scalar_series(&self.sums[1], z);
        let e1 = weights[0] * (self.beta * eta).exp();
        let e2 = weights[1] * (-self.beta * eta).exp();
        h * (e1 * a + e2 * b)
    }
}
