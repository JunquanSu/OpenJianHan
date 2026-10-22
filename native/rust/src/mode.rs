//! Kerr parameters and transformations between P, normal-form X, and physical R.

use crate::complex::{real, C, EPS, I, O, Z};
use crate::polynomial::{ordinary_series, poly_mul, poly_roots, poly_shift, scalar_series, State};
use crate::precision::{log_phase, phase, WideComplex};

/// Validated Kerr mode and coefficients reused by every local expansion.
///
/// Units are M=G=c=1. `a` is the spin, `s` the spin weight, `m` the azimuthal
/// index, and `lambda` the radial separation constant. The computational
/// coordinate is x=(1+kappa-r)/(2*kappa), so the exterior has x<0.
#[derive(Clone)]
pub(crate) struct RadialMode {
    pub(crate) s: f64,
    pub(crate) m: i32,
    pub(crate) a: f64,
    pub(crate) omega: C,
    pub(crate) lambda: C,
    pub(crate) kappa: f64,
    pub(crate) epsilon: C,
    pub(crate) tau: C,
    /// Ascending coefficients of B in x(1-x)P'' + B(x)P' + C(x)P = 0.
    pub(crate) b: [C; 3],
    /// Ascending coefficients of C in the transformed radial equation.
    pub(crate) c: [C; 2],
    /// Physical normalization factors: horizon in/out, then infinity in/out.
    pub(crate) norm: [C; 4],
    /// Quartic numerator of the normal-form potential X'' = f(x)X.
    pub(crate) normal: Vec<C>,
    /// Turning points used to bound WKB discs; calculated only for |omega|>=5.
    pub(crate) roots: Vec<C>,
}

impl RadialMode {
    /// Restore a factored P amplitude only after combining it with the physical
    /// transformation. This avoids both underflowing P and overflowing T.
    pub(crate) fn radial_scaled(&self, x: C, v: State, scale: WideComplex) -> State {
        let aa = real(-self.s) - I * (self.epsilon + self.tau) / 2.;
        let bb = I * (self.epsilon - self.tau) / 2.;
        let f = (log_phase(I * self.epsilon * self.kappa, aa, bb, x) + scale).exp();
        let ld = I * self.epsilon * self.kappa + aa / x - bb / (O - x);
        let l2 = -aa / (x * x) - bb / ((O - x) * (O - x));
        [
            f * v[0],
            -f * (v[1] + ld * v[0]) / (2. * self.kappa),
            f * (v[2] + ld * v[1] * 2. + (ld * ld + l2) * v[0]) / (4. * self.kappa * self.kappa),
        ]
    }
    pub(crate) fn new(s: i32, l: i32, m: i32, a: f64, w: C, lambda: C) -> Result<Self, String> {
        if l < s.abs()
            || m.abs() > l
            || !a.is_finite()
            || a.abs() >= 1.
            || !w.finite()
            || w.abs() == 0.
            || !lambda.finite()
        {
            return Err("invalid mode indices, a, omega or lambda".into());
        }
        let s = s as f64;
        let k = ((1. - a) * (1. + a)).sqrt();
        let e = w * 2.;
        let t = (e - (m as f64 * a)) / k;
        if (e + t).abs() <= 32. * EPS * 1f64.max(e.abs()).max(t.abs()) {
            return Err("synchronous frequency requires logarithmic solution".into());
        }
        let b = [
            real(1. - s) - I * (e + t),
            (O - I * e * k - I * t) * (-2.),
            -I * e * (2. * k),
        ];
        let c = [
            lambda - e * e + I * e * (k * (1. - 2. * s)) + s * (s + 1.) + t * (I + t),
            e * (2. * k) * (-I + I * s + e - t),
        ];
        let rp = 1. + k;
        let kh = w - (m as f64 * a / (2. * rp));
        let norm = [
            (real(s * (4. * k * k).ln()) + I * kh * (2. * k.ln() + rp)).exp(),
            (-I * kh * (2. * k.ln() + rp)).exp(),
            (real((2. * k).ln()) + I * w * (2. * k.ln() + rp)).exp(),
            (real((2. * s + 1.) * (2. * k).ln()) - I * w * (2. * k.ln() + rp)).exp(),
        ];
        let mut p = Self {
            s,
            m,
            a,
            omega: w,
            lambda,
            kappa: k,
            epsilon: e,
            tau: t,
            b,
            c,
            norm,
            normal: Vec::new(),
            roots: Vec::new(),
        };
        // Normal-form data is used only by the WKB branch. Low-frequency
        // construction uses the original P recurrence and needs none of it.
        if w.abs() >= 5. {
            let (_, _, cc) = p.radial_polynomials();
            p.normal = poly_shift(&cc, real(1. + k));
            for (j, z) in p.normal.iter_mut().enumerate() {
                *z = *z * ((-2. * k).powi(j as i32) / (-4. * k * k));
            }
            let corr = [
                -(s + 1.) / 2. + (s + 1.).powi(2) / 4.,
                s + 1. - (s + 1.).powi(2),
                -(s + 1.) + (s + 1.).powi(2),
            ];
            for j in 0..3 {
                p.normal[j] = p.normal[j] + corr[j];
            }
            p.roots = poly_roots(&p.normal);
        }
        Ok(p)
    }

    /// Transform (P, dP/dx, d²P/dx²) into (R, dR/dr, d²R/dr²).
    pub(crate) fn radial(&self, x: C, v: State) -> State {
        let aa = real(-self.s) - I * (self.epsilon + self.tau) / 2.;
        let bb = I * (self.epsilon - self.tau) / 2.;
        let f = phase(I * self.epsilon * self.kappa, aa, bb, x);
        let ld = I * self.epsilon * self.kappa + aa / x - bb / (O - x);
        let l2 = -aa / (x * x) - bb / ((O - x) * (O - x));
        [
            f * v[0],
            -f * (v[1] + ld * v[0]) / (2. * self.kappa),
            f * (v[2] + ld * v[1] * 2. + (ld * ld + l2) * v[0]) / (4. * self.kappa * self.kappa),
        ]
    }

    /// Taylor coefficients at an ordinary point, initialized by P=y and P'=d.
    pub(crate) fn ordinary(&self, x: C, y: C, d: C, n: usize) -> Vec<C> {
        let aa = [x * (O - x), O - x * 2., -O];
        let bb = [
            self.b[0] + self.b[1] * x + self.b[2] * x * x,
            self.b[1] + self.b[2] * x * 2.,
            self.b[2],
        ];
        let cc = [self.c[0] + self.c[1] * x, self.c[1]];
        ordinary_series(aa, bb, cc, y, d, n)
    }

    pub(crate) fn radial_polynomials(&self) -> (Vec<C>, Vec<C>, Vec<C>) {
        let d = [real(self.a * self.a), real(-2.), O];
        let k = [
            self.omega * (self.a * self.a) - self.m as f64 * self.a,
            Z,
            self.omega,
        ];
        let a = poly_mul(&d, &d);
        let b = poly_mul(&[real(-1.), O], &d)
            .iter()
            .map(|z| *z * (2. * (self.s + 1.)))
            .collect::<Vec<_>>();
        let mut c = poly_mul(&k, &k);
        let ld = poly_mul(&[self.lambda, -I * self.omega * (4. * self.s)], &d);
        let rk = poly_mul(&[real(-1.), O], &k);
        for j in 0..ld.len() {
            c[j] = c[j] - ld[j];
        }
        for j in 0..rk.len() {
            c[j] = c[j] - I * rk[j] * (2. * self.s);
        }
        (a, b, c)
    }

    pub(crate) fn normal_potential(&self, x: C) -> C {
        scalar_series(&self.normal, x) / (x * x * (O - x) * (O - x))
    }

    /// Convert normal-form X and its x derivatives to the continued P basis.
    pub(crate) fn normal_to_p(&self, x: C, v: State) -> State {
        let q = -(self.s + 1.) / 2.;
        let ee = ((-x).ln() * q + (O - x).ln() * q).exp();
        let le = (O / x - O / (O - x)) * q;
        let lep = (-O / (x * x) - O / ((O - x) * (O - x))) * q;
        let aa = real(-self.s) - I * (self.epsilon + self.tau) / 2.;
        let bb = I * (self.epsilon - self.tau) / 2.;
        let f = phase(I * self.epsilon * self.kappa, aa, bb, x);
        let lt = I * self.epsilon * self.kappa + aa / x - bb / (O - x);
        let ltp = -aa / (x * x) - bb / ((O - x) * (O - x));
        let l = le - lt;
        let g = ee / f;
        [
            g * v[0],
            g * (v[1] + l * v[0]),
            g * (v[2] + l * v[1] * 2. + (l * l + lep - ltp) * v[0]),
        ]
    }

    /// Value-only counterpart for independent CR samples of WKB patches.
    /// The derivative used by CR is still supplied by `normal_to_p`.
    pub(crate) fn normal_to_p_scalar(&self, x: C, value: C) -> C {
        let q = -(self.s + 1.) / 2.;
        let ee = ((-x).ln() * q + (O - x).ln() * q).exp();
        let aa = real(-self.s) - I * (self.epsilon + self.tau) / 2.;
        let bb = I * (self.epsilon - self.tau) / 2.;
        let f = phase(I * self.epsilon * self.kappa, aa, bb, x);
        let g = ee / f;
        g * value
    }

    /// Direct X→R conversion avoids constructing and cancelling a large P phase.
    pub(crate) fn normal_to_radial(&self, x: C, v: State) -> State {
        let q = -(self.s + 1.) / 2.;
        let ee = ((-x).ln() * q + (O - x).ln() * q).exp();
        let l = (O / x - O / (O - x)) * q;
        let lp = (-O / (x * x) - O / ((O - x) * (O - x))) * q;
        [
            ee * v[0],
            -ee * (v[1] + l * v[0]) / (2. * self.kappa),
            ee * (v[2] + l * v[1] * 2. + (l * l + lp) * v[0]) / (4. * self.kappa * self.kappa),
        ]
    }
}
