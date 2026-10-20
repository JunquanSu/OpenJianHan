//! Independent Rust implementation of the Jiang--Han radial recurrences.
//! No calls into Julia or the companion C++ implementation are made.
use std::cell::RefCell;
use std::ffi::{c_char, c_void, CString};
use std::ops::{Add, Div, Mul, Neg, Sub};

#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct C {
    pub re: f64,
    pub im: f64,
}
const Z: C = C { re: 0., im: 0. };
const O: C = C { re: 1., im: 0. };
const I: C = C { re: 0., im: 1. };
const EPS: f64 = f64::EPSILON;
impl C {
    pub const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }
    fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
    fn exp(self) -> Self {
        let (s, c) = self.im.sin_cos();
        let e = self.re.exp();
        Self::new(e * c, e * s)
    }
    fn ln(self) -> Self {
        Self::new(self.abs().ln(), self.im.atan2(self.re))
    }
    fn finite(self) -> bool {
        self.re.is_finite() && self.im.is_finite()
    }
    fn powu(self, n: usize) -> Self {
        let mut a = O;
        for _ in 0..n {
            a = a * self;
        }
        a
    }
    fn sqrt(self) -> Self {
        let r = self.abs();
        if self.re >= 0. {
            let a = ((r + self.re) / 2.).sqrt();
            Self::new(a, self.im / (2. * a))
        } else {
            let b = ((r - self.re) / 2.).sqrt().copysign(self.im);
            Self::new(self.im / (2. * b), b)
        }
    }
}
impl Add for C {
    type Output = Self;
    #[inline]
    fn add(self, b: Self) -> Self {
        Self::new(self.re + b.re, self.im + b.im)
    }
}
impl Sub for C {
    type Output = Self;
    #[inline]
    fn sub(self, b: Self) -> Self {
        Self::new(self.re - b.re, self.im - b.im)
    }
}
impl Neg for C {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Self::new(-self.re, -self.im)
    }
}
impl Mul for C {
    type Output = Self;
    #[inline]
    fn mul(self, b: Self) -> Self {
        Self::new(
            self.re * b.re - self.im * b.im,
            self.re * b.im + self.im * b.re,
        )
    }
}
impl Div for C {
    type Output = Self;
    #[inline]
    fn div(self, b: Self) -> Self {
        if b.re.abs() >= b.im.abs() {
            let r = b.im / b.re;
            let d = b.re + b.im * r;
            Self::new((self.re + self.im * r) / d, (self.im - self.re * r) / d)
        } else {
            let r = b.re / b.im;
            let d = b.im + b.re * r;
            Self::new((self.re * r + self.im) / d, (self.im * r - self.re) / d)
        }
    }
}
impl Mul<f64> for C {
    type Output = Self;
    #[inline]
    fn mul(self, b: f64) -> Self {
        Self::new(self.re * b, self.im * b)
    }
}
impl Div<f64> for C {
    type Output = Self;
    #[inline]
    fn div(self, b: f64) -> Self {
        Self::new(self.re / b, self.im / b)
    }
}
impl Add<f64> for C {
    type Output = Self;
    #[inline]
    fn add(self, b: f64) -> Self {
        Self::new(self.re + b, self.im)
    }
}
impl Sub<f64> for C {
    type Output = Self;
    #[inline]
    fn sub(self, b: f64) -> Self {
        Self::new(self.re - b, self.im)
    }
}
fn real(x: f64) -> C {
    C::new(x, 0.)
}

// Fixed-size double-double phase arithmetic. On Apple ARM long double has only
// 53 significand bits, so relying on a wider C ABI type would be incorrect.
#[derive(Clone, Copy, Debug)]
struct D(f64, f64);
include!("dd_coefficients.rs");
impl D {
    fn new(a: f64, b: f64) -> Self {
        let s = a + b;
        Self(s, b - (s - a))
    }
    fn from(a: f64) -> Self {
        Self(a, 0.)
    }
    fn ln(self) -> Self {
        if !self.0.is_finite() || self.0 <= 0. {
            return D(self.0.ln(), 0.);
        }
        if self.0 < f64::MIN_POSITIVE {
            return (self * D::from(2f64.powi(54))).ln()
                - D(std::f64::consts::LN_2, 2.3190468138462996e-17) * D::from(54.);
        }
        let e = if (self.0 - 1.).abs() < 1. / 256. {
            0
        } else {
            ((self.0.to_bits() >> 52) & 2047) as i32 - 1023
        };
        let m = self * D::from(2f64.powi(-e));
        // Exact binary table centers reduce |y| below 1/512. Seven odd
        // terms then leave less than 1e-40 truncation error.
        let index = ((m.0 - 1.) * 128.).round().clamp(0., 128.) as usize;
        let center = D::from(1. + index as f64 / 128.);
        let y = (m - center) / (m + center);
        let y2 = y * y;
        let count = 7;
        let mut sum = ODD_RECIPROCALS[count - 1];
        for k in (0..count - 1).rev() {
            sum = sum * y2 + ODD_RECIPROCALS[k];
        }
        sum * y * D::from(2.)
            + LOG_CENTERS[index]
            + D(std::f64::consts::LN_2, 2.3190468138462996e-17) * D::from(e as f64)
    }
    fn atan(self) -> Self {
        if self.0 < 0. {
            return -(-self).atan();
        }
        if self.0 > 1. {
            return D(std::f64::consts::FRAC_PI_2, 6.123233995736766e-17)
                - (D::from(1.) / self).atan();
        }
        if self.0 > 0.414213562373095 {
            return D(std::f64::consts::FRAC_PI_4, 3.061616997868383e-17)
                + ((self - D::from(1.)) / (self + D::from(1.))).atan();
        }
        let q = -(self * self);
        let count = if self.0.abs() < 0.01 {
            9
        } else if self.0.abs() < 0.1 {
            18
        } else {
            45
        };
        let mut sum = ODD_RECIPROCALS[count - 1];
        for k in (0..count - 1).rev() {
            sum = sum * q + ODD_RECIPROCALS[k];
        }
        sum * self
    }
}
impl Add for D {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        let s = self.0 + b.0;
        let v = s - self.0;
        let e = (self.0 - (s - v)) + (b.0 - v) + self.1 + b.1;
        D::new(s, e)
    }
}
impl Sub for D {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        self + (-b)
    }
}
impl Neg for D {
    type Output = Self;
    fn neg(self) -> Self {
        Self(-self.0, -self.1)
    }
}
impl Mul for D {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let p = self.0 * b.0;
        let e = self.0.mul_add(b.0, -p) + self.0 * b.1 + self.1 * b.0 + self.1 * b.1;
        D::new(p, e)
    }
}
impl Div for D {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        let q = self.0 / b.0;
        let r = self - b * D::from(q);
        D::new(q, (r.0 + r.1) / b.0)
    }
}
#[derive(Clone, Copy)]
struct DC(D, D);
impl DC {
    fn from(x: C) -> Self {
        Self(D::from(x.re), D::from(x.im))
    }
    fn ln(self) -> Self {
        let r = (self.0 * self.0 + self.1 * self.1).ln() * D::from(0.5);
        let mut angle = if self.0 .0 != 0. {
            (self.1 / self.0).atan()
        } else {
            D(std::f64::consts::FRAC_PI_2, 6.123233995736766e-17) * D::from(self.1 .0.signum())
        };
        if self.0 .0 < 0. {
            angle = angle
                + D(std::f64::consts::PI, 1.2246467991473532e-16)
                    * D::from(if self.1 .0 < 0. { -1. } else { 1. });
        }
        Self(r, angle)
    }
    fn exp(self) -> C {
        C::new(self.0 .0, self.1 .0).exp() * C::new(self.0 .1, self.1 .1).exp()
    }
}
impl Add for DC {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self(self.0 + b.0, self.1 + b.1)
    }
}
impl Sub for DC {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self(self.0 - b.0, self.1 - b.1)
    }
}
impl Neg for DC {
    type Output = Self;
    fn neg(self) -> Self {
        Self(-self.0, -self.1)
    }
}
impl Mul for DC {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self(self.0 * b.0 - self.1 * b.1, self.0 * b.1 + self.1 * b.0)
    }
}
fn phase(sig: C, rho: C, eta: C, x: C) -> C {
    let real_axis = x.im == 0. && x.re < 0.;
    let a = sig * x;
    let b = rho
        * if real_axis {
            real((-x.re).ln())
        } else {
            (-x).ln()
        };
    let c = eta
        * if real_axis {
            real((1. - x.re).ln())
        } else {
            (O - x).ln()
        };
    if a.abs().max(b.abs()).max(c.abs()) > 128. {
        if real_axis {
            let lx = D::from(-x.re).ln();
            let lm = (D::from(1.) - D::from(x.re)).ln();
            let rr = D::from(sig.re) * D::from(x.re) + D::from(rho.re) * lx + D::from(eta.re) * lm;
            let ii = D::from(sig.im) * D::from(x.re) + D::from(rho.im) * lx + D::from(eta.im) * lm;
            return DC(rr, ii).exp();
        }
        let z = DC::from(x);
        (DC::from(sig) * z + DC::from(rho) * (-z).ln() + DC::from(eta) * (DC::from(O) - z).ln())
            .exp()
    } else {
        (a + b + c).exp()
    }
}
type State = [C; 3];
fn series(a: &[C], z: C) -> State {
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
fn scalar_series(a: &[C], z: C) -> C {
    a.iter().rev().fold(Z, |v, &a| v * z + a)
}
fn combine(a: State, b: State, c: C, d: C) -> State {
    [
        a[0] * c + b[0] * d,
        a[1] * c + b[1] * d,
        a[2] * c + b[2] * d,
    ]
}

#[derive(Clone)]
struct Mode {
    s: f64,
    m: i32,
    a: f64,
    w: C,
    lambda: C,
    k: f64,
    e: C,
    t: C,
    b: [C; 3],
    c: [C; 2],
    norm: [C; 4],
    normal: Vec<C>,
    roots: Vec<C>,
}
impl Mode {
    fn new(s: i32, l: i32, m: i32, a: f64, w: C, lambda: C) -> Result<Self, String> {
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
            w,
            lambda,
            k,
            e,
            t,
            b,
            c,
            norm,
            normal: Vec::new(),
            roots: Vec::new(),
        };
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
        if w.abs() >= 5. {
            p.roots = poly_roots(&p.normal);
        }
        Ok(p)
    }
    fn radial(&self, x: C, v: State) -> State {
        let aa = real(-self.s) - I * (self.e + self.t) / 2.;
        let bb = I * (self.e - self.t) / 2.;
        let f = phase(I * self.e * self.k, aa, bb, x);
        let ld = I * self.e * self.k + aa / x - bb / (O - x);
        let l2 = -aa / (x * x) - bb / ((O - x) * (O - x));
        [
            f * v[0],
            -f * (v[1] + ld * v[0]) / (2. * self.k),
            f * (v[2] + ld * v[1] * 2. + (ld * ld + l2) * v[0]) / (4. * self.k * self.k),
        ]
    }
    fn ordinary(&self, x: C, y: C, d: C, n: usize) -> Vec<C> {
        let aa = [x * (O - x), O - x * 2., -O];
        let bb = [
            self.b[0] + self.b[1] * x + self.b[2] * x * x,
            self.b[1] + self.b[2] * x * 2.,
            self.b[2],
        ];
        let cc = [self.c[0] + self.c[1] * x, self.c[1]];
        ode_series(&aa, &bb, &cc, y, d, n)
    }
    fn radial_polynomials(&self) -> (Vec<C>, Vec<C>, Vec<C>) {
        let d = [real(self.a * self.a), real(-2.), O];
        let k = [
            self.w * (self.a * self.a) - self.m as f64 * self.a,
            Z,
            self.w,
        ];
        let a = poly_mul(&d, &d);
        let b = poly_mul(&[real(-1.), O], &d)
            .iter()
            .map(|z| *z * (2. * (self.s + 1.)))
            .collect::<Vec<_>>();
        let mut c = poly_mul(&k, &k);
        let ld = poly_mul(&[self.lambda, -I * self.w * (4. * self.s)], &d);
        let rk = poly_mul(&[real(-1.), O], &k);
        for j in 0..ld.len() {
            c[j] = c[j] - ld[j];
        }
        for j in 0..rk.len() {
            c[j] = c[j] - I * rk[j] * (2. * self.s);
        }
        (a, b, c)
    }
    fn normal_potential(&self, x: C) -> C {
        scalar_series(&self.normal, x) / (x * x * (O - x) * (O - x))
    }
    fn normal_to_p(&self, x: C, v: State) -> State {
        let q = -(self.s + 1.) / 2.;
        let ee = ((-x).ln() * q + (O - x).ln() * q).exp();
        let le = (O / x - O / (O - x)) * q;
        let lep = (-O / (x * x) - O / ((O - x) * (O - x))) * q;
        let aa = real(-self.s) - I * (self.e + self.t) / 2.;
        let bb = I * (self.e - self.t) / 2.;
        let f = phase(I * self.e * self.k, aa, bb, x);
        let lt = I * self.e * self.k + aa / x - bb / (O - x);
        let ltp = -aa / (x * x) - bb / ((O - x) * (O - x));
        let l = le - lt;
        let g = ee / f;
        [
            g * v[0],
            g * (v[1] + l * v[0]),
            g * (v[2] + l * v[1] * 2. + (l * l + lep - ltp) * v[0]),
        ]
    }
    fn normal_to_radial(&self, x: C, v: State) -> State {
        let q = -(self.s + 1.) / 2.;
        let ee = ((-x).ln() * q + (O - x).ln() * q).exp();
        let l = (O / x - O / (O - x)) * q;
        let lp = (-O / (x * x) - O / ((O - x) * (O - x))) * q;
        [
            ee * v[0],
            -ee * (v[1] + l * v[0]) / (2. * self.k),
            ee * (v[2] + l * v[1] * 2. + (l * l + lp) * v[0]) / (4. * self.k * self.k),
        ]
    }
}
fn ode_series(a: &[C], b: &[C], c: &[C], y: C, d: C, n: usize) -> Vec<C> {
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
#[derive(Clone)]
struct Local {
    infinity: bool,
    outgoing: bool,
    a: Vec<C>,
    rho: C,
    sigma: C,
    radius: f64,
    prefix: [usize; 18],
}
impl Local {
    fn value(&self, x: C) -> State {
        let [v, mut d, mut d2] = series(&self.a, if self.infinity { O / x } else { x });
        if self.infinity {
            d2 = d2 / x.powu(4) + d * 2. / x.powu(3);
            d = -d / (x * x);
        }
        let f = phase(self.sigma, self.rho, Z, x);
        let ld = self.sigma + self.rho / x;
        [
            f * v,
            f * (d + ld * v),
            f * (d2 + ld * d * 2. + (ld * ld - self.rho / (x * x)) * v),
        ]
    }
    fn scalar(&self, x: C) -> C {
        phase(self.sigma, self.rho, Z, x)
            * scalar_series(&self.a, if self.infinity { O / x } else { x })
    }
    fn physical(&self, p: &Mode, x: C) -> State {
        if self.infinity && x.im == 0. && x.re < 0. {
            let xr = x.re;
            let bin = (((-xr) / self.radius).log2().floor().max(0.) as usize).min(17);
            let [v, dy, ddy] = series(&self.a[..self.prefix[bin]], real(1. / xr));
            let d = -dy / (xr * xr);
            let d2 = ddy / xr.powi(4) + dy * (2. / xr.powi(3));
            let sig = if self.outgoing {
                -I * p.e * p.k
            } else {
                I * p.e * p.k
            };
            let alpha = if self.outgoing {
                real(-2. * p.s - 1.) + I * p.e
            } else {
                -O - I * p.e
            };
            let eta = I * (p.e - p.t) / 2.;
            let aa = sig * xr;
            let bb = alpha * (-xr).ln();
            let cc = eta * (-1. / xr).ln_1p();
            let f = if aa.abs().max(bb.abs()).max(cc.abs()) > 128. {
                let lx = D::from(-xr).ln();
                let lm = (D::from(1.) - D::from(1.) / D::from(xr)).ln();
                DC(
                    D::from(sig.re) * D::from(xr) + D::from(alpha.re) * lx + D::from(eta.re) * lm,
                    D::from(sig.im) * D::from(xr) + D::from(alpha.im) * lx + D::from(eta.im) * lm,
                )
                .exp()
            } else {
                (aa + bb + cc).exp()
            };
            let l = sig + alpha / xr + eta / (xr * (xr - 1.));
            let lp = -alpha / (xr * xr) - eta * ((2. * xr - 1.) / (xr * xr * (xr - 1.).powi(2)));
            return [
                f * v,
                -f * (d + l * v) / (2. * p.k),
                f * (d2 + l * d * 2. + (l * l + lp) * v) / (4. * p.k * p.k),
            ];
        }
        let [v, mut d, mut d2] = series(&self.a, if self.infinity { O / x } else { x });
        if self.infinity {
            d2 = d2 / x.powu(4) + d * 2. / x.powu(3);
            d = -d / (x * x);
        }
        let aa = self.rho - p.s - I * (p.e + p.t) / 2.;
        let bb = I * (p.e - p.t) / 2.;
        let sig = self.sigma + I * p.e * p.k;
        let f = phase(sig, aa, bb, x);
        let l = sig + aa / x - bb / (O - x);
        let lp = -aa / (x * x) - bb / ((O - x) * (O - x));
        [
            f * v,
            -f * (d + l * v) / (2. * p.k),
            f * (d2 + l * d * 2. + (l * l + lp) * v) / (4. * p.k * p.k),
        ]
    }
}
fn horizon(p: &Mode, out: bool, n: usize, tol: f64) -> Result<Local, String> {
    let rho = if out { O - p.b[0] } else { Z };
    let mut a = vec![Z; n + 1];
    a[0] = O;
    for j in 1..=n {
        let u = rho + (j - 1) as f64;
        let mut v = (-u * (u - O) + p.b[1] * u + p.c[0]) * a[j - 1];
        if j >= 2 {
            v = v + (p.b[2] * (u - O) + p.c[1]) * a[j - 2];
        }
        let den = (rho + j as f64) * (rho + (j - 1) as f64 + p.b[0]);
        if den.abs() == 0. {
            return Err("resonant horizon recurrence".into());
        }
        a[j] = -v / den;
    }
    let mut rad: f64 = 0.6;
    for j in n - 3..=n {
        if a[j].abs() > 0. {
            rad = rad.min((tol / a[j].abs()).powf(1. / j as f64));
        }
    }
    Ok(Local {
        infinity: false,
        outgoing: out,
        a,
        rho,
        sigma: Z,
        radius: 0.8 * rad,
        prefix: [n + 1; 18],
    })
}
fn infinity(p: &Mode, out: bool, tol: f64) -> Result<Local, String> {
    let sigma = if out { -I * p.e * (2. * p.k) } else { Z };
    let rho = if out {
        I * p.e - p.s + I * p.t - 1.
    } else {
        -I * p.e + p.s + I * p.t - 1.
    };
    let b2 = p.b[2] - sigma * 2.;
    let b1 = p.b[1] + sigma * 2. - rho * 2.;
    let b0 = p.b[0] + rho * 2.;
    let c0 = sigma * rho * 2. - rho * (rho - O) + p.b[0] * sigma + p.b[1] * rho + p.c[0];
    let cm = rho * (rho - O + p.b[0]);
    let mut a = vec![Z; 181];
    a[0] = O;
    for j in 1..=180 {
        let mut v = (real(-(((j - 1) * j) as f64)) - b1 * (j - 1) as f64 + c0) * a[j - 1];
        if j >= 2 {
            v = v + (real(((j - 2) * (j - 1)) as f64) - b0 * (j - 2) as f64 + cm) * a[j - 2];
        }
        a[j] = v / (b2 * j as f64);
    }
    let (mut best, mut n) = (f64::INFINITY, 12);
    for j in 12..=180 {
        let mag = a[j].abs();
        if !mag.is_finite() {
            break;
        }
        if mag > 0. {
            let r = ((mag.ln() - tol.ln()) / j as f64).exp();
            if r < best {
                best = r;
                n = j;
            }
        }
    }
    if !best.is_finite() {
        return Err("no finite infinity truncation".into());
    }
    a.truncate(n + 1);
    let mut radius = (1.15 * best).max(2.);
    let mut accepted = false;
    for _ in 0..100 {
        let x = real(-radius);
        let [y, dy, dy2] = series(&a, O / x);
        let d2 = dy2 / x.powu(4) + dy * 2. / x.powu(3);
        let d = -dy / (x * x);
        let ts = [
            x * (O - x) * d2,
            (b0 + b1 * x + b2 * x * x) * d,
            (c0 + cm / x) * y,
        ];
        let err = (ts[0] + ts[1] + ts[2]).abs()
            / ts.iter().map(|z| z.abs()).fold(f64::MIN_POSITIVE, f64::max);
        if err < tol.max(50. * EPS) {
            accepted = true;
            break;
        }
        radius *= 1.1;
    }
    if !accepted {
        return Err("infinity residual did not converge".into());
    }
    let mut prefix = [a.len(); 18];
    for bin in 0..18 {
        let r = radius * 2f64.powi(bin as i32);
        let mut tail = 0.;
        let mut count = a.len();
        for j in (1..a.len()).rev() {
            let next = tail + a[j].abs() * r.powi(-(j as i32)) * (j * (j + 1)) as f64;
            if next > EPS {
                break;
            }
            tail = next;
            count = j;
        }
        prefix[bin] = count;
    }
    Ok(Local {
        infinity: true,
        outgoing: out,
        a,
        rho,
        sigma,
        radius,
        prefix,
    })
}
#[derive(Clone, Copy, Debug, Default)]
struct CR {
    count: usize,
    residual: f64,
    ratio: f64,
}
impl CR {
    fn merge(&mut self, b: Self) {
        self.count += b.count;
        self.residual = self.residual.max(b.residual);
        self.ratio = self.ratio.max(b.ratio);
    }
}
fn spacing(x: f64) -> f64 {
    let a = x.abs();
    if a == 0. {
        f64::from_bits(1)
    } else {
        f64::from_bits(a.to_bits() + 1) - a
    }
}
fn cr_check<F: Fn(C) -> C>(f: F, z: C, radius: f64, der: C) -> Option<CR> {
    let radius = radius.min(z.abs()).min((O - z).abs()) / 4.;
    let f0 = f(z);
    let mut scale = radius;
    if der.abs() > 0. && f0.abs() > 0. {
        scale = scale.min((f0 / der).abs());
    }
    let mut h = (radius / 8.).min(EPS.powf(1. / 7.) * scale);
    let sp = spacing(z.re).max(spacing(z.im));
    h = 4. * sp * (h / (4. * sp)).round();
    if h <= 8. * EPS * z.abs().max(f64::MIN_POSITIVE) {
        return None;
    }
    let stencil = |dir: C| -> (C, f64) {
        let fp = f(z + dir * h);
        let fm = f(z - dir * h);
        let fpp = f(z + dir * (2. * h));
        let fmm = f(z - dir * (2. * h));
        let fph = f(z + dir * (h / 2.));
        let fmh = f(z - dir * (h / 2.));
        let coarse = ((fp - fm) * 8. - (fpp - fmm)) / (12. * h);
        let fine = ((fph - fmh) * 8. - (fp - fm)) / (6. * h);
        (
            (fine * 16. - coarse) / 15.,
            [fp, fm, fpp, fmm, fph, fmh, f0]
                .iter()
                .map(|z| z.abs())
                .fold(0., f64::max),
        )
    };
    let (dx, sx) = stencil(O);
    let (dy, sy) = stencil(I);
    let residual = (dx + I * dy).abs();
    let mag = dx.abs().max(dy.abs()).max(der.abs()).max(f64::MIN_POSITIVE);
    let mismatch = (dx - der).abs().max((dy - I * der).abs());
    let budget = 500. * EPS.powf(0.8) * mag + 64. * EPS * sx.max(sy) / h;
    let ratio = residual.max(mismatch) / budget;
    if !ratio.is_finite() || ratio > 1. {
        None
    } else {
        Some(CR {
            count: 1,
            residual: residual / mag,
            ratio,
        })
    }
}
// The same twelve independent complex samples as cr_check, evaluated together
// so LLVM can vectorize the polynomial arithmetic across sample locations.
// No coefficient identity is substituted for the Cauchy--Riemann stencils.
fn cr_polynomial(a: &[C], center: C, z: C, radius: f64, state: State) -> Option<CR> {
    let radius = radius.min(z.abs()).min((O - z).abs()) / 4.;
    let f0 = state[0];
    let der = state[1];
    let mut scale = radius;
    if der.abs() > 0. && f0.abs() > 0. {
        scale = scale.min((f0 / der).abs());
    }
    let sp = spacing(z.re).max(spacing(z.im));
    let h0 = (radius / 8.).min(EPS.powf(1. / 7.) * scale);
    let h = 4. * sp * (h0 / (4. * sp)).round();
    if h <= 8. * EPS * z.abs().max(f64::MIN_POSITIVE) {
        return None;
    }
    let mut re = [0.; 12];
    let mut im = [0.; 12];
    let mut yr = [0.; 12];
    let mut yi = [0.; 12];
    for (dir, start) in [(O, 0), (I, 6)] {
        for (k, offset) in [1., -1., 2., -2., 0.5, -0.5].iter().enumerate() {
            let t = z + dir * (h * offset) - center;
            re[start + k] = t.re;
            im[start + k] = t.im;
        }
    }
    for &c in a.iter().rev() {
        for j in 0..12 {
            let nr = yr[j] * re[j] - yi[j] * im[j] + c.re;
            yi[j] = yr[j] * im[j] + yi[j] * re[j] + c.im;
            yr[j] = nr;
        }
    }
    let get = |j: usize| C::new(yr[j], yi[j]);
    let stencil = |j: usize| {
        let fp = get(j);
        let fm = get(j + 1);
        let fpp = get(j + 2);
        let fmm = get(j + 3);
        let fph = get(j + 4);
        let fmh = get(j + 5);
        let coarse = ((fp - fm) * 8. - (fpp - fmm)) / (12. * h);
        let fine = ((fph - fmh) * 8. - (fp - fm)) / (6. * h);
        (fine * 16. - coarse) / 15.
    };
    let dx = stencil(0);
    let dy = stencil(6);
    let residual = (dx + I * dy).abs();
    let mag = dx.abs().max(dy.abs()).max(der.abs()).max(f64::MIN_POSITIVE);
    let mismatch = (dx - der).abs().max((dy - I * der).abs());
    let mut value_scale = f0.abs();
    for j in 0..12 {
        value_scale = value_scale.max(get(j).abs());
    }
    let budget = 500. * EPS.powf(0.8) * mag + 64. * EPS * value_scale / h;
    let ratio = residual.max(mismatch) / budget;
    if !ratio.is_finite() || ratio > 1. {
        None
    } else {
        Some(CR {
            count: 1,
            residual: residual / mag,
            ratio,
        })
    }
}
#[derive(Clone)]
struct Patch {
    x: C,
    r: f64,
    a: Vec<C>,
    wkb: Option<Wkb>,
    weights: [C; 2],
}
impl Patch {
    fn value(&self, p: &Mode, x: C) -> State {
        match &self.wkb {
            None => series(&self.a, x - self.x),
            Some(w) => p.normal_to_p(x, w.weighted(x, self.weights, false)),
        }
    }
    fn physical(&self, p: &Mode, x: C) -> State {
        match &self.wkb {
            None => p.radial(x, series(&self.a, x - self.x)),
            Some(w) => p.normal_to_radial(x, w.weighted(x, self.weights, false)),
        }
    }
}
#[derive(Clone)]
struct Wkb {
    x: C,
    beta: C,
    eta: Vec<C>,
    pref: Vec<C>,
    sums: [Vec<C>; 2],
    lower: [Vec<C>; 2],
    radius: f64,
}
impl Wkb {
    fn new(p: &Mode, x: C) -> Self {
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
    fn weighted(&self, x: C, weights: [C; 2], low: bool) -> State {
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
}
fn continue_path(
    p: &Mode,
    mut x: C,
    mut y: State,
    target: C,
    tol: f64,
    n: usize,
) -> Result<(Vec<Patch>, State, CR), String> {
    let mut path = Vec::new();
    let mut report = CR::default();
    for _ in 0..20000 {
        let distance = (target - x).abs();
        if distance <= 8. * EPS * target.abs().max(1.) {
            return Ok((path, y, report));
        }
        let mut h = (target - x) / distance * distance.min(0.4 * x.abs().min((O - x).abs()));
        if p.w.abs() >= 5. && (p.normal_potential(x).sqrt() * h).abs() > 8. {
            let w = Wkb::new(p, x);
            h = h / h.abs() * h.abs().min(w.radius);
            let aa = p.normal_to_p(x, w.weighted(x, [O, Z], false));
            let bb = p.normal_to_p(x, w.weighted(x, [Z, O], false));
            let det = determinant(aa, bb);
            let weights = [
                (y[0] * bb[1] - y[1] * bb[0]) / det,
                (aa[0] * y[1] - aa[1] * y[0]) / det,
            ];
            let trial = p.normal_to_p(x + h, w.weighted(x + h, weights, false));
            let low = p.normal_to_p(x + h, w.weighted(x + h, weights, true));
            let err = (0..3).map(|j| (trial[j] - low[j]).abs()).fold(0., f64::max)
                / trial
                    .iter()
                    .chain(low.iter())
                    .map(|z| z.abs())
                    .fold(f64::MIN_POSITIVE, f64::max);
            let residual = |xx: C, st: State| {
                let ts = [
                    xx * (O - xx) * st[2],
                    scalar_series(&p.b, xx) * st[1],
                    scalar_series(&p.c, xx) * st[0],
                ];
                (ts[0] + ts[1] + ts[2]).abs()
                    / ts.iter().map(|z| z.abs()).fold(f64::MIN_POSITIVE, f64::max)
            };
            if err.is_finite()
                && err < tol
                && residual(x + h, trial) < 10. * tol
                && residual(
                    x + h / 2.,
                    p.normal_to_p(x + h / 2., w.weighted(x + h / 2., weights, false)),
                ) < 10. * tol
            {
                let mid = x + h / 2.;
                let off =
                    (h.abs() / 16.).min(1. / (1. + (p.e * p.k).abs() + p.t.abs() / mid.abs()));
                let z = mid + I * h / h.abs() * off;
                let state = p.normal_to_p(z, w.weighted(z, weights, false));
                if let Some(cr) = cr_check(
                    |t| p.normal_to_p(t, w.weighted(t, weights, false))[0],
                    z,
                    h.abs() / 4.,
                    state[1],
                ) {
                    report.merge(cr);
                    path.push(Patch {
                        x,
                        r: h.abs(),
                        a: Vec::new(),
                        wkb: Some(w),
                        weights,
                    });
                    x = x + h;
                    y = trial;
                    continue;
                }
            }
        }
        let a = p.ordinary(x, y[0], y[1], n);
        let mut found = None;
        for _ in 0..100 {
            let trial = series(&a, h);
            let scale = trial[0]
                .abs()
                .max((h * trial[1]).abs())
                .max(y[0].abs())
                .max(EPS * y[1].abs());
            let tail = (n - 3..=n)
                .map(|j| (a[j] * h.powu(j)).abs() * j as f64)
                .sum::<f64>();
            if tail.is_finite() && tail <= tol * scale && trial.iter().all(|z| z.finite()) {
                let mid = x + h / 2.;
                let off =
                    (h.abs() / 16.).min(1. / (1. + (p.e * p.k).abs() + p.t.abs() / mid.abs()));
                let z = mid + I * h / h.abs() * off;
                let state = series(&a, z - x);
                if let Some(cr) = cr_polynomial(&a, x, z, h.abs() / 4., state) {
                    found = Some((trial, cr));
                    break;
                }
            }
            h = h / 2.;
            if h.abs() <= EPS * x.abs().max(1.) {
                return Err(format!("Taylor/CR step underflow at {},{}", x.re, x.im));
            }
        }
        let (trial, cr) = found.ok_or("Taylor/CR tolerance failure")?;
        report.merge(cr);
        path.push(Patch {
            x,
            r: h.abs(),
            a,
            wkb: None,
            weights: [Z, Z],
        });
        x = x + h;
        y = trial;
    }
    Err("continuation exceeded 20000 patches".into())
}
fn determinant(a: State, b: State) -> C {
    a[0] * b[1] - a[1] * b[0]
}

struct RealIndex {
    bounds: Vec<f64>,
    points: Vec<usize>,
    intervals: Vec<usize>,
}
impl RealIndex {
    fn new(path: &[Patch]) -> Self {
        let mut out = Self {
            bounds: Vec::new(),
            points: Vec::new(),
            intervals: Vec::new(),
        };
        if path.iter().any(|p| p.x.im != 0.) {
            return out;
        }
        let mut events = Vec::new();
        for (j, p) in path.iter().enumerate() {
            events.push(((p.x.re - p.r).next_down(), j, true));
            events.push(((p.x.re + p.r).next_up(), j, false));
        }
        events.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut active = std::collections::BTreeSet::new();
        let mut j = 0;
        while j < events.len() {
            let mut k = j;
            while k + 1 < events.len() && events[k + 1].0 == events[j].0 {
                k += 1;
            }
            for event in &events[j..=k] {
                if event.2 {
                    active.insert(event.1);
                }
            }
            out.bounds.push(events[j].0);
            out.points
                .push(active.first().copied().unwrap_or(usize::MAX));
            for event in &events[j..=k] {
                if !event.2 {
                    active.remove(&event.1);
                }
            }
            out.intervals
                .push(active.first().copied().unwrap_or(usize::MAX));
            j = k + 1;
        }
        out
    }
    fn get(&self, x: f64) -> usize {
        let k = self.bounds.partition_point(|&b| b <= x);
        if k == 0 {
            usize::MAX
        } else if self.bounds[k - 1] == x {
            self.points[k - 1]
        } else {
            self.intervals[k - 1]
        }
    }
}
pub struct Solution {
    p: Mode,
    locals: [Local; 4],
    paths: [Vec<Patch>; 4],
    seeds: [(C, State); 4],
    co: [C; 4],
    condition: [f64; 4],
    tol: f64,
    order: usize,
    cr: CR,
    indices: [RealIndex; 4],
}
impl Solution {
    pub fn create(
        s: i32,
        l: i32,
        m: i32,
        a: f64,
        w: C,
        lambda: C,
        tol: f64,
        order: usize,
    ) -> Result<Self, String> {
        if !tol.is_finite() || tol < 10. * EPS || tol >= 1. || order < 12 || order > 256 {
            return Err("requires 10eps <= tolerance < 1 and 12 <= order <= 256".into());
        }
        let p = Mode::new(s, l, m, a, w, lambda)?;
        let lt = (tol / 100.).max(10. * EPS);
        let locals = [
            horizon(&p, false, order, lt)?,
            horizon(&p, true, order, lt)?,
            infinity(&p, false, lt)?,
            infinity(&p, true, lt)?,
        ];
        let mut paths: [Vec<Patch>; 4] = std::array::from_fn(|_| Vec::new());
        let mut seeds = [(Z, [Z; 3]); 4];
        let mut states = [[Z; 3]; 4];
        let mut cr = CR::default();
        for j in 0..4 {
            let mut x = real(-locals[j].radius);
            if j >= 2 && w.im != 0. {
                let angle = w.im.atan2(w.re.abs());
                x = x * (-I * (w.re.signum() * angle)).exp();
            }
            let mut v = locals[j].value(x);
            let mut check = None;
            for _ in 0..25 {
                check = cr_check(
                    |z| locals[j].scalar(z),
                    x,
                    x.abs().min((O - x).abs()) / 2.,
                    v[1],
                );
                if check.is_some() {
                    break;
                }
                x = x * if j < 2 { 0.8 } else { 1.2 };
                v = locals[j].value(x);
            }
            cr.merge(check.ok_or_else(|| format!("boundary {} failed Cauchy-Riemann check", j))?);
            if !v.iter().all(|z| z.finite()) {
                return Err("boundary overflow".into());
            }
            seeds[j] = (x, v);
            let (path, state, report) = continue_path(&p, x, v, -O, lt, order)?;
            paths[j] = path;
            states[j] = state;
            cr.merge(report);
        }
        let factor = phase(
            I * p.e * (2. * p.k),
            real(1. - p.s) - I * p.t - I * p.e,
            real(p.s + 1.) - I * p.t + I * p.e,
            -O,
        );
        let wh = -(real(p.s) + I * (p.e + p.t));
        let wi = -I * p.e * (2. * p.k);
        let co = [
            factor * determinant(states[0], states[3]) / wi,
            -factor * determinant(states[0], states[2]) / wi,
            factor * determinant(states[3], states[1]) / wh,
            -factor * determinant(states[3], states[0]) / wh,
        ];
        let cond = |a: State, b: State| {
            ((a[0] * b[1]).abs() + (a[1] * b[0]).abs())
                / determinant(a, b).abs().max(f64::MIN_POSITIVE)
        };
        let condition = [
            cond(states[0], states[3]),
            cond(states[0], states[2]),
            cond(states[3], states[1]),
            cond(states[3], states[0]),
        ];
        if !co.iter().all(|z| z.finite()) {
            return Err("nonfinite matching coefficients".into());
        }
        let far = seeds[2].0.re.min(seeds[3].0.re).min(-1.);
        let near = seeds[0].0.re.max(seeds[1].0.re).max(-1.);
        for (j, dest) in [(0, far), (3, near)] {
            let (path, _, report) = continue_path(&p, -O, states[j], real(dest), lt, order)?;
            paths[j].extend(path);
            cr.merge(report);
        }
        let indices = std::array::from_fn(|j| RealIndex::new(&paths[j]));
        Ok(Self {
            p,
            locals,
            paths,
            seeds,
            co,
            condition,
            tol,
            order,
            cr,
            indices,
        })
    }
    fn basis(&self, j: usize, x: C) -> Result<State, String> {
        let loc = &self.locals[j];
        if (j < 2 && x.abs() <= loc.radius) || (j >= 2 && x.abs() >= loc.radius) {
            return Ok(loc.value(x));
        }
        for patch in &self.paths[j] {
            if (x - patch.x).abs() <= patch.r * (1. + 8. * EPS) {
                return Ok(patch.value(&self.p, x));
            }
        }
        let (mut anchor, mut state) = self.seeds[j];
        let mut dist = (anchor - x).abs();
        for patch in &self.paths[j] {
            let d = (patch.x - x).abs();
            if d < dist {
                anchor = patch.x;
                state = patch.value(&self.p, anchor);
                dist = d;
            }
        }
        let (_, out, _) = continue_path(
            &self.p,
            anchor,
            state,
            x,
            (self.tol / 100.).max(10. * EPS),
            self.order,
        )?;
        Ok(out)
    }
    fn pvalue(&self, branch: usize, x: C) -> Result<State, String> {
        let j = if branch == 0 { 0 } else { 3 };
        for patch in &self.paths[j] {
            if (x - patch.x).abs() <= patch.r {
                return Ok(patch.value(&self.p, x));
            }
        }
        if (branch == 0 && x.re >= -1.) || (branch == 1 && x.re <= -1.) {
            return self.basis(j, x);
        }
        let (a, b, c, d) = if branch == 0 {
            (self.basis(2, x)?, self.basis(3, x)?, self.co[0], self.co[1])
        } else {
            (self.basis(0, x)?, self.basis(1, x)?, self.co[2], self.co[3])
        };
        let v = combine(a, b, c, d);
        if (c * a[0]).abs() + (d * b[0]).abs() > 50. * v[0].abs() {
            self.basis(j, x)
        } else {
            Ok(v)
        }
    }
    pub fn evaluate(&self, r: f64, unit: bool) -> Result<[C; 6], String> {
        if !r.is_finite() || r <= 1. + self.p.k {
            return Err("evaluation requires finite r > rplus".into());
        }
        let x = real((1. + self.p.k - r) / (2. * self.p.k));
        let physical = |branch: usize| -> Result<State, String> {
            let j = if branch == 0 { 0 } else { 3 };
            let index = &self.indices[j];
            if index.bounds.is_empty() {
                for patch in &self.paths[j] {
                    if (x - patch.x).abs() <= patch.r {
                        return Ok(patch.physical(&self.p, x));
                    }
                }
            } else {
                let k = index.get(x.re);
                if k != usize::MAX {
                    let patch = &self.paths[j][k];
                    if (x - patch.x).abs() <= patch.r {
                        return Ok(patch.physical(&self.p, x));
                    }
                }
            }
            if (branch == 0 && x.re >= -1. && x.abs() <= self.locals[0].radius)
                || (branch == 1 && x.re <= -1. && x.abs() >= self.locals[3].radius)
            {
                return Ok(self.locals[j].physical(&self.p, x));
            }
            Ok(self.p.radial(x, self.pvalue(branch, x)?))
        };
        let mut b = physical(1)?;
        let index = &self.indices[0];
        let cached_in = if index.bounds.is_empty() {
            self.paths[0]
                .iter()
                .any(|patch| (x - patch.x).abs() <= patch.r)
        } else {
            let k = index.get(x.re);
            k != usize::MAX && (x - self.paths[0][k].x).abs() <= self.paths[0][k].r
        };
        let mut a = if !cached_in
            && x.re <= -1.
            && -x.re >= self.locals[2].radius.max(self.locals[3].radius)
        {
            let incoming = self.locals[2].physical(&self.p, x);
            let trial = combine(incoming, b, self.co[0], self.co[1]);
            if (self.co[0] * incoming[0]).abs() + (self.co[1] * b[0]).abs() > 50. * trial[0].abs() {
                physical(0)?
            } else {
                trial
            }
        } else {
            physical(0)?
        };
        if unit {
            for z in &mut a {
                *z = *z / self.p.norm[0];
            }
            for z in &mut b {
                *z = *z / self.p.norm[3];
            }
        }
        let out = [a[0], a[1], a[2], b[0], b[1], b[2]];
        if out.iter().all(|z| z.finite()) {
            Ok(out)
        } else {
            Err("radial evaluation overflow".into())
        }
    }
    pub fn amplitudes(&self, unit: bool) -> [C; 6] {
        let n = self.p.norm;
        let mut a = [
            self.co[0] * n[2],
            self.co[1] * n[3],
            n[0],
            self.co[3] * n[1],
            self.co[2] * n[0],
            n[3],
        ];
        if unit {
            for j in 0..2 {
                a[j] = a[j] / n[0];
            }
            for j in 3..5 {
                a[j] = a[j] / n[3];
            }
            a[2] = O;
            a[5] = O;
        }
        a
    }
    pub fn diagnostics(&self) -> [f64; 6] {
        let all = self.paths.iter().flatten();
        let nw = all.clone().filter(|p| p.wkb.is_some()).count();
        [
            self.cr.count as f64,
            self.cr.residual,
            self.cr.ratio,
            (all.count() - nw) as f64,
            nw as f64,
            500. * EPS.powf(0.8),
        ]
    }
    pub fn boundary_determinant(&self, rho_h: C, rho_i: C) -> Result<C, String> {
        if !rho_h.finite() || !rho_i.finite() {
            return Err("reflection coefficients must be finite".into());
        }
        let a = self.basis(0, -O)?;
        let b = self.basis(1, -O)?;
        let c = self.basis(2, -O)?;
        let d = self.basis(3, -O)?;
        let left = combine(a, b, O / self.p.norm[0], rho_h / self.p.norm[1]);
        let right = combine(d, c, O / self.p.norm[3], rho_i / self.p.norm[2]);
        let p = &self.p;
        let factor = phase(
            I * p.e * (2. * p.k),
            real(1. - p.s) - I * p.t - I * p.e,
            real(p.s + 1.) - I * p.t + I * p.e,
            -O,
        );
        Ok(factor * determinant(left, right))
    }
    pub fn derivatives(
        &self,
        branch: usize,
        r: f64,
        n: usize,
        unit: bool,
    ) -> Result<Vec<C>, String> {
        if branch > 1 || n > 128 {
            return Err("requires branch 0/1 and derivative order <=128".into());
        }
        let v = self.evaluate(r, unit)?;
        let st = &v[3 * branch..3 * branch + 3];
        if n <= 2 {
            return Ok(st[..=n].to_vec());
        }
        let p = &self.p;
        let d = [real(p.a * p.a), real(-2.), O];
        let k = [p.w * (p.a * p.a) - p.m as f64 * p.a, Z, p.w];
        let a = poly_mul(&d, &d);
        let b = poly_mul(&[real(-1.), O], &d)
            .iter()
            .map(|z| *z * (2. * (p.s + 1.)))
            .collect::<Vec<_>>();
        let mut c = poly_mul(&k, &k);
        let ld = poly_mul(&[p.lambda, -I * p.w * (4. * p.s)], &d);
        let rk = poly_mul(&[real(-1.), O], &k);
        for j in 0..ld.len() {
            c[j] = c[j] - ld[j];
        }
        for j in 0..rk.len() {
            c[j] = c[j] - I * rk[j] * (2. * p.s);
        }
        let mut out = ode_series(
            &poly_shift(&a, real(r)),
            &poly_shift(&b, real(r)),
            &poly_shift(&c, real(r)),
            st[0],
            st[1],
            n,
        );
        let mut fac = 1.;
        for j in 1..=n {
            fac *= j as f64;
            out[j] = out[j] * fac;
        }
        if out.iter().all(|z| z.finite()) {
            Ok(out)
        } else {
            Err("higher derivative overflow".into())
        }
    }
}
fn poly_mul(a: &[C], b: &[C]) -> Vec<C> {
    let mut c = vec![Z; a.len() + b.len() - 1];
    for (j, &bj) in b.iter().enumerate() {
        for (i, &ai) in a.iter().enumerate() {
            c[i + j] = c[i + j] + ai * bj;
        }
    }
    c
}
fn poly_shift(a: &[C], x: C) -> Vec<C> {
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
fn poly_add(a: &[C], b: &[C]) -> Vec<C> {
    let mut c = vec![Z; a.len().max(b.len())];
    for (j, &v) in a.iter().enumerate() {
        c[j] = c[j] + v;
    }
    for (j, &v) in b.iter().enumerate() {
        c[j] = c[j] + v;
    }
    c
}
fn poly_scale(a: &[C], b: f64) -> Vec<C> {
    a.iter().map(|&z| z * b).collect()
}
fn poly_mul_n(a: &[C], b: &[C], n: usize) -> Vec<C> {
    let mut c = vec![Z; n + 1];
    for (j, &bj) in b.iter().take(n + 1).enumerate() {
        for (i, &ai) in a.iter().take(n - j + 1).enumerate() {
            c[i + j] = c[i + j] + ai * bj;
        }
    }
    c
}
fn poly_div(a: &[C], b: &[C], n: usize) -> Vec<C> {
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
fn poly_der(a: &[C]) -> Vec<C> {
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
fn poly_int(a: &[C]) -> Vec<C> {
    let mut c = vec![Z];
    c.extend(a.iter().enumerate().map(|(j, &v)| v / (j + 1) as f64));
    c
}
fn poly_pow(a: &[C], p: f64, n: usize) -> Vec<C> {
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
fn poly_roots(a: &[C]) -> Vec<C> {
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

#[cfg_attr(target_os = "macos", link(name = "Accelerate", kind = "framework"))]
#[cfg_attr(not(target_os = "macos"), link(name = "lapack"))]
extern "C" {
    fn dsyevr_(
        job: *const c_char,
        range: *const c_char,
        uplo: *const c_char,
        n: *const i32,
        a: *mut f64,
        lda: *const i32,
        vl: *const f64,
        vu: *const f64,
        il: *const i32,
        iu: *const i32,
        abstol: *const f64,
        m: *mut i32,
        w: *mut f64,
        z: *mut f64,
        ldz: *const i32,
        isuppz: *mut i32,
        work: *mut f64,
        lwork: *const i32,
        iwork: *mut i32,
        liwork: *const i32,
        info: *mut i32,
    );
    fn zgeev_(
        jobvl: *const c_char,
        jobvr: *const c_char,
        n: *const i32,
        a: *mut C,
        lda: *const i32,
        w: *mut C,
        vl: *mut C,
        ldvl: *const i32,
        vr: *mut C,
        ldvr: *const i32,
        work: *mut C,
        lwork: *const i32,
        rwork: *mut f64,
        info: *mut i32,
    );
}
fn angular_matrix(s: i32, m: i32, c: C, lmax: i32) -> Vec<C> {
    let j0 = s.abs().max(m.abs());
    let n = (lmax - j0 + 1) as usize;
    let mut diag = vec![0.; n + 1];
    let mut off = vec![0.; n];
    for i in 0..=n {
        let j = (j0 + i as i32) as f64;
        diag[i] = if j == 0. {
            0.
        } else {
            -(m * s) as f64 / (j * (j + 1.))
        };
        if i < n {
            let k = j + 1.;
            off[i] = ((k * k - (m * m) as f64) * (k * k - (s * s) as f64)
                / (k * k * (4. * k * k - 1.)))
                .sqrt();
        }
    }
    let mut h = vec![Z; n * n];
    for i in 0..n {
        let j = (j0 + i as i32) as f64;
        let d = diag[i];
        let lower = if i == 0 { 0. } else { off[i - 1] * off[i - 1] };
        h[i + i * n] = real(j * (j + 1.) - (s * (s + 1)) as f64) + c * (2. * s as f64 * d)
            - c * c * (d * d + lower + off[i] * off[i]);
        if i + 1 < n {
            let v = (c * (2. * s as f64) - c * c * (d + diag[i + 1])) * off[i];
            h[i + (i + 1) * n] = v;
            h[i + 1 + i * n] = v;
        }
        if i + 2 < n {
            let v = -c * c * (off[i] * off[i + 1]);
            h[i + (i + 2) * n] = v;
            h[i + 2 + i * n] = v;
        }
    }
    h
}
fn angular_pair(s: i32, l: i32, m: i32, c: C, lmax: i32) -> Result<(C, Vec<C>), String> {
    let j0 = s.abs().max(m.abs());
    let nn = lmax - j0 + 1;
    let n = nn as usize;
    let index = l - j0 + 1;
    if c.im == 0. {
        let mut a: Vec<f64> = angular_matrix(s, m, c, lmax).iter().map(|z| z.re).collect();
        let (mut count, mut info) = (0, 0);
        let mut vals = vec![0.; n];
        let mut vecs = vec![0.; n];
        let mut support = vec![0; 2];
        let (mut work, mut iw) = (vec![0.], vec![0]);
        let query = -1;
        unsafe {
            dsyevr_(
                b"V".as_ptr() as *const c_char,
                b"I".as_ptr() as *const c_char,
                b"U".as_ptr() as *const c_char,
                &nn,
                a.as_mut_ptr(),
                &nn,
                &0.,
                &0.,
                &index,
                &index,
                &0.,
                &mut count,
                vals.as_mut_ptr(),
                vecs.as_mut_ptr(),
                &nn,
                support.as_mut_ptr(),
                work.as_mut_ptr(),
                &query,
                iw.as_mut_ptr(),
                &query,
                &mut info,
            );
        }
        if info != 0 {
            return Err(format!("LAPACK dsyevr workspace failure {info}"));
        }
        let lw = work[0] as i32;
        let liw = iw[0];
        work.resize(lw as usize, 0.);
        iw.resize(liw as usize, 0);
        unsafe {
            dsyevr_(
                b"V".as_ptr() as *const c_char,
                b"I".as_ptr() as *const c_char,
                b"U".as_ptr() as *const c_char,
                &nn,
                a.as_mut_ptr(),
                &nn,
                &0.,
                &0.,
                &index,
                &index,
                &0.,
                &mut count,
                vals.as_mut_ptr(),
                vecs.as_mut_ptr(),
                &nn,
                support.as_mut_ptr(),
                work.as_mut_ptr(),
                &lw,
                iw.as_mut_ptr(),
                &liw,
                &mut info,
            );
        }
        if info != 0 || count != 1 {
            return Err(format!("LAPACK dsyevr eigenpair failure {info}"));
        }
        Ok((real(vals[0]), vecs.into_iter().map(real).collect()))
    } else {
        let mut prior = vec![Z; n];
        prior[(index - 1) as usize] = O;
        let steps = (4. * c.abs()).ceil().max(1.) as usize;
        let mut val = Z;
        for step in 1..=steps {
            let mut a = angular_matrix(s, m, c * (step as f64 / steps as f64), lmax);
            let mut vals = vec![Z; n];
            let mut vectors = vec![Z; n * n];
            let mut vl = vec![Z];
            let mut work = vec![Z];
            let mut rw = vec![0.; 2 * n];
            let mut info = 0;
            let query = -1;
            unsafe {
                zgeev_(
                    b"N".as_ptr() as *const c_char,
                    b"V".as_ptr() as *const c_char,
                    &nn,
                    a.as_mut_ptr(),
                    &nn,
                    vals.as_mut_ptr(),
                    vl.as_mut_ptr(),
                    &1,
                    vectors.as_mut_ptr(),
                    &nn,
                    work.as_mut_ptr(),
                    &query,
                    rw.as_mut_ptr(),
                    &mut info,
                );
            }
            if info != 0 {
                return Err(format!("LAPACK zgeev workspace failure {info}"));
            }
            let lw = work[0].re as i32;
            work.resize(lw as usize, Z);
            unsafe {
                zgeev_(
                    b"N".as_ptr() as *const c_char,
                    b"V".as_ptr() as *const c_char,
                    &nn,
                    a.as_mut_ptr(),
                    &nn,
                    vals.as_mut_ptr(),
                    vl.as_mut_ptr(),
                    &1,
                    vectors.as_mut_ptr(),
                    &nn,
                    work.as_mut_ptr(),
                    &lw,
                    rw.as_mut_ptr(),
                    &mut info,
                );
            }
            if info != 0 {
                return Err(format!("LAPACK zgeev eigenpair failure {info}"));
            }
            let (mut best, mut which) = (0., 0);
            for j in 0..n {
                let mut overlap = Z;
                for i in 0..n {
                    let z = vectors[i + j * n];
                    overlap = overlap + C::new(z.re, -z.im) * prior[i];
                }
                if overlap.abs() > best {
                    best = overlap.abs();
                    which = j;
                }
            }
            prior.copy_from_slice(&vectors[which * n..(which + 1) * n]);
            val = vals[which];
        }
        Ok((val, prior))
    }
}
pub fn separation_constant(s: i32, l: i32, m: i32, c: C, tol: f64) -> Result<C, String> {
    if l < s.abs().max(m.abs()) || !c.finite() || !tol.is_finite() || tol <= 0. {
        return Err("invalid angular indices, c or tolerance".into());
    }
    let mut lmax = (l + 12).max(s.abs().max(m.abs()) + (2. * c.abs()).ceil() as i32 + 12);
    let mut previous: Option<C> = None;
    while lmax <= 512 {
        let (a, v) = angular_pair(s, l, m, c, lmax)?;
        let tail = v
            .iter()
            .rev()
            .take(4)
            .map(|z| z.abs().powi(2))
            .sum::<f64>()
            .sqrt();
        if let Some(old) = previous {
            if tail < tol && (a - old).abs() / a.abs().max(1.) < tol {
                return Ok(a + c * c - c * (2. * m as f64));
            }
        }
        previous = Some(a);
        lmax += 8;
    }
    Err("angular spectral truncation exceeded degree 512".into())
}

thread_local! {static ERROR: RefCell<CString> = RefCell::new(CString::new("").unwrap());}
fn error(s: String) {
    ERROR.with(|x| *x.borrow_mut() = CString::new(s.replace('\0', " ")).unwrap());
}
fn ffi<F: FnOnce() -> Result<(), String>>(f: F) -> i32 {
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)) {
        Ok(Ok(())) => 0,
        Ok(Err(s)) => {
            error(s);
            1
        }
        Err(_) => {
            error("Rust panic caught at FFI boundary".into());
            2
        }
    }
}
unsafe fn handle<'a>(p: *const c_void) -> Result<&'a Solution, String> {
    if p.is_null() {
        Err("null solution handle".into())
    } else {
        Ok(&*(p as *const Solution))
    }
}
unsafe fn write_complex(out: *mut f64, v: &[C]) -> Result<(), String> {
    if out.is_null() {
        return Err("null output pointer".into());
    }
    for (j, z) in v.iter().enumerate() {
        *out.add(2 * j) = z.re;
        *out.add(2 * j + 1) = z.im;
    }
    Ok(())
}
#[no_mangle]
pub extern "C" fn jh_create(
    s: i32,
    l: i32,
    m: i32,
    a: f64,
    wr: f64,
    wi: f64,
    lr: f64,
    li: f64,
    tol: f64,
    n: i32,
) -> *mut c_void {
    let result = std::panic::catch_unwind(|| {
        Solution::create(
            s,
            l,
            m,
            a,
            C::new(wr, wi),
            C::new(lr, li),
            tol,
            n.max(0) as usize,
        )
    });
    match result {
        Ok(Ok(sol)) => Box::into_raw(Box::new(sol)) as *mut c_void,
        Ok(Err(s)) => {
            error(s);
            std::ptr::null_mut()
        }
        Err(_) => {
            error("Rust panic caught during create".into());
            std::ptr::null_mut()
        }
    }
}
#[no_mangle]
pub unsafe extern "C" fn jh_destroy(p: *mut c_void) {
    if !p.is_null() {
        drop(Box::from_raw(p as *mut Solution));
    }
}
#[no_mangle]
pub extern "C" fn jh_last_error() -> *const c_char {
    ERROR.with(|x| x.borrow().as_ptr())
}
#[no_mangle]
pub unsafe extern "C" fn jh_eval(p: *const c_void, r: f64, unit: i32, out: *mut f64) -> i32 {
    ffi(|| {
        if unit != 0 && unit != 1 {
            return Err("unit must be 0 or 1".into());
        }
        write_complex(out, &handle(p)?.evaluate(r, unit == 1)?)
    })
}
#[no_mangle]
pub unsafe extern "C" fn jh_eval_batch(
    p: *const c_void,
    r: *const f64,
    n: usize,
    unit: i32,
    out: *mut f64,
) -> i32 {
    ffi(|| {
        if (r.is_null() || out.is_null()) && n > 0 {
            return Err("null batch pointer".into());
        }
        if unit != 0 && unit != 1 {
            return Err("unit must be 0 or 1".into());
        }
        let sol = handle(p)?;
        for j in 0..n {
            write_complex(out.add(12 * j), &sol.evaluate(*r.add(j), unit == 1)?)?;
        }
        Ok(())
    })
}
#[no_mangle]
pub unsafe extern "C" fn jh_amplitudes(p: *const c_void, unit: i32, out: *mut f64) -> i32 {
    ffi(|| {
        if unit != 0 && unit != 1 {
            return Err("unit must be 0 or 1".into());
        }
        write_complex(out, &handle(p)?.amplitudes(unit == 1))
    })
}
#[no_mangle]
pub unsafe extern "C" fn jh_diagnostics(p: *const c_void, out: *mut f64) -> i32 {
    ffi(|| {
        if out.is_null() {
            return Err("null diagnostics pointer".into());
        }
        for (j, v) in handle(p)?.diagnostics().iter().enumerate() {
            *out.add(j) = *v;
        }
        Ok(())
    })
}
#[no_mangle]
pub unsafe extern "C" fn jh_derivatives(
    p: *const c_void,
    branch: i32,
    r: f64,
    n: i32,
    unit: i32,
    out: *mut f64,
) -> i32 {
    ffi(|| {
        if n < 0 || branch < 0 || unit < 0 || unit > 1 {
            return Err("invalid derivatives arguments".into());
        }
        write_complex(
            out,
            &handle(p)?.derivatives(branch as usize, r, n as usize, unit == 1)?,
        )
    })
}
#[no_mangle]
pub unsafe extern "C" fn jh_connections(p: *const c_void, out: *mut f64) -> i32 {
    ffi(|| write_complex(out, &handle(p)?.co))
}
#[no_mangle]
pub unsafe extern "C" fn jh_connection_condition(p: *const c_void, out: *mut f64) -> i32 {
    ffi(|| {
        if out.is_null() {
            return Err("null condition pointer".into());
        }
        for (j, v) in handle(p)?.condition.iter().enumerate() {
            *out.add(j) = *v;
        }
        Ok(())
    })
}
#[no_mangle]
pub unsafe extern "C" fn jh_boundary_determinant(
    p: *const c_void,
    hr: f64,
    hi: f64,
    ir: f64,
    ii: f64,
    out: *mut f64,
) -> i32 {
    ffi(|| {
        write_complex(
            out,
            &[handle(p)?.boundary_determinant(C::new(hr, hi), C::new(ir, ii))?],
        )
    })
}
#[no_mangle]
pub unsafe extern "C" fn jh_separation_constant(
    s: i32,
    l: i32,
    m: i32,
    cr: f64,
    ci: f64,
    tol: f64,
    out: *mut f64,
) -> i32 {
    ffi(|| write_complex(out, &[separation_constant(s, l, m, C::new(cr, ci), tol)?]))
}
#[no_mangle]
pub extern "C" fn jh_version() -> *const c_char {
    b"JiangHan Rust 0.1.0; independent angular/Frobenius/asymptotic/Taylor/WKB; mandatory CR\0"
        .as_ptr() as *const c_char
}

#[cfg(test)]
mod tests {
    use super::*;
    include!("phase_reference.rs");
    #[test]
    fn complex_arithmetic() {
        let a = C::new(2., 3.);
        let b = C::new(-4., 2.);
        assert!(((a / b) * b - a).abs() < 1e-14);
    }
    #[test]
    fn guarded_logarithms() {
        for &(x, reference) in &LOG_REFERENCE {
            let err = D::from(x).ln() - reference;
            assert!(
                (err.0 + err.1).abs() < 1e-29 * reference.0.abs().max(1e-10),
                "x={x}, absolute error={}",
                err.0 + err.1
            );
        }
    }
    #[test]
    fn guarded_phase_against_bigfloat() {
        for &(sig, rho, eta, x, expected) in &PHASE_REFERENCE {
            let actual = phase(sig, rho, eta, x);
            assert!(
                (actual - expected).abs() / expected.abs() < 2e-14,
                "x={x:?}"
            );
        }
    }
    #[test]
    fn independent_batched_cr() {
        let a = [
            C::new(1., 2.),
            C::new(-0.3, 0.5),
            C::new(0.7, -0.1),
            C::new(0.2, 0.3),
        ];
        let center = C::new(-3., 0.);
        let z = C::new(-2.9, 0.03);
        let state = series(&a, z - center);
        let reference = cr_check(|t| scalar_series(&a, t - center), z, 0.1, state[1]).unwrap();
        let batched = cr_polynomial(&a, center, z, 0.1, state).unwrap();
        assert!((reference.residual - batched.residual).abs() < 1e-11);
        let mut wrong = state;
        wrong[1] = wrong[1] * 2.;
        assert!(cr_polynomial(&a, center, z, 0.1, wrong).is_none());
    }
    #[test]
    fn cr_rejects_nonholomorphic() {
        let z = C::new(0.3, 0.4);
        assert!(cr_check(|t| C::new(t.re, -t.im), z, 0.1, O).is_none());
        assert!(cr_check(|t| t.exp(), z, 0.1, z.exp()).is_some());
        assert!(cr_check(|t| t.exp(), z, 0.1, z.exp() * 2.).is_none());
    }
    #[test]
    fn published_fixture() {
        let p = Solution::create(
            -2,
            2,
            2,
            0.7,
            C::new(0.5, 0.),
            C::new(1.696609401635342, 0.),
            1e-13,
            40,
        )
        .unwrap();
        let r = p.evaluate(10., true).unwrap();
        assert!((r[0] - C::new(77.57508416835319, -429.40290952262677)).abs() / r[0].abs() < 1e-8);
        let amps = p.amplitudes(true);
        assert!(
            (amps[0] - C::new(6.5365876612287765, -4.9412038970871555)).abs() / amps[0].abs()
                < 1e-8
        );
        assert!(p.cr.ratio <= 1.);
    }
    #[test]
    fn invalid_inputs() {
        assert!(Solution::create(-2, 2, 2, 1., C::new(0.5, 0.), real(4.), 1e-13, 40).is_err());
    }
}
