//! Small complex scalar and arithmetic used by the numerical kernels.
//! `C` is the public Rust complex type; C ABI buffers still use pairs of f64.

use std::ops::{Add, Div, Mul, Neg, Sub};

#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
/// Complex Float64 value used by the public Rust API.
///
/// The short name is retained for API compatibility. In the C interface,
/// complex values are written explicitly as adjacent real/imaginary doubles.
pub struct C {
    pub re: f64,
    pub im: f64,
}
// Short constants keep recurrence formulas close to their mathematical form.
pub(crate) const Z: C = C { re: 0., im: 0. };
pub(crate) const O: C = C { re: 1., im: 0. };
pub(crate) const I: C = C { re: 0., im: 1. };
pub(crate) const EPS: f64 = f64::EPSILON;
impl C {
    pub const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    pub(crate) fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }

    pub(crate) fn exp(self) -> Self {
        let (s, c) = self.im.sin_cos();
        let e = self.re.exp();
        Self::new(e * c, e * s)
    }

    pub(crate) fn ln(self) -> Self {
        Self::new(self.abs().ln(), self.im.atan2(self.re))
    }

    pub(crate) fn finite(self) -> bool {
        self.re.is_finite() && self.im.is_finite()
    }

    pub(crate) fn powu(self, n: usize) -> Self {
        let mut a = O;
        for _ in 0..n {
            a = a * self;
        }
        a
    }

    pub(crate) fn sqrt(self) -> Self {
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

pub(crate) fn real(x: f64) -> C {
    C::new(x, 0.)
}
