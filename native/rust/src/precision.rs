//! Guard digits for elementary phases with large, nearly cancelling terms.
//! Recurrences stay in Float64; only these elementary expressions use two-word arithmetic.

use crate::complex::{real, C, O, Z};
use std::ops::{Add, Div, Mul, Neg, Sub};

// Fixed-size double-double phase arithmetic. On Apple ARM long double has only
// 53 significand bits, so relying on a wider C ABI type would be incorrect.
/// Unevaluated high+low pair, normalized after arithmetic (about 106 bits).
///
/// Tuple components `.0` and `.1` mean high and low, respectively; they are not
/// a value/error interval. Fused multiply-add recovers product roundoff.
#[derive(Clone, Copy, Debug)]
pub(crate) struct DoubleDouble(pub(crate) f64, pub(crate) f64);
include!("dd_coefficients.rs");
impl DoubleDouble {
    pub(crate) fn new(a: f64, b: f64) -> Self {
        let s = a + b;
        Self(s, b - (s - a))
    }

    pub(crate) fn from(a: f64) -> Self {
        Self(a, 0.)
    }

    pub(crate) fn ln(self) -> Self {
        if !self.0.is_finite() || self.0 <= 0. {
            return DoubleDouble(self.0.ln(), 0.);
        }
        if self.0 < f64::MIN_POSITIVE {
            return (self * DoubleDouble::from(2f64.powi(54))).ln()
                - DoubleDouble(std::f64::consts::LN_2, 2.3190468138462996e-17)
                    * DoubleDouble::from(54.);
        }
        let e = if (self.0 - 1.).abs() < 1. / 256. {
            0
        } else {
            ((self.0.to_bits() >> 52) & 2047) as i32 - 1023
        };
        let m = self * DoubleDouble::from(2f64.powi(-e));
        // Exact binary table centers reduce |y| below 1/512. Seven odd
        // terms then leave less than 1e-40 truncation error.
        let index = ((m.0 - 1.) * 128.).round().clamp(0., 128.) as usize;
        let center = DoubleDouble::from(1. + index as f64 / 128.);
        let y = (m - center) / (m + center);
        let y2 = y * y;
        let count = 7;
        let mut sum = ODD_RECIPROCALS[count - 1];
        for k in (0..count - 1).rev() {
            sum = sum * y2 + ODD_RECIPROCALS[k];
        }
        sum * y * DoubleDouble::from(2.)
            + LOG_CENTERS[index]
            + DoubleDouble(std::f64::consts::LN_2, 2.3190468138462996e-17)
                * DoubleDouble::from(e as f64)
    }

    pub(crate) fn atan(self) -> Self {
        if self.0 < 0. {
            return -(-self).atan();
        }
        if self.0 > 1. {
            return DoubleDouble(std::f64::consts::FRAC_PI_2, 6.123233995736766e-17)
                - (DoubleDouble::from(1.) / self).atan();
        }
        if self.0 > 0.414213562373095 {
            return DoubleDouble(std::f64::consts::FRAC_PI_4, 3.061616997868383e-17)
                + ((self - DoubleDouble::from(1.)) / (self + DoubleDouble::from(1.))).atan();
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

impl Add for DoubleDouble {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        let s = self.0 + b.0;
        let v = s - self.0;
        let e = (self.0 - (s - v)) + (b.0 - v) + self.1 + b.1;
        DoubleDouble::new(s, e)
    }
}

impl Sub for DoubleDouble {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        self + (-b)
    }
}

impl Neg for DoubleDouble {
    type Output = Self;
    fn neg(self) -> Self {
        Self(-self.0, -self.1)
    }
}

impl Mul for DoubleDouble {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let p = self.0 * b.0;
        let e = self.0.mul_add(b.0, -p) + self.0 * b.1 + self.1 * b.0 + self.1 * b.1;
        DoubleDouble::new(p, e)
    }
}

impl Div for DoubleDouble {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        let q = self.0 / b.0;
        let r = self - b * DoubleDouble::from(q);
        DoubleDouble::new(q, (r.0 + r.1) / b.0)
    }
}

/// Real and imaginary components, each represented by a DoubleDouble.
#[derive(Clone, Copy)]
pub(crate) struct WideComplex(pub(crate) DoubleDouble, pub(crate) DoubleDouble);
impl WideComplex {
    pub(crate) fn from(x: C) -> Self {
        Self(DoubleDouble::from(x.re), DoubleDouble::from(x.im))
    }

    pub(crate) fn narrow(self) -> C {
        C::new(self.0 .0 + self.0 .1, self.1 .0 + self.1 .1)
    }

    pub(crate) fn ln(self) -> Self {
        let r = (self.0 * self.0 + self.1 * self.1).ln() * DoubleDouble::from(0.5);
        let mut angle = if self.0 .0 != 0. {
            (self.1 / self.0).atan()
        } else {
            DoubleDouble(std::f64::consts::FRAC_PI_2, 6.123233995736766e-17)
                * DoubleDouble::from(self.1 .0.signum())
        };
        if self.0 .0 < 0. {
            angle = angle
                + DoubleDouble(std::f64::consts::PI, 1.2246467991473532e-16)
                    * DoubleDouble::from(if self.1 .0 < 0. { -1. } else { 1. });
        }
        Self(r, angle)
    }

    pub(crate) fn exp(self) -> C {
        C::new(self.0 .0, self.1 .0).exp() * C::new(self.0 .1, self.1 .1).exp()
    }
}

impl Add for WideComplex {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self(self.0 + b.0, self.1 + b.1)
    }
}

impl Sub for WideComplex {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self(self.0 - b.0, self.1 - b.1)
    }
}

impl Neg for WideComplex {
    type Output = Self;
    fn neg(self) -> Self {
        Self(-self.0, -self.1)
    }
}

impl Mul for WideComplex {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self(self.0 * b.0 - self.1 * b.1, self.0 * b.1 + self.1 * b.0)
    }
}

impl Div for WideComplex {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        let den = b.0 * b.0 + b.1 * b.1;
        Self(
            (self.0 * b.0 + self.1 * b.1) / den,
            (self.1 * b.0 - self.0 * b.1) / den,
        )
    }
}

/// Logarithmic prefactor retained as two words until a scale is restored.
/// This path is reserved for exponentially conditioned complex-frequency modes.
pub(crate) fn log_phase(sig: C, rho: C, eta: C, x: C) -> WideComplex {
    let z = WideComplex::from(x);
    let correction = if eta.re == 0. && eta.im == 0. {
        WideComplex::from(Z)
    } else {
        WideComplex::from(eta) * (WideComplex::from(O) - z).ln()
    };
    WideComplex::from(sig) * z + WideComplex::from(rho) * (-z).ln() + correction
}

/// exp(sig*x + rho*log(-x) + eta*log(1-x)), with guarded large arguments.
///
/// Converting the entire wide argument to Float64 before exp would discard the
/// recovered low phase bits. WideComplex::exp therefore multiplies exp(hi) by
/// exp(lo). These logarithms use the same principal branches as the local ODE
/// bases; continuation discs separately avoid their branch points.
pub(crate) fn phase(sig: C, rho: C, eta: C, x: C) -> C {
    let real_axis = x.im == 0. && x.re < 0.;
    let has_eta = eta.re != 0. || eta.im != 0.;
    let a = sig * x;
    let b = rho
        * if real_axis {
            real((-x.re).ln())
        } else {
            (-x).ln()
        };
    // The local boundary bases have eta=0. Omitting their unused logarithm
    // leaves the sampled function unchanged, including the guarded phase.
    let c = if !has_eta {
        Z
    } else {
        eta * if real_axis {
            real((1. - x.re).ln())
        } else {
            (O - x).ln()
        }
    };
    if a.abs().max(b.abs()).max(c.abs()) > 128. {
        if real_axis {
            let lx = DoubleDouble::from(-x.re).ln();
            let lm = if has_eta {
                (DoubleDouble::from(1.) - DoubleDouble::from(x.re)).ln()
            } else {
                DoubleDouble::from(0.)
            };
            let rr = DoubleDouble::from(sig.re) * DoubleDouble::from(x.re)
                + DoubleDouble::from(rho.re) * lx
                + DoubleDouble::from(eta.re) * lm;
            let ii = DoubleDouble::from(sig.im) * DoubleDouble::from(x.re)
                + DoubleDouble::from(rho.im) * lx
                + DoubleDouble::from(eta.im) * lm;
            return WideComplex(rr, ii).exp();
        }
        let z = WideComplex::from(x);
        let correction = if has_eta {
            WideComplex::from(eta) * (WideComplex::from(O) - z).ln()
        } else {
            WideComplex::from(Z)
        };
        (WideComplex::from(sig) * z + WideComplex::from(rho) * (-z).ln() + correction).exp()
    } else {
        (a + b + c).exp()
    }
}
