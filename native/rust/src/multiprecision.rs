//! Owned MPFR scalar primitives for exceptionally conditioned horizon germs.
//! All recurrences, complex arithmetic and validation remain Rust algorithms.
//! Every value carries explicit precision; no global MPFR settings are changed.

use crate::complex::{real, C, I, O, Z};
use crate::mode::RadialMode;
use std::ffi::{c_int, c_long, c_ulong};

#[repr(C)]
struct RawReal {
    precision: c_long,
    sign: c_int,
    exponent: c_long,
    limbs: *mut c_ulong,
}

extern "C" {
    fn mpfr_init2(x: *mut RawReal, precision: c_long);
    fn mpfr_clear(x: *mut RawReal);
    fn mpfr_set(x: *mut RawReal, y: *const RawReal, rounding: c_int) -> c_int;
    fn mpfr_set_d(x: *mut RawReal, y: f64, rounding: c_int) -> c_int;
    fn mpfr_get_d(x: *const RawReal, rounding: c_int) -> f64;
    fn mpfr_add(out: *mut RawReal, a: *const RawReal, b: *const RawReal, rounding: c_int) -> c_int;
    fn mpfr_sub(out: *mut RawReal, a: *const RawReal, b: *const RawReal, rounding: c_int) -> c_int;
    fn mpfr_mul(out: *mut RawReal, a: *const RawReal, b: *const RawReal, rounding: c_int) -> c_int;
    fn mpfr_div(out: *mut RawReal, a: *const RawReal, b: *const RawReal, rounding: c_int) -> c_int;
    fn mpfr_sqrt(out: *mut RawReal, a: *const RawReal, rounding: c_int) -> c_int;
    fn mpfr_log(out: *mut RawReal, a: *const RawReal, rounding: c_int) -> c_int;
    fn mpfr_exp(out: *mut RawReal, a: *const RawReal, rounding: c_int) -> c_int;
    fn mpfr_sin_cos(
        sin: *mut RawReal,
        cos: *mut RawReal,
        a: *const RawReal,
        rounding: c_int,
    ) -> c_int;
    fn mpfr_atan2(
        out: *mut RawReal,
        y: *const RawReal,
        x: *const RawReal,
        rounding: c_int,
    ) -> c_int;
    fn mpfr_buildopt_tls_p() -> c_int;
}

/// Each raw allocation has exactly one owner. Move transfers that ownership;
/// Clone allocates distinct limbs and Drop calls clear exactly once.
struct Real(RawReal);
// The limbs have one owner and immutable operands are only read by MPFR. All
// outputs use distinct allocations. The guarded solver checks that MPFR uses
// thread-local state before sharing any constructed solution across threads.
unsafe impl Send for Real {}
unsafe impl Sync for Real {}

pub(crate) fn thread_safe_runtime() -> bool {
    unsafe { mpfr_buildopt_tls_p() != 0 }
}

impl Real {
    fn new(bits: u32, value: f64) -> Self {
        let mut raw = RawReal {
            precision: 0,
            sign: 0,
            exponent: 0,
            limbs: std::ptr::null_mut(),
        };
        // SAFETY: init initializes an uninitialized MPFR struct; subsequent set
        // receives that initialized owner, using round-to-nearest (MPFR_RNDN=0).
        unsafe {
            mpfr_init2(&mut raw, bits as c_long);
            mpfr_set_d(&mut raw, value, 0);
        }
        Self(raw)
    }

    fn bits(&self) -> u32 {
        self.0.precision as u32
    }

    fn narrow(&self) -> f64 {
        unsafe { mpfr_get_d(&self.0, 0) }
    }

    fn binary(
        &self,
        other: &Self,
        operation: unsafe extern "C" fn(
            *mut RawReal,
            *const RawReal,
            *const RawReal,
            c_int,
        ) -> c_int,
    ) -> Self {
        let mut out = Self::new(self.bits(), 0.);
        // SAFETY: all operands are initialized and live; output is distinct.
        unsafe {
            operation(&mut out.0, &self.0, &other.0, 0);
        }
        out
    }

    fn unary(
        &self,
        operation: unsafe extern "C" fn(*mut RawReal, *const RawReal, c_int) -> c_int,
    ) -> Self {
        let mut out = Self::new(self.bits(), 0.);
        unsafe {
            operation(&mut out.0, &self.0, 0);
        }
        out
    }

    fn add(&self, other: &Self) -> Self {
        self.binary(other, mpfr_add)
    }

    fn sub(&self, other: &Self) -> Self {
        self.binary(other, mpfr_sub)
    }

    fn mul(&self, other: &Self) -> Self {
        self.binary(other, mpfr_mul)
    }

    fn div(&self, other: &Self) -> Self {
        self.binary(other, mpfr_div)
    }
}

impl Clone for Real {
    fn clone(&self) -> Self {
        let mut out = Self::new(self.bits(), 0.);
        unsafe {
            mpfr_set(&mut out.0, &self.0, 0);
        }
        out
    }
}

impl Drop for Real {
    fn drop(&mut self) {
        unsafe {
            mpfr_clear(&mut self.0);
        }
    }
}

#[derive(Clone)]
pub(crate) struct Number {
    re: Real,
    im: Real,
}

impl Number {
    pub(crate) fn new(bits: u32, value: C) -> Self {
        Self {
            re: Real::new(bits, value.re),
            im: Real::new(bits, value.im),
        }
    }

    pub(crate) fn bits(&self) -> u32 {
        self.re.bits()
    }

    pub(crate) fn narrow(&self) -> C {
        C::new(self.re.narrow(), self.im.narrow())
    }

    pub(crate) fn add(&self, b: &Self) -> Self {
        Self {
            re: self.re.add(&b.re),
            im: self.im.add(&b.im),
        }
    }

    pub(crate) fn sub(&self, b: &Self) -> Self {
        Self {
            re: self.re.sub(&b.re),
            im: self.im.sub(&b.im),
        }
    }

    pub(crate) fn mul(&self, b: &Self) -> Self {
        Self {
            re: self.re.mul(&b.re).sub(&self.im.mul(&b.im)),
            im: self.re.mul(&b.im).add(&self.im.mul(&b.re)),
        }
    }

    pub(crate) fn div(&self, b: &Self) -> Self {
        let den = b.re.mul(&b.re).add(&b.im.mul(&b.im));
        Self {
            re: self.re.mul(&b.re).add(&self.im.mul(&b.im)).div(&den),
            im: self.im.mul(&b.re).sub(&self.re.mul(&b.im)).div(&den),
        }
    }

    pub(crate) fn scale(&self, a: f64) -> Self {
        self.mul(&Self::new(self.bits(), real(a)))
    }

    pub(crate) fn abs(&self) -> f64 {
        self.re
            .mul(&self.re)
            .add(&self.im.mul(&self.im))
            .unary(mpfr_sqrt)
            .narrow()
    }

    pub(crate) fn modulus(&self) -> Self {
        Self {
            re: self
                .re
                .mul(&self.re)
                .add(&self.im.mul(&self.im))
                .unary(mpfr_sqrt),
            im: Real::new(self.bits(), 0.),
        }
    }

    pub(crate) fn sqrt_real(&self) -> Self {
        Self {
            re: self.re.unary(mpfr_sqrt),
            im: Real::new(self.bits(), 0.),
        }
    }

    pub(crate) fn log_abs(&self) -> f64 {
        self.re
            .mul(&self.re)
            .add(&self.im.mul(&self.im))
            .unary(mpfr_log)
            .narrow()
            / 2.
    }

    pub(crate) fn ln(&self) -> Self {
        let modulus = self
            .re
            .mul(&self.re)
            .add(&self.im.mul(&self.im))
            .unary(mpfr_log)
            .mul(&Real::new(self.bits(), 0.5));
        let mut angle = Real::new(self.bits(), 0.);
        unsafe {
            mpfr_atan2(&mut angle.0, &self.im.0, &self.re.0, 0);
        }
        Self {
            re: modulus,
            im: angle,
        }
    }

    pub(crate) fn exp(&self) -> Self {
        let modulus = self.re.unary(mpfr_exp);
        let mut sin = Real::new(self.bits(), 0.);
        let mut cos = Real::new(self.bits(), 0.);
        unsafe {
            mpfr_sin_cos(&mut sin.0, &mut cos.0, &self.im.0, 0);
        }
        Self {
            re: modulus.mul(&cos),
            im: modulus.mul(&sin),
        }
    }
}

/// Regular P germ with coefficients computed from exact Float64 mode inputs.
#[derive(Clone)]
pub(crate) struct HorizonGerm {
    pub(crate) coefficients: Vec<Number>,
    pub(crate) b: [Number; 3],
    pub(crate) c: [Number; 2],
    pub(crate) rho: Number,
}

impl HorizonGerm {
    pub(crate) fn new(p: &RadialMode, bits: u32, order: usize) -> Self {
        Self::new_branch(p, bits, order, false)
    }

    pub(crate) fn new_branch(p: &RadialMode, bits: u32, order: usize, out: bool) -> Self {
        let num = |z| Number::new(bits, z);
        let one = num(O);
        let zero = num(Z);
        let i = num(I);
        let e = num(p.epsilon);
        // Form (1-a)(1+a) before rounding, rather than rounding 1±a in f64.
        let a = num(real(p.a));
        let k = one.sub(&a).mul(&one.add(&a)).sqrt_real();
        let t = e.sub(&a.scale(p.m as f64)).div(&k);
        let b = [
            num(real(1. - p.s)).sub(&i.mul(&e.add(&t))),
            one.sub(&i.mul(&e).mul(&k)).sub(&i.mul(&t)).scale(-2.),
            i.mul(&e).mul(&k).scale(-2.),
        ];
        let c = [
            num(p.lambda)
                .sub(&e.mul(&e))
                .add(&i.mul(&e).mul(&k).scale(1. - 2. * p.s))
                .add(&num(real(p.s * (p.s + 1.))))
                .add(&t.mul(&i.add(&t))),
            e.mul(&k).scale(2.).mul(&i.scale(p.s - 1.).add(&e).sub(&t)),
        ];
        let rho = if out { one.sub(&b[0]) } else { zero.clone() };
        let mut coefficients = vec![one.clone()];
        for n in 1..=order {
            let u = rho.add(&num(real((n - 1) as f64)));
            let mut v = zero
                .sub(&u.mul(&u.sub(&one)))
                .add(&b[1].mul(&u))
                .add(&c[0])
                .mul(&coefficients[n - 1]);
            if n >= 2 {
                v = v.add(&b[2].mul(&u.sub(&one)).add(&c[1]).mul(&coefficients[n - 2]));
            }
            let den = rho.add(&num(real(n as f64))).mul(&u.add(&b[0]));
            coefficients.push(zero.sub(&v).div(&den));
        }
        Self {
            coefficients,
            b,
            c,
            rho,
        }
    }

    pub(crate) fn value(&self, x: C) -> [Number; 3] {
        let z = Number::new(self.rho.bits(), x);
        let v = series(&self.coefficients, x);
        prefactor_state(v, &z, &Number::new(z.bits(), Z), &self.rho)
    }
}

pub(crate) fn series(a: &[Number], x: C) -> [Number; 3] {
    let z = Number::new(a[0].bits(), x);
    series_at(a, &z)
}
pub(crate) fn series_at(a: &[Number], z: &Number) -> [Number; 3] {
    let mut state = std::array::from_fn(|_| Number::new(z.bits(), Z));
    for c in a.iter().rev() {
        state[2] = state[2].mul(z).add(&state[1].scale(2.));
        state[1] = state[1].mul(z).add(&state[0]);
        state[0] = state[0].mul(z).add(c);
    }
    state
}

/// Scalar-only Horner for the independent CR samples. Their analytic
/// derivative still comes from the separately differentiated full expansion.
pub(crate) fn scalar_series_at(a: &[Number], z: &Number) -> Number {
    a.iter()
        .rev()
        .fold(Number::new(z.bits(), Z), |value, c| value.mul(z).add(c))
}

pub(crate) fn prefactor_state(
    v: [Number; 3],
    x: &Number,
    sigma: &Number,
    rho: &Number,
) -> [Number; 3] {
    let f = sigma.mul(x).add(&rho.mul(&x.scale(-1.).ln())).exp();
    let l = sigma.add(&rho.div(x));
    let lp = rho.div(&x.mul(x)).scale(-1.);
    [
        f.mul(&v[0]),
        f.mul(&v[1].add(&l.mul(&v[0]))),
        f.mul(
            &v[2]
                .add(&l.mul(&v[1]).scale(2.))
                .add(&l.mul(&l).add(&lp).mul(&v[0])),
        ),
    ]
}
