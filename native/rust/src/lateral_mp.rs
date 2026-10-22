//! Independently verified MPFR path near the imaginary-frequency axis.
//! The Float64 real-frequency solver remains separate. Here the original
//! boundary recurrences and Taylor ODE are evaluated with an extended range,
//! balanced infinity seeds, and two precision/truncation choices.

use crate::analyticity::{cr_check, CrReport};
use crate::complex::{real, C, EPS, I, O, Z};
use crate::lateral::balanced_seed;
use crate::mode::RadialMode;
use crate::multiprecision::{
    prefactor_state, scalar_series_at, series, series_at, HorizonGerm, Number,
};

type State = [Number; 3];

struct Boundary {
    coefficients: Vec<Number>,
    rho: Number,
    sigma: Number,
    radius: f64,
    infinity: bool,
}

impl Boundary {
    fn scalar(&self, x: C) -> Number {
        let z = Number::new(self.rho.bits(), x);
        let one = Number::new(z.bits(), O);
        let value = scalar_series_at(
            &self.coefficients,
            &if self.infinity {
                one.div(&z)
            } else {
                z.clone()
            },
        );
        self.sigma
            .mul(&z)
            .add(&self.rho.mul(&z.scale(-1.).ln()))
            .exp()
            .mul(&value)
    }

    fn value(&self, x: C) -> State {
        let bits = self.rho.bits();
        let z = Number::new(bits, x);
        let one = Number::new(bits, O);
        let mut state = series_at(
            &self.coefficients,
            &if self.infinity {
                one.div(&z)
            } else {
                z.clone()
            },
        );
        if self.infinity {
            let xx = z.mul(&z);
            state[2] = state[2]
                .div(&xx.mul(&xx))
                .add(&state[1].scale(2.).div(&xx.mul(&z)));
            state[1] = state[1].div(&xx).scale(-1.);
        }
        prefactor_state(state, &z, &self.sigma, &self.rho)
    }
}

fn state_scale(state: &State) -> &Number {
    state
        .iter()
        .max_by(|a, b| a.log_abs().total_cmp(&b.log_abs()))
        .unwrap()
}

fn relative_number(a: &Number, b: &Number) -> f64 {
    let (la, lb) = (a.log_abs(), b.log_abs());
    if la == f64::NEG_INFINITY && lb == f64::NEG_INFINITY {
        return 0.;
    }
    // f64::max ignores NaN. Reject it before the componentwise aggregation so
    // a failed primitive cannot masquerade as a successful convergence check.
    if la.is_nan() || lb.is_nan() || la == f64::INFINITY || lb == f64::INFINITY {
        return f64::INFINITY;
    }
    let error = a.sub(b).div(if la > lb { a } else { b }).abs();
    if error.is_finite() {
        error
    } else {
        f64::INFINITY
    }
}

fn relative_state(a: &State, b: &State) -> f64 {
    (0..3)
        .map(|j| relative_number(&a[j], &b[j]))
        .fold(0., f64::max)
}

fn checked_narrow(value: &Number, description: &str, tolerance: f64) -> Result<C, String> {
    let out = value.narrow();
    if !out.finite() || (out.abs() == 0. && value.log_abs().is_finite()) {
        Err(format!("{description} exceeds Float64 output range"))
    } else if relative_number(value, &Number::new(value.bits(), out)) > tolerance {
        // A nonzero subnormal can retain too few significant bits even when
        // it neither overflows nor rounds entirely to zero.
        Err(format!("{description} Float64 rounding exceeds tolerance"))
    } else {
        Ok(out)
    }
}

fn determinant(a: &State, b: &State) -> Number {
    a[0].mul(&b[1]).sub(&a[1].mul(&b[0]))
}

struct Core {
    mode: RadialMode,
    bits: u32,
    local_tolerance: f64,
    order: usize,
    b: [Number; 3],
    c: [Number; 2],
    kappa: Number,
    epsilon: Number,
    tau: Number,
    boundary: [Boundary; 4],
    seeds: [C; 4],
    connections: [Number; 4],
    conditions: [f64; 4],
    cr: CrReport,
    matched: Vec<State>,
    weighted_factor: Number,
}

impl Core {
    fn number(&self, x: C) -> Number {
        Number::new(self.bits, x)
    }

    fn infinity(
        p: &RadialMode,
        bits: u32,
        b: &[Number; 3],
        c: &[Number; 2],
        e: &Number,
        k: &Number,
        t: &Number,
        out: bool,
        tol: f64,
        maximum_order: usize,
    ) -> Result<Boundary, String> {
        let num = |z| Number::new(bits, z);
        let one = num(O);
        let i = num(I);
        let sigma = if out {
            i.mul(e).mul(k).scale(-2.)
        } else {
            num(Z)
        };
        let rho = if out {
            i.mul(e).sub(&num(real(p.s))).add(&i.mul(t)).sub(&one)
        } else {
            i.mul(e)
                .scale(-1.)
                .add(&num(real(p.s)))
                .add(&i.mul(t))
                .sub(&one)
        };
        let b2 = b[2].sub(&sigma.scale(2.));
        let b1 = b[1].add(&sigma.scale(2.)).sub(&rho.scale(2.));
        let b0 = b[0].add(&rho.scale(2.));
        let c0 = sigma
            .mul(&rho)
            .scale(2.)
            .sub(&rho.mul(&rho.sub(&one)))
            .add(&b[0].mul(&sigma))
            .add(&b[1].mul(&rho))
            .add(&c[0]);
        let cm = rho.mul(&rho.sub(&one).add(&b[0]));
        let mut a = vec![one.clone()];
        let (mut best, mut n) = (f64::INFINITY, 12);
        for j in 1..=maximum_order {
            let mut v = num(real(-(((j - 1) * j) as f64)))
                .sub(&b1.scale((j - 1) as f64))
                .add(&c0)
                .mul(&a[j - 1]);
            if j >= 2 {
                v = v.add(
                    &num(real(((j - 2) * (j - 1)) as f64))
                        .sub(&b0.scale((j - 2) as f64))
                        .add(&cm)
                        .mul(&a[j - 2]),
                );
            }
            a.push(v.div(&b2.scale(j as f64)));
            if j >= 12 {
                let radius = ((a[j].log_abs() - tol.ln()) / j as f64).exp();
                if radius.is_finite() && radius < best {
                    best = radius;
                    n = j;
                }
            }
        }
        if !best.is_finite() {
            return Err("MPFR infinity truncation did not converge".into());
        }
        a.truncate(n + 1);
        let mut radius = (best * 1.15).max(2.);
        for _ in 0..100 {
            let z = num(real(-radius));
            let xx = z.mul(&z);
            let state = series_at(&a, &one.div(&z));
            let d = state[1].div(&xx).scale(-1.);
            let d2 = state[2]
                .div(&xx.mul(&xx))
                .add(&state[1].scale(2.).div(&xx.mul(&z)));
            let terms = [
                z.mul(&one.sub(&z)).mul(&d2),
                b0.add(&b1.mul(&z)).add(&b2.mul(&xx)).mul(&d),
                c0.add(&cm.div(&z)).mul(&state[0]),
            ];
            let err = terms[0]
                .add(&terms[1])
                .add(&terms[2])
                .div(state_scale(&terms))
                .abs();
            if err.is_finite() && err < tol {
                return Ok(Boundary {
                    coefficients: a,
                    rho,
                    sigma,
                    radius,
                    infinity: true,
                });
            }
            radius *= 1.1;
        }
        Err("MPFR infinity residual did not converge".into())
    }

    fn horizon(p: &RadialMode, bits: u32, out: bool, tol: f64) -> Result<Boundary, String> {
        let minimum = (2. * (O - p.b[0]).abs()).ceil() as usize + 64;
        let mut previous: Option<State> = None;
        for n in [128, 256, 512, 1024, 2048, 4096, 8192] {
            if n < minimum {
                continue;
            }
            let germ = HorizonGerm::new_branch(p, bits, n, out);
            let x = real(-0.7);
            let state = germ.value(x);
            let num = |z| Number::new(bits, z);
            let mut power = num(O);
            let mut tail = num(Z);
            for (j, c) in germ.coefficients.iter().enumerate() {
                if j + 16 > n {
                    tail = tail.add(&c.modulus().mul(&power).scale((j * j).max(1) as f64));
                }
                power = power.scale(0.7);
            }
            // Tail is for the regular factor, so compare to its own state.
            let regular = series(&germ.coefficients, x);
            let tail_error = tail.div(state_scale(&regular)).abs();
            if previous
                .as_ref()
                .is_some_and(|old| relative_state(old, &state) < tol)
                && tail_error.is_finite()
                && tail_error < tol
            {
                return Ok(Boundary {
                    coefficients: germ.coefficients,
                    rho: germ.rho,
                    sigma: num(Z),
                    radius: 0.7,
                    infinity: false,
                });
            }
            previous = Some(state);
        }
        Err("MPFR horizon germ failed independent order convergence".into())
    }

    fn new(
        p: &RadialMode,
        bits: u32,
        digits: f64,
        maximum_infinity_order: usize,
    ) -> Result<Self, String> {
        let tol = 10f64.powf(-digits);
        let num = |z| Number::new(bits, z);
        let one = num(O);
        let i = num(I);
        let a = num(real(p.a));
        let k = one.sub(&a).mul(&one.add(&a)).sqrt_real();
        let e = num(p.epsilon);
        let t = e.sub(&a.scale(p.m as f64)).div(&k);
        let base = HorizonGerm::new(p, bits, 1);
        let b = base.b;
        let c = base.c;
        let boundary = [
            Self::horizon(p, bits, false, tol)?,
            Self::horizon(p, bits, true, tol)?,
            Self::infinity(
                p,
                bits,
                &b,
                &c,
                &e,
                &k,
                &t,
                false,
                tol,
                maximum_infinity_order,
            )?,
            Self::infinity(
                p,
                bits,
                &b,
                &c,
                &e,
                &k,
                &t,
                true,
                tol,
                maximum_infinity_order,
            )?,
        ];
        let large_frequency = p.omega.im.abs() > 40.;
        let complex_matching = p.omega.im < -40.;
        let seeds = [
            real(-0.7),
            real(-0.7),
            balanced_seed(p, boundary[2].radius)?,
            if large_frequency && p.omega.im > 0. {
                // The upper-half-plane outgoing germ is uniquely recessive
                // on the real exterior. Preserve that boundary specification
                // when transporting it to the complex matching point.
                real(-boundary[3].radius)
            } else {
                balanced_seed(p, boundary[3].radius)?
            },
        ];
        let matching = if complex_matching {
            // At large imaginary frequency the exterior real Wronskian can
            // subtract almost parallel waves. This point stays inside both
            // converged horizon discs and on the infinity seed's log branch.
            C::new(0.4, 0.4_f64.copysign(seeds[2].im))
        } else {
            real(-0.5)
        };
        let mut core = Self {
            mode: p.clone(),
            bits,
            local_tolerance: tol,
            order: 80usize.max(32 + p.omega.im.abs().ceil() as usize),
            b,
            c,
            kappa: k,
            epsilon: e,
            tau: t,
            boundary,
            seeds,
            connections: std::array::from_fn(|_| num(Z)),
            conditions: [0.; 4],
            cr: CrReport::default(),
            matched: Vec::new(),
            weighted_factor: num(Z),
        };
        let mut states = Vec::new();
        for j in 0..4 {
            // Evaluate the horizon germs directly inside their convergence
            // circle. Their query seeds remain on the real exterior so this
            // matching change cannot alter the stable physical query path.
            let seed = if complex_matching && j < 2 {
                matching
            } else {
                seeds[j]
            };
            let initial = core.boundary[j].value(seed);
            let scale = state_scale(&initial);
            let report = cr_check(
                |z| core.boundary[j].scalar(z).div(scale).narrow(),
                seed,
                seed.abs().min((O - seed).abs()) / 2.,
                initial[1].div(scale).narrow(),
            )
            .ok_or_else(|| format!("MPFR boundary {j} failed independent CR"))?;
            core.cr.merge(report);
            let (state, report) = core.continue_to(seed, initial, matching)?;
            core.cr.merge(report);
            states.push(state);
        }
        let z = num(matching);
        let factor = i
            .mul(&core.epsilon)
            .mul(&core.kappa)
            .scale(2.)
            .mul(&z)
            .add(
                &num(real(1. - p.s))
                    .sub(&i.mul(&core.tau))
                    .sub(&i.mul(&core.epsilon))
                    .mul(&z.scale(-1.).ln()),
            )
            .add(
                &num(real(p.s + 1.))
                    .sub(&i.mul(&core.tau))
                    .add(&i.mul(&core.epsilon))
                    .mul(&one.sub(&z).ln()),
            )
            .exp();
        let wh = num(real(p.s))
            .add(&i.mul(&core.epsilon.add(&core.tau)))
            .scale(-1.);
        let wi = i.mul(&core.epsilon).mul(&core.kappa).scale(-2.);
        let pairs = [(0, 3), (0, 2), (3, 1), (3, 0)];
        for (j, (a, b)) in pairs.into_iter().enumerate() {
            let det = determinant(&states[a], &states[b]);
            core.conditions[j] = states[a][0]
                .mul(&states[b][1])
                .modulus()
                .add(&states[a][1].mul(&states[b][0]).modulus())
                .div(&det)
                .abs();
            core.connections[j] = factor
                .mul(&det)
                .div(if j < 2 { &wi } else { &wh })
                .scale(if j == 1 || j == 3 { -1. } else { 1. });
        }
        core.matched = states;
        core.weighted_factor = factor;
        Ok(core)
    }

    fn ordinary(&self, x: C, state: &State) -> Vec<Number> {
        let z = self.number(x);
        let one = self.number(O);
        let zero = self.number(Z);
        let a = [z.mul(&one.sub(&z)), one.sub(&z.scale(2.)), one.scale(-1.)];
        let b = [
            self.b[0]
                .add(&self.b[1].mul(&z))
                .add(&self.b[2].mul(&z.mul(&z))),
            self.b[1].add(&self.b[2].mul(&z).scale(2.)),
            self.b[2].clone(),
        ];
        let c = [self.c[0].add(&self.c[1].mul(&z)), self.c[1].clone()];
        let mut v = vec![state[0].clone(), state[1].clone()];
        for k in 0..self.order - 1 {
            let mut t = zero.clone();
            if k >= 1 {
                t = t.add(&a[1].mul(&v[k + 1]).scale(((k + 1) * k) as f64));
            }
            if k >= 2 {
                t = t.add(&a[2].mul(&v[k]).scale((k * (k - 1)) as f64));
            }
            t = t.add(&b[0].mul(&v[k + 1]).scale((k + 1) as f64));
            if k >= 1 {
                t = t.add(&b[1].mul(&v[k]).scale(k as f64));
            }
            if k >= 2 {
                t = t.add(&b[2].mul(&v[k - 1]).scale((k - 1) as f64));
            }
            t = t.add(&c[0].mul(&v[k]));
            if k >= 1 {
                t = t.add(&c[1].mul(&v[k - 1]));
            }
            v.push(t.scale(-1.).div(&a[0].scale(((k + 2) * (k + 1)) as f64)));
        }
        v
    }

    fn continue_to(
        &self,
        mut x: C,
        mut state: State,
        target: C,
    ) -> Result<(State, CrReport), String> {
        let mut report = CrReport::default();
        for _ in 0..20000 {
            let distance = (target - x).abs();
            if distance == 0. {
                return Ok((state, report));
            }
            let mut h = (target - x) / distance * distance.min(0.4 * x.abs().min((O - x).abs()));
            let a = self.ordinary(x, &state);
            let center = self.number(x);
            let mut accepted = None;
            for _ in 0..100 {
                let next = if h.abs() >= distance * (1. - 8. * EPS) {
                    target
                } else {
                    x + h
                };
                let dz = self.number(next).sub(&center);
                let trial = series_at(&a, &dz);
                let scale = state_scale(&trial);
                let mut power = self.number(O);
                let mut tail = self.number(Z);
                for (j, c) in a.iter().enumerate() {
                    if j + 4 > a.len() {
                        tail = tail.add(&c.mul(&power).modulus().scale(j.max(1) as f64));
                    }
                    power = power.mul(&dz);
                }
                let err = tail.div(scale).abs();
                if err.is_finite() && err < self.local_tolerance {
                    let mid = x + h / 2.;
                    let off = (h.abs() / 16.).min(
                        1. / (1.
                            + (self.mode.epsilon * self.mode.kappa).abs()
                            + self.mode.tau.abs() / mid.abs()),
                    );
                    let probe = mid + I * h / h.abs() * off;
                    let probe_state = series_at(&a, &self.number(probe).sub(&center));
                    let normalization = state_scale(&probe_state);
                    if let Some(check) = cr_check(
                        |z| {
                            scalar_series_at(&a, &self.number(z).sub(&center))
                                .div(normalization)
                                .narrow()
                        },
                        probe,
                        h.abs() / 4.,
                        probe_state[1].div(normalization).narrow(),
                    ) {
                        accepted = Some((next, trial, check));
                        break;
                    }
                }
                h = h / 2.;
                if h.abs() <= EPS * x.abs().max(1.) {
                    return Err("MPFR Taylor/CR step underflow".into());
                }
            }
            let (next, value, check) = accepted.ok_or("MPFR Taylor/CR tolerance failure")?;
            x = next;
            state = value;
            report.merge(check);
        }
        Err("MPFR continuation exceeded step limit".into())
    }

    fn radial(&self, x: C, state: State) -> State {
        let z = self.number(x);
        self.radial_at(&z, state)
    }

    fn radial_at(&self, z: &Number, state: State) -> State {
        let one = self.number(O);
        let i = self.number(I);
        let aa = self
            .number(real(-self.mode.s))
            .sub(&i.mul(&self.epsilon.add(&self.tau)).scale(0.5));
        let bb = i.mul(&self.epsilon.sub(&self.tau)).scale(0.5);
        let sig = i.mul(&self.epsilon).mul(&self.kappa);
        let f = sig
            .mul(&z)
            .add(&aa.mul(&z.scale(-1.).ln()))
            .add(&bb.mul(&one.sub(&z).ln()))
            .exp();
        let l = sig.add(&aa.div(&z)).sub(&bb.div(&one.sub(&z)));
        let lp = aa
            .div(&z.mul(&z))
            .scale(-1.)
            .sub(&bb.div(&one.sub(&z).mul(&one.sub(&z))));
        [
            f.mul(&state[0]),
            f.mul(&state[1].add(&l.mul(&state[0])))
                .div(&self.kappa.scale(-2.)),
            f.mul(
                &state[2]
                    .add(&l.mul(&state[1]).scale(2.))
                    .add(&l.mul(&l).add(&lp).mul(&state[0])),
            )
            .div(&self.kappa.mul(&self.kappa).scale(4.)),
        ]
    }

    fn finish_query(&self, x: C, state: State, r: f64) -> Result<State, String> {
        if self.mode.omega.im.abs() <= 40. {
            return Ok(self.radial(x, state));
        }
        // Contour centers use Float64 coordinates for step selection. At large
        // frequency, even the final coordinate rounding can cause noticeable
        // physical phase error. Translate the accepted state to the exact MP
        // image of the caller's Float64 radius before applying its prefactor.
        let target = self
            .number(O)
            .add(&self.kappa)
            .sub(&self.number(real(r)))
            .div(&self.kappa.scale(2.));
        let center = self.number(x);
        let offset = target.sub(&center);
        let a = self.ordinary(x, &state);
        let corrected = series_at(&a, &offset);
        let scale = state_scale(&corrected);
        let mut power = self.number(O);
        let mut tail = self.number(Z);
        for (j, coefficient) in a.iter().enumerate() {
            if j + 4 > a.len() {
                tail = tail.add(&coefficient.mul(&power).modulus().scale(j.max(1) as f64));
            }
            power = power.mul(&offset);
        }
        let error = tail.div(scale).abs();
        if !error.is_finite() || error > self.local_tolerance {
            return Err("MP query-coordinate correction failed Taylor tail check".into());
        }
        let normalization = state_scale(&state);
        cr_check(
            |z| {
                scalar_series_at(&a, &self.number(z).sub(&center))
                    .div(normalization)
                    .narrow()
            },
            x,
            x.abs().min((O - x).abs()) / 2.,
            state[1].div(normalization).narrow(),
        )
        .ok_or("MP query-coordinate correction failed independent CR")?;
        Ok(self.radial_at(&target, corrected))
    }

    fn evaluate_branch(&self, branch: usize, r: f64) -> Result<State, String> {
        let x = real((1. + self.mode.kappa - r) / (2. * self.mode.kappa));
        let j = if branch == 0 { 0 } else { 3 };
        let boundary = &self.boundary[j];
        if branch == 0 && x.abs() <= boundary.radius {
            return self.finish_query(x, boundary.value(x), r);
        }
        if branch == 1 && x.abs() >= boundary.radius {
            return self.finish_query(x, boundary.value(x), r);
        }
        let seed = if branch == 1 && self.mode.omega.im > 0. {
            real(-1.2 * boundary.radius)
        } else {
            self.seeds[j]
        };
        let initial = boundary.value(seed);
        let scale = state_scale(&initial);
        cr_check(
            |z| boundary.scalar(z).div(scale).narrow(),
            seed,
            seed.abs().min((O - seed).abs()) / 2.,
            initial[1].div(scale).narrow(),
        )
        .ok_or("query boundary failed MPFR independent CR")?;
        let (state, _) = self.continue_to(seed, initial, x)?;
        self.finish_query(x, state, r)
    }

    fn green_function(&self, r: f64, source_radius: f64) -> Result<Number, String> {
        let incoming = self.evaluate_branch(0, r.min(source_radius))?;
        let outgoing = self.evaluate_branch(1, r.max(source_radius))?;
        // R=F*P and d/dr=-(2*kappa)^(-1)d/dx give the Abel invariant
        // Wpaper=-(2*kappa)^(2*s+1)*iota*det(P_Hin,P_Iout). Keeping this
        // matching expression in MP avoids subtracting huge exterior waves.
        let wronskian = self
            .kappa
            .scale(2.)
            .ln()
            .scale(2. * self.mode.s + 1.)
            .exp()
            .scale(-1.)
            .mul(&self.weighted_factor)
            .mul(&determinant(&self.matched[0], &self.matched[3]));
        if !wronskian.log_abs().is_finite() {
            return Err("Green-function Wronskian is zero or nonfinite".into());
        }
        let source = self.number(real(source_radius));
        let spin = self.number(real(self.mode.a));
        let delta = source
            .mul(&source)
            .sub(&source.scale(2.))
            .add(&spin.mul(&spin));
        let source_weight = delta.ln().scale(self.mode.s).exp();
        Ok(incoming[0]
            .mul(&outgoing[0])
            .mul(&source_weight)
            .div(&wronskian))
    }
}

pub(crate) struct GuardedLateral {
    primary: Core,
    verification: Core,
    tolerance: f64,
}

impl GuardedLateral {
    pub(crate) fn new(p: &RadialMode, tolerance: f64) -> Result<Self, String> {
        if !crate::multiprecision::thread_safe_runtime() {
            return Err("MPFR runtime must provide thread-local state".into());
        }
        let magnitude = p.omega.im.abs();
        // The complex match resolves much smaller Wronskians than physical
        // state queries. Retain extra boundary digits and mantissa guard bits
        // in this large-frequency regime; agreement is still checked below.
        let large_frequency = magnitude > 40.;
        let digits =
            32. + (magnitude - 20.).max(0.).ceil() + if large_frequency { 16. } else { 0. };
        let transport = if p.omega.im > 0. { 16. } else { 4. };
        let initial_bits = (if large_frequency { 768u32 } else { 256u32 })
            .max((128. + transport * magnitude).ceil() as u32)
            .max((3.322 * (digits + 8.) + 96.).ceil() as u32);
        for attempt in 0..4 {
            let bits = initial_bits + 128 * attempt;
            // A fixed 180-term far-field cap forces unnecessarily remote
            // seeds at large imaginary frequency. More terms allow a closer,
            // better conditioned start. Vary the cap as well as precision and
            // tolerance so a common boundary truncation bias cannot pass.
            let primary = Core::new(p, bits, digits, if large_frequency { 512 } else { 180 })?;
            let verification = Core::new(
                p,
                bits + 64,
                digits + 8.,
                if large_frequency { 640 } else { 180 },
            )?;
            let mut accepted = true;
            for r in [3_f64, 5., 10.] {
                for branch in 0..2 {
                    let radius = r.max(1. + p.kappa + 0.1);
                    let a = primary.evaluate_branch(branch, radius)?;
                    let b = verification.evaluate_branch(branch, radius)?;
                    let error = relative_state(&a, &b);
                    accepted &= error.is_finite() && error < tolerance / 8.;
                }
            }
            if accepted {
                return Ok(Self {
                    primary,
                    verification,
                    tolerance,
                });
            }
        }
        Err("lateral physical states failed independent precision/truncation convergence".into())
    }

    pub(crate) fn connections(&self) -> [C; 4] {
        self.verification.connections.each_ref().map(|z| z.narrow())
    }

    fn verify_connections(&self) -> Result<(), String> {
        for j in 0..4 {
            let a = &self.primary.connections[j];
            let b = &self.verification.connections[j];
            let error = relative_number(a, b);
            if !error.is_finite() || error > self.tolerance / 4. {
                return Err(format!(
                    "connection {j} is unresolved by independent precision/truncation checks (relative difference {error:.3e})"
                ));
            }
        }
        Ok(())
    }

    pub(crate) fn checked_connections(&self) -> Result<[C; 4], String> {
        self.verify_connections()?;
        let mut out = [Z; 4];
        for (j, value) in self.verification.connections.iter().enumerate() {
            out[j] = checked_narrow(value, "connection", self.tolerance / 4.)?;
        }
        Ok(out)
    }

    pub(crate) fn conditions(&self) -> [f64; 4] {
        self.verification.conditions
    }

    pub(crate) fn diagnostics(&self) -> CrReport {
        let mut r = self.primary.cr;
        r.merge(self.verification.cr);
        r
    }

    fn amplitudes(&self, unit: bool) -> [Number; 6] {
        let core = &self.verification;
        let n = core.mode.norm.map(|z| core.number(z));
        let c = &core.connections;
        let mut a = [
            c[0].mul(&n[2]),
            c[1].mul(&n[3]),
            n[0].clone(),
            c[3].mul(&n[1]),
            c[2].mul(&n[0]),
            n[3].clone(),
        ];
        if unit {
            for j in 0..2 {
                a[j] = a[j].div(&n[0]);
            }
            for j in 3..5 {
                a[j] = a[j].div(&n[3]);
            }
            a[2] = core.number(O);
            a[5] = core.number(O);
        }
        a
    }

    pub(crate) fn checked_amplitudes(&self, unit: bool) -> Result<[C; 6], String> {
        self.verify_connections()?;
        let mut out = [Z; 6];
        for (j, value) in self.amplitudes(unit).iter().enumerate() {
            out[j] = checked_narrow(value, "amplitude", self.tolerance / 4.)?;
        }
        Ok(out)
    }

    pub(crate) fn boundary_determinant(&self, rho_h: C, rho_i: C) -> Result<C, String> {
        let evaluate = |core: &Core| {
            let n = core.mode.norm.map(|z| core.number(z));
            let s = &core.matched;
            let a = std::array::from_fn(|j| {
                s[0][j]
                    .div(&n[0])
                    .add(&s[1][j].mul(&core.number(rho_h)).div(&n[1]))
            });
            let b = std::array::from_fn(|j| {
                s[3][j]
                    .div(&n[3])
                    .add(&s[2][j].mul(&core.number(rho_i)).div(&n[2]))
            });
            core.weighted_factor.mul(&determinant(&a, &b))
        };
        let a = evaluate(&self.primary);
        let b = evaluate(&self.verification);
        let error = relative_number(&a, &b);
        if !error.is_finite() || error > self.tolerance / 4. {
            return Err("boundary determinant failed precision convergence".into());
        }
        checked_narrow(&b, "boundary determinant", self.tolerance / 4.)
    }

    pub(crate) fn green_function(&self, r: f64, source_radius: f64) -> Result<C, String> {
        let a = self.primary.green_function(r, source_radius)?;
        let b = self.verification.green_function(r, source_radius)?;
        if relative_number(&a, &b) > self.tolerance / 4. {
            return Err("Green function failed precision/truncation convergence".into());
        }
        // Narrow only the completed ratio. Its factors may individually lie
        // outside Float64 range even when the Green kernel is well resolved.
        checked_narrow(&b, "Green function", self.tolerance / 4.)
    }

    pub(crate) fn evaluate(&self, r: f64, unit: bool) -> Result<[C; 6], String> {
        let mut out = [Z; 6];
        for branch in 0..2 {
            let a = self.primary.evaluate_branch(branch, r)?;
            let mut b = self.verification.evaluate_branch(branch, r)?;
            let error = relative_state(&a, &b);
            if !error.is_finite() || error > self.tolerance / 4. {
                return Err("lateral query failed precision/truncation convergence".into());
            }
            if unit {
                let norm = self
                    .verification
                    .number(self.verification.mode.norm[if branch == 0 { 0 } else { 3 }]);
                b = b.map(|z| z.div(&norm));
            }
            for j in 0..3 {
                out[branch * 3 + j] =
                    checked_narrow(&b[j], "physical lateral state", self.tolerance / 4.)?;
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
mod output_tests {
    use super::*;

    #[test]
    fn narrowing_rejects_lost_subnormal_precision() {
        let normal = Number::new(256, real(-700.)).exp();
        assert!(checked_narrow(&normal, "test", 1e-14).is_ok());
        let subnormal = Number::new(256, real(-735.)).exp();
        assert!(subnormal.narrow().abs() > 0.);
        assert!(checked_narrow(&subnormal, "test", 1e-14)
            .unwrap_err()
            .contains("rounding exceeds tolerance"));
        let zero = Number::new(256, Z);
        assert_eq!(checked_narrow(&zero, "test", 1e-14).unwrap().abs(), 0.);
    }
}
