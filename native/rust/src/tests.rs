use crate::analyticity::{cr_check, cr_polynomial};
use crate::complex::{real, O};
use crate::polynomial::{scalar_series, series};
use crate::precision::{phase, DoubleDouble, LOG_REFERENCE};
use crate::{Solution, C};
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
        let err = DoubleDouble::from(x).ln() - reference;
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
        (amps[0] - C::new(6.5365876612287765, -4.9412038970871555)).abs() / amps[0].abs() < 1e-8
    );
    assert!(p.diagnostics()[2] <= 1.);
}

#[test]
fn invalid_inputs() {
    assert!(Solution::create(-2, 2, 2, 1., C::new(0.5, 0.), real(4.), 1e-13, 40).is_err());
}

#[test]
fn wkb_scalar_matches_differentiated_value() {
    let mode = crate::mode::RadialMode::new(-2, 2, 2, 0.7, real(100.), real(-500.)).unwrap();
    let expansion = crate::wkb::WkbExpansion::new(&mode, real(-3.));
    let weights = [C::new(0.3, -0.2), C::new(0.5, 0.1)];
    for x in [real(-3.), real(-3.01), C::new(-2.99, 0.001)] {
        let state = expansion.weighted(x, weights, false);
        let value = expansion.scalar(x, weights);
        assert_eq!(value.re.to_bits(), state[0].re.to_bits());
        assert_eq!(value.im.to_bits(), state[0].im.to_bits());
        let p = mode.normal_to_p(x, state)[0];
        let scalar = mode.normal_to_p_scalar(x, value);
        assert_eq!(scalar.re.to_bits(), p.re.to_bits());
        assert_eq!(scalar.im.to_bits(), p.im.to_bits());
    }
}

#[test]
fn banded_angular_known_and_near_zero_eigenvalues() {
    let lambda = crate::separation_constant(-2, 2, 2, real(0.35), 2.3e-14).unwrap();
    assert!((lambda - real(1.696609401635342)).abs() < 2e-13);
    assert_eq!(
        crate::separation_constant(-2, 2, 2, real(0.), 2.3e-14)
            .unwrap()
            .re,
        4.
    );
    // For s=l=m=2, A(0)=0 and d(lambda)/dc=-20/3. This stresses
    // absolute convergence when relative-to-eigenvalue error is ill-scaled.
    let tiny = crate::separation_constant(2, 2, 2, real(1e-8), 2.3e-14).unwrap();
    assert!((tiny.re + 20. / 3. * 1e-8).abs() < 2e-13);
}
