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
fn ordinary_complex_near_extremal_frobenius_regression() {
    // Frozen independent Julia fixture, mode 23 in native/testdata/reference.csv.
    // This ordinary QNM must keep its local Frobenius seed: evaluating a DD
    // horizon germ near its convergence boundary unnecessarily rejects it.
    let omega = C::new(0.4, -0.08);
    assert!(!crate::lateral::near_axis(omega));
    let solution = Solution::create(
        -2,
        2,
        2,
        0.9999,
        omega,
        C::new(1.3709885342923747, 0.5185016953917148),
        1e-13,
        40,
    )
    .unwrap();
    let expected = [
        C::new(-4.813826060378779e8, 1.0945114270601177e10),
        C::new(-5.225437481165212e9, 4.440876444722014e9),
        C::new(-4.205774518924821e9, -9.366784623469421e8),
        C::new(-1.1187012922290301e8, 1.506793098182438e8),
        C::new(-1.16800032550845e8, 1.2876923021785729e7),
        C::new(-5.0694466479871005e7, -5.364995914760253e7),
    ];
    let actual = solution.evaluate(10., false).unwrap();
    for (value, reference) in actual.into_iter().zip(expected) {
        assert!((value - reference).abs() / reference.abs() < 1e-8);
    }
}

#[test]
fn invalid_inputs() {
    assert!(Solution::create(-2, 2, 2, 1., C::new(0.5, 0.), real(4.), 1e-13, 40).is_err());
}

#[test]
fn green_function_source_jump() {
    let solution =
        Solution::create(-2, 2, 2, 0.7, real(0.5), real(1.696609401635342), 1e-13, 40).unwrap();
    let radius = 5.;
    let jump = |h: f64| {
        (solution.green_function(radius + h, radius).unwrap()
            - solution.green_function(radius, radius).unwrap() * 2.
            + solution.green_function(radius - h, radius).unwrap())
            / h
    };
    let discontinuity = jump(5e-5) * 2. - jump(1e-4);
    let delta = radius * radius - 2. * radius + 0.7_f64.powi(2);
    assert!((discontinuity * delta - O).abs() < 2e-6);
    assert!(solution.green_function(1., radius).is_err());
    assert!(solution.green_function(radius, f64::NAN).is_err());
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

#[test]
fn mpfr_owned_complex_and_extended_range() {
    use crate::multiprecision::Number;
    fn assert_send_sync<T: Send + Sync>() {}
    assert_send_sync::<Number>();
    assert!(crate::multiprecision::thread_safe_runtime());
    let original = Number::new(256, C::new(0.75, -0.25));
    let independent = original.clone();
    drop(original);
    let error = independent.ln().exp().sub(&independent).abs();
    assert!(error < 1e-74, "complex exp/log error={error}");

    // Both factors are outside the Float64 exponent range. Their product must
    // stay valid until the final physical-state conversion and narrowing.
    let small = Number::new(256, real(-1000.)).exp();
    let large = Number::new(256, real(1000.)).exp();
    assert!((small.mul(&large).narrow() - O).abs() < 1e-15);
}

#[test]
fn lateral_dispatch_preserves_real_fast_path() {
    use crate::lateral::near_axis;
    assert!(!near_axis(real(1e-4)));
    assert!(!near_axis(C::new(0.4, -0.08)));
    assert!(near_axis(C::new(-1e-3, -1e-4)));
    assert!(near_axis(C::new(1e-8, 30.)));
    // No promise is made about values exactly on a frequency branch cut.
    assert!(!near_axis(C::new(0., -30.)));
}

#[test]
fn lower_lateral_horizon_against_independent_512bit_germ() {
    // Reference: validation/lateral_horizon_reference.jl, 512-bit Frobenius
    // order 2048 at x=-.75, Taylor order 80 and tolerance 1e-50. An independent
    // 384-bit/order-1536/x=-.7 run agrees to better than 1e-54. Fixed lambda
    // isolates the radial problem from angular branch tracking.
    let expected = [
        C::new(-7.891378721344026e87, -1.3961162106473174e90),
        C::new(-5.189149192630166e89, -6.9748036007885e91),
        C::new(-3.2039250256545005e91, -3.475787868784581e93),
    ];
    let solution =
        Solution::create(-2, 2, 2, 0.7, C::new(1e-6, -30.), real(4.), 1e-13, 40).unwrap();
    let state = solution.evaluate(5., false).unwrap();
    for j in 0..3 {
        assert!((state[j] - expected[j]).abs() / expected[j].abs() < 1e-12);
    }
    assert!(solution.diagnostics()[2] <= 1.);
    assert!(solution.checked_amplitudes(false).is_ok());
}

#[test]
fn upper_lateral_recessive_query_against_scaled_inward_reference() {
    // Frozen Julia reference from the independently verified scaled infinity
    // seed propagated inward; r=5 used to select a contaminated outward patch.
    // Relative checks have no absolute floor: these tiny values are essential.
    let expected = [
        C::new(9.659275540536037e-62, 3.5976186042014497e-62),
        C::new(-4.708717993395737e-60, -1.7638313839761383e-60),
        C::new(2.3011989009121574e-58, 8.66952593400172e-59),
    ];
    let solution = Solution::create(-2, 2, 2, 0.7, C::new(1e-6, 30.), real(4.), 1e-13, 40).unwrap();
    let state = solution.evaluate(5., false).unwrap();
    for j in 0..3 {
        assert!((state[j + 3] - expected[j]).abs() / expected[j].abs() < 1e-12);
    }
    assert!(solution.diagnostics()[2] <= 1.);
}

#[test]
#[ignore = "large-frequency MPFR regression; run explicitly when changing lateral matching"]
fn large_lateral_connections_against_two_complex_matches() {
    // Independent Julia diagnostic: 896-bit arithmetic, tolerance 1e-128,
    // direct horizon germs and balanced infinity continuation. Matching at
    // x=.4-.4i and x=.5-.3i agrees to 1.2e-23. The former real-axis matching
    // point could not resolve the first and third coefficients at this mode.
    let expected = [
        C::new(-3.7992276588895084, 0.04017327276470763),
        C::new(-1.378440440899307e77, 5.587119964112045e77),
        C::new(-8.570247579181822e-79, -3.471250657856447e-78),
        C::new(-2.2702471403195177, 0.014695364647858629),
    ];
    let solution =
        Solution::create(-2, 2, 2, 0.7, C::new(1e-8, -100.), real(4.), 1e-13, 40).unwrap();
    let actual = solution.connections().unwrap();
    for j in 0..4 {
        assert!(
            (actual[j] - expected[j]).abs() / expected[j].abs() < 1e-12,
            "connection {j}: {:?} versus {:?}",
            actual[j],
            expected[j]
        );
    }
    assert!(solution.checked_amplitudes(false).is_ok());
    assert!(solution.boundary_determinant(real(0.), real(0.)).is_ok());
    assert!(solution.evaluate(5., false).is_ok());
    assert!(solution
        .evaluate(10., false)
        .unwrap_err()
        .contains("Float64 output range"));
    let green = solution.green_function(3., 3.).unwrap();
    let reference = C::new(3.6362256959485623e143, 5.18887559651969e142);
    assert!((green - reference).abs() / reference.abs() < 1e-14);
}

#[test]
#[ignore = "large-frequency MPFR regression; run explicitly when changing lateral queries"]
fn large_lateral_green_survives_raw_state_overflow() {
    // Independent Julia paired-precision reference from
    // validation/lateral_interface_reference.jl. Both raw factors are outside
    // the Float64 range at r=10, while their normalized Green ratio is finite.
    let solution =
        Solution::create(-2, 2, 2, 0.7, C::new(-1e-8, 100.), real(4.), 1e-13, 40).unwrap();
    assert!(solution.evaluate(10., false).is_err());
    let actual = solution.green_function(10., 10.).unwrap();
    let expected = C::new(-4.982572784914708e-5, 6.973483206006219e-9);
    assert!((actual - expected).abs() / expected.abs() < 1e-14);
}
