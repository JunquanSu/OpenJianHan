//! Direct-Rust comparison using the same mode table and six complex outputs as
//! the foreign-function benchmarks. Warmup is excluded; ten samples are reduced
//! to their median. Solution destruction is outside the initialization timer.

use jianghan_rust::{Solution, C};
use std::hint::black_box;
use std::time::Instant;

fn median(v: &mut [f64]) -> f64 {
    v.sort_by(f64::total_cmp);
    (v[(v.len() - 1) / 2] + v[v.len() / 2]) / 2.
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let input = args
        .get(1)
        .map(String::as_str)
        .unwrap_or("native/testdata/modes.csv");
    let text = std::fs::read_to_string(input).expect("modes CSV");
    println!("language,mode_id,a,omega_re,omega_im,init_seconds,eval1000_seconds,cr_checks,cr_ratio,taylor_patches,wkb_patches,checksum");
    for row in text.lines().skip(1) {
        let f: Vec<&str> = row.split(',').collect();
        assert_eq!(f.len(), 9, "malformed mode CSV");
        // modes.csv: id,s,l,m,a,omega_re,omega_im,lambda_re,lambda_im
        let num = |j: usize| f[j].parse::<f64>().unwrap();
        let (id, s, l, m, a, w, lambda) = (
            f[0],
            num(1) as i32,
            num(2) as i32,
            num(3) as i32,
            num(4),
            C::new(num(5), num(6)),
            C::new(num(7), num(8)),
        );
        let make = || Solution::create(s, l, m, a, w, lambda, 1e-13, 40);
        let sol = make().unwrap_or_else(|e| panic!("Rust mode {id}: {e}"));
        let rp = 1. + ((1. - a) * (1. + a)).sqrt();
        let rs: Vec<f64> = (0..1000)
            .map(|j| 2. * rp + 18. * rp * j as f64 / 999.)
            .collect();
        let eval = || -> f64 {
            let mut checksum = 0.;
            for &r in &rs {
                for z in sol.evaluate(black_box(r), false).unwrap() {
                    checksum += z.re + z.im;
                }
            }
            assert!(checksum.is_finite(), "nonfinite benchmark checksum");
            black_box(checksum)
        };
        black_box(eval());
        let mut ti = Vec::new();
        let mut tq = Vec::new();
        for _ in 0..10 {
            let t = Instant::now();
            let fresh = black_box(make().unwrap());
            ti.push(t.elapsed().as_secs_f64());
            drop(fresh); // Match the C ABI timing: destruction is outside init.
        }
        let mut checksum = 0.;
        for _ in 0..10 {
            let t = Instant::now();
            checksum = eval();
            tq.push(t.elapsed().as_secs_f64());
        }
        let d = sol.diagnostics();
        println!(
            "rust,{id},{a},{},{},{:.12},{:.12},{},{},{},{},{:.15e}",
            w.re,
            w.im,
            median(&mut ti),
            median(&mut tq),
            d[0],
            d[2],
            d[3],
            d[4],
            checksum
        );
    }
}
