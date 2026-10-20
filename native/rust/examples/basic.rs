//! Minimal safe-Rust usage and a convenient debugger entry point.
use jianghan_rust::{separation_constant, Solution, C};

fn main() -> Result<(), String> {
    // Dimensionless Kerr parameters in units M=G=c=1.
    let (s, l, m) = (-2, 2, 2);
    let a = 0.7;
    let omega = C::new(0.5, 0.0);
    let c = C::new(a * omega.re, a * omega.im);

    // Angular and radial work are explicit, so either phase can be debugged alone.
    let lambda = separation_constant(s, l, m, c, 2e-14)?;
    let solution = Solution::create(s, l, m, a, omega, lambda, 1e-13, 40)?;

    // true requests unit transmission amplitudes for Rin and Rup.
    let state = solution.evaluate(10.0, true)?;
    for (name, value) in ["Rin", "dRin/dr", "d²Rin/dr²", "Rup", "dRup/dr", "d²Rup/dr²"]
        .iter()
        .zip(state)
    {
        println!("{name:10} = {:+.12e} {:+.12e}i", value.re, value.im);
    }

    let report = solution.diagnostics();
    println!(
        "CR checks: {}; largest acceptance ratio: {:.6e}",
        report[0], report[2]
    );
    Ok(())
}
