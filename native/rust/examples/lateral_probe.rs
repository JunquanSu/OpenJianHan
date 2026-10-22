//! Readable standalone lateral-axis sweep. The default separation constant is
//! fixed at four, so a radial discontinuity cannot come from angular tracking.
use jianghan_rust::{separation_constant, Solution, C};

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let angular = args.iter().any(|s| s == "--angular");
    let selected_epsilon = args.iter().find_map(|s| {
        s.strip_prefix("--epsilon=")
            .and_then(|v| v.parse::<f64>().ok())
    });
    let selected_real = args.iter().find_map(|s| {
        s.strip_prefix("--real-sign=")
            .and_then(|v| v.parse::<f64>().ok())
    });
    let selected_imag = args.iter().find_map(|s| {
        s.strip_prefix("--imag-sign=")
            .and_then(|v| v.parse::<f64>().ok())
    });
    let magnitudes: Vec<f64> = args.iter().filter_map(|s| s.parse().ok()).collect();
    let magnitudes = if magnitudes.is_empty() {
        vec![1e-4, 1e-3, 0.1, 1., 5., 10., 30.]
    } else {
        magnitudes
    };
    println!("omega_re,omega_im,r,lambda_re,lambda_im,status,cr_ratio,Rin_re,Rin_im,dRin_re,dRin_im,ddRin_re,ddRin_im,Rup_re,Rup_im,dRup_re,dRup_im,ddRup_re,ddRup_im");
    for sigma in magnitudes {
        for epsilon in selected_epsilon.map_or_else(|| vec![1e-3, 1e-6, 1e-8], |x| vec![x]) {
            for sr in selected_real.map_or_else(|| vec![-1., 1.], |x| vec![x]) {
                for si in selected_imag.map_or_else(|| vec![-1., 1.], |x| vec![x]) {
                    let w = C::new(sr * epsilon, si * sigma);
                    let lambda = if angular {
                        separation_constant(-2, 2, 2, w * 0.7, 2e-14).unwrap()
                    } else {
                        C::new(4., 0.)
                    };
                    match Solution::create(-2, 2, 2, 0.7, w, lambda, 1e-13, 40) {
                        Ok(solution) => {
                            for r in [3., 5., 10.] {
                                match solution.evaluate(r, false) {
                                    Ok(state) => {
                                        print!(
                                            "{},{},{},{},{},ok,{}",
                                            w.re,
                                            w.im,
                                            r,
                                            lambda.re,
                                            lambda.im,
                                            solution.diagnostics()[2]
                                        );
                                        for z in state {
                                            print!(",{},{}", z.re, z.im);
                                        }
                                        println!();
                                    }
                                    Err(e) => println!(
                                        "{},{},{},{},{},\"{}\",{}",
                                        w.re,
                                        w.im,
                                        r,
                                        lambda.re,
                                        lambda.im,
                                        e.replace('"', "'"),
                                        solution.diagnostics()[2]
                                    ),
                                }
                            }
                        }
                        Err(e) => println!(
                            "{},{},0,{},{},\"{}\",",
                            w.re,
                            w.im,
                            lambda.re,
                            lambda.im,
                            e.replace('"', "'")
                        ),
                    }
                }
            }
        }
    }
}
