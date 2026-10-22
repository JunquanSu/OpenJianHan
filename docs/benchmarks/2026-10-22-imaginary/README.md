# Imaginary-frequency and branch-cut diagnostic snapshot

Recorded 2026-10-22 against numerical commit
`8a50fb0255dfb767331cff10037c986b1875add9`, macOS arm64, Julia 1.11.9.
Production numerical sources and CR thresholds are unchanged. This is an
accuracy/branch diagnostic snapshot, not a warmed performance benchmark.

Read the [full report](../../imaginary_frequencies_and_branch_cuts.md) for the
mathematics, interpretation, failure causes and repair directions.

## Main evidence

| File | Meaning |
|---|---|
| [branch_diagnostics.png](branch_diagnostics.png), [SVG](branch_diagnostics.svg) | Scalar/gravitational angular sheet exchange, radial lateral limits and precision comparisons |
| [imaginary_failure_modes.png](imaginary_failure_modes.png), [SVG](imaginary_failure_modes.svg) | Intermediate-radius radial query contamination and angular-tail cancellation |
| [diagnostic_summary.json](diagnostic_summary.json) | 112 Julia case outcomes, numerical source hashes and 14 feature/data consistency checks |
| [julia_smoke_summary.csv](julia_smoke_summary.csv) | 20 pure-imaginary cases, including all six exceptions |
| [julia_precision_comparison.csv](julia_precision_comparison.csv) | Joint precision/tolerance/method sensitivity checks; differences are not certified exact errors |
| [radial_cut_limits.csv](radial_cut_limits.csv) | Projective state differences at r=3,5,10 for all lateral tests |
| [angular_monodromy.csv](angular_monodromy.csv), [angular_spin_monodromy.csv](angular_spin_monodromy.csv) | One/two loops at 3 truncations ×2 step counts for scalar and gravitational modes |
| [angular_ep_high_precision.csv](angular_ep_high_precision.csv) | Independent 192-bit characteristic-determinant refinement of the scalar branch point |
| [angular_pure_imaginary.csv](angular_pure_imaginary.csv), [angular_cr_refinement.csv](angular_cr_refinement.csv) | 48 angular cases, raw CR failures and independent Rayleigh-value checks |
| [angular_pointwise_precision.csv](angular_pointwise_precision.csv) | Degree160/192 reference, separated coefficient/summation errors and absolute/relative residuals |
| [inherited_angular_cut.csv](inherited_angular_cut.csv) | Radial solutions at identical frequency after zero/one/two angular loops |
| [julia_ray_ab.csv](julia_ray_ab.csv) | Controlled temporary-source experiment changing only the exact-axis ray sign, with/without WKB |
| [native_branch_analysis.json](native_branch_analysis.json) | Combined native 308-stage/528-query outcomes and cross-kernel discrepancies |
| [native_detailed_comparisons.csv](native_detailed_comparisons.csv), [native_branch_sides.csv](native_branch_sides.csv) | Per-component/radius discrepancies and signed-zero/lateral effects |
| [radial_audit_query_route.csv](radial_audit_query_route.csv) | Actual query path, nearest anchor and stable scaled-inward comparison |
| [radial_audit_query_seed_sensitivity.csv](radial_audit_query_seed_sensitivity.csv) | Stability of the inward reference under a valid seed-position change |
| [radial_audit_low_boundary.csv](radial_audit_low_boundary.csv) | Tricomi-cut, signed-zero, CR and minimal-solution root diagnostics |
| [radial_audit_frobenius.csv](radial_audit_frobenius.csv), [radial_audit_amplification.csv](radial_audit_amplification.csv) | Resonances and approximate exponential conditioning factors |
| [angular_summary.txt](angular_summary.txt), [native_findings.md](native_findings.md), [radial_audit_findings.txt](radial_audit_findings.txt) | Detailed experiment notes and exact reproduction commands |
| [experiment_manifest.json](experiment_manifest.json) | Final diagnostic-script hashes and hashes of every retained data/log/figure artifact |

The five `julia_*.json` suite files retain every state, stage, error and
backtrace. Their individual flushed key/value CSV files are in [cases/](cases/).
Native `*.jsonl` files retain full stage and query records; their metadata
records interpreter/library versions, inputs and library hashes. Logs are in
[logs/](logs/).

## Successful return does not mean certified accuracy

`returned_checks_pass` means finite queried states and small local radial ODE
residuals. It is not a global boundary-condition guarantee. Four raw angular
CR failures, six Julia construction exceptions, and large cross-method/native
disagreements are retained deliberately.

Files containing `unscaled` record failed exploratory query references and
**must not be used as truth data**. The final inward reference uses scaled
seeds and unchanged CR acceptance thresholds, with seed-position sensitivity
below `2.28e-13` for `(R,Rr)` in the twelve retained checks.
`angular_pointwise_precision_exploratory_L112.csv` is also an insufficient
exploratory reference. The report uses the degree160/192 file instead.

Numerical scripts were formatted after execution. Julia AST preservation was
checked; Python received formatting-only changes. The final script hashes in
the manifest identify the readable reproduction code. Earlier native metadata
retains its execution-time script hash and unchanged library hashes.

## Reproduce data-derived checks and figures

These commands consume this archive without rerunning numerical solves:

```sh
python3 validation/summarize_imaginary_frequencies.py \
    --directory docs/benchmarks/2026-10-22-imaginary
julia --project=examples/plotting examples/plotting/plot_imaginary_frequencies.jl \
    docs/benchmarks/2026-10-22-imaginary
```

They overwrite derived summaries/figures in the supplied directory; use a
scratch copy to preserve this recorded snapshot and its manifest. To rerun the
numerical experiments, follow the [report](../../imaginary_frequencies_and_branch_cuts.md#reproduce-the-diagnostics).
All new scripts are in [validation/](../../../validation/) and
[examples/plotting/](../../../examples/plotting/).
