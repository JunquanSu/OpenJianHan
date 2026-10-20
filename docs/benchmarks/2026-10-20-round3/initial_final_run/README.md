# Initial measurement before the scalar-inline correction

These complete measurements preceded the final Julia scalar-query fix.
The initial paired check identified extra overhead after the common radial
transformation was extracted into a helper for the new batch API.

The correction marks `transformed_radial_state` as `@inline`; its arithmetic
and numerical acceptance conditions are unchanged. The final scalar hot-path
instructions match the original implementation after generated symbol names
are removed. The final run in the parent directory repeats the entire common
sweep and the seven-mode paired Julia check. No rows here are substituted into
that final dataset to select better timings.

The native kernels and Python wrapper are identical in the two complete runs.
Differences in their timings illustrate run-to-run variability on this scale.
The environment record retains the source hashes at the initial measurement.
`julia_source.tar.gz` contains the exact Julia numerical sources for that run.
Documentation and the supplemental benchmark script subsequently changed;
the numerical difference is the single inline annotation and its explanation.
