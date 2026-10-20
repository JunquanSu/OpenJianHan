# Formatting tools

These tools are optional development dependencies. They do not change the
Julia package environment or add runtime dependencies to the native libraries.
Run commands from the repository root.

## Setup

```sh
python3 -m venv tmp/format-tools
tmp/format-tools/bin/python -m pip install -r dev/requirements.txt
julia --project=dev -e 'using Pkg; Pkg.instantiate()'
```

Use the formatter versions in these files for repeatable results. Rust uses
`cargo fmt`/`rustfmt`; the validated toolchain is Rust 1.90.0. A normal Rust
installation needs its `rustfmt` component installed.

## Apply formatting

```sh
tmp/format-tools/bin/black bindings/python native/*.py
tmp/format-tools/bin/clang-format -i \
    native/include/jianghan.h native/benchmark_driver.cpp \
    native/cpp/*.cpp native/cpp/detail/*.hpp
cargo fmt --manifest-path native/rust/Cargo.toml
julia --project=dev dev/format_julia.jl
```

The Julia runner limits traversal to source directories and excludes build
products, `tmp/`, `output/` and the frozen measurement records. Optional path
arguments select only the files being edited:

```sh
julia --project=dev dev/format_julia.jl src/solver.jl bindings/julia
```

JuliaFormatter 2.14 preserves some compact binary-operator spelling. The
project's small `space_julia_operators.jl` pass inserts missing spaces using
the concrete syntax tree, preserving strings, comments, unary operators and
matrix structure. The runner compares Julia ASTs, with source locations
removed, before writing each file. A syntax difference aborts that file's
write instead of silently changing an expression. These helpers use the
pinned formatter version's syntax API.

Blank lines between conceptual blocks and explanatory comments still require
human judgment; formatters do not replace that review.

## Check without writing

```sh
tmp/format-tools/bin/black --check bindings/python native/*.py
tmp/format-tools/bin/clang-format --dry-run --Werror \
    native/include/jianghan.h native/benchmark_driver.cpp \
    native/cpp/*.cpp native/cpp/detail/*.hpp
cargo fmt --check --manifest-path native/rust/Cargo.toml
julia --project=dev dev/format_julia.jl --check
```

These checks only validate style. Numerical and ABI validation commands are in
the [developer guide](../docs/development.md).
