#!/bin/sh
set -eu
TASK_ROOT=$(CDPATH= cd -- "$(dirname -- "$0")/../.." && pwd)
if command -v cargo >/dev/null 2>&1; then
    RUST_CARGO=$(command -v cargo)
else
    export RUSTUP_HOME="$TASK_ROOT/tmp/rust-toolchain/rustup"
    export CARGO_HOME="$TASK_ROOT/tmp/rust-toolchain/cargo"
    export PATH="$CARGO_HOME/bin:$PATH"
    RUST_CARGO="$CARGO_HOME/bin/cargo"
fi
"$RUST_CARGO" build --release --offline --manifest-path "$TASK_ROOT/native/rust/Cargo.toml"
mkdir -p "$TASK_ROOT/native/build"
case "$(uname -s)" in
    Darwin) cp "$TASK_ROOT/native/rust/target/release/libjianghan_rust.dylib" "$TASK_ROOT/native/build/" ;;
    *) cp "$TASK_ROOT/native/rust/target/release/libjianghan_rust.so" "$TASK_ROOT/native/build/" ;;
esac
cp "$TASK_ROOT/native/rust/target/release/jianghan-rust-benchmark" "$TASK_ROOT/native/build/"
