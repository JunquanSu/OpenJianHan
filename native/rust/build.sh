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

# Replacing an inode atomically keeps already-loaded backend handles valid while
# another process builds a candidate. Do not truncate a mapped shared library.
publish_artifact() {
    artifact_source=$1
    artifact_destination=$2
    artifact_temporary=$(mktemp "$artifact_destination.XXXXXX")
    cp -p "$artifact_source" "$artifact_temporary"
    mv -f "$artifact_temporary" "$artifact_destination"
}

case "$(uname -s)" in
    Darwin) publish_artifact "$TASK_ROOT/native/rust/target/release/libjianghan_rust.dylib" "$TASK_ROOT/native/build/libjianghan_rust.dylib" ;;
    *) publish_artifact "$TASK_ROOT/native/rust/target/release/libjianghan_rust.so" "$TASK_ROOT/native/build/libjianghan_rust.so" ;;
esac
publish_artifact "$TASK_ROOT/native/rust/target/release/jianghan-rust-benchmark" "$TASK_ROOT/native/build/jianghan-rust-benchmark"
