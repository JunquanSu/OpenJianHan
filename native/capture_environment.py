"""Record the machine, benchmark contract and exact source hashes for a run."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SOURCE_SUFFIXES = {".jl", ".rs", ".cpp", ".hpp", ".h", ".py", ".sh"}
SKIP_DIRECTORIES = {"target", "build", "tmp", "__pycache__"}


def command_output(arguments):
    """Return a read-only version query, retaining a useful failure diagnostic."""
    try:
        return subprocess.check_output(
            arguments, text=True, stderr=subprocess.STDOUT
        ).strip()
    except (OSError, subprocess.CalledProcessError) as error:
        return f"unavailable: {error}"


def source_hashes(source_root):
    paths = []
    for directory in ("src", "bindings", "native", "examples", "test", "validation"):
        for parent, subdirectories, names in os.walk(source_root / directory):
            subdirectories[:] = [
                name for name in subdirectories if name not in SKIP_DIRECTORIES
            ]
            for name in names:
                path = Path(parent) / name
                if path.suffix in SOURCE_SUFFIXES or name in ("Cargo.toml", "Cargo.lock"):
                    paths.append(path)
    paths.extend(
        source_root / name
        for name in ("Project.toml", "Manifest.toml")
        if (source_root / name).exists()
    )
    return {
        str(path.relative_to(source_root)): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(paths)
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-root", type=Path, default=ROOT)
    parser.add_argument(
        "--output", type=Path, default=ROOT / "output/benchmark_environment.json"
    )
    parser.add_argument("--samples", type=int, default=15)
    arguments = parser.parse_args()
    if arguments.samples < 2:
        parser.error("--samples must be at least 2")

    rustc = shutil.which("rustc")
    if rustc is None:
        installed = sorted(
            (ROOT / "tmp/rust-toolchain/rustup/toolchains").glob("*/bin/rustc")
        )
        rustc = str(installed[-1]) if installed else "rustc"
    cpu = (
        command_output(["sysctl", "-n", "machdep.cpu.brand_string"])
        if platform.system() == "Darwin"
        else platform.processor()
    )
    record = {
        "recorded_at_utc": datetime.now(timezone.utc).isoformat(),
        "cpu": cpu,
        "system": platform.platform(),
        "python": platform.python_version(),
        "python_executable": sys.executable,
        "numpy": np.__version__,
        "julia": command_output([os.environ.get("JH_JULIA_BIN", "julia"), "--version"]),
        "rust": command_output([rustc, "--version"]),
        "clang": command_output([os.environ.get("CXX", "c++"), "--version"]).splitlines()[
            0
        ],
        "threads": 1,
        "samples": arguments.samples,
        "rust_direct_samples": 10,
        "tolerance": 1e-13,
        "order": 40,
        "points": 1000,
        "outputs_per_point": "Rin,dRin,ddRin,Rup,dRup,ddRup, all complex128",
        "cr": "mandatory independent real/imaginary Richardson stencils",
        "flags_cpp": "-std=c++17 -O3 -DNDEBUG -fPIC; no fast-math",
        "flags_rust": "opt-level=3, lto=thin, codegen-units=1; no fast-math",
        "source_sha256": source_hashes(arguments.source_root.resolve()),
        "input_sha256": {
            str(path.relative_to(arguments.source_root)): hashlib.sha256(
                path.read_bytes()
            ).hexdigest()
            for path in sorted((arguments.source_root / "native/testdata").glob("*.csv"))
        },
    }
    arguments.output.parent.mkdir(parents=True, exist_ok=True)
    arguments.output.write_text(json.dumps(record, indent=2) + "\n")
    print(f"Recorded {len(record['source_sha256'])} source hashes in {arguments.output}")


if __name__ == "__main__":
    main()
