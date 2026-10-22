"""Run existing C ABI/Python tests for C++ without changing shared test outputs.

Optionally supply a pre-repair library to check the real-frequency hot path
bit for bit at 1,000 radii for every real mode in the frozen 27-mode suite.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "native"))
import test_python as existing


class CppTests(existing.NativeTests):
    @classmethod
    def setUpClass(cls):
        cls.modes = existing.read_csv("modes.csv")
        cls.reference = existing.read_csv("reference.csv")
        cls.big_amplitudes = {
            int(row["id"]): row for row in existing.read_csv("amplitudes_big.csv")
        }
        cls.libraries = [existing.Library("cpp")]
        cls.metrics = []
        cls.identity = {"cpp": []}

    @classmethod
    def tearDownClass(cls):
        path = ROOT / "output/lateral_repair/cpp_legacy_validation.csv"
        if cls.metrics:
            with path.open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(cls.metrics[0]))
                writer.writeheader()
                writer.writerows(cls.metrics)


def real_path_comparison(baseline):
    current = existing.Library("cpp")
    previous = existing.Library("cpp", baseline)
    assert (
        current.dll._handle != previous.dll._handle
    ), "Baseline resolved to current library"
    results = []
    for row in existing.read_csv("modes.csv"):
        if float(row["omega_im"]) != 0:
            continue
        spin, ell, azimuth = (int(row[key]) for key in ("s", "l", "m"))
        a, omega = float(row["a"]), float(row["omega_re"])
        separation = complex(float(row["lambda_re"]), float(row["lambda_im"]))
        radii = np.linspace(1 + np.sqrt((1 - a) * (1 + a)) + 0.02, 100, 1000)
        with current.solve(spin, ell, azimuth, a, omega, lambda_=separation) as new:
            with previous.solve(spin, ell, azimuth, a, omega, lambda_=separation) as old:
                states_equal = np.array_equal(
                    new.evaluate_batch(radii), old.evaluate_batch(radii)
                )
                amplitudes_equal = new.amplitudes() == old.amplitudes()
                diagnostics_equal = new.diagnostics() == old.diagnostics()
                results.append(
                    dict(
                        mode=int(row["id"]),
                        points=len(radii),
                        states_bitwise_equal=states_equal,
                        amplitudes_bitwise_equal=amplitudes_equal,
                        diagnostics_equal=diagnostics_equal,
                    )
                )
    manifest = dict(
        baseline=str(baseline),
        baseline_version=previous.version,
        baseline_sha256=hashlib.sha256(baseline.read_bytes()).hexdigest(),
        current_sha256=hashlib.sha256(Path(current.path).read_bytes()).hexdigest(),
        backend_version=current.version,
        results=results,
    )
    (ROOT / "output/lateral_repair/cpp_real_path_regression.json").write_text(
        json.dumps(manifest, indent=2) + "\n"
    )
    assert all(
        row["states_bitwise_equal"]
        and row["amplitudes_bitwise_equal"]
        and row["diagnostics_equal"]
        for row in results
    ), "Real-frequency path changed against the pre-repair build"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path)
    args = parser.parse_args()
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(CppTests)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    if not result.wasSuccessful():
        raise SystemExit(1)
    if args.baseline:
        real_path_comparison(args.baseline)
