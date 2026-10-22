"""Retain exact-input before/after errors against the archived failed bank runs.

First run with --prepare, run lateral_before_after_reference.jl, then rerun
without --prepare. Old JSONL states are immutable; both new kernels receive
exactly the archived supplied lambda, not a newly computed angular eigenvalue.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
DIRECTORY = ROOT / "output/lateral_repair"
sys.path.insert(0, str(ROOT / "bindings/python"))
from jianghan import Library


def records():
    result = []
    for side in ("left", "right"):
        source = ROOT / f"docs/benchmarks/2026-10-22-imaginary/native_{side}_limit.jsonl"
        for line in source.read_text().splitlines():
            record = json.loads(line)
            if record["operation"] == "radial_explicit":
                result.append(record)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare", action="store_true")
    args = parser.parse_args()
    DIRECTORY.mkdir(exist_ok=True)
    old = records()
    cases = {(r["omega_re"], r["omega_im"], *r["supplied_lambda"]) for r in old}
    if args.prepare:
        with (DIRECTORY / "before_after_inputs.csv").open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("omega_re", "omega_im", "lambda_re", "lambda_im"))
            writer.writerows(sorted(cases))
        return
    references = {}
    with (DIRECTORY / "before_after_reference.csv").open() as stream:
        for row in csv.DictReader(stream):
            key = tuple(
                float(row[k])
                for k in ("omega_re", "omega_im", "lambda_re", "lambda_im", "r")
            )
            references.setdefault(key, {})[int(row["component"])] = complex(
                float(row["re"]), float(row["im"])
            )
    # A copy identifies the exact binary loaded, even if a later build replaces it.
    libraries, hashes = {}, {}
    for backend in ("cpp", "rust"):
        extension = ".dylib" if sys.platform == "darwin" else ".so"
        source = ROOT / f"native/build/libjianghan_{backend}{extension}"
        payload = source.read_bytes()
        digest = hashlib.sha256(payload).hexdigest()
        target = ROOT / f"tmp/lateral_validation_libraries/{backend}_{digest}{extension}"
        target.parent.mkdir(parents=True, exist_ok=True)
        if not target.exists():
            target.write_bytes(payload)
        libraries[backend] = Library(backend, path=target)
        hashes[backend] = digest
    fields = (
        "backend",
        "omega_re",
        "omega_im",
        "lambda_re",
        "lambda_im",
        "r",
        "component",
        "reference_abs",
        "before_abs",
        "after_abs",
        "before_relative_error",
        "after_relative_error",
        "before_cr_ratio",
        "after_cr_ratio",
    )
    with (DIRECTORY / "before_after.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for record in old:
            re, im = record["omega_re"], record["omega_im"]
            lr, li = record["supplied_lambda"]
            backend = record["backend"]
            old_cr = next(
                e["diagnostics"]["cr_max_acceptance_ratio"]
                for e in record["events"]
                if "diagnostics" in e
            )
            with libraries[backend].solve(
                -2, 2, 2, 0.7, complex(re, im), lambda_=complex(lr, li)
            ) as sol:
                new_cr = sol.diagnostics()["cr_max_acceptance_ratio"]
                for event in record["events"]:
                    if "states" not in event:
                        continue
                    radius = event["radius"]
                    actual = sol.evaluate(radius)
                    reference = references[re, im, lr, li, radius]
                    for component, pair in enumerate(event["states"], 1):
                        before = complex(*pair)
                        after = actual[component - 1]
                        truth = reference[component]
                        writer.writerow(
                            dict(
                                backend=backend,
                                omega_re=re,
                                omega_im=im,
                                lambda_re=lr,
                                lambda_im=li,
                                r=radius,
                                component=component,
                                reference_abs=abs(truth),
                                before_abs=abs(before),
                                after_abs=abs(after),
                                before_relative_error=abs(before - truth) / abs(truth),
                                after_relative_error=abs(after - truth) / abs(truth),
                                before_cr_ratio=old_cr,
                                after_cr_ratio=new_cr,
                            )
                        )
                    stream.flush()
    (DIRECTORY / "before_after_binaries.json").write_text(
        json.dumps(hashes, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
