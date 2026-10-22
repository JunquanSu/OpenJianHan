"""Check native Green output when its separate radial factors exceed Float64."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bindings/python"))
from jianghan import Library


def main():
    reference_path = ROOT / "output/lateral_repair/interface_reference.csv"
    references = [
        row
        for row in csv.DictReader(reference_path.open())
        if float(row["omega_re"]) == -1e-8
        and float(row["omega_im"]) == 100
        and row["kind"] == "green"
        and float(row["r"]) == 10
        and float(row["rprime"]) == 10
    ]
    assert len(references) == 1, "Generate the independent Julia interface reference first"
    expected = complex(float(references[0]["re"]), float(references[0]["im"]))
    library = Library("cpp")
    record = dict(
        backend_version=library.version,
        omega_re=-1e-8,
        omega_im=100,
        lambda_re=4,
        r=10,
        rprime=10,
        expected=[expected.real, expected.imag],
        binary_sha256=hashlib.sha256(Path(library.path).read_bytes()).hexdigest(),
        reference_sha256=hashlib.sha256(reference_path.read_bytes()).hexdigest(),
    )
    start = time.perf_counter()
    try:
        with library.solve(-2, 2, 2, 0.7, -1e-8 + 100j, lambda_=4) as solution:
            record["construction_seconds"] = time.perf_counter() - start
            try:
                solution.evaluate(10)
                record["raw_evaluation_unexpectedly_succeeded"] = True
            except Exception as error:
                record["raw_eval_error"] = str(error)
            start = time.perf_counter()
            value = solution.green_function(10, 10)
            record.update(
                green=[value.real, value.imag],
                green_seconds=time.perf_counter() - start,
                relative_error=abs(value - expected) / abs(expected),
                cr=solution.diagnostics(),
            )
    except Exception as error:
        record["error"] = str(error)
    (ROOT / "output/lateral_repair/cpp_green_large_fixture.json").write_text(
        json.dumps(record, indent=2) + "\n"
    )
    print(json.dumps(record, indent=2))
    assert record.get("relative_error", float("inf")) < 1e-12
    assert "raw_eval_error" in record


if __name__ == "__main__":
    main()
