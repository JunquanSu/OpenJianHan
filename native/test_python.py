"""Cross-language numerical and Python interface acceptance tests.

Run after building both native libraries:
  PYTHONPATH=bindings/python python3 native/test_python.py
"""
import csv
import math
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bindings" / "python"))
from jianghan import Library, ConvergenceError, separation_constant


def read_csv(name):
    with (ROOT / "native" / "testdata" / name).open() as stream:
        return list(csv.DictReader(stream))


def complex_values(row, names):
    return np.array([complex(float(row[n + "_re"]), float(row[n + "_im"])) for n in names])


def relative(a, b):
    return float(np.max(abs(a - b) / np.maximum(abs(b), 1e-280)))


class NativeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        (ROOT / "output").mkdir(exist_ok=True)
        cls.modes = read_csv("modes.csv")
        cls.reference = read_csv("reference.csv")
        cls.big_amplitudes = {int(x["id"]): x for x in read_csv("amplitudes_big.csv")}
        cls.libraries = [Library("cpp"), Library("rust")]
        cls.metrics = []
        cls.identity = {"cpp": [], "rust": []}

    def test_all_modes(self):
        for lib in self.libraries:
            for mode in self.modes:
                with self.subTest(backend=lib.backend, mode=mode["id"]):
                    s, l, m = (int(mode[k]) for k in ("s", "l", "m"))
                    a = float(mode["a"])
                    omega = complex(float(mode["omega_re"]), float(mode["omega_im"]))
                    lam = complex(float(mode["lambda_re"]), float(mode["lambda_im"]))
                    records = [
                        x for x in self.reference if float(x["id"]) == float(mode["id"])
                    ]
                    rs = np.array([float(x["r"]) for x in records])
                    ref = np.array(
                        [
                            complex_values(
                                x, [f"{b}_{d}" for b in ("in", "up") for d in range(3)]
                            )
                            for x in records
                        ]
                    )
                    ampref = complex_values(
                        records[0], ("Binc", "Bref", "Btrans", "Cinc", "Cref", "Ctrans")
                    )
                    with lib.solve(s, l, m, a, omega, lambda_=lam) as sol:
                        diag = sol.diagnostics()
                        self.assertGreater(diag["cr_checks"], 4)
                        self.assertLessEqual(diag["cr_max_acceptance_ratio"], 1)
                        self.assertTrue(all(math.isfinite(x) for x in diag.values()))
                        batch = sol.evaluate_batch(rs)
                        self.identity[lib.backend].append(batch.copy())
                        self.assertTrue(np.isfinite(batch).all())
                        error = relative(batch, ref)
                        self.assertLess(error, 2e-7)
                        amps = sol.amplitudes()
                        av = np.array(list(amps.values()))
                        self.assertTrue(np.isfinite(av).all())
                        conditions = np.array(list(sol.connection_condition().values()))
                        self.assertTrue((conditions >= 1 - 1e-14).all())
                        # Cref/Bref can be numerically zero: report their raw
                        # relative error, but test the determinant's backward
                        # error scale rather than divide by an unresolved zero.
                        ac = np.array(
                            [
                                conditions[0],
                                conditions[1],
                                1,
                                conditions[3],
                                conditions[2],
                                1,
                            ]
                        )
                        if int(mode["id"]) in self.big_amplitudes:
                            ampref = complex_values(
                                self.big_amplitudes[int(mode["id"])],
                                ("Binc", "Bref", "Btrans", "Cinc", "Cref", "Ctrans"),
                            )
                        ae = abs(av - ampref) / np.maximum(abs(ampref), 1e-280)
                        amperror = float(max(ae))
                        # κ*|computed amplitude| estimates the sum of the
                        # determinant terms. This remains an absolute check
                        # when the high-precision reflected amplitude is zero.
                        scale = np.array(
                            [max(abs(av[0]), abs(av[1]))] * 2
                            + [abs(av[2])]
                            + [max(abs(av[3]), abs(av[4]))] * 2
                            + [abs(av[5])]
                        )
                        np.multiply(ac, abs(av), out=scale, where=np.isfinite(ac))
                        # Empirical consistency budget includes observed global
                        # state error as well as accumulated local tolerance.
                        # This does NOT certify a tiny reflection's relative error.
                        propagation_budget = max(error, 1e-13 * diag["cr_checks"])
                        bound = np.maximum(2e-7 * abs(ampref), propagation_budget * scale)
                        self.assertTrue(
                            (abs(av - ampref) <= bound).all(),
                            f"amplitude absolute error={abs(av-ampref)}, bounds={bound}",
                        )
                        resolved_amperror = float(max(ae[ac < 1e4], default=0))
                        residuals, wronskians = [], []
                        for r, got in zip(rs, batch):
                            np.testing.assert_array_equal(sol.evaluate(r), got)
                            kappa = math.sqrt((1 - a) * (1 + a))
                            delta = (r - 1 - kappa) * (r - 1 + kappa)
                            K = (r * r + a * a) * omega - m * a
                            V = (
                                lam
                                - 4j * s * omega * r
                                - (K * K - 2j * s * (r - 1) * K) / delta
                            )
                            for y, d, dd in (got[:3], got[3:]):
                                terms = (delta * dd, 2 * (s + 1) * (r - 1) * d, -V * y)
                                residuals.append(abs(sum(terms)) / max(map(abs, terms)))
                            t1, t2 = got[0] * got[4], got[1] * got[3]
                            condition = (abs(t1) + abs(t2)) / max(abs(t1 - t2), 1e-280)
                            if condition < 1e4:
                                w = delta ** (s + 1) * (t1 - t2)
                                wronskians.append(
                                    abs(w - 2j * omega * amps["Binc"] * amps["Ctrans"])
                                    / abs(w)
                                )
                        self.assertLess(max(residuals), 1e-8)
                        self.assertLess(max(wronskians, default=0), 2e-7)
                        unit = sol.evaluate_batch(rs, normalization="unit")
                        np.testing.assert_allclose(
                            unit[:, :3], batch[:, :3] / amps["Btrans"], rtol=2e-14
                        )
                        np.testing.assert_allclose(
                            unit[:, 3:], batch[:, 3:] / amps["Ctrans"], rtol=2e-14
                        )
                        dest = np.empty_like(batch)
                        self.assertIs(sol.evaluate_batch(rs, out=dest), dest)
                        np.testing.assert_array_equal(dest, batch)
                        self.metrics.append(
                            dict(
                                backend=lib.backend,
                                id=mode["id"],
                                a=a,
                                omega_re=omega.real,
                                omega_im=omega.imag,
                                state_relative=error,
                                amplitudes_relative=amperror,
                                residual=max(residuals),
                                resolved_amplitudes_relative=resolved_amperror,
                                amplitude_reference=(
                                    "BigFloat192"
                                    if int(mode["id"]) in self.big_amplitudes
                                    else "JuliaFloat64"
                                ),
                                unresolved_reflections=int(ac[1] >= 1e4)
                                + int(ac[4] >= 1e4),
                                max_matching_condition=float(max(ac)),
                                resolved_wronskian=max(wronskians, default=0),
                                **diag,
                            )
                        )

    def test_angular(self):
        # Compare independently implemented NumPy angular solve with Julia fixture.
        for mode in self.modes:
            s, l, m = (int(mode[k]) for k in ("s", "l", "m"))
            c = float(mode["a"]) * complex(float(mode["omega_re"]), float(mode["omega_im"]))
            expected = complex(float(mode["lambda_re"]), float(mode["lambda_im"]))
            value = separation_constant(s, l, m, c)
            self.assertLess(abs(value - expected) / max(1, abs(expected)), 2e-12)
            for lib in self.libraries:
                native = lib.separation_constant(s, l, m, c)
                self.assertLess(abs(native - expected) / max(1, abs(expected)), 2e-12)

    def test_lifetime_and_errors(self):
        for lib in self.libraries:
            sol = lib.solve(-2, 2, 2, 0.7, 0.5)
            self.assertEqual(sol.evaluate_batch([]).shape, (0, 6))
            for r in (1.0, float("nan"), float("inf")):
                with self.assertRaises(ConvergenceError):
                    sol.evaluate(r)
            with self.assertRaises(ValueError):
                sol.evaluate(10, normalization="typo")
            with self.assertRaises(ValueError):
                sol.evaluate_batch([10], out=np.zeros((1, 6), dtype=np.float64))
            with self.assertRaises(ValueError):
                sol.evaluate_batch([[10]])
            with self.assertRaises(ValueError):
                sol.derivatives("bad", 10)
            with self.assertRaises(ValueError):
                sol.derivatives("in", 10, 10**12)
            with self.assertRaises(ValueError):
                lib.solve(-2, 2**32 + 2, 2**32 + 2, 0.7, 0.5, lambda_=2)
            with self.assertRaises(ValueError):
                lib.solve(-2, 2, 2, 0.7, 0.5, lambda_=2, order=2**32 + 40)
            unaligned_in = np.ndarray((1,), dtype=np.float64, buffer=bytearray(9), offset=1)
            unaligned_in[0] = 10
            np.testing.assert_array_equal(
                sol.evaluate_batch(unaligned_in), sol.evaluate_batch([10])
            )
            unaligned_out = np.ndarray(
                (1, 6), dtype=np.complex128, buffer=bytearray(97), offset=1
            )
            with self.assertRaises(ValueError):
                sol.evaluate_batch([10], out=unaligned_out)
            for args in ((-2, 1, 2, 0.7, 0.5), (-2, 2, 2, 1.0, 0.5), (-2, 2, 2, 0.7, 0.0)):
                with self.assertRaises((ValueError, ConvergenceError)):
                    lib.solve(*args, lambda_=2)
            for options in (dict(tolerance=0), dict(tolerance=1e-20), dict(order=2)):
                with self.assertRaises(ConvergenceError):
                    lib.solve(-2, 2, 2, 0.7, 0.5, lambda_=2, **options)
            out = sol.derivatives("in", 10, 5)
            self.assertTrue(np.isfinite(out).all())
            np.testing.assert_allclose(out[:3], sol.evaluate(10)[:3], rtol=1e-13)
            sol.close()
            sol.close()
            with self.assertRaises(RuntimeError):
                sol.evaluate(10)

    def test_green_and_modes(self):
        for lib in self.libraries:
            with lib.solve(-2, 2, 2, 0.7, 0.5) as sol:
                r = 10.0
                h = 1e-4

                def jump(step):
                    return (
                        sol.green_function(r + step, r)
                        - 2 * sol.green_function(r, r)
                        + sol.green_function(r - step, r)
                    ) / step

                # Cancel O(h) smooth-background curvature without imposing
                # an unrealistically tiny subtraction step.
                discontinuity = 2 * jump(h / 2) - jump(h)
                delta = r * r - 2 * r + 0.7**2
                self.assertLess(abs(delta * discontinuity - 1), 2e-6)
                self.assertTrue(
                    np.isfinite(sol.boundary_determinant(rho_h=0.1j, rho_inf=0.2))
                )
            root = lib.find_mode(-2, 2, 2, 0.0, 0.37 - 0.09j)
            self.assertLess(abs(root["omega"] - (0.373671684418 - 0.088962315689j)), 2e-8)

    @classmethod
    def tearDownClass(cls):
        for backend, arrays in cls.identity.items():
            if arrays:
                np.concatenate(arrays).tofile(
                    ROOT / "output" / f"{backend}_python_values.bin"
                )
        if cls.metrics:
            path = ROOT / "output" / "native_validation.csv"
            path.parent.mkdir(exist_ok=True)
            with path.open("w") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(cls.metrics[0]))
                writer.writeheader()
                writer.writerows(cls.metrics)


if __name__ == "__main__":
    unittest.main(verbosity=2)
