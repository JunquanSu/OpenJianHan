"""Python/NumPy interface to the independent Jiang–Han C++ and Rust solvers.

No Julia process is started. Angular eigenvalues and radial solutions are
computed in the selected native library. The separate ``angular_mode`` function
provides a NumPy spectral reference and angular eigenvectors.
Use ``evaluate_batch`` to amortize Python/FFI overhead.
"""
from __future__ import annotations

import ctypes as ct
import math
import pathlib
import sys

import numpy as np


class ConvergenceError(RuntimeError):
    """A native acceptance check or wrapper-level root iteration failed."""


# Field order is part of native/include/jianghan.h, shared by both backends.
# Keep these names in one place so diagnostics cannot silently relabel a buffer.
_AMPLITUDE_FIELDS = ("Binc", "Bref", "Btrans", "Cinc", "Cref", "Ctrans")
_CONNECTION_FIELDS = ("infinity_in", "infinity_out", "horizon_in", "horizon_out")
_DIAGNOSTIC_FIELDS = (
    "cr_checks",
    "cr_max_residual",
    "cr_max_acceptance_ratio",
    "taylor_patches",
    "wkb_patches",
    "cr_tolerance",
)
_RadialBuffer = ct.c_double * 12


def _guarded_frequency(omega):
    return (
        omega.real != 0
        and omega.imag != 0
        and (abs(omega.real) <= abs(omega.imag) / 4 or abs(omega) < 0.01)
    )


def _scaled_ratio(numerators, denominators=()):
    """Multiply normalized complex mantissas; restore the binary exponent once."""
    mantissa, exponent = 1 + 0j, 0
    for values, inverse in ((denominators, True), (numerators, False)):
        for value in values:
            value = complex(value)
            scale = max(abs(value.real), abs(value.imag))
            if not math.isfinite(scale):
                raise ConvergenceError("nonfinite Green-function factor")
            if scale == 0:
                if inverse:
                    raise ConvergenceError("Green function pole")
                return 0j
            _, shift = math.frexp(scale)
            normalized = complex(
                math.ldexp(value.real, -shift), math.ldexp(value.imag, -shift)
            )
            mantissa = mantissa / normalized if inverse else mantissa * normalized
            exponent += -shift if inverse else shift
            _, shift = math.frexp(max(abs(mantissa.real), abs(mantissa.imag)))
            mantissa = complex(
                math.ldexp(mantissa.real, -shift), math.ldexp(mantissa.imag, -shift)
            )
            exponent += shift
    try:
        result = complex(
            math.ldexp(mantissa.real, exponent), math.ldexp(mantissa.imag, exponent)
        )
    except OverflowError as error:
        raise ConvergenceError("physical result exceeds output range") from error
    scale = max(abs(result.real), abs(result.imag))
    if scale == 0 or math.ulp(scale) > 1e-13 * scale:
        raise ConvergenceError("physical result cannot meet Float64 output precision")
    return result


def _indices(s, l, m):
    if not all(isinstance(v, (int, np.integer)) for v in (s, l, m)):
        raise ValueError("s, l, m must be integers")
    if l < max(abs(s), abs(m)):
        raise ValueError("l must be >= max(|s|, |m|)")
    if not all(-(2**31) < v < 2**31 for v in (s, l, m)):
        raise ValueError("indices must fit the native signed 32-bit integer range")


def angular_mode(s, l, m, c, *, tol=2.3e-14, max_degree=512):
    """Return a NumPy reference eigenpair at spheroidicity ``c = a * omega``.

    The dictionary contains ``A``, ``lambda = A + c**2 - 2*m*c``, normalized
    spherical-basis ``coefficients``, the first basis degree ``lmin``, and the
    truncation estimate ``error``. Complex c follows eigenvector overlap from
    c=0, avoiding an arbitrary sort of complex eigenvalues.

    ``Library.solve`` instead uses the selected backend's native angular solver.
    """
    _indices(s, l, m)
    c = complex(c)
    if not np.isfinite(c) or not 0 < tol < 1:
        raise ValueError("finite c and 0 < tol < 1 required")
    j0 = max(abs(s), abs(m))
    degree = max(l + 12, j0 + math.ceil(2 * abs(c)) + 12)
    previous = None
    while degree <= max_degree:
        js = np.arange(j0, degree + 2, dtype=float)
        x = np.zeros((len(js), len(js)))
        diag = np.zeros_like(js)
        np.divide(-m * s, js * (js + 1), out=diag, where=js != 0)
        np.fill_diagonal(x, diag)
        k = js[:-1] + 1
        off = np.sqrt((k * k - m * m) * (k * k - s * s) / (k * k * (4 * k * k - 1)))
        ii = np.arange(len(off))
        x[ii, ii + 1] = x[ii + 1, ii] = off
        # Include one extra degree before squaring: truncating x first would
        # discard the contribution through that degree to the last diagonal.
        xx = (x @ x)[:-1, :-1]
        x = x[:-1, :-1]
        base = np.diag(js[:-1] * (js[:-1] + 1) - s * (s + 1))

        def matrix(t):
            z = c * t
            return base + 2 * s * z * x - z * z * xx

        if c.imag == 0:
            vals, vecs = np.linalg.eigh(matrix(1).real)
            value, vector = vals[l - j0], vecs[:, l - j0].astype(complex)
        else:
            vector = np.zeros(len(x), dtype=complex)
            vector[l - j0] = 1
            for t in np.linspace(0, 1, max(2, math.ceil(4 * abs(c)) + 1))[1:]:
                vals, vecs = np.linalg.eig(matrix(t))
                index = np.argmax(abs(vecs.conj().T @ vector))
                value, vector = vals[index], vecs[:, index]
        vector /= np.linalg.norm(vector)
        pivot = np.argmax(abs(vector))
        vector *= vector[pivot].conjugate() / abs(vector[pivot])
        tail = np.linalg.norm(vector[-4:])
        error = math.inf if previous is None else abs(value - previous) / max(1, abs(value))
        if tail < tol and error < tol:
            return {
                "A": complex(value),
                "lambda": complex(value + c * c - 2 * m * c),
                "coefficients": vector,
                "lmin": j0,
                "error": max(tail, error),
            }
        previous = value
        degree += 8
    raise ConvergenceError(f"angular truncation did not converge by degree {max_degree}")


def separation_constant(s, l, m, c, **kwargs):
    """Compute lambda through the independent NumPy reference angular solver."""
    return angular_mode(s, l, m, c, **kwargs)["lambda"]


class Library:
    """Load one backend and declare its C ABI signatures once.

    ``backend`` is ``"cpp"`` or ``"rust"``. ``path`` can select a debug library;
    otherwise the shared library is loaded from the project's native/build.
    Solutions retain this object to keep the library alive until they close.
    """

    def __init__(self, backend="cpp", path=None):
        if backend not in ("cpp", "rust"):
            raise ValueError("backend must be cpp or rust")
        if path is None:
            extension = ".dylib" if sys.platform == "darwin" else ".so"
            path = (
                pathlib.Path(__file__).resolve().parents[2]
                / "native"
                / "build"
                / ("libjianghan_" + backend + extension)
            )
        self.backend, self.path = backend, str(path)
        self.dll = lib = ct.CDLL(self.path)
        ptr = ct.POINTER(ct.c_double)
        signatures = {
            "jh_create": ([ct.c_int] * 3 + [ct.c_double] * 6 + [ct.c_int], ct.c_void_p),
            "jh_destroy": ([ct.c_void_p], None),
            "jh_last_error": ([], ct.c_char_p),
            "jh_eval": ([ct.c_void_p, ct.c_double, ct.c_int, ptr], ct.c_int),
            "jh_eval_batch": ([ct.c_void_p, ptr, ct.c_size_t, ct.c_int, ptr], ct.c_int),
            "jh_amplitudes": ([ct.c_void_p, ct.c_int, ptr], ct.c_int),
            "jh_diagnostics": ([ct.c_void_p, ptr], ct.c_int),
            "jh_derivatives": (
                [ct.c_void_p, ct.c_int, ct.c_double, ct.c_int, ct.c_int, ptr],
                ct.c_int,
            ),
            "jh_version": ([], ct.c_char_p),
            "jh_separation_constant": (
                [ct.c_int] * 3 + [ct.c_double] * 3 + [ptr],
                ct.c_int,
            ),
            "jh_connections": ([ct.c_void_p, ptr], ct.c_int),
            "jh_connection_condition": ([ct.c_void_p, ptr], ct.c_int),
            "jh_boundary_determinant": (
                [ct.c_void_p] + [ct.c_double] * 4 + [ptr],
                ct.c_int,
            ),
        }
        if hasattr(lib, "jh_green_function"):
            signatures["jh_green_function"] = (
                [ct.c_void_p, ct.c_double, ct.c_double, ptr],
                ct.c_int,
            )
        for name, (args, result) in signatures.items():
            function = getattr(lib, name)
            function.argtypes, function.restype = args, result

    @property
    def version(self):
        return self.dll.jh_version().decode()

    def check(self, code):
        """Translate a native status code while its thread-local error is current."""
        if code:
            message = self.dll.jh_last_error()
            raise ConvergenceError(message.decode() if message else "native solver error")

    def solve(self, s, l, m, a, omega, **kwargs):
        """Construct an owned solution; use it in a ``with`` block for cleanup.

        ``lambda_`` skips the angular solve when supplied. ``tolerance`` and
        ``order`` control local radial acceptance and Taylor expansion order.
        """
        return Solution(self, s, l, m, a, omega, **kwargs)

    def separation_constant(self, s, l, m, c, *, tolerance=2.3e-14):
        """Compute native lambda at ``c = a * omega`` in Float64 precision."""
        _indices(s, l, m)
        c = complex(c)
        out = (ct.c_double * 2)()
        self.check(self.dll.jh_separation_constant(s, l, m, c.real, c.imag, tolerance, out))
        return complex(out[0], out[1])

    def find_mode(
        self,
        s,
        l,
        m,
        a,
        guess,
        *,
        second=None,
        rho_h=0,
        rho_inf=0,
        tolerance=1e-9,
        maxiter=40,
        **solver_options,
    ):
        """Complex secant search with native angular and radial initialization."""
        z0 = complex(guess)
        z1 = z0 * (1 + 1e-3) + 1e-4j if second is None else complex(second)

        def objective(z):
            with self.solve(s, l, m, a, z, **solver_options) as sol:
                return sol.boundary_determinant(rho_h=rho_h, rho_inf=rho_inf)

        f0, f1 = objective(z0), objective(z1)
        for iteration in range(1, maxiter + 1):
            if f1 == f0:
                raise ConvergenceError("mode secant iteration stagnated")
            z2 = z1 - f1 * (z1 - z0) / (f1 - f0)
            f2 = objective(z2)
            if abs(z2 - z1) < tolerance * max(1, abs(z2)) and abs(f2) < math.sqrt(
                tolerance
            ):
                return dict(omega=z2, residual=abs(f2), iterations=iteration)
            z0, z1, f0, f1 = z1, z2, f1, f2
        raise ConvergenceError("mode search did not converge")


def _pointer(array):
    return array.ctypes.data_as(ct.POINTER(ct.c_double))


def _unit(normalization):
    if normalization == "paper":
        return 0
    if normalization == "unit":
        return 1
    raise ValueError("normalization must be paper or unit")


class Solution:
    """Own one native solution, its mode parameters, and its library.

    Queries are read-only. Concurrent queries need distinct output buffers;
    ``close`` must not race any query. Derivatives are with respect to physical
    radius r. ``paper`` normalization has unit leading P-series coefficients;
    ``unit`` sets each physical solution's transmission amplitude to one.
    """

    def __init__(
        self, library, s, l, m, a, omega, *, lambda_=None, tolerance=1e-13, order=40
    ):
        self.library, self._handle = library, None
        _indices(s, l, m)
        if not isinstance(order, (int, np.integer)) or not -(2**31) < order < 2**31:
            raise ValueError("order must fit a native signed 32-bit integer")
        self.s, self.l, self.m = s, l, m
        self.a, self.omega = float(a), complex(omega)
        self.lambda_ = complex(
            library.separation_constant(s, l, m, a * omega) if lambda_ is None else lambda_
        )
        self._handle = library.dll.jh_create(
            s,
            l,
            m,
            a,
            self.omega.real,
            self.omega.imag,
            self.lambda_.real,
            self.lambda_.imag,
            tolerance,
            order,
        )
        if not self._handle:
            library.check(1)

    def _alive(self):
        if self._handle is None:
            raise RuntimeError("solution has been closed")
        return self._handle

    def close(self):
        """Release the native handle once; repeated close calls are harmless."""
        if getattr(self, "_handle", None) is not None:
            self.library.dll.jh_destroy(self._handle)
            self._handle = None

    def __enter__(self):
        self._alive()
        return self

    def __exit__(self, *_):
        self.close()

    def __del__(self):
        self.close()

    def evaluate(self, r, *, normalization="paper"):
        """Return (Rin, Rin', Rin'', Rup, Rup', Rup'')."""
        output = _RadialBuffer()
        self.library.check(
            self.library.dll.jh_eval(self._alive(), r, _unit(normalization), output)
        )
        # The ABI has exactly six values. Explicit unpacking avoids a generator
        # frame and repeated index arithmetic on every scalar Python call.
        return (
            complex(output[0], output[1]),
            complex(output[2], output[3]),
            complex(output[4], output[5]),
            complex(output[6], output[7]),
            complex(output[8], output[9]),
            complex(output[10], output[11]),
        )

    def evaluate_batch(self, radii, *, normalization="paper", out=None):
        """Return a C-contiguous complex128 array of shape (n, 6).

        Providing ``out`` reuses its storage; the returned object is that array.
        A contiguous float64 input also avoids an input copy.
        """
        # Already suitable NumPy vectors are the repeated-query hot path. Keep
        # np.require for conversion, strided/unaligned inputs and subclasses.
        if not (
            type(radii) is np.ndarray
            and radii.dtype == np.float64
            and radii.flags.c_contiguous
            and radii.flags.aligned
        ):
            radii = np.require(radii, dtype=np.float64, requirements=["C", "A"])
        if radii.ndim != 1:
            raise ValueError("radii must be one-dimensional")
        if out is None:
            out = np.empty((len(radii), 6), dtype=np.complex128)
        if (
            not isinstance(out, np.ndarray)
            or out.shape != (len(radii), 6)
            or out.dtype != np.complex128
            or not out.flags.c_contiguous
            or not out.flags.writeable
            or not out.flags.aligned
        ):
            raise ValueError(
                "out must be an aligned writable C-contiguous complex128 (n, 6) array"
            )
        if np.shares_memory(radii, out):
            raise ValueError("input and output buffers must not overlap")
        self.library.check(
            self.library.dll.jh_eval_batch(
                self._alive(),
                _pointer(radii),
                len(radii),
                _unit(normalization),
                _pointer(out),
            )
        )
        return out

    def derivatives(self, branch, r, n=2, *, normalization="paper"):
        """Return derivatives of order 0 through n in r; 0 <= n <= 100."""
        if branch not in ("in", "up") or not isinstance(n, int) or not 0 <= n <= 100:
            raise ValueError("branch must be in/up and derivative order must be 0...100")
        out = np.empty(n + 1, dtype=np.complex128)
        self.library.check(
            self.library.dll.jh_derivatives(
                self._alive(),
                int(branch == "up"),
                r,
                n,
                _unit(normalization),
                _pointer(out),
            )
        )
        return out

    def amplitudes(self, *, normalization="paper"):
        """Return the six named scattering amplitudes in the requested normalization."""
        output = np.empty(6, dtype=np.complex128)
        self.library.check(
            self.library.dll.jh_amplitudes(
                self._alive(), _unit(normalization), _pointer(output)
            )
        )
        return dict(zip(_AMPLITUDE_FIELDS, output))

    def diagnostics(self):
        """Return construction CR statistics and accepted Taylor/WKB patch counts.

        cr_max_acceptance_ratio must be <= 1. Query-time temporary continuation
        also checks CR, but does not update this shared construction snapshot.
        """
        output = np.empty(6, dtype=np.float64)
        self.library.check(self.library.dll.jh_diagnostics(self._alive(), _pointer(output)))
        return dict(zip(_DIAGNOSTIC_FIELDS, output))

    def connections(self):
        """Return the four coefficients that connect horizon and infinity bases."""
        output = np.empty(4, dtype=np.complex128)
        self.library.check(self.library.dll.jh_connections(self._alive(), _pointer(output)))
        return dict(zip(_CONNECTION_FIELDS, output))

    def connection_condition(self):
        """Return cancellation estimates for the four matching determinants.

        Large values mean that relative accuracy of a small reflected amplitude
        may be unresolved even when the radial state itself is accurate.
        """
        output = np.empty(4, dtype=np.float64)
        self.library.check(
            self.library.dll.jh_connection_condition(self._alive(), _pointer(output))
        )
        return dict(zip(_CONNECTION_FIELDS, output))

    def boundary_determinant(self, *, rho_h=0, rho_inf=0):
        """Evaluate the modified-boundary determinant; zeros define mode candidates."""
        rho_h, rho_inf = complex(rho_h), complex(rho_inf)
        output = (ct.c_double * 2)()
        self.library.check(
            self.library.dll.jh_boundary_determinant(
                self._alive(), rho_h.real, rho_h.imag, rho_inf.real, rho_inf.imag, output
            )
        )
        return complex(output[0], output[1])

    def wronskian(self, r):
        """Evaluate Delta**(s+1) * (Rin*Rup' - Rin'*Rup) using r derivatives."""
        if _guarded_frequency(self.omega):
            kappa = math.sqrt((1 - self.a) * (1 + self.a))
            rplus = 1 + kappa
            if not math.isfinite(r) or r <= rplus:
                raise ValueError("radial evaluation requires finite r > rplus")
            # Wpaper=-(2kappa)^(2s+1)*Nh*Ni*Dunit. The frequency phases
            # in Nh*Ni cancel analytically, before any Float64 conversion.
            phase = -self.m * self.a / (2 * rplus) * (2 * math.log(kappa) + rplus)
            factor = -complex(math.cos(phase), math.sin(phase))
            return _scaled_ratio(
                ((2 * kappa) ** (6 * self.s + 2), factor, self.boundary_determinant())
            )
        ri, di, _, ru, du, _ = self.evaluate(r)
        kappa = math.sqrt((1 - self.a) * (1 + self.a))
        delta = (r - 1 - kappa) * (r - 1 + kappa)
        return delta ** (self.s + 1) * (ri * du - di * ru)

    def green_function(self, r, rprime):
        """Evaluate G, combining full-range native states before output conversion."""
        if hasattr(self.library.dll, "jh_green_function"):
            output = (ct.c_double * 2)()
            self.library.check(
                self.library.dll.jh_green_function(self._alive(), r, rprime, output)
            )
            return complex(output[0], output[1])
        if _guarded_frequency(self.omega):
            w = self.wronskian(min(r, rprime))
            ri = self.evaluate(min(r, rprime))[0]
            ru = self.evaluate(max(r, rprime))[3]
            kappa = math.sqrt((1 - self.a) * (1 + self.a))
            delta = (rprime - 1 - kappa) * (rprime - 1 + kappa)
            return _scaled_ratio((delta**self.s, ri, ru), (w,))
        amp = self.amplitudes()
        w = 2j * self.omega * amp["Binc"] * amp["Ctrans"]
        if w == 0:
            raise ConvergenceError("Green function pole")
        ri = self.evaluate(min(r, rprime))[0]
        ru = self.evaluate(max(r, rprime))[3]
        kappa = math.sqrt((1 - self.a) * (1 + self.a))
        delta = (rprime - 1 - kappa) * (rprime - 1 + kappa)
        return delta**self.s * ri * ru / w
