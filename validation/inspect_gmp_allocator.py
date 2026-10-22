"""Read active GMP allocation hooks in a standalone Python host.

Pass the GMP library path printed by inspect_gmp_allocator.jl to compare the
same installed image in two processes. This never changes allocation hooks.
"""
import argparse
import ctypes as ct
import ctypes.util
import json
from pathlib import Path


class SymbolInfo(ct.Structure):
    _fields_ = [
        ("filename", ct.c_char_p),
        ("base", ct.c_void_p),
        ("symbol", ct.c_char_p),
        ("address", ct.c_void_p),
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    args = parser.parse_args()
    gmp = ct.CDLL(str(args.library.resolve()))
    pointers = [ct.c_void_p() for _ in range(3)]
    gmp.__gmp_get_memory_functions.argtypes = [ct.POINTER(ct.c_void_p)] * 3
    gmp.__gmp_get_memory_functions.restype = None
    gmp.__gmp_get_memory_functions(*(ct.byref(pointer) for pointer in pointers))
    system = ct.CDLL(ctypes.util.find_library("dl") or None)
    system.dladdr.argtypes = [ct.c_void_p, ct.POINTER(SymbolInfo)]
    system.dladdr.restype = ct.c_int
    records = []
    for operation, pointer in zip(("allocate", "reallocate", "free"), pointers):
        info = SymbolInfo()
        if not system.dladdr(pointer, ct.byref(info)):
            raise RuntimeError(f"cannot resolve {operation} hook")
        records.append(
            dict(
                operation=operation,
                library=info.filename.decode(),
                symbol=info.symbol.decode() if info.symbol else None,
            )
        )
    output = (
        Path(__file__).resolve().parents[1]
        / "output/lateral_repair/python_gmp_allocator.json"
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(records, indent=2) + "\n")
    print(output.read_text(), end="")


if __name__ == "__main__":
    main()
