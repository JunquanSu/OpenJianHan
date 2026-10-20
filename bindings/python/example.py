from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from jianghan import Library

for backend in ("cpp", "rust"):
    lib = Library(backend)
    with lib.solve(-2, 2, 2, 0.7, 0.5) as sol:
        values = sol.evaluate_batch(np.linspace(2.0, 200.0, 1000), normalization="unit")
        print(backend, lib.version)
        print("Rin(10),Rup(10):", sol.evaluate(10, normalization="unit")[::3])
        print("shape:", values.shape, "CR:", sol.diagnostics())
        print("amplitudes:", sol.amplitudes(normalization="unit"))
