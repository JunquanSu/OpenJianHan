| Backend | Caller | Im(omega) | Init (ms) | Scalar, 2 radii (ms) | Batch, 2 radii (ms) |
|---|---|---:|---:|---:|---:|
| cpp | julia_ccall | -0.001 | 780.728 | 639.597 | 642.216 |
| cpp | julia_ccall | 10.0 | 648.945 | 412.340 | 412.812 |
| cpp | python_ctypes | -0.001 | 781.993 | 641.180 | 642.425 |
| cpp | python_ctypes | 10.0 | 648.073 | 415.614 | 412.376 |
| julia | julia_direct | -0.001 | 1417.726 | 0.589 | 0.619 |
| julia | julia_direct | 10.0 | 246.395 | 0.588 | 0.605 |
| rust | julia_ccall | -0.001 | 1266.274 | 468.210 | 468.476 |
| rust | julia_ccall | 10.0 | 920.571 | 364.221 | 361.024 |
| rust | python_ctypes | -0.001 | 939.041 | 357.404 | 360.328 |
| rust | python_ctypes | 10.0 | 690.515 | 271.552 | 272.807 |
