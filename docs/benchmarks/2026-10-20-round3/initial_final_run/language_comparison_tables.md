# Same-machine measurements: a=0.7, six complex outputs, CR enabled

All times are in ms; init uses a precomputed separation constant, init_full includes the angular solve; queries cover 1000 points.

| Backend | Caller | Operation | ω=1e-4 | ω=.01 | ω=1 | ω=10 | ω=100 |
|---|---|---|---:|---:|---:|---:|---:|---:|
| cpp | native_c_abi | init | 0.2260 | 0.1565 | 0.0952 | 0.8995 | 2.6423 |
| cpp | native_c_abi | init_full | 0.2437 | 0.1708 | 0.1105 | 0.9071 | 3.1402 |
| cpp | native_c_abi | scalar_1000 | 0.1828 | 0.1792 | 0.1769 | 0.3812 | 0.5443 |
| cpp | native_c_abi | batch_1000 | 0.2259 | 0.1820 | 0.1796 | 0.3871 | 0.5398 |
| rust | native_c_abi | init | 0.2148 | 0.1530 | 0.0869 | 0.6002 | 1.5295 |
| rust | native_c_abi | init_full | 0.2380 | 0.1666 | 0.1143 | 0.6400 | 2.0020 |
| rust | native_c_abi | scalar_1000 | 0.2039 | 0.2092 | 0.1733 | 0.3409 | 0.4537 |
| rust | native_c_abi | batch_1000 | 0.2139 | 0.2075 | 0.1847 | 0.3520 | 0.4600 |
| cpp | python_ctypes | init | 0.2313 | 0.1974 | 0.0974 | 0.9074 | 2.8726 |
| cpp | python_ctypes | init_full | 0.2469 | 0.1756 | 0.1135 | 1.1492 | 3.2477 |
| cpp | python_ctypes | scalar_1000 | 1.2076 | 1.2124 | 1.2225 | 1.4622 | 1.6183 |
| cpp | python_ctypes | raw_scalar_1000 | 0.9402 | 0.9635 | 0.9383 | 1.1820 | 1.3270 |
| cpp | python_ctypes | batch_1000 | 0.2265 | 0.1830 | 0.1843 | 0.4878 | 0.5624 |
| rust | python_ctypes | init | 0.2206 | 0.1558 | 0.0885 | 0.6400 | 1.6134 |
| rust | python_ctypes | init_full | 0.2313 | 0.1633 | 0.1164 | 0.6800 | 2.0785 |
| rust | python_ctypes | scalar_1000 | 1.2428 | 1.2843 | 1.2268 | 1.7184 | 1.5360 |
| rust | python_ctypes | raw_scalar_1000 | 0.9452 | 0.9399 | 0.9207 | 1.1081 | 1.2189 |
| rust | python_ctypes | batch_1000 | 0.2088 | 0.2100 | 0.1855 | 0.3479 | 0.4738 |
| julia | julia_direct | init | 0.3928 | 0.3337 | 0.1593 | 0.9637 | 3.2475 |
| julia | julia_direct | init_full | 0.3953 | 0.2844 | 0.3348 | 1.0042 | 4.0376 |
| julia | julia_direct | scalar_1000 | 0.2872 | 0.3039 | 0.2982 | 0.5931 | 0.6272 |
| julia | julia_direct | batch_1000 | 0.1460 | 0.1394 | 0.2072 | 0.5466 | 0.5570 |
| cpp | julia_ccall | init | 0.2284 | 0.1568 | 0.0960 | 0.9126 | 2.6623 |
| cpp | julia_ccall | init_full | 0.2431 | 0.1722 | 0.1451 | 0.9039 | 3.2078 |
| cpp | julia_ccall | scalar_1000 | 0.1873 | 0.1977 | 0.2327 | 0.3881 | 0.5379 |
| cpp | julia_ccall | batch_1000 | 0.1795 | 0.2192 | 0.1780 | 0.3783 | 0.5317 |
| rust | julia_ccall | init | 0.2151 | 0.1463 | 0.0866 | 0.6020 | 1.5195 |
| rust | julia_ccall | init_full | 0.2262 | 0.1600 | 0.1137 | 0.6333 | 2.0465 |
| rust | julia_ccall | scalar_1000 | 0.2032 | 0.2030 | 0.1768 | 0.3398 | 0.4612 |
| rust | julia_ccall | batch_1000 | 0.2014 | 0.1978 | 0.1792 | 0.3343 | 0.4544 |
