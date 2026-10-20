# Same-machine measurements: a=0.7, six complex outputs, CR enabled

All times are in ms; init uses a precomputed separation constant, init_full includes the angular solve; queries cover 1000 points.

| Backend | Caller | Operation | ω=1e-4 | ω=.01 | ω=1 | ω=10 | ω=100 |
|---|---|---|---:|---:|---:|---:|---:|
| cpp | native_c_abi | init | 0.2262 | 0.1539 | 0.0939 | 0.8829 | 2.6067 |
| cpp | native_c_abi | init_full | 0.2415 | 0.1805 | 0.1103 | 0.9133 | 3.1545 |
| cpp | native_c_abi | scalar_1000 | 0.1790 | 0.1757 | 0.1795 | 0.3872 | 0.5391 |
| cpp | native_c_abi | batch_1000 | 0.1817 | 0.1785 | 0.1804 | 0.3621 | 0.5430 |
| rust | native_c_abi | init | 0.1978 | 0.1457 | 0.0777 | 0.5905 | 1.4742 |
| rust | native_c_abi | init_full | 0.2347 | 0.1467 | 0.1097 | 0.6284 | 2.0088 |
| rust | native_c_abi | scalar_1000 | 0.1979 | 0.1950 | 0.1688 | 0.3249 | 0.4433 |
| rust | native_c_abi | batch_1000 | 0.1998 | 0.2123 | 0.1780 | 0.3288 | 0.4413 |
| cpp | python_ctypes | init | 0.2247 | 0.1545 | 0.0950 | 0.8853 | 2.5843 |
| cpp | python_ctypes | init_full | 0.2399 | 0.1695 | 0.1102 | 0.8850 | 3.0911 |
| cpp | python_ctypes | scalar_1000 | 1.1854 | 1.1897 | 1.2022 | 1.4273 | 1.5763 |
| cpp | python_ctypes | raw_scalar_1000 | 0.9093 | 0.9050 | 0.9243 | 1.1410 | 1.2943 |
| cpp | python_ctypes | batch_1000 | 0.1829 | 0.1782 | 0.1818 | 0.3792 | 0.5446 |
| rust | python_ctypes | init | 0.2067 | 0.1470 | 0.0861 | 0.5960 | 1.5352 |
| rust | python_ctypes | init_full | 0.2228 | 0.1561 | 0.1132 | 0.6348 | 2.0320 |
| rust | python_ctypes | scalar_1000 | 1.2036 | 1.2163 | 1.1798 | 1.3639 | 1.5037 |
| rust | python_ctypes | raw_scalar_1000 | 0.9140 | 0.9207 | 0.8928 | 1.0860 | 1.2142 |
| rust | python_ctypes | batch_1000 | 0.2089 | 0.2015 | 0.1768 | 0.3481 | 0.4565 |
| julia | julia_direct | init | 0.3691 | 0.2591 | 0.1551 | 0.9308 | 2.9611 |
| julia | julia_direct | init_full | 0.3821 | 0.2729 | 0.2500 | 0.9732 | 3.9344 |
| julia | julia_direct | scalar_1000 | 0.2666 | 0.2427 | 0.2273 | 0.5685 | 0.5524 |
| julia | julia_direct | batch_1000 | 0.1398 | 0.1277 | 0.1700 | 0.5567 | 0.5365 |
| cpp | julia_ccall | init | 0.2232 | 0.1501 | 0.0925 | 0.8838 | 2.5915 |
| cpp | julia_ccall | init_full | 0.2315 | 0.1647 | 0.1063 | 0.8923 | 3.0102 |
| cpp | julia_ccall | scalar_1000 | 0.1848 | 0.1799 | 0.1798 | 0.3734 | 0.5177 |
| cpp | julia_ccall | batch_1000 | 0.1749 | 0.1720 | 0.1678 | 0.3706 | 0.5163 |
| rust | julia_ccall | init | 0.2045 | 0.1421 | 0.0849 | 0.5775 | 1.4504 |
| rust | julia_ccall | init_full | 0.2150 | 0.1528 | 0.1128 | 0.6028 | 1.9083 |
| rust | julia_ccall | scalar_1000 | 0.1972 | 0.1966 | 0.1713 | 0.3115 | 0.4374 |
| rust | julia_ccall | batch_1000 | 0.1953 | 0.1970 | 0.1671 | 0.3242 | 0.4122 |
