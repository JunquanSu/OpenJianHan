# Same-machine measurements: a=0.7, six complex outputs, CR enabled

All times are in ms; init uses a precomputed separation constant, init_full includes the angular solve; queries cover 1000 points.

| Backend | Caller | Operation | ω=1e-4 | ω=.01 | ω=1 | ω=10 | ω=100 |
|---|---|---|---:|---:|---:|---:|---:|
| cpp | native_c_abi | init | 0.2410 | 0.1654 | 0.1033 | 1.1174 | 3.6350 |
| cpp | native_c_abi | init_full | 0.2579 | 0.2265 | 0.1540 | 1.2538 | 9.4840 |
| cpp | native_c_abi | scalar_1000 | 0.1878 | 0.1788 | 0.2057 | 0.6147 | 0.8821 |
| cpp | native_c_abi | batch_1000 | 0.1842 | 0.1812 | 0.2082 | 0.6119 | 0.9265 |
| rust | native_c_abi | init | 0.2820 | 0.1918 | 0.1419 | 0.6862 | 1.7057 |
| rust | native_c_abi | init_full | 0.2935 | 0.2092 | 0.2993 | 0.7848 | 2.9623 |
| rust | native_c_abi | scalar_1000 | 0.2251 | 0.2219 | 0.2040 | 0.5785 | 0.5556 |
| rust | native_c_abi | batch_1000 | 0.2312 | 0.2277 | 0.2638 | 0.5126 | 0.5577 |
| cpp | python_ctypes | init | 0.2729 | 0.1717 | 0.1162 | 1.1440 | 7.1275 |
| cpp | python_ctypes | init_full | 0.4624 | 0.1945 | 0.1452 | 1.4385 | 15.5321 |
| cpp | python_ctypes | scalar_1000 | 1.5873 | 1.5855 | 1.6425 | 2.1312 | 2.5766 |
| cpp | python_ctypes | raw_scalar_1000 | 0.9589 | 0.9412 | 0.9826 | 1.4104 | 2.4958 |
| cpp | python_ctypes | batch_1000 | 0.2245 | 0.1896 | 0.2336 | 0.6246 | 0.9253 |
| rust | python_ctypes | init | 0.2780 | 0.1916 | 0.1134 | 0.6637 | 1.6473 |
| rust | python_ctypes | init_full | 0.2977 | 0.2090 | 0.2533 | 0.7638 | 2.8772 |
| rust | python_ctypes | scalar_1000 | 1.6302 | 1.6084 | 1.6089 | 1.8738 | 1.9333 |
| rust | python_ctypes | raw_scalar_1000 | 0.9735 | 0.9565 | 0.9519 | 1.2135 | 1.2948 |
| rust | python_ctypes | batch_1000 | 0.2327 | 0.2294 | 0.2101 | 0.4753 | 0.5517 |
| julia | julia_direct | init | 0.3864 | 0.2670 | 0.1570 | 1.3870 | 4.4180 |
| julia | julia_direct | init_full | 0.3980 | 0.2797 | 0.2821 | 1.4073 | 5.4824 |
| julia | julia_direct | scalar_1000 | 0.2843 | 0.2739 | 0.2734 | 0.6327 | 0.7694 |
| cpp | julia_ccall | init | 0.2385 | 0.1644 | 0.1010 | 1.1297 | 3.6849 |
| cpp | julia_ccall | init_full | 0.2643 | 0.1840 | 0.1303 | 1.2184 | 9.3925 |
| cpp | julia_ccall | scalar_1000 | 0.1855 | 0.1854 | 0.2106 | 0.6290 | 0.8935 |
| cpp | julia_ccall | batch_1000 | 0.1800 | 0.1742 | 0.2043 | 0.6190 | 0.8900 |
| rust | julia_ccall | init | 0.2821 | 0.1896 | 0.1098 | 0.8235 | 1.6627 |
| rust | julia_ccall | init_full | 0.2983 | 0.2053 | 0.2474 | 0.7731 | 3.1045 |
| rust | julia_ccall | scalar_1000 | 0.2266 | 0.2707 | 0.2047 | 0.4707 | 0.5496 |
| rust | julia_ccall | batch_1000 | 0.2260 | 0.2224 | 0.2014 | 0.4666 | 0.5439 |
| julia | julia_direct | batch_1000 | 0.2420 | 0.2387 | 0.2229 | 0.5856 | 0.5584 |
