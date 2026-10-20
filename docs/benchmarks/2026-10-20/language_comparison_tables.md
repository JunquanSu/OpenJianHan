# Same-machine measurements: a=0.7, six complex outputs, CR enabled

All times are in ms; init uses a precomputed separation constant, init_full includes the angular solve; queries cover 1000 points.

| Backend | Caller | Operation | ω=1e-4 | ω=.01 | ω=1 | ω=10 | ω=100 |
|---|---|---|---:|---:|---:|---:|---:|
| cpp | native_c_abi | init | 0.2384 | 0.1644 | 0.1029 | 1.1191 | 3.8370 |
| cpp | native_c_abi | init_full | 0.3435 | 0.1836 | 0.1299 | 1.2061 | 9.5138 |
| cpp | native_c_abi | scalar_1000 | 0.2009 | 0.1825 | 0.2073 | 0.7369 | 1.0475 |
| cpp | native_c_abi | batch_1000 | 0.1845 | 0.1815 | 0.2102 | 0.6181 | 0.8872 |
| rust | native_c_abi | init | 0.2914 | 0.1960 | 0.1129 | 0.7008 | 1.6902 |
| rust | native_c_abi | init_full | 0.3205 | 0.2066 | 0.2640 | 0.7887 | 2.9071 |
| rust | native_c_abi | scalar_1000 | 0.2323 | 0.2239 | 0.2034 | 0.4744 | 0.5662 |
| rust | native_c_abi | batch_1000 | 0.2374 | 0.2424 | 0.2096 | 0.4709 | 0.5526 |
| cpp | python_ctypes | init | 0.2432 | 0.1671 | 0.1035 | 1.1089 | 3.7242 |
| cpp | python_ctypes | init_full | 0.2623 | 0.1969 | 0.1931 | 1.2105 | 9.5937 |
| cpp | python_ctypes | scalar_1000 | 1.5464 | 1.5812 | 1.7814 | 2.0368 | 2.3315 |
| cpp | python_ctypes | raw_scalar_1000 | 0.9374 | 0.9968 | 0.9705 | 1.4029 | 1.6984 |
| cpp | python_ctypes | batch_1000 | 0.1866 | 0.1828 | 0.2693 | 0.6303 | 0.9218 |
| rust | python_ctypes | init | 0.2995 | 0.2316 | 0.1136 | 0.6674 | 1.6705 |
| rust | python_ctypes | init_full | 0.2975 | 0.2177 | 0.2584 | 0.8952 | 2.9298 |
| rust | python_ctypes | scalar_1000 | 1.6113 | 1.6238 | 1.6104 | 1.8702 | 1.9856 |
| rust | python_ctypes | raw_scalar_1000 | 1.1952 | 0.9701 | 0.9678 | 1.2288 | 1.3220 |
| rust | python_ctypes | batch_1000 | 0.2472 | 0.2424 | 0.2100 | 0.4777 | 0.5899 |
| julia | julia_direct | init | 0.3959 | 0.2656 | 0.1583 | 1.3856 | 4.5224 |
| julia | julia_direct | init_full | 0.4301 | 0.2877 | 0.2764 | 1.4460 | 5.8486 |
| julia | julia_direct | scalar_1000 | 0.2578 | 0.2559 | 0.2389 | 0.6063 | 0.5786 |
| cpp | julia_ccall | init | 0.3115 | 0.1673 | 0.1025 | 1.3967 | 4.1545 |
| cpp | julia_ccall | init_full | 0.2515 | 0.1852 | 0.1295 | 1.1920 | 9.9803 |
| cpp | julia_ccall | scalar_1000 | 0.1854 | 0.1860 | 0.2111 | 0.6183 | 0.8854 |
| cpp | julia_ccall | batch_1000 | 0.1817 | 0.1746 | 0.2046 | 0.6179 | 0.8921 |
| rust | julia_ccall | init | 0.2930 | 0.1902 | 0.1100 | 0.6608 | 1.6372 |
| rust | julia_ccall | init_full | 0.2991 | 0.2059 | 0.2462 | 0.8188 | 2.9218 |
| rust | julia_ccall | scalar_1000 | 0.2260 | 0.2184 | 0.2602 | 0.4731 | 0.5596 |
| rust | julia_ccall | batch_1000 | 0.2252 | 0.2751 | 0.2047 | 0.4642 | 0.5440 |
