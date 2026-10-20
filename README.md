# JiangHan.jl

在 Julia 中实现 Jiang–Han 齐次 Teukolsky 求解方法，依据
[Jiang & Han, arXiv:2507.15363v1](https://arxiv.org/abs/2507.15363)。
采用 \(G=c=M=1\)，求解 Kerr 外部区域 \(r>r_+\)。

## 快速运行

需要 Julia 1.10 或更新版本。首次安装会下载数学库依赖。

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia --project=. examples/basic.jl
```

```julia
using JiangHan

sol = solve_radial(-2, 2, 2, 0.7, 0.5)  # s,l,m,a,omega
R, dR, ddR = radial(sol, :in, 10.; normalization=:unit)
Rup = radial(sol, :up, 10.; normalization=:unit)
amp = amplitudes(sol; normalization=:unit)
derivs = radial_derivatives(sol, :in, 10., 8)
cr = analyticity_report(sol)

angular = angular_mode(-2, 2, 2, 0.7*0.5) # 最后一个参数为 c=a*omega
S = angular(0.3)                         # 参数为 x=cos(theta)
Sd = angular_derivatives(angular, 0.3, 4) # 对 x 求导，不是对 theta
```

`radial` 返回函数值、一阶和二阶 **r 导数**；二阶导数由局部表达式直接微分，
用于独立的方程残差验证。更高阶导数采用多项式化方程的七项递推。
`normalization=:paper`（默认）表示局部 \(P\) 级数首项为 1；
`:unit` 表示 `Rin` 的 `Btrans=1`、`Rup` 的 `Ctrans=1`。
六个振幅都可通过 `amplitudes` 访问。

## 论文功能覆盖

| 论文部分 | 实现与接口 |
|---|---|
| II A，近视界 Frobenius 展开 | `horizon_series`，ingoing/outgoing 两支 |
| II B，无穷远渐近级数 | `infinity_series`，最优截断、余项残差检查 |
| II C，普通点解析延拓 | `ordinary_series`、自适应步长和局部缓存 |
| II D，全局匹配和渐近振幅 | `solve_radial`、`connection_coefficients`、`amplitudes` |
| III，高频普通点展开 | `wkb_local`，任意阶递推；验收失败回退 Taylor |
| III，高频视界展开 | `wkb_horizon`；与 Frobenius 独立对照后采用 |
| IV，残差、Wronskian、计时 | `radial_residual`、`wronskian_deviation`、示例脚本 |
| A，角向谱展开 | `angular_mode`、`spherical`、`spheroidal`，归一化 Jacobi 基 |
| B，低频合流超几何展开 | `mst_coefficients`、`low_frequency_series`，双向最小解与 Tricomi U |
| C，高阶导数 | `radial_derivatives`、`angular_derivatives`，固定带宽递推 |
| D，无穷远展开独立检查 | `infinity_series` 内部执行 |
| E，Wronskian 变换 | 物理 r 导数与 x 导数之间的正确 Jacobian，测试验证 |
| F，转向点 | `turning_points`，实际频率的势函数四次多项式零点 |
| 结论中的应用接口 | `green_function`、`boundary_determinant`、`find_mode` |
| 用户要求的解析性验收 | 强制执行 `cauchy_riemann_check`，记录 `analyticity_report` |

这里实现论文提出的齐次方程算法及其应用接口。引言提到的完整 EMRI 轨道演化、
源项构建、探测器响应，不是这篇论文给出的算法。MST/Sasaki–Nakamura 的完整外部
实现用作比较对象；低频所需的 MST 递推在本包内实现。

## Cauchy–Riemann 条件

每个边界种子、每个接受的 Taylor/WKB 片段，都必须在一个复邻域内通过

\[
u_x-v_y=0,\qquad u_y+v_x=0,\qquad
\partial_{\bar z}f=\tfrac12(f_x+i f_y)=0.
\]

检查沿实轴与虚轴分别进行五点有限差分并用两个步长作 Richardson 外推，
另外比较解析导数；不是把解析导数
乘以 \(i\) 代替第二个方向的检查。延拓片段的检查点包含离开实际路径的复数偏移。
测试还检查片段接缝，以及同一端点沿两条复路径延拓的结果。

```julia
analyticity_report(sol)   # 检查次数、最大 CR 残差、容差
cauchy_riemann_check(exp, -0.7+0.2im;
                    radius=0.2, derivative=exp(-0.7+0.2im))
cauchy_riemann_check(conj, -0.7+0.2im; radius=0.2) # passed=false
```

局部数值 CR 检查是必要的验收条件，不是整个复平面解析性的证明。步长还必须受
奇点、转向点和对数支切限制。CR 容差默认按当前浮点精度设定，可通过
`solve_radial(...; cr_tol=...)` 收紧；不提供关闭检查的选项。

## 频率、精度与误差

`omega` 可以是实数或复数，正负实频均有测试。默认在 `abs(omega)<0.01` 时
选择低频展开；可指定 `infinity=:hypergeometric` 或 `:asymptotic` 交叉比较。
低频最小解求根接口限定 `abs(omega)<=0.1`。`high_frequency=false`
允许用普通 Taylor 方法独立核对高频结果。

支持 `Float64` 和 `BigFloat`。`tol` 控制局部数值验收，并不是全局相对误差保证。
本次 192 位对照中，Float64 的最大函数值差异约为 \(1.3\times10^{-8}\)
（\(a=0.9999,\omega=100,r=200\)）；完整参数和结果见验证记录。
远区或带虚部频率下，Wronskian 可能由两个很大的数相减得到；请同时查看
`wronskian_condition(sol,r)`。`eps(T)*condition` 给出相减的舍入误差量级。

```julia
setprecision(192) do
    p = TeukolskyMode(-2,2,2,big"0.99",big"0.4"-big"0.08"*im;
                     angular_tol=big"1e-38")
    q = solve_radial(p; tol=big"1e-32", order=72, low_frequency_bits=256)
    println(wronskian_deviation(q,big"200"))
end
```

若需要高精度角向本征值，应像上例那样用高精度输入及 `angular_tol` 构造模式；
把已经舍入为 Float64 的 `lambda` 转成 BigFloat 无法恢复丢失的位数。

明确排除论文假设之外的 `omega=0`、`abs(a)=1`、同步频率
\(\omega=ma/(2r_+)\)，以及产生对数项的精确 Frobenius 共振。
这些情况不会返回伪造的数值，而是抛出异常。极端参数若无法满足截断/步长/
CR 验收，也会抛出 `ConvergenceError`。

低频无穷远基解从波动区向内延拓，避免向外传播衰减支时放大舍入污染。
每个边界种子也必须通过 CR 检查；失败时调整起点重新检查，而不会跳过验收。

## 验证、复现实验和绘图

```sh
julia --project=. test/runtests.jl
julia --project=. examples/validation_grid.jl
julia --project=. examples/benchmark.jl
julia --project=. examples/high_precision.jl
julia --project=. examples/precision_comparison.jl

# 可选的绘图环境，不增加求解器的绘图库依赖
julia --project=examples/plotting -e 'using Pkg; Pkg.instantiate()'
julia --project=examples/plotting examples/plotting/plot_validation.jl

# 可选的独立 GSN 数值比较环境
julia --project=validation -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --project=validation validation/compare_gsn.jl
```

输出写到 `output/`。参数扫描包含 4 个黑洞自旋、7 个实/复频率、40 个径向点。
计时区分初始化和 1000 个点的双解及一、二阶导数求值，实际使用全部六个输出，
排除 JIT，取 10 次中位数，并记录内存分配。
实现包含强制 CR 检查、额外稳定性缓存和低频高精度特殊函数，不能把论文 Rust
版本的性能数字直接视为本包的性能。实测数据以 `output/benchmark.csv` 为准。

数值约定、推导和公式修正见 [docs/numerical_conventions.md](docs/numerical_conventions.md)；
本次运行结果见 [docs/validation.md](docs/validation.md)；
优化前后计时及与论文的差距见 [docs/performance.md](docs/performance.md)。
