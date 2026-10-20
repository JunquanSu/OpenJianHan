# 数值约定与实现细节

依据 [arXiv:2507.15363v1](https://arxiv.org/abs/2507.15363)，同时以原始径向
Teukolsky 方程验证变换后的公式。以下修正是本实现的推导与数值验证结论，
不代表作者发布的勘误。

## 坐标、边界与振幅

\[
\kappa=\sqrt{1-a^2},\quad r_\pm=1\pm\kappa,\quad
x=\frac{r_+-r}{2\kappa},\quad
\epsilon=2\omega,\quad\tau=\frac{\epsilon-ma}{\kappa}.
\]

在物理外区 \(x<0\)，使用实值 \(\log(-x)\)、\(\log(1-x)\)；
复延拓时延续相应的主支，局部展开圆盘不跨越奇点。

\[
T=e^{i\epsilon\kappa x}(-x)^{-s-i(\epsilon+\tau)/2}
(1-x)^{i(\epsilon-\tau)/2},\qquad R=TP .
\]

本文沿用论文式 (7) 的 tortoise 常数：

\[
r_*=r+\frac{r_+}{\kappa}\log\frac{r-r_+}{2}
-\frac{r_-}{\kappa}\log\frac{r-r_-}{2}.
\]

视界频率必须为 \(k=\omega-ma/(2r_+)\)。论文式 (7) 后文字给出的
\(\omega-ma/r_+\) 缺少因子 2，与式 (10) 的 Frobenius 指数不一致。

当四个 \(P\) 局部级数首项为 1 时，其物理径向振幅为

\[
\begin{aligned}
g_{H-}&=(4\kappa^2)^s\kappa^{2ik}e^{ikr_+},\\
g_{H+}&=\kappa^{-2ik}e^{-ikr_+},\\
g_{\infty-}&=2\kappa^{1+2i\omega}e^{i\omega r_+},\\
g_{\infty+}&=(2\kappa)^{2s+1}\kappa^{-2i\omega}e^{-i\omega r_+}.
\end{aligned}
\]

例如 \(TP_{\infty}^{out}/(r^{-2s-1}e^{i\omega r_*})\to
g_{\infty+}\)。这是从极限直接计算的 **解/基准波**，而式 (55–58) 的
左侧印成了相反比值；式 (56) 的基准波指数应为 outgoing 正号；
式 (58) 右侧还缺少 \(2^{2s}\)。

由连接系数得到
\(B^{trans}=g_{H-}\)、\(B^{inc}=C_\infty^{in}g_{\infty-}\)、
\(B^{ref}=C_\infty^{out}g_{\infty+}\)，另一支同理。
单位透射归一化将整支解及其全部振幅除以对应 transmission。
测试直接计算 \(r\to r_+\) 和 \(r\to\infty\) 的比值。

## Wronskian 的符号及 Jacobian

固定 \(\mathcal I_x(f,g)=fg_x-f_xg\) 与论文式 (50) 的 \(\iota\) 后，
由于 \(d\log(-x)/dx=1/x\)，在负实轴上有

\[
\iota\mathcal I_x(P_0^{in},P_0^{out})=-[s+i(\epsilon+\tau)],
\qquad
\iota\mathcal I_x(P_\infty^{in},P_\infty^{out})=-2i\epsilon\kappa.
\]

式 (48–54) 的正号若直接用于同一约定，会使连接系数相反。
物理径向守恒量从 Abel 恒等式直接得到

\[
\mathcal W_r=\Delta^{s+1}(R^{in}R_r^{up}-R_r^{in}R^{up})
=2i\omega B^{inc}C^{trans}.
\]

式 (94) 后将 \(\Delta^{s+1}\) 写在分母，与原方程的 Abel 恒等式不一致。
实现同时使用 \(dx/dr=-1/(2\kappa)\) 转换导数。
避免使用病态的数值 Wronskian 分母；匹配采用解析常数。

## 递推与局部误差

对于 \(A(x)P''+B(x)P'+C(x)P=0\)，在普通点 \(x_0\) 展开各多项式，
直接逐幂配平得到 \(P\) 的系数。保留未归一化的 \(P(x_0),P'(x_0)\)，
不除以 \(P(x_0)\)，因此可以穿过解的零点。
步长由最近奇点、末四项的值与导数贡献共同约束。

近视界用两个 Frobenius 指数 \(0\) 与 \(s+i(\epsilon+\tau)\)。
无穷远将 \(P=e^{\sigma x}(-x)^\rho F(1/x)\) 代回同一方程后生成三项递推。
所有递推都由底层 ODE 系数生成；测试再代回未变换的物理方程。
无穷远先选择使估计起始半径最小的截断阶数，再执行去除指数因子的独立残差检查。

低频时两个无穷远基解可能几乎平行。即使匹配系数正确，直接线性组合也会丢失
全部有效数字。实现额外缓存 `Rin` 和 `Rup` 在重叠区的直接延拓，超出缓存且
组合条件数恶化时继续使用直接延拓。

## 高频分支

用 \(R=E X\)、\(E=[(-x)(1-x)]^{-(s+1)/2}\) 得到 \(X''=fX\)。
若原径向方程乘以 \(\Delta\) 后为
\(A_rR''+B_rR'+C_rR=0\)，则 normal potential 的分子是

\[
\alpha(x)=-\frac{C_r(r_+-2\kappa x)}{4\kappa^2}
-\frac{s+1}{2}(1-2x+2x^2)
+\frac{(s+1)^2}{4}(1-4x+4x^2).
\]

这一定义避免依赖式 (64–68) 的逐项抄写。`turning_points` 计算这个实际势的
四次多项式零点；采用当前复频率，不将式 (130) 的极限示意用于有限频率。

`wkb_local` 使用截断幂级数代数执行式 (74)，而不是只保留论文展示的四阶项。
`wkb_horizon` 执行式 (84)，并按选定的 Frobenius 指数和 \(\log(-x)\)
在视界归一化。每个候选普通点 WKB 片段同时经过降阶比较、ODE 残差和 CR 检查；
不合格时使用 Taylor。视界 WKB 种子还必须与独立 Frobenius 种子一致。

## 低频分支

MST 三项递推采用
[Fujita & Tagoshi, gr-qc/0410018，式 (2.10)](https://arxiv.org/abs/gr-qc/0410018)。
本实现以两个方向的后向连分式求最小解，解 \(\nu\) 的连接条件，
并加倍连分式深度验证结果；不是论文建议但未要求的 Olver 算法。
`f_0=1`，使用 Arb/FLINT 的复 Tricomi \(U\)。

式 (108) 的两支函数按其无穷远首项归一化：必须 **除以** 式 (110–111)
对应的求和，才能使首项为 1。outgoing 支的相位通过
\(\exp[a(\log z-\log(-z))]\) 计算，以兼容正负实频。
使用 \(U_z(a,b,z)=-aU(a+1,b+1,z)\) 求导，避开式 (112) 的 \(b=2\) 分母。
检查两端尾项，未收敛时显式失败。

计算时按 \(n=0,\pm1,\pm2,\ldots\) 求和。越过可能的近整数递推特殊位置之后，
只有连续三层的函数值和所需导数贡献都小于当前保护精度的
\(256\epsilon_{\rm mach}\) 倍累积值时才提前结束；否则计算完整的
\(-N:N\) 范围。`series_value(q,x; adaptive=false)` 保留完整求和参考。
测试将自适应结果与完整求和比较。CR 取样仍直接调用特殊函数，
但只求函数值，不额外计算不会使用的 \(U'\)、\(U''\)；
解析导数仍由独立的相邻参数 \(U\) 恒等式给出。

无穷远基解在 \(|x|\ge(l+1)/(\kappa|\omega|)\) 的波动区初始化，再向内延拓。
低频出射解在近区是衰减支；从近区向外传播会放大另一独立解的舍入污染，
即使局部 ODE 残差、CR 和 Wronskian 仍很小。测试使用独立的 192 位计算检查
\(a=0.9999,\omega=10^{-4},r=2,10,200\)，专门防止这个问题回归。

## 角向、高阶导数与 CR

以式 (101) 的归一化 Jacobi 基构造 \(x\) 的三对角矩阵 \(X\)，再求

\[
H=\operatorname{diag}(l'(l'+1)-s(s+1))+2scX-c^2X^2.
\]

计算 \(X^2\) 时多保留一个基函数，避免最高阶对角元缺少耦合。
实 \(c\) 用 Sturm–Liouville 本征值排序；复 \(c\) 从 0 连续跟踪本征向量。
大精度计算对本征对执行 Newton 修正。Jacobi 导数用
\(J_n'=\tfrac12(n+\alpha+\beta+1)J_{n-1}^{(\alpha+1,\beta+1)}\)，
不使用存在系数问题的式 (107)。

高阶径向/角向导数直接从乘去分母后的多项式 ODE 生成固定带宽递推；
后者能自然避免逐项转录式 (117) 的符号差异。极高阶递推可能受舍入误差放大，
应提升精度并进行精度收敛检查。

CR 检查用独立五点差分：

\[
D_hf=\frac{8[f(z+h)-f(z-h)]-[f(z+2h)-f(z-2h)]}{12h},
\]

虚方向把取样位移改为 \(ih\)，分母仍为 \(12h\)。
检查 \(D_x+iD_y\) 及两个方向对解析导数的一致性。
再用 \(h\) 与 \(h/2\) 两个步长的 Richardson 外推消去四阶误差，
默认 \(h\propto\epsilon_{\rm mach}^{1/7}\)，将六阶截断与相减舍入误差平衡；
同时报告显式舍入误差界。局部 CR 不是边界条件正确性的充分条件，因此
本包另测 Wronskian、匹配点变化、跨片段接缝、复路径独立性和外部 GSN 结果。

差分位移量化到两个坐标共同可表示的浮点间距，避免 `z+h` 的舍入伪装成
CR 残差。大相位的初等指数在保护精度下计算后转回 Float64；
离开路径的检查点也受局部指数增长尺度约束。最终验收是
`max(CR_error, derivative_error) <= tolerance + roundoff_bound`，
`analyticity_report(...).max_acceptance_ratio <= 1` 表示所有构造检查均通过。

性能优化后，通常的 Float64 大相位采用 `Double64`（约 106 个有效二进制位）
计算复相位，再拆成高、低两部分，用
\(\exp(z_{\rm hi})\exp(z_{\rm lo})\) 得到 Float64 结果。不能先把大相位简单舍入
为 Float64，否则低位误差会进入三角函数。极端指数范围保留原来的 128 位
MPFR 回退。测试将这条路径与 192 位直接计算比较，CR 容差保持不变。

高频修正级数在构造时先合并为
\(S_\pm(h)=\sum_n(\pm\beta)^{-n}A_n(h)\) 的多项式系数；
查询时对两个合并多项式求值，避免重复逐阶求和。
缓存 WKB 片段直接按 \(R=EX\) 求值及微分，避免 \(X\to P\to R\) 的
重复相位变换。Float64 实轴片段另建区间索引，在保证原先“第一个覆盖片段”
选择规则的条件下将查询从线性扫描变为二分查找。索引端点扩展一个浮点间距，
查询后仍检查真实圆盘；复路径继续使用原有圆盘搜索。
