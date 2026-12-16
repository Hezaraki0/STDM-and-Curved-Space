# 有限圆环热饱和相变折痕与两切片有限区间（四点 Twist）STDM 的曲率重建

**阶段 ⓪ 拓展查新基线 · 2026-12-16 · `stdm_circle_4pt`（承接 [`stdm_curved_2dcft`](../stdm_curved_2dcft/03_DELIVERY_REPORT.md)）**

- [ ] 🔴 撞车预警
- [ ] 🟡 部分重叠
- [x] 🟢 高新颖度（Open / High Novelty）

## 1. 文献核查结论与精确增量

基于第一阶段已解包核实的 22 篇核心 `.tex` 源码库（索引见 [`data/stdm_curved_2dcft/source_index.json`](../../data/stdm_curved_2dcft/source_index.json)），对**方向 1（有限周长圆环 $S^1_L$ 上的全息 BTZ 热饱和鞍点相变对曲时空重建律的修正）**与**方向 3（两切片有限区间四点 twist 关联函数的交比共形块多体修正与曲率恢复）**交叉核查如下：

| 相关先例文献 | 已有结果与公式定位 | 未触及的空白（本阶段核心 Delta） |
| :--- | :--- | :--- |
| **Miyata–Nozaki–Zhang** [`2612.12873v1`](../../data/stdm_curved_2dcft/papers/2612.12873/Manuscript-submission.tex) | 式 (3.56–3.65)、表 1（行 974–1065, 1299–1340）：给出周长 $L$ 圆环高温全息 BTZ 单时区间熵 $S_A = S_A^{\mathrm{cor}} + S_A^{\mathrm{Jac}}$，其中 $S_A^{\mathrm{cor}}$ 含直接连通测地线与包裹黑洞视界测地线（$+c\pi L/(3\beta)$）的 `min` 竞争，并在双曲/抛物非均匀淬火下分类了晚时行为。 | 仅限**单时约化态**（无两切片有序 STDM 与复相位），且未作用协变波动算符或类时-类空 Cauchy 重建泛函，未揭示跨鞍点切换面时涌现的**纠缠相变折痕（phase-transition crease）线源项**。 |
| **Wang–Guo** [`2609.10967v2`](../../data/stdm_curved_2dcft/papers/2609.10967/Timelike_EE_Lattice.tex) | 式 (6)（行 224–244）：明确指出无边界圆环 $S^1_L$ 上两切片有限区间 $A_0=[a,b], B_t=[c,d]$ 的 STDM 矩 $\operatorname{tr}(T_{A_0 B_t}^n)$ 必为洛伦兹**四点** twist 关联函数，依赖交比与算符谱；数值研究平直自由实标量格点。 | 仅在**平直背景真空**研究格点高斯谱与有质量形状因子，未涉及弯曲背景、高温淬火或类时-类空 Cauchy 重建残差。 |
| **Gong–Guo–Xu** [`2508.05158v1`](../../data/stdm_curved_2dcft/papers/2508.05158/Timelike_measure_arxiv.tex) | 式 (17–19) 与附录 A（行 770–810, 1688–1755）：计算平直真空全息大 $c$ 下两类时区间的四点 twist 共形块（s 通道 $\eta\sim 0$ 与 t 通道 $\eta\sim 1$ 相变）及时空互信息 $I = S_1 + S_2 - S_{12}$。 | 限于平直真空（及单区间静态平面 BTZ），未研究弯曲度规下的协变波动重建方程，亦未发现四点相变折痕与曲率面积分的分离律。 |
| **Milekhin–Adamska–Preskill** [`2502.12240v2`](../../data/stdm_curved_2dcft/papers/2502.12240/v2.tex) | 式 (40–42)（行 763–786）：给出平直平面双区间二阶矩 $\operatorname{Tr}(T^2)$ 到环面配分函数 $Z_2(\tau(\eta^+), \bar{\tau}(\eta^-))$ 的映射（其中洛伦兹光锥延拓下 $\tau, \bar{\tau}$ 不再互为复共轭），并给出自由 Dirac 费米子例。 | 仅限**平直真空 $n=2$**，未考察 $\square_g \ln\operatorname{Tr}(T^n)$ 在弯曲时空中的手征可分性判据（自由费米子 $\partial_{\eta^+}\partial_{\eta^-}\ln\mathcal{F}_n \equiv 0$ vs 紧致化玻色子非零耦合）。 |
| **Estienne–Lin** [`2501.19014v1`](../../data/stdm_curved_2dcft/papers/2501.19014/QFT_short.tex) | 命题 6.3（行 341–353, 1539–1551）：证明多分支点欧氏覆盖归一化比值在 Weyl 变换下贡献各端点局部权重之积 $\exp[-\sum_j \Delta_j \omega(w_j)]$。 | 限于闭欧氏流形，未涉及实时间 SK 排序、高温淬火特征流及非齐次波动重建。 |

## 2. 本阶段两个方向的内在统一性

在无边界空间圆环 $S^1_L$ 上，由于不存在空间无穷远，任何真正的两切片子系统 $A_0 \subset C_0, A_1 \subset C_1$ 至少具有四个分支端点（`2609.10967` 式 (6)），而在全息大 $c$ 下四点关联函数恰由成对的圆环二点 BTZ 测地线（`2612.12873` 式 (3.62)）竞争决定。因此，**方向 1 与方向 3 在物理与数学上高度统一**：两者共同回答了**当左右手征可分性被“大 $c$ 鞍点切换折痕”或“有限 $c$ 多体交比耦合”打破时，弯曲时空 STDM 类时-类空重建律如何演化，以及如何通过折痕势定理与时空互信息重新无损蒸馏出背景标量曲率 $R[g]$**。
