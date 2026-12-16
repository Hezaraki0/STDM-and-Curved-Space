# 课题方案书：`stdm_circle_4pt`（有限圆环 BTZ 热饱和相变折痕 + 两切片有限区间四点 STDM 曲率重建）

- **课题名称**：有限圆环全息热饱和相变折痕与两切片有限区间（四点 Twist）STDM 的曲率蒸馏与多体修正
- **创建时间**：`2026-12-16`
- **前置已验真基线**：承接 [`stdm_curved_2dcft`](../stdm_curved_2dcft/03_DELIVERY_REPORT.md)（可复用 `src/stdm_curved_2dcft/geometry.py` 的高精度黎曼曲率与零特征线理念，但在 `src/stdm_circle_4pt/` 下构建独立完整的圆环周期与四点多体模块，**严禁修改或覆盖 `stdm_curved_2dcft` 目录下的任何既有文件**）
- **计算路线**：`[x] 路线 A：解析推导 (Wolfram 14.3) + 50 位高精度独立数值对拍 (Python mpmath)` / `[ ] 路线 B：纯数值计算与收敛性分析`
- **PI 方案审批状态**：`[ ] 待用户过目确认` / `[x] 用户已确认，准予派发 Codex`

---

## 1. 物理问题与核心目标 (Physical Problem & Motivation)

在第一阶段（`stdm_curved_2dcft`）中，我们在无限直线 $L \to \infty$ 上对半线二点切口证明了高温热态曲度规全局淬火下的精确曲率蒸馏恒等式 $\Delta S_n^{\mathrm{rec, (1)}} = +\frac{K_n}{4}\iint_{\mathcal{D}_1} R[g]\,dA_g$（$K_n = \frac{c}{12}(1+\frac{1}{n})$），其数学根基是连通二点热关联对数满足严格的手征加法分离 $f_+(X^+) + f_-(X^-)$，从而被 $\square_g = 4e^{-2\sigma}\partial_{X^+}\partial_{X^-}$ 恒等湮灭。

本阶段同时推进用户指定的**方向 1** 与**方向 3**，直面打破手征可分性的两类核心物理机制：

1. **方向 1（有限周长圆环 $S^1_L$ 上的全息大 $c$ 热饱和鞍点切换与纠缠相变折痕定理）**：
   回到 `Miyata–Nozaki–Zhang 2612.12873` 的空间周期圆环 $x \sim x + L$（高温 BTZ 黑洞相 $\beta < L$，周期弯曲度规 $ds^2 = e^{2\rho(t,x)}(dx + v(t,x)\,dt)(dx - \bar{v}(t,x)\,dt)$）。在圆环二点全息扭结基元（`2612.12873` 式 (3.62) 的两时推广）及圆环有限区间配置中，大 $c$ 主导鞍点由**直接连通测地线 $\mathcal{S}_{\mathrm{dir}}$** 与**互补包裹黑洞视界测地线 $\mathcal{S}_{\mathrm{wrap}}$（含热熵 $S_{\mathrm{BH}} = \frac{c\pi L}{3\beta}$）**按最小实部原则 $\operatorname{argmin}_\alpha \operatorname{Re}\mathcal{S}_\alpha$ 竞争决定。
   - **待解核心问题**：当弯曲因果菱形 $\mathcal{D}$ 跨越鞍点切换超曲面（**纠缠相变折痕曲线 $\gamma_{\mathrm{PT}}$**：$\operatorname{Re}\mathcal{S}_{\mathrm{dir}} = \operatorname{Re}\mathcal{S}_{\mathrm{wrap}}$）时，重建残差 $\Delta S_{\mathrm{holo}}^{\mathrm{rec}}$ 如何在平滑体曲率积分 $+\frac{c}{24}\iint_{\mathcal{D}} R[g]\,dA_g$ 之上激发出**精确的相变折痕项 $\mathcal{I}_{\mathrm{crease}}[\gamma_{\mathrm{PT}}\cap\mathcal{D}]$**？该折痕项是否满足不依赖菱形内部 Weyl 因子 $\rho(t,x)$ 的**折痕端点势闭合定理（Seam-Endpoint Potential Theorem）**？当一个鞍点位于光锥内（虚部 $-\frac{\pi c}{6}$）而另一鞍点位于光锥外（虚部 $0$）时，跨折痕的虚部不连续跳变在分段 Stokes 重建中如何精确闭合？

2. **方向 3（两切片有限区间切口 $A_0=[x_{0L}, x_{0R}]\subset C_0,\ A_1=[x_{1L}, x_{1R}]\subset C_1$ 的四点 Twist 多体修正与时空互信息曲率恢复）**：
   无边界圆环（或无限直线上的有限双区间）上真正的约化 STDM $T_{A_0 A_1}$ 矩由**四点洛伦兹 twist 关联函数**给出（`Wang–Guo 2609.10967` 式 (6)，`Gong–Guo–Xu 2508.05158` 式 (16)，`MAP 2502.12240` 式 (40)）。
   - **待解核心问题**：
     - **(3a) 普适多体波动源分解**：证明四点协变 STDM 熵对单个演化端点（如 $p_4=(t_1, x_{1R})$）或晚切片双端点 $(p_3, p_4)$ 的协变波动算符精确分解为**局部标量曲率源 $-\frac{K_n}{2}R[g]$** 与**完全 Weyl 不变（$\rho$ 无关、紫外截断无关）的交比混合导数源** $\propto \partial_{X^+}\eta^+\,\partial_{X^-}\eta^-\,\partial_{\eta^+}\partial_{\eta^-}\operatorname{Log}\mathcal{F}_n(\eta^+, \eta^-)$；
     - **(3b) 二维 CFT 算符谱的手征二分性（Dichotomy）**：对比三类代表性二维 CFT——
       ① **自由无质量 Dirac 费米子（$c=1$, 任意 $n$）**：证明四点块手征因子化 $\partial_{\eta^+}\partial_{\eta^-}\operatorname{Log}\mathcal{F}_n^{\mathrm{Dirac}} \equiv 0$，从而**四点有限区间重建残差在平滑区内依然零多体污染地纯提取 $+\frac{K_n}{4}\iint R\,dA_g$**（同时精确追踪跨越四条零特征光锥时的多阶虚部平台 $0, -i\pi K_n, -2i\pi K_n$）；
       ② **全息大 $c$ CFT（s 通道 $\leftrightarrow$ t 通道连通/非连通相变）**：证明在极端高温 $\beta = 0.05$ 下，两有限区间在 $\Delta t \sim \ell$ 处即发生显著的 $\mathcal{O}(c/\beta)$ 实部斜率折痕与 **$-i\frac{\pi c}{3} \leftrightarrow 0$ 的虚部突变**，其重建残差精确等于体曲率积分加上与方向 1 同构的**相变折痕泛函 $\mathcal{I}_{\mathrm{crease}}^{s\leftrightarrow t}$**（并在圆环 $S^1_L$ 上与 BTZ 视界包裹鞍点构成多相图！）；
       ③ **紧致化自由玻色子（$c=1, n=2$, Luttinger 参数 $\eta_{\mathrm{Lut}} \neq 1$，`MAP 2502.12240` 式 (40) / `Calabrese–Cardy–Tonni 0905.2069`）**：由非因子化环面配分函数计算平滑非零多体交比源 $\Delta_\times^{(2)}(\eta_{\mathrm{Lut}})$，验证其在自对偶/费米化点 vs 一般紧致半径的行为及严格 Weyl 不变性（$\partial_\rho \Delta_\times^{(2)} \equiv 0$）；
     - **(3c) 普适时空互信息曲率蒸馏恒等式**：证明对**任意**二维 CFT（无论紧致玻色子 $\eta_{\mathrm{Lut}} \neq 1$ 还是跨相变折痕的全息大 $c$ CFT），引入紫外有限且 Weyl 不变的**时空互信息** $I_n(A_0 : A_1) \equiv S_n^{\mathrm{cov}}(A_0) + S_n^{\mathrm{cov}}(A_1) - S_n^{\mathrm{4pt, cov}}(A_0 \cup A_1)$ 后，组合量 $S_n^{\mathrm{4pt, cov}}(A_0 \cup A_1) + I_n(A_0 : A_1)$ 的协变重建残差**100% 消除全部多体交比项与 s/t 相变折痕**，在任何相互作用 CFT 中精确恢复背景标量曲率积分！

---

## 2. 可计算物理量与精确数学构造 (Formulation & Conventions)

### 2.1 方向 1：圆环 $S^1_L$ 周期弯曲度规与全息 BTZ 鞍点切换折痕定理
1. **周期弯曲柱面几何**（严格对齐 `CONVENTIONS.md` 与 `2612.12873`）：
   $x \sim x + L$，$\rho(t, x+L) = \rho(t,x),\ v(t, x+L) = v(t,x),\ \bar{v}(t, x+L) = \bar{v}(t,x)$（$v + \bar{v} > 0$）。零特征坐标提升至万有覆盖满足 $(\partial_t - v\partial_x)X^+ = 0,\ (\partial_t + \bar{v}\partial_x)X^- = 0,\ X^\pm(0,x)=x,\ X^\pm(t, x+L) = X^\pm(t,x) + L$，$\sigma = \rho - \frac{1}{2}\ln[(\partial_x X^+)(\partial_x X^-)]$，$R[g] = -2\square_g\sigma$。
2. **两时全息 BTZ 圆环二点扭结基元（`2612.12873` 式 (3.62) 两时有序延拓）**：
   设 $p_0=(t_0, x_0),\ p_1=(t_1, \hat{x}_1)$（等时提升满足 $0 < \hat{x}_1 - x_0 < L$），记 $\Delta X^\pm = X^\pm(p_1) - X^\pm(p_0)$，固有截断 $a_0, a_1$，$\epsilon_{01} > 0$。在高温解禁闭 BTZ 黑洞背景（$\beta < L$，大 $c$ 领头阶）下，两个同调候选鞍点复泛函为：
   $$S_{\mathrm{dir}}(p_0; p_1; \epsilon_{01}) = \frac{c}{6}\left\{\sigma(p_0) + \sigma(p_1) + \ln\frac{\beta^2}{\pi^2 a_0 a_1} + \operatorname{Log}\sinh\frac{\pi(\Delta X^+ + i\epsilon_{01})}{\beta} + \operatorname{Log}\sinh\frac{\pi(\Delta X^- - i\epsilon_{01})}{\beta}\right\},$$
   $$S_{\mathrm{wrap}}(p_0; p_1; \epsilon_{01}) = \frac{c}{6}\left\{\sigma(p_0) + \sigma(p_1) + \ln\frac{\beta^2}{\pi^2 a_0 a_1} + \operatorname{Log}\sinh\frac{\pi(L - \Delta X^+ - i\epsilon_{01})}{\beta} + \operatorname{Log}\sinh\frac{\pi(L - \Delta X^- + i\epsilon_{01})}{\beta}\right\} + \frac{c\pi L}{3\beta}$$
   *(注：若晚时手征漂移使 $\Delta X^\pm$ 跨越多个周期 $m L$，脚本须一并核查整数绕数像族 $m\in\mathbb{Z}$ 的最短实部包络，确保圆环周期单值性！)*
   大 $c$ 主导复熵由 $M_n \sim \sum_{\alpha\in\{\mathrm{dir, wrap}\}} e^{-(n-1)S_n^{(\alpha)}}$（$n \to 1^+$）唯一选定最小实部鞍点：
   $$S_{\mathrm{BTZ}}^{\mathrm{2pt}}(p_0; p_1) = \lim_{\epsilon_{01}\to 0^+} S_{\alpha_*(p_0, p_1)}(p_0; p_1; \epsilon_{01}), \qquad \alpha_*(p_0, p_1) = \operatorname*{argmin}_{\alpha\in\{\mathrm{dir, wrap}\}} \operatorname{Re} S_\alpha(p_0; p_1; 0^+).$$
3. **纠缠相变折痕（Phase-Transition Crease）定理待证精确形式**：
   记两鞍点差值 $\delta S \equiv S_{\mathrm{wrap}} - S_{\mathrm{dir}}$，注意 $\sigma(p_i)$ 与 $\ln(a_0 a_1)$ 在 $\delta S$ 中**完全抵消**，使得实部差恒为手征可分形式：
   $$\delta S_{\mathrm{Re}}(X^+, X^-) = \delta f_+(X^+) + \delta f_-(X^-), \qquad \gamma_{\mathrm{PT}} \equiv \big\{p \in \mathcal{D}_1 \,\big|\, \delta S_{\mathrm{Re}}(p) = 0\big\}.$$
   当因果菱形 $\mathcal{D}_1 = \mathcal{D}(p_1; C_0)$ 被光滑相变曲线 $\gamma_{\mathrm{PT}}$ 横截为 $\mathcal{D}_{\mathrm{dir}}$ 与 $\mathcal{D}_{\mathrm{wrap}}$ 时，严格推导分段 Stokes 恒等式（分别处理连续有折角的实部与可能发生跳变的虚部）：
   $$\Delta S_{\mathrm{BTZ}}^{\mathrm{rec, (1)}}(p_0; p_1) \equiv S_{\mathrm{BTZ}}^{\mathrm{2pt}}(p_0; p_1) - S_{\mathrm{BTZ}}^{\mathrm{Cauchy, (1)}}[C_0] = +\frac{c}{24}\iint_{\mathcal{D}_1} R[g]\,dA_g \;+\; \mathcal{I}_{\mathrm{crease}}\big[\gamma_{\mathrm{PT}}\cap\mathcal{D}_1\big],$$
   证明以下两条核心性质：
   - **实部折痕线积分 = 折痕边界端点势差**：证明 $\operatorname{Re}\mathcal{I}_{\mathrm{crease}}$ 既等于沿 $\gamma_{\mathrm{PT}}\cap\mathcal{D}_1$ 的协变法向斜率跳变线积分，又可通过全微分恒等式 $d(\delta f_+ + \delta f_-)|_{\gamma_{\mathrm{PT}}} = 0$ **精确积分为仅依赖相变线进出因果菱形边界交点 $(P_{\mathrm{in}}, P_{\mathrm{out}}) = \gamma_{\mathrm{PT}}\cap\partial\mathcal{D}_1$ 的闭合代数势差**（且与菱形内部的 $\rho(t,x)$ 完全无关！）；
   - **有限 $c$ / 有限 $(n-1)$ 复本和光滑化检验**：构造双鞍点有限大参数平滑和 $S_{\mathrm{smooth}}^{(N_c)} = -\frac{1}{N_c}\operatorname{Log}\big(e^{-N_c S_{\mathrm{dir}}} + e^{-N_c S_{\mathrm{wrap}}}\big)$，证明当 $N_c \equiv c(n-1) \to \infty$ 时，体内的平滑分布源 $-\frac{1}{2}\square_g S_{\mathrm{smooth}}^{(N_c)}$ 在 $\gamma_{\mathrm{PT}}$ 的 $O(1/N_c)$ 薄层内坍缩为上述精确折痕项 $\mathcal{I}_{\mathrm{crease}}$！

### 2.2 方向 3：两切片有限区间（四点 Twist）STDM 的多体结构与互信息蒸馏
设早切片 $C_0$（$t=t_0 \ge 0^+$）上有有限空间区间 $A_0 = [x_{0L}, x_{0R}]$（端点 $p_1=(t_0, x_{0L}),\ p_2=(t_0, x_{0R})$，$x_{0L} < x_{0R}$），晚切片 $C_1$（$t=t_1 > t_0$）上有有限空间区间 $A_1 = [x_{1L}, x_{1R}]$（端点 $p_3=(t_1, x_{1L}),\ p_4=(t_1, x_{1R})$，$x_{1L} < x_{1R}$）。在高温热态曲度规全局淬火下，两切片约化 STDM $T_{A_0 A_1}$ 的 $n$ 阶矩为四点有序洛伦兹 twist 关联函数（$C_0$ 端点虚时调节 $\epsilon_0$，$C_1$ 端点调节 $\epsilon_1$，$\epsilon_{01} = \epsilon_0 - \epsilon_1 > 0$）：
$$M_n^{\mathrm{4pt, cov}}(p_1, p_2; p_3, p_4; \epsilon_{01}) = \operatorname{Tr}\!\Big[\rho_0^{\otimes n}\,\sigma_n^{[g]}(p_1)\tilde{\sigma}_n^{[g]}(p_2)\sigma_n^{[g]}(p_3)\tilde{\sigma}_n^{[g]}(p_4)\Big].$$

1. **热平面共形映射与手征热交比（无限线极限 $L \to \infty$）**：
   令 $Z_j^\pm = \exp\!\big[\frac{2\pi}{\beta}(X^\pm(p_j) \mp i\epsilon_j)\big]$（注意检查与第一阶段严格一致的 $i\epsilon$ 符号：对 $j\in\{3,4\}$ 相对 $k\in\{1,2\}$，$X_j^+ - X_k^+ \to X_j^+ - X_k^+ + i\epsilon_{01}$，$X_j^- - X_k^- \to X_j^- - X_k^- - i\epsilon_{01}$；同切片内部 $(1,2)$ 与 $(3,4)$ 等时类空无虚位移！）。定义手征与反手征热弦长及交比：
   $$s_{jk}^\pm \equiv \frac{\beta}{\pi}\sinh\!\left[\frac{\pi(X_j^\pm - X_k^\pm + i\sigma_{jk}^\pm \epsilon_{01})}{\beta}\right], \qquad \eta^+ \equiv \frac{s_{21}^+\, s_{43}^+}{s_{31}^+\, s_{42}^+}, \qquad \eta^- \equiv \frac{s_{21}^-\, s_{43}^-}{s_{31}^-\, s_{42}^-}$$
   （脚本须先在等时类空区核验 $0 < \eta^\pm < 1$：当两区间远离 $|x_3 - x_1| \to \infty$ 时 $\eta^\pm \to 0^+$ [s 通道非连通极限]，当两区间趋于重合 $t_1 \to t_0, x_{1L}\to x_{0L}, x_{1R}\to x_{0R}$ 时 $\eta^\pm \to 1^-$ [t 通道强关联极限]！）。
   由此四点协变 STDM 熵精确写为：
   $$S_n^{\mathrm{4pt, cov}}(p_1,p_2;p_3,p_4) = K_n\sum_{j=1}^{4}\big(\sigma(p_j) - \ln a_j\big) + K_n\Big(\operatorname{Log} s_{21}^+ + \operatorname{Log} s_{21}^- + \operatorname{Log} s_{43}^+ + \operatorname{Log} s_{43}^-\Big) - I_n\big(\eta^+, \eta^-\big),$$
   其中**时空 Rényi 互信息** $I_n(A_0 : A_1) = S_n^{\mathrm{cov}}(A_0) + S_n^{\mathrm{cov}}(A_1) - S_n^{\mathrm{4pt, cov}}(A_0 \cup A_1) = \frac{1}{n-1}\operatorname{Log}\mathcal{G}_n(\eta^+, \eta^-)$ 满足 $\mathcal{G}_n(0,0) = 1 \implies I_n(0,0) = 0$，且**严格不含 $\sigma(p_j)$ 与 $a_j$**！

2. **三类具体 CFT 模型的精确表达式与重建律对比**：
   - **模型 3-I（$c=1$ 自由无质量 Dirac 费米子，任意 $n$）**：
     由 Casini–Huerta / `MAP 2502.12240` 费米子多区间行列式公式，四点关联完全按手征幂律乘积分解：
     $$\mathcal{G}_n^{\mathrm{Dirac}}(\eta^+, \eta^-) = (1 - \eta^+)^{-2 h_n}(1 - \eta^-)^{-2 h_n} \quad \Longrightarrow \quad I_n^{\mathrm{Dirac}}(\eta^+, \eta^-) = -K_n\big[\operatorname{Log}(1 - \eta^+) + \operatorname{Log}(1 - \eta^-)\big]$$
     （脚本须通过等价的 6 对弦长组合 $\ln\frac{s_{21}s_{43}s_{41}s_{32}}{s_{31}s_{42}}$ 独立核验 $1 - \eta^\pm = \frac{s_{41}^\pm s_{32}^\pm}{s_{31}^\pm s_{42}^\pm}$ 的符号与连续解析延拓分支，精确给出跨四条特征光锥的因果虚部台阶！），证明 $\square_g^{(p_4)} I_n^{\mathrm{Dirac}} \equiv 0$！
   - **模型 3-II（全息大 $c$ CFT，$n \to 1$，含无限线 s/t 相变与圆环 $S^1_L$ BTZ 多鞍点相图）**：
     - 在无限线 $L \to \infty$ 上，$S_{\mathrm{holo}}^{\mathrm{4pt}} = \operatorname*{argmin}\operatorname{Re}\{S_{\text{s-ch}}, S_{\text{t-ch}}\}$，其中 $S_{\text{s-ch}} = S^{\mathrm{2pt}}(p_1, p_2) + S^{\mathrm{2pt}}(p_3, p_4)$（虚部恒为 $0$），$S_{\text{t-ch}} = S^{\mathrm{2pt}}(p_1, p_3) + S^{\mathrm{2pt}}(p_2, p_4)$（当 $(p_1,p_3)$ 与 $(p_2,p_4)$ 均类时时虚部为 $-i\frac{\pi c}{3}$，一类时一类空时为 $-i\frac{\pi c}{6}$！），等价于 $I_{\mathrm{holo}}(\eta^+, \eta^-) = \max_{\operatorname{Re}}\big\{0,\; \frac{c}{6}[\operatorname{Log}\frac{\eta^+}{1-\eta^+} + \operatorname{Log}\frac{\eta^-}{1-\eta^-}]\big\}$（核验 `2508.05158` 式 (A12–A15) 与 RT 测地线配对精确一致！）；
     - 在**有限圆环 $S^1_L$（将方向 1 与方向 3 完全合流！）**上，将每个二点配对升级为 `2612.12873` 式 (3.62) 的圆环 BTZ 测地线（含包裹视界与圆环绕数分支），完整刻画圆环两区间在高温曲度规淬火下的相变折痕与曲率分离！
   - **模型 3-III（$c=1$ 紧致化自由玻色子，$n=2$ 二阶 Rényi 矩，Luttinger 参数 $\eta_{\mathrm{Lut}} > 0$）**：
     采用 `Calabrese–Cardy–Tonni 0905.2069` / `MAP 2502.12240` 式 (40) 的精确二复本环面公式（注意在洛伦兹延拓下 $\eta^+, \eta^-$ 独立，超几何核 $F(z) \equiv {}_2F_1(\frac{1}{2}, \frac{1}{2}; 1; z)$ 分支按有限 $i\epsilon_{01}$ 连续跟踪）：
     核验在 $\eta_{\mathrm{Lut}} = 1$（无紧致自对偶点，注意区分 $\mathcal{G}_2(\eta_{\mathrm{Lut}}=1) = 1$！WAIT：脚本须用 Mathematica 直接核对 CCT `0905.2069` 式 (55)/(67) 中 $\mathcal{F}_2(\eta^+, \eta^-; \eta_{\mathrm{Lut}})$ 的精确超几何/Theta 函数表达式：在 $\eta_{\mathrm{Lut}} = 1$ 处 CCT 因子 $\mathcal{F}_2 \equiv 1$ 恰退化为幂律因子化形式，而在 $\eta_{\mathrm{Lut}} \neq 1$ 处由经典动量-绕数求和或等效椭圆模比耦合 $\eta^+$ 与 $\eta^-$！），严格计算 $\partial_{\eta^+}\partial_{\eta^-}\ln\mathcal{G}_2(\eta^+, \eta^-; \eta_{\mathrm{Lut}})$，验证当 $\eta_{\mathrm{Lut}} \neq 1$ 时涌现非零、Weyl 不变（改换 $\rho(t,x)$ 完全不变！）的多体交比残差 $\Delta_\times^{(2)}(\eta_{\mathrm{Lut}})$，且加上 $I_2(A_0 : A_1)$ 的重建残差后再次以机器精度恢复纯曲率积分 $+\frac{K_2}{4}\iint R\,dA_g$！

---

## 3. 执行路线与任务拆解（交付给 Codex 的路线 A 执行契约）

### 3.1 符号推导脚本（WolframScript 14.3：`src/stdm_circle_4pt/derive_circle_4pt.wl`）
1. **分段 Stokes 定理与相变折痕端点势定理严格符号证明**：
   - 对一般手征可分鞍点差 $\delta S_{\mathrm{Re}}(X^+, X^-) = \delta f_+(X^+) + \delta f_-(X^-)$ 与带曲率公因子的双鞍点 $S_\alpha = K_1[\sigma(p_0) + \sigma(p_1)] + s_\alpha(X^+, X^-)$，在 Mathematica 中严格推导横截因果菱形 $\mathcal{D}_1$ 的分段散度定理；
   - 符号证明实部折痕积分恒等于交点势差（覆盖折痕分别穿过左零边、右零边、底面 $C_0$ 的所有拓扑情形！），并导出含虚部跳变 $[\![\operatorname{Im} S]\!]$ 时的完整复数折痕修正公式；
   - 对平滑复本和 $-\frac{1}{N_c}\ln(e^{-N_c S_{\mathrm{I}}} + e^{-N_c S_{\mathrm{II}}})$ 求 $\square_g$，符号化简得到正比于 $\operatorname{sech}^2\big(\frac{N_c \delta S}{2}\big)\,\partial_{X^+}S_{\Delta}\,\partial_{X^-}S_{\Delta}$ 的局域化激波核，验证其跨折痕积分在 $N_c \to \infty$ 时精确收敛至折痕势公式！
2. **四点 Twist 协变波动分解与三类 CFT 交比块符号核验**：
   - 符号证明对任意 $\mathcal{G}_n(\eta^+, \eta^-)$，单端点波动算符满足
     $$\square_g^{(p_4)} S_n^{\mathrm{4pt, cov}} = -\frac{K_n}{2} R[g](p_4) - \frac{4 e^{-2\sigma(p_4)}}{n - 1}\frac{\partial \eta^+}{\partial X_4^+}\frac{\partial \eta^-}{\partial X_4^-}\frac{\partial^2 \operatorname{Log}\mathcal{G}_n(\eta^+, \eta^-)}{\partial \eta^+\,\partial \eta^-},$$
     以及晚切片双端点整体演化（对 $p_3$ 在 $\mathcal{D}(p_3; C_0)$ 与对 $p_4$ 在 $\mathcal{D}(p_4; C_0)$ 依次/同步重建，以及组合 $S_n^{\mathrm{4pt, cov}} + I_n(A_0:A_1)$ 重建）的精确曲率蒸馏恒等式：
     $$\Delta^{\mathrm{rec}}\big[S_n^{\mathrm{4pt, cov}}(A_0 \cup A_1) + I_n(A_0 : A_1)\big] = \Delta^{\mathrm{rec}}\big[S_n^{\mathrm{cov}}(A_0) + S_n^{\mathrm{cov}}(A_1)\big] \quad (\text{纯体曲率积分，零多体/相变污染！});$$
   - 符号验证 Dirac 费米子 $\partial_{\eta^+}\partial_{\eta^-}\ln\mathcal{G}_n^{\mathrm{Dirac}} \equiv 0$，以及紧致玻色子 $n=2$ CCT 公式在 $\eta_{\mathrm{Lut}} = 1$ 与 $\eta_{\mathrm{Lut}} \neq 1$（如 $\eta_{\mathrm{Lut}} = 1/2, 2, 3$）下的解析性质、小交比 $\eta^\pm \to 0$ 展开与 Weyl 不变性。

### 3.2 独立 50 位精度数值验证脚本（Python `mpmath`：`src/stdm_circle_4pt/verify_circle_4pt.py` 及子模块）
**铁律：数值 Cauchy 线积分、二维体曲率积分、相变折痕根追踪与紧致玻色子二维交比源积分必须走各自独立的第一性原理数值路径，严禁相互代入闭式答案！**
1. **实验 A（方向 1：圆环 $S^1_L$ 周期弯曲度规下的全息 BTZ 热饱和折痕对拍）**：
   - 设定周长 $L = 4.0$ 的圆环周期弯曲非可积度规：$\rho(t,x) = 0.2\sin(1.1 t)\cos(\frac{2\pi x}{L})$，$v(t,x) = 1 - 0.55\cos(\frac{2\pi x}{L}) + 0.1\sin(t)\sin(\frac{2\pi x}{L})$，$\bar{v}(t,x) = 1 - 0.50\cos(\frac{2\pi x}{L}) - 0.08\cos(t)\sin(\frac{2\pi x}{L})$（严格周期 $L$，非对称含时弯曲且将大区间压缩跨过 BTZ 包裹视界阈值！）；
   - 分别测试 **(i) 不跨相变区（纯单鞍点）** 与 **(ii) 横跨 BTZ 直接/视界包裹相变折痕区**（如取 $\beta = 0.9, L = 4.0$ 及更高温双曲压缩配置）：
     - 直接在初态切片 $C_0$ 上对分段最小实部熵做高精度自适应 Cauchy 通量积分（在 $C_0$ 若被相变线截断处用牛顿寻根精确切分积分面板！）；
     - 独立用二维原始坐标积分体曲率 $\frac{c}{24}\iint_{\mathcal{D}_1} R[g]\,dA_g$，并分别用 **(a) 沿相变曲线 $\gamma_{\mathrm{PT}}(t)$ 的一维数值法向跳变线积分** 与 **(b) 边界交点 $(P_{\mathrm{in}}, P_{\mathrm{out}})$ 势差闭式公式** 独立计算 $\mathcal{I}_{\mathrm{crease}}$；
     - 检验 $\Delta S_{\mathrm{BTZ}}^{\mathrm{rec, (1)}} - \frac{c}{24}\iint_{\mathcal{D}_1} R\,dA_g - \mathcal{I}_{\mathrm{crease}} = 0$ 至 $< 10^{-18}$ 精度，同时扫描平滑参数 $N_c \in \{20, 40, 80, 160\}$ 验证有限 $N_c$ 平滑复本和向尖锐折痕定理的 $O(1/N_c)$ 收敛！
2. **实验 B（方向 3 + 方向 1 合流：高温 $\beta = 0.05$ 及圆环 $S^1_L$ 两切片有限区间全息大 $c$ s/t 相变与虚部跳变对拍）**：
   - 在极端高温 $\beta = 0.05$（非可积含时弯曲背景及周期圆环弯曲背景）下，取两有限区间 $A_0 = [-0.55, 0.55]\subset C_0$、$A_1 = [x_{1L}, x_{1R}]\subset C_1$，扫描晚切片时间 $t_1$ 使系统从 **t 通道（跨切片连通，$\operatorname{Im}S = -i\frac{\pi c}{3}$）** 跨越相变进入 **s 通道（跨切片退纠缠热饱和，$\operatorname{Im}S = 0$）**；
   - 验证在 s/t 相变前、相变后及**因果菱形正被 s/t 相变线横截**三种情形下：
     1. 裸四点残差 $\Delta S_{\mathrm{holo}}^{\mathrm{4pt, rec}}$ 精确等于体曲率积分 $+\frac{c}{24}\iint R\,dA_g$ 加上含复数相位跳变的 $\mathcal{I}_{\mathrm{crease}}^{s\leftrightarrow t}$；
     2. 互信息补偿组合 $\Delta^{\mathrm{rec}}[S_{\mathrm{holo}}^{\mathrm{4pt}} + I_{\mathrm{holo}}(A_0:A_1)]$ **完全抹平高达 $\mathcal{O}(c/\beta) \sim 40$ 的 s/t 相变折痕与 $-i\frac{\pi c}{3}$ 相位跳变**，在整个时间轴上以 $< 10^{-20}$ 误差平滑锁定在纯曲率积分上！
3. **实验 C（方向 3 有限 $c=1$ 精确量子场论对比：自由 Dirac 费米子 vs 紧致化自由玻色子 $n=2$）**：
   - 在同一含时非均匀弯曲背景与高温 $\beta \in \{0.1, 0.5, 2.0\}$（涵盖类空与类时因果配置）下：
     1. **自由 Dirac 费米子（$n \in \{1, 2, 3\}$）**：有限 $\epsilon_{01}\in\{10^{-2}, 10^{-3}, 10^{-4}, 10^{-5}\}$ 外推计算裸四点重建残差 $\Delta S_n^{\mathrm{4pt, rec, (1)}}(p_4; C_0)$，验证**无需扣除互信息**即已严格等于单端点因果菱形曲率积分 $+\frac{K_n}{4}\iint_{\mathcal{D}(p_4; C_0)} R[g]\,dA_g$（相对误差 $< 10^{-15}$），且多区间因果虚部台阶精确闭合；
     2. **紧致化自由玻色子（$n = 2$，$\eta_{\mathrm{Lut}} \in \{1,\; 0.5,\; 1.7,\; 2.5\}$）**：
        - 验证 $\eta_{\mathrm{Lut}} = 1$ 时 $\Delta_\times^{(2)} = 0$；
        - 验证 $\eta_{\mathrm{Lut}} \neq 1$ 时裸四点残差减去 $+\frac{K_2}{4}\iint R\,dA_g$ 等于非零的二维交比混合导数积分 $\Delta_\times^{(2)}(\eta_{\mathrm{Lut}})$（独立用二维 Gauss–Legendre 积分 $\partial_{X^+}\partial_{X^-}\ln\mathcal{G}_2$ 对拍，误差 $< 10^{-14}$）；
        - **Weyl 不变性盲测**：保持 $v(t,x), \bar{v}(t,x)$ 与端点不变，将曲率鼓包 $\rho(t,x)$ 改变为 $0$、$1\times\rho$、$2.5\times\rho$（体曲率积分剧烈变化！），验证多体偏差 $\Delta_\times^{(2)}(\eta_{\mathrm{Lut}})$ **保持严格不变**（漂移 $< 10^{-16}$），而互信息补偿组合 $\Delta^{\mathrm{rec}}[S_2^{\mathrm{4pt}} + I_2]$ 在所有 $\eta_{\mathrm{Lut}}$ 下均精确还原各自的体曲率积分！

---

## 4. 物理一致性门禁（必过判据）

脚本须在 `data/stdm_circle_4pt/results.json` 中自动评估并输出以下 6 项硬性门禁：
- [ ] **门禁 1（圆环周期单值性与 `2612.12873` 等时全息圆环公式退化）**：$X^\pm(t, x+L) - X^\pm(t, x) = L$ 机器精度成立；$t_1 = t_0, \rho = 0$ 时圆环二点全息熵与 `2612.12873` 式 (3.56, 3.62) 两个分支均吻合至 $< 10^{-45}$。
- [ ] **门禁 2（方向 1 圆环 BTZ 相变折痕定理与平滑复本收敛）**：横跨圆环直接/包裹视界相变线时，$\Delta S_{\mathrm{BTZ}}^{\mathrm{rec, (1)}}$ 与“二维体曲率积分 + 一维折痕线积分 / 端点势公式”三方对拍误差 $< 10^{-18}$；有限 $N_c$ 平滑和残差随 $N_c \to \infty$ 以 $O(N_c^{-1})$ 收敛至折痕值。
- [ ] **门禁 3（方向 3 高温 $\beta=0.05$ 全息四点 s/t 相变折痕与虚部突变闭合）**：跨 s/t 通道相变时，裸四点残差精确匹配体曲率加复折痕项（误差 $< 10^{-18}$），而加上时空互信息 $I_{\mathrm{holo}}(A_0:A_1)$ 后相变折痕与 $-i\frac{\pi c}{3}$ 跳变完全消除，全时间段纯曲率恢复相对误差 $< 10^{-18}$。
- [ ] **门禁 4（自由 Dirac 费米子四点有限区间零多体污染定理）**：在类空与类时四点配置、$n\in\{1,2,3\}$ 下，Dirac 费米子裸四点重建残差与 $+\frac{K_n}{4}\iint_{\mathcal{D}} R\,dA_g$ 相对误差 $< 10^{-15}$，虚部残差 $< 10^{-18}$。
- [ ] **门禁 5（紧致玻色子 $n=2$ 多体交比源对拍与严格 Weyl 不变性）**：$\eta_{\mathrm{Lut}}=1$ 时 $\Delta_\times^{(2)} < 10^{-18}$；$\eta_{\mathrm{Lut}}\in\{0.5, 1.7, 2.5\}$ 时裸残差减体曲率与二维混合交比导数积分相对误差 $< 10^{-14}$，且改换 $\rho(t,x)$ 幅度时 $\Delta_\times^{(2)}$ 漂移 $< 10^{-16}$。
- [ ] **门禁 6（跨理论普适互信息曲率蒸馏恒等式）**：对 Dirac 费米子、紧致玻色子（所有 $\eta_{\mathrm{Lut}}$）及跨相变全息大 $c$ CFT，互信息补偿重建残差全部精确等于各自因果菱形的体标量曲率积分（相对误差 $< 10^{-15}$）。

---

## 5. 约定产物清单 (Expected Artifacts)

- **符号推导脚本**：`src/stdm_circle_4pt/derive_circle_4pt.wl`（输出 `data/stdm_circle_4pt/symbolic.json`）
- **独立高精度数值验证与绘图模块**：`src/stdm_circle_4pt/verify_circle_4pt.py`（及配套几何/四点模块，输出 `data/stdm_circle_4pt/results.json`）
- **出版级物理矢量图**：
  1. `figures/stdm_circle_4pt/circle_btz_crease.pdf`（圆环 $S^1_L$ 周期弯曲淬火下直接/视界包裹 BTZ 鞍点切换因果菱形横截面、相变折痕贡献分解以及有限 $N_c$ 平滑复本向尖锐折痕的收敛图）
  2. `figures/stdm_circle_4pt/four_point_dichotomy_and_recovery.pdf`（高温四点有限区间 STDM 的三类 CFT 对比图：全息 s/t 相变实虚部突变、自由费米子零多体偏差 vs 紧致玻色子 $\eta_{\mathrm{Lut}}$ 依赖且 Weyl 不变的交比源 $\Delta_\times^{(2)}$，以及经时空互信息 $I_n(A_0:A_1)$ 补偿后三类理论统一坍缩至纯标量曲率积分曲线）
