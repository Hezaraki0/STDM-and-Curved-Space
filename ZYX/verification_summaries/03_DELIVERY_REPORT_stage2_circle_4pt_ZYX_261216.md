# 物理课题交付报告：有限圆环全息热饱和相变折痕与两切片有限区间（四点 Twist）STDM 的曲率蒸馏与多体结构

- **课题目录**：`research_log/stdm_circle_4pt/`（承接第一阶段 [`stdm_curved_2dcft`](../stdm_curved_2dcft/03_DELIVERY_REPORT.md)）
- **计算路线**：`路线 A：解析推导 (Wolfram 14.3, 77/77 通过) + 55~235 位高精度独立数值对拍 (Python mpmath)`
- **关联 Codex 会话**：`01a27e9e-77fd-77d1-84c6-3656e1015bcd`

---

## 1. 核心科学突破概览

在第一阶段无限直线半线切口（二点手征可分热关联）确立曲率蒸馏恒等式 $\Delta S_n^{\mathrm{rec, (1)}} = \frac{K_n}{4}\iint_{\mathcal{D}} R[g]\,dA_g$（$K_n = \frac{c}{12}(1+\frac{1}{n})$）的基础上，本阶段完整攻克了**方向 1（有限周长圆环 $S^1_L$ 上的全息 BTZ 热饱和相变折痕）**与**方向 3（两切片有限区间四点 twist 关联函数的交比多体修正与曲率恢复）**，获得了四项可直接支撑高水平论文核心章节的精确理论成果：

1. **相变折痕端点势闭合定理（Seam-Endpoint Potential Theorem）**：当全息大 $c$ 主导鞍点在弯曲因果菱形 $\mathcal{D}$ 内部发生切换（无论是圆环 $S^1_L$ 上直接/包裹视界 BTZ 测地线切换，还是两有限区间的 s/t 通道切换），重建残差精确分解为**平滑体曲率积分 + 折痕项 $\mathcal{I}_{\mathrm{crease}}$**；且因局部 Weyl 因子在鞍点差中完全抵消，实部折痕法向跳变线积分可严格积分为仅依赖相变线进出 $\partial\mathcal{D}$ 交点 $(P_{\mathrm{in}}, P_{\mathrm{out}})$ 的闭合代数势差（与菱形内部 $\rho(t,x)$ 完全无关！）。
2. **自对偶紧致玻色子（$\eta_{\mathrm{Lut}}=1$）的隐藏洛伦兹多体源（不等时 STDM 独有分辨力！）**：证明单实紧致标量在自对偶半径 $\eta_{\mathrm{Lut}}=1$ 处的二阶 Rényi 四点因子为
   $$\mathcal{F}_2(\eta^+, \eta^-; \eta_{\mathrm{Lut}}=1) = \cos\!\left(\frac{\arcsin\sqrt{\eta^+} - \arcsin\sqrt{\eta^-}}{2}\right).$$
   在**任何单时等时切片**（$\eta^+ = \eta^- = x$）上 $\mathcal{F}_2(x,x;1) \equiv 1$，使其等时双区间 $n=2$ Rényi 熵与自由无质量 Dirac 费米子**完全不可区分**；但在**跨时刻 STDM 及其波动重建残差**中，$\eta^+ \neq \eta^-$ 独立演化，即使在对角线上亦有 $\partial_{\eta^+}\partial_{\eta^-}\ln\mathcal{F}_2|_{\eta^+=\eta^-=x} = \frac{1}{16 x(1-x)} \neq 0$，产生严格 Weyl 不变的非零多体源，而自由 Dirac 费米子在任意 $n$ 下恒有 $\Delta_\times^{(n),\mathrm{Dirac}} \equiv 0$！
3. **极端高温全息四点相变与复因果相位坍缩**：在 $\beta=0.05$ 高温弯曲淬火下，两有限区间跨越 s/t 相变时同时经历高达 $|\Delta\dot{S}/c| \sim 30\text{–}60$ 的实部斜率折痕与 **$-i\frac{\pi c}{3} \to 0$ 的虚部突变**，含虚部边界脉冲的复数折痕定理对拍相对误差达 $5.52\times 10^{-38}$。
4. **时空互信息补偿与圆环边缘折痕分离律**：由精确恒等式 $S_n^{\mathrm{4pt, cov}}(A_0\cup A_1) + I_n(A_0:A_1) = S_n^{\mathrm{cov}}(A_0) + S_n^{\mathrm{cov}}(A_1)$，加上紫外有限且 Weyl 不变的时空互信息 $I_n(A_0:A_1)$ **100% 消除全部四点交比耦合（含自对偶与一般半径紧致玻色子）及跨切片 s/t 相变折痕**；在无限线或平滑边缘区精确恢复纯体曲率，而在有限圆环 $S^1_L$ 上若单区间 $A_1$ 自身跨过 BTZ 包裹阈值，则精确分离出边缘单区间折痕 $\mathcal{I}_{\mathrm{marginal}}[S(A_1)]$（闭合误差 $5.42\times 10^{-56}$）。

---

## 2. 精确解析公式体系

### 2.1 全息鞍点切换的分段 Stokes 与折痕端点势定理（方向 1 & 方向 3 全息）
设两候选鞍点（如圆环 $S^1_L$ 上的 $S_{\mathrm{dir}}$ 与 $S_{\mathrm{wrap}}$，或四点 $S_s$ 与 $S_t$）共享同一端点 Weyl 装饰，其复差值在零特征坐标 $(u, v) \equiv (X^+, X^-)$ 下具有手征分离形式：
$$\delta S(u,v) \equiv S_{\mathrm{II}} - S_{\mathrm{I}} = D(u,v) + i J(u,v), \qquad D(u,v) = f(u) + g(v), \qquad J(u,v) = j(u) + k(v).$$
按最小实部规则选定 $S_{\mathrm{holo}} = S_{\mathrm{I}} + \Theta(-D)\,\delta S$。当正则相变折痕 $\gamma_{\mathrm{PT}} = \{D(u,v)=0\}$ 横截因果菱形 $\mathcal{D}$ 时：
$$\Delta S_{\mathrm{holo}}^{\mathrm{rec}} = \frac{c}{24}\iint_{\mathcal{D}} R[g]\,dA_g \;+\; \mathcal{I}_{\mathrm{crease}}\big[\gamma_{\mathrm{PT}}\cap\mathcal{D}\big].$$
- **实部折痕闭合公式**：定义手征差势 $P_{\mathrm{Re}}(u,v) \equiv \frac{f(u) - g(v)}{2}$，沿使 $D$ 在出口递增的切向 $(D_v, -D_u)$ 定向，实部折痕贡献恒等于：
  $$\operatorname{Re}\mathcal{I}_{\mathrm{crease}} = \iint_{\mathcal{D}} \delta\big(D(u,v)\big)\,f'(u)g'(v)\,du\,dv = \Big[\frac{f(u) - g(v)}{2}\Big]_{P_{\mathrm{in}}}^{P_{\mathrm{out}}} \quad (\text{多段折痕对各进出交点求和}).$$
- **复相位跳变与边界权重**：当跨折痕伴随虚部跳变 $J \neq 0$ 时，定义有向复势 $\mathcal{P}(u,v) = \frac{f(u)-g(v)+i(j(u)-k(v))}{2}$，折痕与 $\partial\mathcal{D}$ 逆时针边界（切向 $(a,b)$）的每个横截交点贡献精确闭合权重：
  $$\mathcal{W}_{\partial\mathcal{D}}(a,b) = \operatorname{sgn}(a D_u + b D_v)\,\mathcal{P} + \frac{i J}{2}\,\frac{b D_v - a D_u}{|a D_u + b D_v|}$$
  （左零边 $v=V$ 系数为 $-\operatorname{sgn}(D_u)$，右零边 $u=U$ 为 $+\operatorname{sgn}(D_v)$，初态切片 $u=v$ 为 $\frac{D_u - D_v}{|D_u + D_v|}$，并计入初态切片通量中的分布跳变项）。
- **有限参数平滑化定律与复本干涉禁戒**：对同相位实鞍点差，软最小值 $S_{\mathrm{soft}}^{(N_c)} = -\frac{1}{N_c}\ln(e^{-N_c S_{\mathrm{I}}} + e^{-N_c S_{\mathrm{II}}})$ 的附加体源密度为 $\frac{N_c}{4}\operatorname{sech}^2\!\big(\frac{N_c D}{2}\big)f'(u)g'(v)$，以 $\mathcal{O}(N_c^{-1})$ 收敛至 $\mathcal{I}_{\mathrm{crease}}$（当菱形顶点恰位于折痕上时 $N_c|\Delta_{N_c} - \Delta_\infty| \to \ln 2$）。**但若两鞍点存在非零相位差 $J \neq 0$（如 $J = -\pi/6$），未规范化的复指数和在 $D=0, N_c \equiv 6\pmod{12}$ 处发生精确相消零点，不可直接用朴素复本对数和替代尖锐鞍点切换。**

### 2.2 四点有限区间 STDM 的波动分解、费米/玻色二分性与互信息蒸馏（方向 3）
对 $A_0=[x_{0L}, x_{0R}]\subset C_0$（端点 $1,2$）与 $A_1=[x_{1L}, x_{1R}]\subset C_1$（端点 $3,4$），手征热交比 $\eta^\pm = \frac{s_{21}^\pm s_{43}^\pm}{s_{31}^\pm s_{42}^\pm}$（跨切片弦带 $\pm i\epsilon_{01}$ 位移），记 $S_n^{\mathrm{4pt, cov}} = S_n^{\mathrm{cov}}(A_0) + S_n^{\mathrm{cov}}(A_1) - I_n(\eta^+, \eta^-)$，$I_n = \frac{1}{n-1}\operatorname{Log}\mathcal{G}_n(\eta^+, \eta^-)$：

1. **单端点协变波动方程与 Weyl 不变多体源**：
   $$\square_g^{(p_4)} S_n^{\mathrm{4pt, cov}} = -\frac{K_n}{2}\,R[g](p_4) - 4 e^{-2\sigma(p_4)}\,\frac{\partial_{X_4^+}\eta^+\,\partial_{X_4^-}\eta^-}{n-1}\,\frac{\partial^2 \operatorname{Log}\mathcal{G}_n(\eta^+, \eta^-)}{\partial \eta^+\,\partial \eta^-},$$
   积分后体积元中的 $\frac{1}{2}e^{2\sigma}$ 与 $4e^{-2\sigma}$ 精确相消，给出**完全不依赖 Weyl 因子 $\rho(t,x)$ 与紫外截断 $a_j$** 的多体残差：
   $$\Delta S_n^{\mathrm{4pt, rec, (1)}}(p_4; C_0) = +\frac{K_n}{4}\iint_{\mathcal{D}(p_4; C_0)} R[g]\,dA_g \;+\; \Delta_\times^{(n)}(\eta^+, \eta^-), \qquad \Delta_\times^{(n)} = -\frac{1}{n-1}\iint_{\mathcal{D}(p_4; C_0)} du\,dv\,\partial_u\partial_v\operatorname{Log}\mathcal{G}_n\big(\eta^+(u), \eta^-(v)\big).$$
2. **自由 Dirac 费米子（$c=1$, 任意 $n$）**：
   $\mathcal{G}_n^{\mathrm{Dirac}}(\eta^+,\eta^-) = [(1-\eta^+)(1-\eta^-)]^{-2h_n} \implies \Delta_\times^{(n),\mathrm{Dirac}} \equiv 0$；虚部满足精确有符号因果计数律 $\frac{\operatorname{Im}S_n^{\mathrm{4pt}}}{\pi K_n} = T_{31} + T_{42} - T_{41} - T_{32}$（$T_{jk}=1$ 当且仅当 $(k,j)$ 为未来类时对，可取 $0, \pm 1, +2$ 台阶）。
3. **紧致化自由玻色子（$c=1, n=2$, Luttinger 参数 $\eta_{\mathrm{Lut}} > 0$）**：
   记椭圆模对数名数 $\ln q(z) = -\pi K(1-z)/K(z)$（$\frac{d\ln q}{dz} = \frac{\pi^2}{4z(1-z)K(z)^2}$），左/右荷平方 $p_{L,R}^2 = \frac{1}{2}(m/\sqrt{\eta_{\mathrm{Lut}}} \pm w\sqrt{\eta_{\mathrm{Lut}}})^2$，混合导数精确表为二维环面系综中的**左右共形维数统计协方差**：
   $$\frac{\partial^2 \ln\mathcal{G}_2(\eta^+, \eta^-; \eta_{\mathrm{Lut}})}{\partial \eta^+\,\partial \eta^-} = \frac{\pi^4\,\mathrm{Cov}_{(q_+, q_-)}(p_L^2, p_R^2)}{16\,\eta^+(1-\eta^+)\eta^-(1-\eta^-)\,K(\eta^+)^2 K(\eta^-)^2} \neq 0 \quad (\forall\,\eta_{\mathrm{Lut}} > 0),$$
   特别在自对偶点 $\eta_{\mathrm{Lut}} = 1$ 化为初等函数 $\mathcal{F}_2(\eta^+,\eta^-;1) = \cos\big(\frac{\arcsin\sqrt{\eta^+}-\arcsin\sqrt{\eta^-}}{2}\big)$。
4. **互信息补偿精确恒等式**：
   $$\Delta^{\mathrm{rec}}\big[S_n^{\mathrm{4pt, cov}}(A_0\cup A_1) + I_n(A_0:A_1)\big] = \Delta^{\mathrm{rec}}\big[S_n^{\mathrm{cov}}(A_0) + S_n^{\mathrm{cov}}(A_1)\big] = \frac{K_n}{4}\iint R[g]\,dA_g + \mathcal{I}_{\mathrm{marginal}},$$
   其中当边缘区间处于平滑手征相时 $\mathcal{I}_{\mathrm{marginal}} = 0$。

---

## 3. 55~235 位高精度独立数值对拍汇总表

| 物理门禁 / 实验模块 | 代表性参数与物理特征 | 独立数值对拍核心指标 | 结论 |
| :--- | :--- | :--- | :---: |
| **1. 圆环周期与等时双分支** | $L=4$, 非对称含时周期弯曲度规，对拍 `2612.12873` (3.56, 3.62) | 周期误差 $4.89\times 10^{-55}$；等时双分支误差 $6.53\times 10^{-55}$ | ✅ |
| **2. 圆环 BTZ 相变折痕定理** | $L=4, \beta=0.9, p_1=(0.1, 3.90)$ 横跨直接/视界包裹折痕 | 体曲率 $-5.837\times 10^{-4}$ + 折痕势 $+0.1070754$ vs Cauchy 残差：相对误差 $5.37\times 10^{-45}$ | ✅ |
| **3. 极端高温全息四点折痕** | $\beta=0.05$, $14\mid 23$ 与 $13\mid 24$ 跨相变（$\Delta\dot{S}/c = -60.03$, $\Delta\operatorname{Im}S = +\frac{\pi c}{3}$） | 裸残差对拍相对误差 $5.52\times 10^{-38}$；一维折痕线积分误差 $1.98\times 10^{-32}$ | ✅ |
| **4. Dirac 费米子四点零污染** | $c=1, n\in\{1,2,3\}, \beta\in\{0.1,0.5,2\}$，单/双端点演化 + 四光锥扫描 | 裸四点残差直接等于体曲率积分，相对误差 $2.37\times 10^{-29}$，虚部残差 $2.98\times 10^{-33}$ | ✅ |
| **5. 紧致玻色子 $n=2$ 协方差源** | $\eta_{\mathrm{Lut}}\in\{0.5, 1, 1.7, 2.5\}$，改换 $\rho\in\{0, 1, 2.5\}$ 检验 Weyl 不变性 | 二维协方差积分相对误差 $1.34\times 10^{-24}$；Weyl 漂移 $3.88\times 10^{-56}$；发现 $\eta_{\mathrm{Lut}}=1$ 非零源 $1.22\times 10^{-4}$ | ✅ 新定理 |
| **6. 互信息曲率恢复与边缘折痕** | 三类理论全覆盖 + 圆环 $S^1_L$ 边缘单区间自身跨 BTZ 阈值检验 | 平滑边缘曲率恢复误差 $\le 3.09\times 10^{-24}$；圆环边缘折痕三项闭合误差 $5.42\times 10^{-56}$ | ✅ 新定理 |

*(附注：`phase_map.py` 另对照 `Ben-Ami, Carmi, Sonnenschein 1409.6305` 式 (4.3) 检验了圆环双区间四类整体不交叉同调相 `A, B, G, H`，定位 42 个相边界根最大残差 $7.13\times 10^{-48}$，指出 `H` 相因双互补弧反向绕数抵消而不带视界熵惩罚，避免了逐对加视界熵导致的 $0.632 c$ 高估。)*

---

## 4. 关联代码、数据与出版级矢量图清单

- **审计清单**：[02_AUDIT_CHECKLIST.md](file://research_log/stdm_circle_4pt/02_AUDIT_CHECKLIST.md)
- **符号与数值源码**：
  - Wolfram 14.3 符号推演（77 项全过）：[derive_circle_4pt.wl](file://src/stdm_circle_4pt/derive_circle_4pt.wl)
  - 周期 Beltrami–Weyl 几何：[circle_geometry.py](file://src/stdm_circle_4pt/circle_geometry.py) · 圆环二点 BTZ 折痕与平滑核：[btz.py](file://src/stdm_circle_4pt/btz.py)
  - 高温四点全息折痕与边缘测试：[holography.py](file://src/stdm_circle_4pt/holography.py) · 圆环四相整体同调相图：[phase_map.py](file://src/stdm_circle_4pt/phase_map.py)
  - 自由 Dirac 费米子四点模块：[dirac.py](file://src/stdm_circle_4pt/dirac.py) · 紧致玻色子二维格点协方差模块：[boson.py](file://src/stdm_circle_4pt/boson.py)
  - 主验证驱动与绘图：[verify_circle_4pt.py](file://src/stdm_circle_4pt/verify_circle_4pt.py) · [plot_circle.py](file://src/stdm_circle_4pt/plot_circle.py)
- **数据与矢量图产物**：
  - 符号数据：[symbolic.json](file://data/stdm_circle_4pt/symbolic.json) · 高精度全量数据：[results.json](file://data/stdm_circle_4pt/results.json)
  - 图 1（圆环 BTZ 因果菱形内鞍点切换相变线、体曲率/法向积分/端点势分解与 $N_c$ 平滑收敛）：[circle_btz_crease.pdf](file://figures/stdm_circle_4pt/circle_btz_crease.pdf)
  - 图 2（高温全息四点实虚部跳变、圆环 `A/B/G/H` 四相图、Dirac 多光锥相位台阶、紧致玻色子 Weyl 不变混合源（含 $\eta_{\mathrm{Lut}}=1$ 非零峰！）及三类理论经互信息补偿后跨 5 个数量级坍缩至纯曲率对角线）：[four_point_dichotomy_and_recovery.pdf](file://figures/stdm_circle_4pt/four_point_dichotomy_and_recovery.pdf)
