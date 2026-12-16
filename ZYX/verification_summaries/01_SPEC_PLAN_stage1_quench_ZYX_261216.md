# 课题方案书：`stdm_curved_2dcft`（v2 · 聚焦高温热态曲度规全局淬火与协变类时-类空重建曲率探针）

- **课题名称**：高温热态在弯曲时空全局淬火下的时空密度矩阵（STDM）演化与协变类时-类空重建曲率提取
- **更新时间**：`2026-12-16`
- **计算路线**：`[x] 路线 A：解析推导 + MMA/Python 高精度数值对拍` / `[ ] 路线 B：纯数值计算与收敛性分析`
- **PI 方案审批状态**：`[ ] 待用户过目确认` / `[x] 用户已确认，准予派发 Codex`
- **关联 Codex Session ID**：`01a27e09-97a8-7570-8da4-47ee1256ca64`

---

## 1. 物理问题与核心目标 (Physical Problem & Motivation)

- **出发物理背景（串联 `Guo 2508.20397` / `2512.19955` + `Miyata–Nozaki–Zhang 2612.12873` + `Guo–He–Zhang 2402.00268`）**：
  1. 在 `Miyata–Nozaki–Zhang 2612.12873` 中，二维 CFT（中心荷 $c_L = c_R = c$）从平直空间的**高温热初态** $\rho_0 = e^{-\beta H_0}/Z_0$ 出发，在 $t > 0$ 经历含时/空间非均匀哈密顿量驱动，其几何实现对应一般弯曲洛伦兹度规 $ds^2 = e^{2\rho(t,x)}(dx + v_t(x)\,dt)(dx - \bar{v}_t(x)\,dt)$。在单切片约化态 $\rho_A(t)$ 的高温展开（$\beta \to 0$）中，纠缠熵被 $\mathcal{O}(\beta^{-1})$ 的经典相对论准粒子热体积律流彻底主导，而蕴含几何形变与量子 Weyl 反常的 Jacobian / 度规因子项仅为 $\mathcal{O}(\beta^0)$ 次领头修正，在高温观测中被完全淹没，且单切片熵无法捕获跨时刻的非厄米因果关联。
  2. 另一方面，对于一般含时弯曲背景度规（无时间平移对称性、无全局实欧氏流形），传统的“欧氏两点函数全局 Wick 转动”失去先验依据；唯有采用郭武忠提出的**实时间两切片时空密度矩阵（STDM）** $T_{A_0 A_1}$（通过两支 Schwinger–Keldysh 实时间幺正演化缝合），跨时刻复数熵 $S_n^{\mathrm{cov}}(p_0; p_1)$ 与等时切片法向导数才在纯洛伦兹流形上统一为同一算符族的 Rényi 矩。
- **核心待回答物理疑问（聚焦抓手 B）**：
  1. **高温曲度规全局淬火下的实时间 STDM 演化律**：从 $t=0$ 平直高温热初态 $\rho_0 = e^{-\beta H_0}/Z_0$（经热场双态 $|\mathrm{TFD}_\beta\rangle$ 纯化以定义无红外歧义的半线切口）在 $t=0^+$ 全局淬火至弯曲度规 $ds^2 = e^{2\rho(t,x)}(dx + v_t(x)\,dt)(dx - \bar{v}_t(x)\,dt)$，如何从实时间算符演化 $U(t_i, 0)$ 与微分同胚不变固有测地紫外截断 $a_i$ 严格导出两切片 STDM Rényi 熵 $S_n^{\mathrm{cov}}(t_0, x_0; t_1, x_1)$（$0^+ \le t_0 < t_1$）？在高温极限 $\beta \ll \Delta t, |\Delta x|, L_0$ 下，弯曲光锥内外（类空 vs 类时）的 $\mathcal{O}(\beta^{-1})$ 有效热流行为与 $\mathcal{O}(\beta^0)$ 复相位/几何项呈现何种转变？
  2. **弯曲因果菱形上的协变类时-类空重建定理与“高温热流滤波器”效应**：将平直 `Guo–He–Zhang 2402.00268` / `2512.19955` 重建和规则推广到一般 Beltrami-Weyl 弯曲度规 $ds^2 = e^{2\rho}(dx + v_t dt)(dx - \bar{v}_t dt)$ 时，由**弯曲零测地线**围成的因果菱形 $\mathcal{D}$ 及其初态切片上的**协变法向导数通量** $\sqrt{\gamma}\, n^\mu \partial_\mu S_n^{\mathrm{cov}}$ 取何精确形式？在重建残差 $\Delta S_n^{\mathrm{rec}} \equiv S_n^{\mathrm{cov}} - S_n^{\mathrm{Cauchy}}$ 中，高达 $\mathcal{O}(\beta^{-1})$ 的非均匀高温热输运项、$\mathcal{O}(\beta^0)$ 的全纯/反全纯波前畸变项以及紫外截断 $a_i$ 是否**100% 精确抵消**，从而把被淹没的**因果菱形内禀标量曲率积分 $\iint_{\mathcal{D}} \sqrt{-g}\, R[g]$** 无损提取出来（包括仅由空间非均匀速度包络 $v_t(x), \bar{v}_t(x)$ 在 $\rho=0$ 时诱导的内禀曲率 $R \neq 0$）？
  3. **STDM 非厄米通道分离（$T_{A_0 A_1}$ vs $T_{A_0 A_1}^\dagger$）**：在高温曲度规淬火下，厄米对称部 $\frac{1}{2}[S_n(T) + S_n(T^\dagger)]$ 与反厄米因果部 $\frac{1}{2i}[S_n(T) - S_n(T^\dagger)]$ 在协变重建方程中如何各自闭合？（验证反厄米通道无体曲率源项、完全由初态切片 $i\epsilon_{01}$ 对易子接触项跨弯曲零测地线锥重建普适虚部 $\mp \frac{\pi c}{12}(1+\frac{1}{n})$，而厄米通道独自承载 Weyl 迹反常曲率源项。）

---

## 2. 可计算物理量转化 (Reduction to Computable Observable)

### 2.1 物理模型与实时间 STDM 构造
1. **高温热初态与热场双态（TFD）纯化半线切口**：
   - $t \le 0$ 时，二维 CFT（$c_L = c_R = c$）处于无限直线 $x \in \mathbb{R}$（对应 `2612.12873` 高温解紧致区 $L \to \infty$，$\beta$ 固定且小）上的平直高温热态 $\rho_0 = e^{-\beta H_0}/\operatorname{Tr}(e^{-\beta H_0})$，$H_0 = \frac{1}{2\pi}\int_{-\infty}^{+\infty} dx\,[T(ix) + \bar{T}(-ix)]$。
   - 引入辅助纯化空间 $\mathcal{H}_{\mathrm{aux}}$ 上的热场双纯态 $|\mathrm{TFD}_\beta\rangle$（$\operatorname{Tr}_{\mathrm{aux}}|\mathrm{TFD}_\beta\rangle\langle\mathrm{TFD}_\beta| = \rho_0$），物理演化算符为 $U_{\mathrm{tot}}(t,0) = U(t,0) \otimes I_{\mathrm{aux}}$。在两张淬火后 Cauchy 切片 $C_0$（$t = t_0 \ge 0^+$）与 $C_1$（$t = t_1 \ge t_0$）上选取子系统：
     $$A_0 = (-\infty, x_0)_{C_0} \cup \mathrm{aux}, \qquad A_1 = (x_1, +\infty)_{C_1}.$$
     等时 $t_1 = t_0, x_0 < x_1$ 时，$A_0 \cup A_1$ 在纯态 $(U(t_0,0)\otimes I_{\mathrm{aux}})|\mathrm{TFD}_\beta\rangle$ 中恰为有限区间 $[x_0, x_1]$ 的纯态补集，故无无穷远红外发散且无需无穷远额外 twist 插入，其 $n$ 阶 STDM 矩严格化为物理热态中的反时间序二点 twist 关联函数：
     $$M_n^{\mathrm{cov}}(p_0; p_1) \equiv \operatorname{tr}\!\big(T_{A_0 A_1}^n\big)\Big|_{a_0, a_1} = \operatorname{Tr}\!\Big[\rho_0^{\otimes n}\, \big(U_n(t_0,0)^\dagger \tilde{\sigma}_n^{[g]}(p_0) U_n(t_0,0)\big)\, \big(U_n(t_1,0)^\dagger \sigma_n^{[g]}(p_1) U_n(t_1,0)\big)\Big].$$
2. **$t = 0^+$ 弯曲度规 / 非均匀哈密顿量全局淬火与零特征流**：
   - 在 $t > 0$，系统突然淬火至一般弯曲洛伦兹度规（对齐 `2612.12873` 式 (A.1)）：
     $$ds^2 = g_{\mu\nu}(t,x)\, dx^\mu dx^\nu = e^{2\rho(t,x)}\big(dx + v(t,x)\, dt\big)\big(dx - \bar{v}(t,x)\, dt\big), \qquad v(t,x) + \bar{v}(t,x) > 0,$$
     对应含时薛定谔哈密顿量 $H^S(t) \mathrel{\dot{=}} \frac{1}{2\pi}\int_{-\infty}^{+\infty} dx\,\big[v(t,x)\tilde{T}(ix) + \bar{v}(t,x)\tilde{\bar{T}}(-ix)\big]$（标量反常项在 $U^\dagger(\cdots)U$ 中严格抵消）。
   - 定义沿两条弯曲零特征线逆向回溯到淬火初面 $t = 0$ 的特征坐标 $X^+(t,x), X^-(t,x)$：
     $$\big(\partial_t - v(t,x)\partial_x\big) X^+(t,x) = 0, \qquad \big(\partial_t + \bar{v}(t,x)\partial_x\big) X^-(t,x) = 0, \qquad X^\pm(0, x) = x.$$
     因 $dX^+ = (\partial_x X^+)(dx + v\,dt)$，$dX^- = (\partial_x X^-)(dx - \bar{v}\,dt)$（平直极限 $v=\bar{v}=1$ 时 $X^\pm = x \pm t$，$dX^+ dX^- = -dt^2 + dx^2$），度规恒等改写为共形规范：
     $$ds^2 = e^{2\sigma(t,x)}\, dX^+\, dX^- = e^{2\sigma(t,x)}(-dT^2 + dY^2), \qquad \sigma(t,x) \equiv \rho(t,x) - \frac{1}{2}\ln\!\Big[\big(\partial_x X^+(t,x)\big)\big(\partial_x X^-(t,x)\big)\Big],$$
     其中 $Y = \frac{1}{2}(X^+ + X^-),\ T = \frac{1}{2}(X^+ - X^-)$（即 `2612.12873` 式 (3.61) 的 $(t_{\mathrm{new}}, x_{\mathrm{new}})$）。
3. **固定固有测地紫外截断下的两切片高温淬火 STDM 复熵**：
   在微分同胚不变 Liouville 正规化方案下，固定两端点**固有测地紫外截断** $a_0, a_1$（满足 $a_i = e^{\sigma(p_i)} \varepsilon_{Y,i}$）及反时间序 Wightman 解析延拓处方（$T_j \to T_j - i\epsilon_j$，$\epsilon_{01} \equiv \epsilon_0 - \epsilon_1 > 0$，即 $\Delta X^+ \to \Delta X^+ + i\epsilon_{01},\ \Delta X^- \to \Delta X^- - i\epsilon_{01}$，其中 $\Delta X^\pm \equiv X^\pm(p_1) - X^\pm(p_0)$）：
   $$M_n^{\mathrm{cov}}(p_0; p_1; \epsilon_{01}) = b(n)\left[\frac{a_0 a_1\, e^{-\sigma(p_0) - \sigma(p_1)}}{\frac{\beta^2}{\pi^2}\sinh\!\left(\frac{\pi(\Delta X^+ + i\epsilon_{01})}{\beta}\right)\sinh\!\left(\frac{\pi(\Delta X^- - i\epsilon_{01})}{\beta}\right)}\right]^{\Delta_n}, \qquad b(1) = 1,$$
   $$S_n^{\mathrm{cov}}(p_0; p_1; \epsilon_{01}) = \frac{\operatorname{Log} M_n^{\mathrm{cov}}(p_0; p_1; \epsilon_{01})}{1 - n}, \qquad S_{\mathrm{ST}}^{\mathrm{cov}}(p_0; p_1) = \lim_{\epsilon_{01}\to 0^+}\lim_{n\to 1} S_n^{\mathrm{cov}}(p_0; p_1; \epsilon_{01}).$$
   *(注：脚本须首先从 `2612.12873` 附录 A 的算符演化 $U^\dagger \tilde{\mathcal{O}} U = (\partial_x X^+)^h (\partial_x X^-)^{\bar{h}}\tilde{\mathcal{O}}(X^+, X^-)$ 与固有截断换算 $\mathcal{O}[g] = e^{-\Delta_n \sigma}\tilde{\mathcal{O}}$ 严格核验上式，并确认当 $\rho=0, t_1=t_0, a_i=\varepsilon_x$ 时精确还原 `2612.12873` 式 (3.56)！)*

### 2.2 核心待导出与核验的观测量（协变类时-类空重建泛函与曲率残差）
1. **单因果菱形协变重建残差（固定早切片点 $p_0 \in C_0$，从 $C_0$ 重建晚切片点 $p_1 \in C_1$，推广 `2512.19955` 式 (55)）**：
   设从 $p_1 = (t_1, x_1)$ 沿过去方向发出的两条弯曲零测地线 $\gamma_+$（$X^+(t,x) = X^+(p_1)$）与 $\gamma_-$（$X^-(t,x) = X^-(p_1)$）交初态切片 $C_0$（$t = t_0 \ge 0^+$）于 $q_+ = (t_0, x_+)$ 与 $q_- = (t_0, x_-)$（注意当 $t_0 = 0^+$ 时由初值条件直接给出 $x_\pm = X^\pm(t_1, x_1)$！）。记围成的弯曲因果菱形为 $\mathcal{D}(p_1; C_0)$。定义 $C_0$ 上的**协变 Cauchy 重建泛函**：
   $$S_n^{\mathrm{Cauchy, (1)}}(p_0; p_1; \epsilon_{01}) \equiv \frac{1}{2}\Big[S_n^{\mathrm{cov}}(p_0; q_-; \epsilon_{01}) + S_n^{\mathrm{cov}}(p_0; q_+; \epsilon_{01})\Big] + \frac{1}{2}\int_{x_-}^{x_+} dy \sqrt{\gamma_{C_0}(t_0, y)}\, \big(n^\mu \partial_\mu^{(q)} S_n^{\mathrm{cov}}(p_0; q; \epsilon_{01})\big)\Big|_{q=(t_0, y)},$$
   其中 $C_0$ 的诱导线元与未来指向单位法向通量算符必须由度规协变导出并核验：
   $$\sqrt{\gamma_{C_0}}\, (n^\mu \partial_\mu \Phi)\, dy = \frac{2\,\partial_t \Phi + \big(\bar{v}(t_0, y) - v(t_0, y)\big)\partial_y \Phi}{v(t_0, y) + \bar{v}(t_0, y)}\, dy.$$
   定义单菱形重建残差 $\Delta S_n^{\mathrm{rec, (1)}}(p_0; p_1) \equiv \lim_{\epsilon_{01}\to 0^+}\big[S_n^{\mathrm{cov}}(p_0; p_1; \epsilon_{01}) - S_n^{\mathrm{Cauchy, (1)}}(p_0; p_1; \epsilon_{01})\big]$，严格推导并检验恒等式：
   $$\Delta S_n^{\mathrm{rec, (1)}}(p_0; p_1) \stackrel{?}{=} +\frac{c}{48}\left(1 + \frac{1}{n}\right)\iint_{\mathcal{D}(p_1; C_0)} dt\, dx \sqrt{-g(t,x)}\, R[g](t,x).$$
2. **双因果菱形协变重建残差（将两切片端点 $p_0=(t_0,x_0), p_1=(t_1,x_1)$ 统一回溯至淬火初面 $C_{0^+}$（$t=0^+$），推广 `Guo–He–Zhang 2402.00268` 式 (18)）**：
   利用 $t = 0^+$ 上 $X^\pm(0^+, x) = x$ 的优美性质，将任意淬火后两时刻 $0^+ < t_0 < t_1$ 的 $S_n^{\mathrm{cov}}(p_0; p_1)$ 完全用淬火初面 $t = 0^+$ 上的等时热关联数据（四角点值 + 四条单端点协变法向导数积分 + 双重混合协变法向导数积分 $S_n^{\mathrm{Cauchy, (2)}}$）表达，严格推导双菱形残差：
   $$\Delta S_n^{\mathrm{rec, (2)}}(p_0; p_1) \equiv \lim_{\epsilon_{01}\to 0^+}\Big[S_n^{\mathrm{cov}}(p_0; p_1; \epsilon_{01}) - S_n^{\mathrm{Cauchy, (2)}}(p_0; p_1; \epsilon_{01})\Big] \stackrel{?}{=} +\frac{c}{48}\left(1 + \frac{1}{n}\right)\left(\iint_{\mathcal{D}(p_0; C_{0^+})} + \iint_{\mathcal{D}(p_1; C_{0^+})}\right) dt\, dx \sqrt{-g}\, R[g].$$
3. **小菱形局域曲率密度提取极限（微分推论）**：
   证明当因果菱形时间高度 $\delta t = t_1 - t_0 \to 0^+$ 时，$\lim_{\delta t \to 0^+} \frac{\Delta S_{n\to 1}^{\mathrm{rec, (1)}}(p_0; p_1)}{\mathrm{Area}_g(\mathcal{D}(p_1; C_0))} = +\frac{c}{24} R[g](p_0)$，无需任何测地打靶即可从高温非平衡纠缠数据逐点读出局域标量曲率 $R(t,x)$！

### 2.3 锁定的符号与归一化约定（严格对齐 `CONVENTIONS.md` 与 `2612.12873`）
- **度规签名与体积元**：洛伦兹签名 $(-, +)$。对 Beltrami-Weyl 度规 $ds^2 = e^{2\rho}(dx + v\,dt)(dx - \bar{v}\,dt)$，$g_{tt} = -e^{2\rho}v\bar{v},\ g_{tx} = \frac{1}{2}e^{2\rho}(v - \bar{v}),\ g_{xx} = e^{2\rho}$，行列式 $\det g = -\frac{1}{4}e^{4\rho}(v + \bar{v})^2$，故**面积元严格为 $\sqrt{-g}\, dt\, dx = \frac{1}{2} e^{2\rho(t,x)}\big(v(t,x) + \bar{v}(t,x)\big)\, dt\, dx = \frac{1}{2} e^{2\sigma}\, dX^+\, dX^-$**（严防漏乘 $1/2$ 因子！）。
- **标量曲率符号约定**：采用圆球与 $\mathrm{dS}_2$ 为 $R > 0$ 的约定（对齐 `2612.12873` 附录 A）：
  $$\square_g \Phi = \frac{1}{\sqrt{-g}}\partial_\mu(\sqrt{-g} g^{\mu\nu}\partial_\nu \Phi) = +4 e^{-2\sigma}\partial_{X^+}\partial_{X^-}\Phi \quad (X^\pm|_{v=\bar{v}=1} = x \pm t),$$
  $$R[g] = -2 \square_g \sigma = -8 e^{-2\sigma}\partial_{X^+}\partial_{X^-}\sigma.$$
  *(脚本须直接在原始 $(t, x)$ 坐标中由 Christoffel 符号计算一般 $(\rho(t,x), v(t,x), \bar{v}(t,x))$ 的闭合 $R[g](t,x)$ 表达式，与 $-2\square_g\sigma$ 符号比对核验一致！)*
- **Twist 算符权重与复相位分支**：$h_n = \bar{h}_n = \frac{c}{24}(n - \frac{1}{n})$，$\Delta_n = \frac{c}{12}(n - \frac{1}{n})$，$\frac{\Delta_n}{1 - n} = -\frac{c}{12}(1 + \frac{1}{n})$。当 $t_1 > t_0$ 且 $p_1$ 位于 $p_0$ 的弯曲未来光锥内（$\Delta X^+ > 0,\ \Delta X^- < 0$）时，$\epsilon_{01} > 0$ 锁定 $\operatorname{Log}[\sinh\frac{\pi(\Delta X^- - i\epsilon_{01})}{\beta}] \to \ln\sinh\frac{\pi|\Delta X^-|}{\beta} - i\pi$，从而 $\operatorname{Im} S_n^{\mathrm{cov}}(T_{A_0 A_1}) = -\frac{\pi c}{12}(1 + \frac{1}{n}) \xrightarrow{n\to 1} -\frac{\pi c}{6}$，共轭算符 $T_{A_0 A_1}^\dagger$ 虚部为 $+\frac{\pi c}{6}$。

---

## 3. 执行路线与任务拆解（交付给 Codex 的路线 A 执行契约）

### 3.1 符号/解析推导步骤（WolframScript 14.3：`src/stdm_curved_2dcft/derive_quench_stdm.wl`）
1. **Beltrami-Weyl 一般度规几何量第一性原理符号推演**：
   - 在 Mathematica 中直接输入二维洛伦兹度规矩阵 $g_{\mu\nu}(t,x)$（含任意光滑函数 $\rho(t,x), v(t,x), \bar{v}(t,x)$），由 Levi-Civita 联络和 Riemann 张量定义**从头符号计算** $\sqrt{-g}$、逆度规 $g^{\mu\nu}$、标量曲率 $R[g](t,x)$、标量协变波动算符 $\square_g \Phi(t,x)$ 以及等 $t$ 切片诱导度规与单位法矢算符 $\sqrt{\gamma}\, n^\mu \partial_\mu \Phi$；
   - 特别导出 $\rho(t,x) = 0$（纯非均匀哈密顿量速度包络驱动 `2612.12873`）时内禀标量曲率 $R[g](t,x)$ 关于 $v(t,x), \bar{v}(t,x)$ 及其偏导数的精确闭合公式（核验静态对称特例 $v=\bar{v}=v(x)$ 退化为 $R(x) = -2 v''(x)/v(x)$！）。
2. **特征流恒等式与非齐次波动方程符号证明**：
   - 利用一阶偏微分特征流关系 $\partial_t X^+ = v\,\partial_x X^+$ 与 $\partial_t X^- = -\bar{v}\,\partial_x X^-$（及其高阶混合导数消元规则），在 $(t, x)$ 坐标中严格符号证明：
     - 对任意二元可微函数 $F_+(X^+(t,x)) + F_-(X^-(t,x))$（特别取包含有限 $i\epsilon_{01} > 0$ 与任意逆温度 $\beta$ 的高温热关联对数项），恒有 $\square_g [F_+(X^+) + F_-(X^-)] \equiv 0$；
     - 对有效共形因子 $\sigma(t,x) = \rho(t,x) - \frac{1}{2}\ln[(\partial_x X^+)(\partial_x X^-)]$，在 $(t, x)$ 坐标中符号化简 $-2\square_g \sigma(t,x)$，证明其**逐项恒等于步骤 1 由 Riemann 张量算出的 $R[g](t,x)$**（差值 `FullSimplify` 严格为 `0`！），从而在有限 $\epsilon_{01} > 0$ 下严格确立：
       $$\square_g^{(p_1)} S_n^{\mathrm{cov}}(p_0; p_1; \epsilon_{01}) = -\frac{c}{24}\left(1 + \frac{1}{n}\right) R[g](p_1), \qquad \square_g^{(p_0)} S_n^{\mathrm{cov}}(p_0; p_1; \epsilon_{01}) = -\frac{c}{24}\left(1 + \frac{1}{n}\right) R[g](p_0).$$
3. **弯曲因果菱形 Stokes 定理、高温渐近展开与非厄米实/虚通道分离**：
   - 在 Mathematica 中证明协变散度恒等式，导出单菱形（2.2.1）与双菱形（2.2.2）重建公式；
   - 对高温极限 $\beta \to 0^+$ 做渐近分析：展示类空区 $S_{n\to 1}^{\mathrm{cov}} = \frac{c\pi}{3\beta}|\Delta x_{\mathrm{new}}| + \mathcal{O}(\beta^0)$ 与类时区 $S_{n\to 1}^{\mathrm{cov}} = \frac{c\pi}{3\beta}\Delta t_{\mathrm{new}} - i\frac{\pi c}{6} + \mathcal{O}(\beta^0)$ 的跨弯曲光锥转变，并符号验证在 $\epsilon_{01} \to 0^+$ 下，右侧初态切片协变法向导数积分在重合奇点 $y = x_0$ 附近的局部贡献精确给出 $-i\frac{\pi c}{12}(1+\frac{1}{n})\Theta_{\mathrm{cone}}$（且与局部包络速度 $v(t_0, x_0), \bar{v}(t_0, x_0)$ 及温度 $\beta$ 完全无关！必须用显式局部积分证明 $v, \bar{v}$ 在接触项留数中精确约消！）。

### 3.2 独立高精度数值对拍步骤（Python `mpmath` 50 位精度：`src/stdm_curved_2dcft/verify_quench_stdm.py`）
**铁律：数值脚本严禁调用任何 Green 定理化简结论，必须从原始特征线 ODE 追踪、原始有限差分/解析偏导 Cauchy 线积分与原始二维面积分独立计算左右两侧并对拍！**
在以下 **3 类代表性高温曲度规全局淬火协议** 中（覆盖高温 $\beta \in \{0.05, 0.1, 0.2, 0.5, 2.0\}$、紫外截断 $a_0, a_1 \in \{10^{-3}, 10^{-1}\}$、正则化参数 $\epsilon_{01} \in \{10^{-2}, 10^{-3}, 10^{-4}, 10^{-5}\}$、中心荷 $c=1, 12$，Rényi 指标 $n \in \{1, 2, 3\}$）：
1. **协议 I（零曲率非平凡驱动盲测：$R[g] \equiv 0$，但 $v(t,x) \neq \bar{v}(t,x) \neq 1,\ \rho(t,x) \neq 0$）**：
   - 由光滑非线性双微分同胚 $X^+(t,x) = x + t + 0.25\sin(x + t),\ X^-(t,x) = x - t + 0.2\cos(x - t)$ 反解对应的 $v(t,x), \bar{v}(t,x)$ 并配以调和因子使 $\sigma(t,x) = 0.15\sin(X^+) - 0.1\cos(X^-)$（故 $R[g] \equiv 0$，但在高温 $\beta = 0.05$ 下 $S_{\mathrm{ST}}^{\mathrm{cov}}$ 本身量级高达 $\sim 50$ 且剧烈含时变化！）；
   - 数值核验协变 Cauchy 重建残差 $\Delta S_n^{\mathrm{rec}}$ 在 $\epsilon_{01} \to 0^+$ 时严格收敛到 $0$（同时作为对照实验，数值计算“若不加协变法向权重 $\frac{2\partial_t + (\bar{v}-v)\partial_y}{v+\bar{v}}$ 而误用平直 $\partial_t$”产生的显著伪残差，量化协变通量的必要性）。
2. **协议 II（`2612.12873` 型纯非均匀哈密顿量速度淬火：$\rho(t,x) \equiv 0$，手征不对称空间包络 $v(x) \neq \bar{v}(x)$）**：
   - 取 $t=0^+$ 突然开启空间非均匀速度场 $v(x) = 1 + 0.35\operatorname{sech}^2(x),\ \bar{v}(x) = 1 - 0.25\operatorname{sech}^2(x - 0.3)$（$\rho \equiv 0$）；
   - 通过数值 ODE 求解特征线与 Jacobian $\partial_x X^\pm(t,x)$，在高温 $\beta = 0.05, 0.1, 0.5, 2.0$ 下独立计算 $S_n^{\mathrm{cov}} - S_n^{\mathrm{Cauchy, (1)}}$ 与双菱形 $S_n^{\mathrm{cov}} - S_n^{\mathrm{Cauchy, (2)}}$，并与直接由 $(t,x)$ 度规 Christoffel 符号算出的二维面积分 $+\frac{c}{48}(1+\frac{1}{n})\iint_{\mathcal{D}} \sqrt{-g}\, R[g]\, dt\, dx$ 对拍！
3. **协议 III（一般含时弯曲时空全局淬火：无闭式特征解的含时 $\rho(t,x) \neq 0$ 与含时 $v(t,x), \bar{v}(t,x)$，另附常曲率 $\mathrm{dS}_2$ 膨胀淬火基准）**：
   - **III-a（常正曲率 $\mathrm{dS}_2$ 淬火解析+数值双基准）**：$v = \bar{v} = 1,\ \rho(t) = -\ln(1 + H t)$（$t \ge 0^+$，$R = +2 H^2 > 0$），在高温 $\beta = 0.05$ 下检验重建残差与 $\mathrm{dS}_2$ 因果菱形精确双曲面积 $\iint_{\mathcal{D}} \sqrt{-g}\, R$ 的机器精度吻合；
   - **III-b（完全非可积含时非均匀弯曲背景）**：取 $\rho(t,x) = 0.25\sin(1.3 t)e^{-x^2},\ v(t,x) = 1 + 0.2\cos(t)\operatorname{sech}(x),\ \bar{v}(t,x) = 1 + 0.15\sin(0.8 t)\operatorname{sech}(x + 0.2)$。用高精度 Runge–Kutta / `mpmath.odefun` **纯数值逆向积分零测地线 ODE** $\frac{dx_+}{ds} = -v(s, x_+),\ \frac{dx_-}{ds} = +\bar{v}(s, x_-)$ 定位因果菱形边界与交点 $x_\pm$，通过变分 ODE 同步积分 $\partial_x X^\pm$ 及其导数，独立做有限 $\epsilon_{01}$ Cauchy 积分与二维数值曲率积分，检验单菱形、双菱形及小菱形微分极限 $\lim_{\delta t \to 0} \Delta S^{\mathrm{rec}}/\mathrm{Area}_g(\mathcal{D}) = \frac{c}{24}R(p_0)$！

---

## 4. 物理一致性门禁（极限情况与必过判据）

Codex 完成计算后，脚本必须自动检验并在 `data/stdm_curved_2dcft/results.json` 中逐项汇报以下 6 项硬性门禁：
- [ ] **门禁 1（`2612.12873` 等时退化与平直高温热态退化）**：
  当 $\rho = 0,\ t_1 = t_0,\ a_i = \varepsilon_x$ 时，$S_{n\to 1}^{\mathrm{cov}}$ 严格还原 `Miyata–Nozaki–Zhang 2612.12873` 式 (3.56) 及高温线性律式 (3.60)；当 $\rho = 0,\ v = \bar{v} = 1$ 时严格还原平直热态 STDM 公式（`2402.00268` 式 (19) 反时间序支 $\operatorname{Im} S = -\frac{\pi c}{6}$）且重建残差 $< 10^{-35}$。
- [ ] **门禁 2（零曲率非平凡驱动盲测 $R[g] \equiv 0$）**：
  在协议 I（高温 $\beta = 0.05$，原始熵值 $\sim \mathcal{O}(10^1\text{–}10^2)$）中，$\lim_{\epsilon_{01}\to 0^+} \Delta S_n^{\mathrm{rec}}$ 实部与虚部均严格收敛至 $0$（外推残差 $< 10^{-12}$，解析符号恒为 $0$），且证明漏掉协变法向因子会产生 $\mathcal{O}(1)$ 伪残差。
- [ ] **门禁 3（高温热流滤波不变量：温度 $\beta$ 与紫外截断 $a_i$ 完全无关性）**：
  在协议 II 与 III 中，固定几何与端点 $(p_0, p_1)$，将逆温度从极端高温 $\beta = 0.05$ 扫描至低温 $\beta = 2.0$（跨越 40 倍温度变化，原始 $S_{\mathrm{ST}}^{\mathrm{cov}}$ 变化数十倍！），并将固有截断 $a_0, a_1$ 改变 100 倍，核验极限重建残差 $\Delta S_n^{\mathrm{rec}}$ **保持严格不变**（温度与截断敏感度 $< 10^{-12}$）！
- [ ] **门禁 4（STDM 非厄米因果相位精确闭合与速度无关性）**：
  在所有三类协议中，当 $p_1$ 位于 $p_0$ 弯曲未来光锥内（$\Delta X^+ > 0, \Delta X^- < 0$）时，$S_{\mathrm{ST}}^{\mathrm{cov}}(T_{A_0 A_1})$ 与 $S_{\mathrm{ST}}^{\mathrm{Cauchy}}(T_{A_0 A_1})$ 的虚部均各自收敛于 $-\frac{\pi c}{6}$（光锥外均为 $0$；对 $T_{A_0 A_1}^\dagger$ 为 $+\frac{\pi c}{6}$），从而**重建残差 $\Delta S_n^{\mathrm{rec}}$ 严格为纯实数**（$|\operatorname{Im}\Delta S_n^{\mathrm{rec}}| \to 0$ as $\epsilon_{01} \to 0^+$）！
- [ ] **门禁 5（单菱形、双菱形曲率面积分对拍与非可积含时背景精度）**：
  在协议 II、III-a、III-b 中，有限 $\epsilon_{01} \to 0^+$ 外推得到的数值重建残差（单菱形与双菱形两套公式）与二维数值曲率积分 $+\frac{c}{48}(1+\frac{1}{n})\iint_{\mathcal{D}}\sqrt{-g}\, R$ 的相对误差 $< 10^{-10}$。
- [ ] **门禁 6（小因果菱形收缩还原局域标量曲率密度）**：
  在协议 III-b 非均匀含时背景中，扫描 $\delta t = t_1 - t_0 \in \{0.1, 0.05, 0.025, 0.0125\}$，验证 $\frac{\Delta S_{n\to 1}^{\mathrm{rec, (1)}}}{\mathrm{Area}_g(\mathcal{D})} - \frac{c}{24} R[g](p_0) = \mathcal{O}(\delta t)$（对称中点采样下达 $\mathcal{O}(\delta t^2)$）精确收敛至局域曲率！

---

## 5. 约定产物清单 (Expected Artifacts)

- **符号推导脚本**：`src/stdm_curved_2dcft/derive_quench_stdm.wl`（WolframScript 14.3）
- **独立高精度数值验证与绘图脚本**：`src/stdm_curved_2dcft/verify_quench_stdm.py`（Python 3.14 + `mpmath` 50 位精度 / `scipy` / `matplotlib`）
- **机器可读结果与门禁日志**：`data/stdm_curved_2dcft/results.json`
- **物理图像产物**：
  1. `figures/stdm_curved_2dcft/highT_thermal_filtering.pdf`（展示高温 $\beta \ll L_0$ 下原始两时 STDM 熵 $S_{\mathrm{ST}}^{\mathrm{cov}}$ 随 $\beta^{-1}$ 的剧烈增长/跨光锥转变，以及协变重建残差 $\Delta S^{\mathrm{rec}}$ 滤除全部 $\mathcal{O}(\beta^{-1})$ 热体积律后跨越 40 倍温度严格锁定在 $\frac{c}{24}\iint_{\mathcal{D}}\sqrt{-g}\, R$ 平台上的对比图）
  2. `figures/stdm_curved_2dcft/curved_diamond_protocols.pdf`（三类淬火协议——零曲率盲测、`2612.12873` 非均匀速度包络诱导曲率、一般含时弯曲背景——的弯曲零测地线因果菱形示意、有限 $\epsilon_{01} \to 0^+$ 实/虚部收敛与小菱形局域曲率 $R(t,x)$ 提取对拍图）
