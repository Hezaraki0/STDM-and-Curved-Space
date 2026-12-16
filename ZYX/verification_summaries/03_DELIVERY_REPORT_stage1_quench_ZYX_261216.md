# 物理课题交付报告：高温热态在弯曲时空全局淬火下的时空密度矩阵（STDM）演化与协变重建曲率提取

- **课题目录**：`research_log/stdm_curved_2dcft/`
- **计算路线**：`路线 A：解析推导 (Wolfram 14.3) + 50 位高精度独立数值对拍 (Python mpmath)`
- **关联 Codex 会话**：`01a27e09-97a8-7570-8da4-47ee1256ca64`

---

## 1. 问题转化与核心计算框架

### 1.1 研究动机与切入点
本课题将郭武忠（Wu-Zhong Guo）提出的**时空密度矩阵（STDM）**（`arXiv:2508.20397`, `2512.19955`, `2611.25634`）、您与郭武忠及何松老师提出的**平直类时-类空纠缠重建和规则**（`arXiv:2402.00268`），以及您与 Miyata、Nozaki 近期的**弯曲时空 / 非均匀驱动二维 CFT 实时间演化框架**（`arXiv:2612.12873`）有机结合，聚焦回答以下核心问题：

> 当二维 CFT（$c_L = c_R = c$）从平直空间的高温热初态 $\rho_0 = e^{-\beta H_0}/Z_0$ 出发，在 $t = 0^+$ 全局淬火至一般含时弯曲背景度规（或非均匀驱动哈密顿量）时：
> 1. 如何在不依赖全局欧氏流形 Wick 转动的条件下，严格构造跨时刻 Cauchy 切片的约化 STDM $T_{A_0 A_1}$ 及其复数 Rényi / 纠缠熵？
> 2. 在高温区（$\beta \ll \Delta t, |\Delta x|, L_0$），直接纠缠观测量被 $\mathcal{O}(\beta^{-1})$ 的非均匀准粒子热体积律彻底淹没，能否通过弯曲因果菱形上的**协变类时-类空重建残差**滤除全部热流与坐标重参数化伪影，无损提取出 $\mathcal{O}(\beta^0)$ 的内禀标量曲率 $R[g]$？

### 1.2 实时间 STDM 设定与锁定约定
- **热场双态（TFD）纯化半线切口**：在无限直线 $x \in \mathbb{R}$（`2612.12873` 高温解紧致区 $L/\beta \to \infty$）上，用 $|\mathrm{TFD}_\beta\rangle \in \mathcal{H}_S \otimes \mathcal{H}_{\mathrm{aux}}$ 纯化热初态 $\rho_0$，演化算符 $U(t,0) \otimes I_{\mathrm{aux}}$ 仅作用于物理系统。在两张淬火后 Cauchy 切片 $C_0$（$t = t_0 \ge 0^+$）与 $C_1$（$t = t_1 > t_0$）上取 $A_0 = (-\infty, x_0)_{C_0} \cup \mathrm{aux}$ 与 $A_1 = (x_1, +\infty)_{C_1}$，其等时极限严格退化为有限区间 $[x_0, x_1]$ 的热态约化谱，不等时 $n$ 阶矩化为无无穷远红外发散的实时间反时间序二点热 twist 关联函数。
- **淬火后一般 Beltrami–Weyl 弯曲度规**（`2612.12873` 式 (A.1)，签名 $(-,+)$）：
  $$ds^2 = e^{2\rho(t,x)}\big(dx + v(t,x)\,dt\big)\big(dx - \bar{v}(t,x)\,dt\big) = e^{2\sigma(t,x)}\,dX^+\,dX^-, \qquad v + \bar{v} > 0,$$
  其中零特征坐标 $X^\pm(t,x)$ 由 $(\partial_t - v\partial_x)X^+ = 0$、$(\partial_t + \bar{v}\partial_x)X^- = 0$ 及淬火面初值 $X^\pm(0,x) = x$ 唯一确定，总有效共形因子为 $\sigma(t,x) = \rho(t,x) - \frac{1}{2}\ln[(\partial_x X^+)(\partial_x X^-)]$，面积元为 $dA_g = \sqrt{-g}\,dt\,dx = \frac{1}{2}e^{2\rho}(v+\bar{v})\,dt\,dx$，圆球/$\mathrm{dS}_2$ 取正标量曲率约定 $R[g] = -2\square_g\sigma$。

---

## 2. 核心理论与计算结果

### 2.1 高温曲度规淬火下的两时 STDM 复熵与跨弯曲光锥转变
结合 `2612.12873` 附录 A 的实时间算符演化 $U^\dagger \tilde{\mathcal{O}} U = (\partial_x X^+)^h(\partial_x X^-)^{\bar{h}}\tilde{\mathcal{O}}(X^+, X^-)$（哈密顿量中的标量反常项在 $U^\dagger(\cdots)U$ 中精确抵消）与微分同胚不变固有测地紫外截断 $a_i$（$\mathcal{O}[g] = e^{-\Delta_n \sigma}\tilde{\mathcal{O}}$），记 $K_n \equiv \frac{c}{12}\left(1 + \frac{1}{n}\right)$（$n\to 1$ 时 $K_1 = \frac{c}{6}$），反时间序 Wightman 调节 $\epsilon_{01} = \epsilon_0 - \epsilon_1 \in (0, \beta/2)$ 下的协变 STDM Rényi 熵为（取普适归一化 $b(n)=1$）：
$$S_n^{\mathrm{cov}}(p_0; p_1; \epsilon_{01}) = K_n\left\{\sigma(p_0) + \sigma(p_1) + \ln\frac{\beta^2}{\pi^2 a_0 a_1} + \operatorname{Log}\sinh\!\left[\frac{\pi(\Delta X^+ + i\epsilon_{01})}{\beta}\right] + \operatorname{Log}\sinh\!\left[\frac{\pi(\Delta X^- - i\epsilon_{01})}{\beta}\right]\right\},$$
其中 $\Delta X^\pm = X^\pm(p_1) - X^\pm(p_0)$，两个手征对数分别在复本连续分支上取值。
- **高温渐近转变（$\beta \ll |\Delta X^\pm|$，$\epsilon_{01} \to 0^+$，$n \to 1$）**：定义流动时空坐标 $x_{\mathrm{new}} = \frac{X^+ + X^-}{2},\ t_{\mathrm{new}} = \frac{X^+ - X^-}{2}$，有
  $$S_{\mathrm{ST}}^{\mathrm{cov}}(p_0; p_1) = \begin{cases} \dfrac{c\pi}{3\beta}|\Delta x_{\mathrm{new}}| + \dfrac{c}{6}\Big(\sigma(p_0)+\sigma(p_1)+2\ln\dfrac{\beta}{2\pi\sqrt{a_0 a_1}}\Big) + \mathcal{O}(e^{-2\pi|\Delta X^\pm|/\beta}), & \text{弯曲光锥外 }(\Delta X^+\Delta X^- > 0), \\[10pt] \dfrac{c\pi}{3\beta}\Delta t_{\mathrm{new}} + \dfrac{c}{6}\Big(\sigma(p_0)+\sigma(p_1)+2\ln\dfrac{\beta}{2\pi\sqrt{a_0 a_1}}\Big) - i\dfrac{\pi c}{6} + \mathcal{O}(e^{-2\pi|\Delta X^\pm|/\beta}), & \text{弯曲未来光锥内 }(\Delta X^+ > 0, \Delta X^- < 0). \end{cases}$$
  即高温 $\mathcal{O}(\beta^{-1})$ 主导项在跨越弯曲光锥边界时，从实数的“流动空间体积律”（推广 `2612.12873` 式 (3.65)）突变为带普适因果虚部 $-i\frac{\pi c}{6}$ 的“流动热时间增长律”。

### 2.2 非均匀哈密顿量诱导的内禀曲率与非齐次波动定理
1. **非均匀速度包络自身的内禀时空曲率**：
   定义有效 ADM 消逝函数 $N_0(t,x) \equiv \frac{v(t,x)+\bar{v}(t,x)}{2}$、移位矢 $\beta^x(t,x) \equiv \frac{v(t,x)-\bar{v}(t,x)}{2}$ 及手征剪切率 $Z(t,x) \equiv \frac{\partial_x \beta^x}{N_0}$。即使无显式 Weyl 因子（$\rho \equiv 0$，即 `2612.12873` 纯非均匀应力张量驱动），度规仍具有精确内禀标量曲率：
   $$R_{\rho=0}(t,x) = \frac{2}{N_0}\Big(-\partial_t Z + \partial_x(\beta^x Z) - \partial_x^2 N_0\Big)$$
   （静态手征对称特例 $v=\bar{v}=v(x)$ 下退化为 $R(x) = -\frac{2v''(x)}{v(x)}$）；引入一般 $\rho(t,x)$ 后满足 $R[g] = e^{-2\rho}R_{\rho=0} - 2\square_{\rho=0}\rho$。
2. **精确非齐次协变波动方程**：
   在任意有限调节量 $0 < \epsilon_{01} < \beta/2$ 与任意逆温度 $\beta > 0$ 下，手征热关联项被协变波动算符 $\square_g = 4e^{-2\sigma}\partial_{X^+}\partial_{X^-}$ **恒等湮灭**，唯有固有紫外截断经 Weyl 迹反常注入的 $\sigma(p_i)$ 贡献非零体源项：
   $$\square_g^{(p_1)} S_n^{\mathrm{cov}}(p_0; p_1; \epsilon_{01}) = -\frac{K_n}{2} R[g](p_1), \qquad \square_g^{(p_0)} S_n^{\mathrm{cov}}(p_0; p_1; \epsilon_{01}) = -\frac{K_n}{2} R[g](p_0).$$

### 2.3 弯曲因果菱形协变重建定理与高温热流滤波
设从 $p_1=(t_1, x_1)$ 逆向发出的两条弯曲零测地线交初态切片 $C_0$（$t=t_0 \ge 0^+$）于 $q_\pm = (t_0, x_\pm)$，围成弯曲因果菱形 $\mathcal{D}_1 \equiv \mathcal{D}(p_1; C_0)$。初态切片上的**协变法向导数通量微元**为
$$\sqrt{\gamma_{C_0}}\,(n^\mu \partial_\mu \Phi)\,dy = \frac{2\,\partial_t \Phi + \big(\bar{v}(t_0, y) - v(t_0, y)\big)\partial_y \Phi}{v(t_0, y) + \bar{v}(t_0, y)}\,dy.$$

- **单因果菱形重建曲率恒等式**（推广 `2512.19955` 式 (55)）：
  $$\Delta S_n^{\mathrm{rec, (1)}}(p_0; p_1) \equiv S_n^{\mathrm{cov}}(p_0; p_1) - \frac{1}{2}\Big[S_n^{\mathrm{cov}}(p_0; q_-) + S_n^{\mathrm{cov}}(p_0; q_+) + \int_{x_-}^{x_+} dy\sqrt{\gamma_{C_0}}\,n^\mu \partial_\mu^{(q)} S_n^{\mathrm{cov}}(p_0; q)\Big] = +\frac{c}{48}\left(1 + \frac{1}{n}\right)\iint_{\mathcal{D}_1} R[g]\,dA_g.$$
- **双因果菱形淬火面重建曲率恒等式**（回溯至淬火初面 $C_{0^+}$，推广 `2402.00268` 式 (18)）：
  $$\Delta S_n^{\mathrm{rec, (2)}}(p_0; p_1) \equiv S_n^{\mathrm{cov}}(p_0; p_1) - S_n^{\mathrm{Cauchy, (2)}}[C_{0^+}] = +\frac{c}{48}\left(1 + \frac{1}{n}\right)\left(\iint_{\mathcal{D}(p_0; C_{0^+})} + \iint_{\mathcal{D}(p_1; C_{0^+})}\right) R[g]\,dA_g$$
  （$n \to 1$ 时系数均为 $+\frac{c}{24}$；当两因果菱形重叠时，重叠区曲率按重数相加）。
- **初态切片接触项中的局部速度精确约消**：
  在 $C_0$ 积分点 $y \to x_0$ 附近，尽管正反特征波速 $v(t_0, x_0) \neq \bar{v}(t_0, x_0)$ 且 Jacobian $a_\pm = \partial_x X^\pm(t_0, x_0) \neq 1$，协变通量算符作用在热极点上给出 $\frac{2(v a_+) + (\bar{v}-v)a_+}{v+\bar{v}} = +a_+$ 与 $\frac{2(-\bar{v}a_-) + (\bar{v}-v)a_-}{v+\bar{v}} = -a_-$，使极点积分严格化为 $\frac{i K_n}{2}[-\arctan\frac{a_+ z}{\epsilon_{01}} - \arctan\frac{a_- z}{\epsilon_{01}}]_{-\delta}^{+\delta} \xrightarrow{\epsilon_{01}\to 0^+} -i\pi K_n$，**不依赖局部波速 $v, \bar{v}$、Jacobian $a_\pm$ 与温度 $\beta^{-1}$**，与左侧类时虚部完美抵消！

### 2.4 六项基准门禁与 50 位精度数值对拍汇总

| 检验维度 / 门禁 | 物理设定与参数范围 | 独立数值对拍结果 | 判定 |
| :--- | :--- | :--- | :---: |
| **1. 等时与平直基准退化** | $\rho=0$ 等时对拍 `2612.12873` (3.56)；平直热态对拍 `2402.00268` (19) | 等时误差 $4.28\times 10^{-50}$；平直重建残差 $4.76\times 10^{-46}$ | ✅ |
| **2. 零曲率非对称驱动盲测** | `I*` ($v=1.25, \bar{v}=0.9, R\equiv 0, \beta=0.05$)，原始 $\operatorname{Re}S \approx 20.96$ | 协变残差 $1.05\times 10^{-25}$；误用平直 $\partial_t$ 伪残差 $-1.095 + 0.039i$ | ✅ |
| **3. 高温热流与截断滤波不变性** | 协议 II, III-a, III-b 扫描 $\beta \in [0.05, 2.0]$ (40 倍) 与 $a_i \in [10^{-3}, 10^{-1}]$ | 温度跨度漂移 $\le 5.12\times 10^{-25}$；紫外截断漂移 $\le 2.30\times 10^{-48}$ | ✅ |
| **4. STDM 非厄米因果相位闭合** | 弯曲光锥内外扫描，$T_{A_0 A_1}$ 与 $T_{A_0 A_1}^\dagger$ 双序独立积分 | $|\operatorname{Im}\Delta S_n^{\mathrm{rec}}| \le 5.35\times 10^{-24}$；共轭偏差 $0.0$ | ✅ |
| **5. 单/双菱形曲率面积分对拍** | 非均匀静态速度 (II)、$\mathrm{dS}_2$ (III-a)、非可积含时曲度规 (III-b) | 单菱形最大相对误差 $1.69\times 10^{-22}$；双菱形 $2.46\times 10^{-24}$ | ✅ |
| **6. 小因果菱形局域曲率提取** | III-b 中收缩 $\delta t \in [0.0125, 0.1]$ 提取 $\frac{c}{24}R(q)$ | 对底点 $p_0$ 收敛阶 $0.95$ ($O(\delta t)$)；对面积质心/正反对称平均达 $2.01 / 2.00$ ($O(\delta t^2)$) | ✅ |

---

## 3. 独立核验与产物索引

- **审计清单**：[02_AUDIT_CHECKLIST.md](file://research_log/stdm_curved_2dcft/02_AUDIT_CHECKLIST.md)
- **符号与数值计算脚本**：
  - Wolfram 14.3 符号推演（64/64 恒等式零残差通过）：[derive_quench_stdm.wl](file://src/stdm_curved_2dcft/derive_quench_stdm.wl)
  - 原始坐标黎曼曲率与零测地线变分 ODE 求解器：[geometry.py](file://src/stdm_curved_2dcft/geometry.py)
  - 有限 $\epsilon_{01}$ 自适应 Cauchy 通量积分与二维曲率求积：[cauchy.py](file://src/stdm_curved_2dcft/cauchy.py)
  - 11,520 组合主验证程序与门禁评估：[verify_quench_stdm.py](file://src/stdm_curved_2dcft/verify_quench_stdm.py)
  - 矢量科研绘图脚本：[plot_quench.py](file://src/stdm_curved_2dcft/plot_quench.py)
- **机器可读数据与出版级矢量图**：
  - 符号输出：[symbolic.json](file://data/stdm_curved_2dcft/symbolic.json) · 50 位数值全量输出：[results.json](file://data/stdm_curved_2dcft/results.json)
  - 图 1（高温增长、跨弯曲光锥相位跳变与 40 倍温度跨度下的曲率平台恢复）：[highT_thermal_filtering.pdf](file://figures/stdm_curved_2dcft/highT_thermal_filtering.pdf)
  - 图 2（三类淬火协议的弯曲零测地线因果菱形、$\epsilon_{01}\to 0^+$ 相位/残差收敛与局域曲率提取阶数）：[curved_diamond_protocols.pdf](file://figures/stdm_curved_2dcft/curved_diamond_protocols.pdf)

---

## 4. 物理意义、适用边界与后续成文推进建议

1. **核心物理图像（“量子反常从高温经典热流中的协变蒸馏” + “洛伦兹 Gauss–Bonnet 和乐”）**：
   - 在高温非平衡淬火（$\beta \to 0$）中，单时或两时纠缠熵本身完全被 $\mathcal{O}(\beta^{-1})$ 的左右手征准粒子弹道输运所支配。然而，由于二维无质量自由度（无论温度多高、驱动包络如何扭曲）严格沿弯曲零特征线传播，协变 Cauchy 重建算符精确构成一个**非平衡热流零模投影器**，将全部手征热涨落与坐标微分同胚伪影一举归零，唯独把破坏左右手征解耦的**量子 Weyl 迹反常** $\langle T^\mu{}_\mu \rangle \propto c R[g]$ 蒸馏为因果菱形面积分 $\frac{c}{24}\iint_{\mathcal{D}} R\,dA_g$。
   - 几何上，二维洛伦兹流形因果菱形上的 $\frac{1}{2}\iint_{\mathcal{D}} R\,dA_g$ 恰控制着沿因果菱形边界平行移动一圈的**洛伦兹快度（boost rapidity）和乐转动角**；而 STDM 的非厄米性（$T_{A_0 A_1} \neq T_{A_0 A_1}^\dagger$）则表现为纯拓扑/因果边界效应——虚部 $-\frac{\pi c}{6}$ 不受局域曲率 $R$、局部光速 $v, \bar{v}$ 或温度 $\beta^{-1}$ 的连续重整化，仅起着勾勒**弯曲光锥因果域支撑集**的量子指示器作用。
2. **适用边界与三项极具价值的后续拓展方向（可直接衔接成一篇完整论文）**：
   - **有限圆环 $S^1_L$ 上的全息热饱和相变折痕（对接 `2612.12873` 式 (3.62) 的 `min` 鞍点切换）**：在本文无限线极限 $L \to \infty$ 下热关联始终处于连通鞍点；若回到有限圆环 $\beta \ll \ell \ll L$，当演化跨越连通/黑洞视界包裹鞍点相变面时，$\square_g S^{\mathrm{cor}}$ 除了平滑体曲率 $-\frac{c}{12}R$ 外，还将在因果菱形内的**纠缠相变折痕线（entanglement phase-transition crease）**上激发出正比于法向斜率跳变的分布源项，可同时探测背景曲率与全息黑洞热化相变！
   - **跨 $t=0$ 淬火冲击面的分布外曲率（Israel 跃变项）**：本文取 $0^+ \le t_0 < t_1$ 避开了 $t=0$ 度规突变的分布奇点；若取 $t_0 < 0 < t_1$（早切片在淬火前平直热平衡、晚切片在淬火后曲时空），重建残差还将额外捕获沿 $t=0$ 淬火超曲面的**外曲率跳变线积分**。
   - **有限双区间（四点 twist 交比）的曲率-多体关联耦合**：由半线二点切口升级为两切片有限区间 $A_0=[x_{0L}, x_{0R}],\ A_1=[x_{1L}, x_{1R}]$，定量刻画共形交比四点块对线性波动和规则的非平直修正。
