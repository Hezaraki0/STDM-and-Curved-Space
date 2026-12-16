# 独立物理与代码验真清单 (Antigravity Independent Audit Checklist)

- **课题标识**：`stdm_curved_2dcft`（v2 · 高温热态曲度规全局淬火与 STDM 协变重建曲率提取）
- **核验时间**：`2026-12-16`
- **被核验 Codex Session ID**：`01a27e09-97a8-7570-8da4-47ee1256ca64`
- **核验结论**：`[x] 通过，准予交付` / `[ ] 存疑或不合格，打回 Codex 返工`

---

## 1. 代码与实现真实性审查（防伪造/防投机取巧）

- [x] **已亲自查阅全部核心源码与图件**：
  逐行审阅了 [derive_quench_stdm.wl](file://src/stdm_curved_2dcft/derive_quench_stdm.wl)（337 行）、[geometry.py](file://src/stdm_curved_2dcft/geometry.py)（281 行）、[cauchy.py](file://src/stdm_curved_2dcft/cauchy.py)（220 行）、[verify_quench_stdm.py](file://src/stdm_curved_2dcft/verify_quench_stdm.py)（443 行）、[plot_quench.py](file://src/stdm_curved_2dcft/plot_quench.py)（227 行），抽检了 [symbolic.json](file://data/stdm_curved_2dcft/symbolic.json) 与 [results.json](file://data/stdm_curved_2dcft/results.json)，并目视核验了 [highT_thermal_filtering.pdf](file://figures/stdm_curved_2dcft/highT_thermal_filtering.pdf) 和 [curved_diamond_protocols.pdf](file://figures/stdm_curved_2dcft/curved_diamond_protocols.pdf)。
- [x] **零硬编码作弊，解析与数值路径 100% 物理独立**：
  - **几何曲率层**：`geometry.py::curvature()` 完全在原始 $(t,x)$ 坐标系下由度规分量 $g_{\mu\nu}$ 及其一类 Christoffel 符号计算 $R = 2 R_{txtx}/\det g$，完全不借道共形坐标 $\sigma$ 或波动算符 $-2\square_g\sigma$；另设 `_full_ricci()` 用 `mpmath.diff` 数值微分二类联络缩并独立复核，最大差值 $6.68\times 10^{-52}$。
  - **弯曲零测地线追踪层**：对非可积协议 II 与 III-b，`geometry.py::ray()` 用 Gragg 修正中点法 + Richardson $h^2\to 0$ 外推（容差 $10^{-24}$）直接逆向积分零特征线及一阶/二阶变分 Jacobian 方程，并与 `mpmath.odefun` 32 阶泰勒求解器及 5 点中心有限差分交叉核验（位置误差 $\le 2.28\times 10^{-29}$，Jacobian 误差 $\le 1.26\times 10^{-25}$）。
  - **Cauchy 边界积分与体曲率面积分层**：`cauchy.py` 完全未调用任何波动方程或 Stokes 化简。一维 Cauchy 通量在有限调节参数 $\epsilon_{01}\in\{10^{-2}, 10^{-3}, 10^{-4}, 10^{-5}\}$ 下用自适应几何加密 Gauss–Legendre 面板直接积分（另经 5 点时空有限差分独立校验被积通量，误差 $1.20\times 10^{-20}$；双菱形二阶混合项另经物理坐标 $(y_0,y_1)$ 二维笛卡尔直积积分校验，误差 $4.03\times 10^{-26}$），再由三次多项式无偏外推至 $\epsilon_{01}\to 0^+$，与二维原始坐标 Gauss–Legendre 曲率面积分比对。
- [x] **无静默吞错或捏造数据**：
  `verify_quench_stdm.py` 对所有非有限数（`NaN`/`Inf`）、Jacobian 退化（`J <= 0`）、度规退化（`det >= 0` 或 `v + \bar{v} <= 0`）及 Chebyshev 光滑插值超限（`> 1e-16`）均设硬异常抛出，所有 50 位有效数字结果无任何精度坍塌或告警压制。

---

## 2. 理论物理严谨性审查

- [x] **符号、支割线与因子一致性**：
  - 洛伦兹度规签名 $(-,+)$，面积元 $\sqrt{-g}\,dt\,dx = \frac{1}{2}e^{2\rho}(v+\bar{v})\,dt\,dx$（$1/2$ 因子精确无误）；
  - 标量曲率符号满足 $\mathrm{dS}_2$ 正曲率 $R = +2H^2 > 0$ 及 $R[g] = -2\square_g\sigma$；
  - Twist 权重 $\Delta_n = \frac{c}{12}(n - \frac{1}{n})$，$K_n \equiv \frac{\Delta_n}{n-1} = \frac{c}{12}(1 + \frac{1}{n}) \to \frac{c}{6}$；
  - 复对数严格在手征连续黎曼面上跟踪（`verify_quench_stdm.py` 第 288–294 行还专门构造了 $c=12, n=2,3$ 时主值 `Log[M_n]` 与复本连续分支不交换的显式反例，证明代码正确避开了主值截断陷阱！）。
- [x] **量纲与标度齐次性**：
  $S_n^{\mathrm{cov}}$ 对数宗量 $\frac{\beta^2}{\pi^2 a_0 a_1}\sinh(\cdots)\sinh(\cdots)$ 严格无量纲（含固定固有截断下高温展开次领头项 $\frac{c}{3}\ln\frac{\beta}{2\pi\sqrt{a_0 a_1}}$）；重建残差 $\Delta S_n^{\mathrm{rec}} = \frac{K_n}{4}\iint_{\mathcal{D}}\sqrt{-g}\,R\,dt\,dx$ 中 $[R]=L^{-2}, [\sqrt{-g}\,dt\,dx]=L^2$，整体无量纲且紫外截断 $a_0, a_1$ 严格抵消。
- [x] **六项基准门禁实测核验**：
  1. **门禁 1（`2612.12873` 等时退化与平直热态退化）**：与 `2612.12873` 式 (3.56–3.57) 等时平面映射导数值误差 $4.28\times 10^{-50}$；与 `2402.00268` 式 (19) 误差 $4.28\times 10^{-50}$；平直重建残差 $4.76\times 10^{-46}$（远优于 $10^{-35}$ 阈值）。
  2. **门禁 2（零曲率盲测与协变法向通量必要性）**：
     - Codex 诚实指出 `01_SPEC_PLAN.md` 原协议 I 字面形式 $X^+=f(x+t), X^-=g(x-t)$ 蕴含 $v=\bar{v}=1$（虽零曲率残差 $1.09\times 10^{-25}$ 达标，但此时普通 $\partial_t$ 恰与协变法向重合）；
     - Codex 补充了手征不对称零曲率对照 `Istar`（$v=1.25, \bar{v}=0.9, \rho=0.15\sin X^+ - 0.1\cos X^-$），高温 $\beta=0.05$ 下原始熵 $\operatorname{Re}S \approx 20.961$，协变重建残差仅 $1.05\times 10^{-25}$，而误用平直 $\partial_t$ 通量则产生显著复伪残差 $-1.094628 + 0.039270i$；
     - **Antigravity 独立加测**：本审计员另用 `/usr/local/bin/wolframscript` 独立测试了时空双非均匀零曲率微分同胚 $X^+(t,x)=x+t+\frac{1}{5}\sin t\cos x,\ X^-(t,x)=x-t+\frac{3}{20}\sin t\sin x$（严格满足 $X^\pm(0,x)=x$ 且 $v(t,x)\neq\bar{v}(t,x)$ 随 $(t,x)$ 变化），独立确认 $R[g]\equiv 0$ 且有限 $\epsilon_{01}$ 下 $\square_g S_n^{\mathrm{cov}}\equiv 0$。
  3. **门禁 3（40 倍温度与 100 倍截断扫描不变性）**：$\beta\in[0.05, 2.0]$ 跨度下 $\Delta S_n^{\mathrm{rec}}$ 最大漂移 $5.12\times 10^{-25}$；$a_i\in[10^{-3}, 10^{-1}]$ 跨度下最大漂移 $2.30\times 10^{-48}$。
  4. **门禁 4（STDM 非厄米相位闭合与共轭对称）**：弯曲光锥内虚部与 $\mp\frac{\pi c}{12}(1+\frac{1}{n})$ 最大偏差 $5.63\times 10^{-16}$（双精度浮点打印无关，来自有限 $\epsilon_{01}$ 三次外推极限），残差虚部 $|\operatorname{Im}\Delta S_n^{\mathrm{rec}}| \le 5.35\times 10^{-24}$，$T$ 与 $T^\dagger$ 共轭差 $0.0$。
  5. **门禁 5（单/双因果菱形曲率面积分对拍）**：所有弯曲协议（II, III-a, III-b）单菱形最大相对误差 $1.69\times 10^{-22}$，双菱形最大相对误差 $2.46\times 10^{-24}$；$\mathrm{dS}_2$ 闭式积分与数值积分差 $\le 2.67\times 10^{-51}$。
  6. **门禁 6（小因果菱形局域曲率密度提取）**：单侧收缩（相对底面顶点 $p_0$）观测收敛阶 $0.947$（理论 1 阶），相对因果菱形固有面积质心（centroid）收敛阶 $2.005$，正反时间对称平均收敛阶 $1.9996$（理论 2 阶）。

---

## 3. 发现的问题与处理结论

- **无需打回返工**：Codex 对原协议 I 字面参数退化为 $v=\bar{v}=1$ 的诊断完全正确且科学诚实，其增补的 `Istar` 协议及本审计员独立执行的非均匀 $(t,x)$ 零曲率符号测试已共同构成完整的零曲率盲测闭环；同时图件排版清晰、无重叠或乱码，64 项符号恒等式与全部可行数值门禁均以逾 20 位有效数字精度通过。准予正式交付。
