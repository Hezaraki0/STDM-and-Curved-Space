# 独立物理与代码验真清单 (Antigravity Independent Audit Checklist)

- **课题标识**：`stdm_circle_4pt`（方向 1 有限圆环全息热饱和相变折痕 + 方向 3 两切片有限区间四点 STDM 多体修正与曲率恢复）
- **核验时间**：`2026-12-16`
- **被核验 Codex Session ID**：`01a27e9e-77fd-77d1-84c6-3656e1015bcd`
- **核验结论**：`[x] 通过，准予交付（含两项证伪原天真猜想后导出的精确新定理）` / `[ ] 存疑或不合格，打回 Codex 返工`

---

## 1. 代码与实现真实性审查（防伪造/防循环论证）

- [x] **第一阶段产物完整性核查**：确认 `*/stdm_curved_2dcft/` 下所有既有文件未被触碰或覆盖。
- [x] **逐行审阅全部核心脚本与矢量图**：
  审阅了 [derive_circle_4pt.wl](file://src/stdm_circle_4pt/derive_circle_4pt.wl)（361 行）、[circle_geometry.py](file://src/stdm_circle_4pt/circle_geometry.py)（155 行）、[btz.py](file://src/stdm_circle_4pt/btz.py)（264 行）、[holography.py](file://src/stdm_circle_4pt/holography.py)（318 行）、[phase_map.py](file://src/stdm_circle_4pt/phase_map.py)（166 行）、[dirac.py](file://src/stdm_circle_4pt/dirac.py)（294 行）、[boson.py](file://src/stdm_circle_4pt/boson.py)（250 行）、[verify_circle_4pt.py](file://src/stdm_circle_4pt/verify_circle_4pt.py)（191 行），核验了 [symbolic.json](file://data/stdm_circle_4pt/symbolic.json)（77/77 符号断言通过）与 [results.json](file://data/stdm_circle_4pt/results.json)，并目视检查了 [circle_btz_crease.pdf](file://figures/stdm_circle_4pt/circle_btz_crease.pdf) 和 [four_point_dichotomy_and_recovery.pdf](file://figures/stdm_circle_4pt/four_point_dichotomy_and_recovery.pdf)。
- [x] **解析分支与数值分支 100% 物理独立**：
  - **圆环几何与曲率**：`circle_geometry.py` 用半周期面板上的基本解幂级数推进无迹 $2\times 2$ 矩阵生成元求解周期零特征线（与 `mpmath.odefun` 40 阶直接积分对拍误差 $1.13\times 10^{-41}$），正交标架曲率密度与原始度规二阶数值微分 Riemann 分量对拍误差 $4.08\times 10^{-56}$；
  - **相变折痕三路独立对拍**：① 沿初态切片 $C_0$ 牛顿寻根分段 Cauchy 通量积分（主值极点显式扣除平滑余项求积）；② 因果菱形内沿相变轨迹 $\gamma_{\mathrm{PT}}(\tau)$ 逐点牛顿追踪的一维法向斜率跳变线积分（在极端高温 $\beta=0.05$ 四点测试中采用 160~235 位工作精度与对数距离坐标消解距热极点 $10^{-60}$ 量级的近简并根）；③ 闭合折痕端点势差 $[\frac{f-g}{2}]_{\mathrm{in}}^{\mathrm{out}}$；
  - **紧致玻色子三路独立对拍**：`boson.py` 在 Cauchy 边界端用未旋转 $(m,n)$ 矩形格点求和配合中心差分求法向导数（零解析导数输入！），在体源端用左/右共形维数协方差 $\mathrm{Cov}(p_L^2, p_R^2)$ 的二维 Gauss–Legendre 积分，在互信息端用对偶格点一阶矩与椭圆积分 $K, E$ 解析导数。

---

## 2. 理论物理严谨性审查与两项关键新发现核定

- [x] **门禁 1~4 高精度全面通过**：
  - **门禁 1（圆环周期提升与 `2612.12873` 等时双分支退化）**：周期误差 $4.89\times 10^{-55}$，等时双分支误差 $6.53\times 10^{-55}$；
  - **门禁 2（圆环 BTZ 相变折痕定理与平滑复本核收敛）**：三路对拍相对误差 $5.37\times 10^{-45}$，法向线积分与端点势差吻合至 $3.13\times 10^{-46}$；实鞍点差平滑 $\operatorname{sech}^2$ 核积分误差 $7.78\times 10^{-33}$，折痕顶点渐近偏差 $N_c|\Delta_{N_c}-\Delta_\infty|\to \ln 2$（实测 $0.693147180559944$）；同时严格指出了**跨光锥复鞍点差（$J=-\pi/6$）在 $N_c\equiv 6\pmod{12}$ 时因复本相消产生对数零点、不可无条件套用软最小值平滑化**的重要物理限制；
  - **门禁 3（极端高温 $\beta=0.05$ 全息四点 s/t 相变与 $-i\frac{\pi c}{3}\to 0$ 相位跳变）**：澄清了标准交比 $\frac{\eta}{1-\eta}=\frac{s_{21}s_{43}}{s_{41}s_{32}}$ 对应 $14\mid 23$ 配对（并同时测试了 $13\mid 24$ 候选模型），在 235 位精度下相变根残差 $1.74\times 10^{-171}$，裸四点残差对拍相对误差 $5.52\times 10^{-38}$，一维折痕线积分与端点势差误差 $1.98\times 10^{-32}$；同时在 `phase_map.py` 中对照 `Ben-Ami et al. 1409.6305` 式 (4.3) 补齐了圆环两区间的四类整体不交叉同调相（`A, B, G, H`，指出 `H` 相因两互补长弧反向绕数抵消而不付黑洞视界熵代价）；
  - **门禁 4（自由 Dirac 费米子四点零多体污染定理）**：单端点与双端点直接混合导数测试相对误差 $\le 2.37\times 10^{-29}$，虚部残差 $2.98\times 10^{-33}$，并确认四条光锥交叉下的有符号相位台阶律 $\frac{\operatorname{Im}S_4}{\pi K_n} = T_{31}+T_{42}-T_{41}-T_{32} \in \{0, \pm 1, +2\}$。

- [x] **对门禁 5 & 6 中两项“证伪天真预期 -> 导出更深刻精确规律”的独立审计复核**：
  1. **自对偶紧致玻色子（$\eta_{\mathrm{Lut}}=1$）的非零洛伦兹混合源（本审计员已用 Wolfram 14.3 独立复核至 109 位有效数字！）**：
     - 方案书原预期自对偶点 $\eta_{\mathrm{Lut}}=1$ 因等时退化 $\mathcal{F}_2(x,x;1)\equiv 1$ 会像自由费米子一样给出零多体源。
     - Codex 从单实紧致标量的真实二维动量-绕数格点求和及同奇偶子格分解严格导出非对角闭合公式
       $$\mathcal{F}_2(\eta^+, \eta^-; 1) = \cos\!\left(\frac{\arcsin\sqrt{\eta^+} - \arcsin\sqrt{\eta^-}}{2}\right), \qquad \left.\partial_{\eta^+}\partial_{\eta^-}\ln\mathcal{F}_2(\eta^+,\eta^-;1)\right|_{\eta^+=\eta^-=x} = \frac{1}{16 x(1-x)} \neq 0!$$
     - 本审计员独立运行 `wolframscript` 在非对角点 $(0.3, 0.7)$ 直接对 $45\times 45$ 动量-绕数格点求和，与上式余弦公式差值为 `0`（精度 $10^{-109}$）！同时所有半径 $\eta_{\mathrm{Lut}}\in\{0.5, 1, 1.7, 2.5\}$ 的二维交比积分对拍误差 $\le 1.34\times 10^{-24}$，改换 $\rho$ 幅度 2.5 倍的 Weyl 漂移仅 $3.88\times 10^{-56}$。这是一个**仅在不等时 STDM 中才能分辨自由 Dirac 费米子与自对偶 $SU(2)_1$ 紧致玻色子**的重要原创发现！
  2. **圆环边缘单区间自身相变折痕保留律**：
     - 由精确恒等式 $S_4 + I(A_0:A_1) = S(A_0) + S(A_1)$，当边缘单区间平滑时，三类理论（费米子 $2.33\times 10^{-29}$、紧致玻色子含自对偶点 $3.09\times 10^{-24}$、全息跨 s/t 相变 $5.52\times 10^{-38}$）均精确还原纯体曲率；
     - 在有限圆环 $S^1_L$ 上，若晚切片单区间 $A_1$ 自身跨过单区间 BTZ 视界包裹阈值，则互信息精确消除四点多体折痕后保留 $S(A_1)$ 自身的边缘单区间折痕 $\mathcal{I}_{\mathrm{marginal}}$，三项闭合误差仅 $5.42\times 10^{-56}$。

---

## 3. 终审结论

所有计算真实独立、精度极高（24~176 位有效数字），且诚实证伪了原方案中两处天真外推并转化为严格的解析定理，图件规范美观。**无需返工，准予正式交付。**
