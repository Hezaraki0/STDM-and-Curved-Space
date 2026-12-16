# 面向人类读者的中文导读：弯曲时空高温淬火下的时空密度矩阵、Weyl 反常曲率蒸馏与多区间 CFT 二分性

> **文件标识**：`README_HUMAN_ZYX_261216.md`（日期：`2026-12-16`）
> **对应 PRL 手稿**：[`manuscript_prl/stdm-curvature-prl-letter_ZYX_261216.pdf`](./manuscript_prl/stdm-curvature-prl-letter_ZYX_261216.pdf)（LaTeX 源码：[`stdm-curvature-prl-letter_ZYX_261216.tex`](./manuscript_prl/stdm-curvature-prl-letter_ZYX_261216.tex)；补充材料：[`supplemental_ZYX_261216.pdf`](./manuscript_prl/supplemental_ZYX_261216.pdf)；投稿信：[`cover-letter_ZYX_261216.pdf`](./manuscript_prl/cover-letter_ZYX_261216.pdf)）
> **配套讲解动画**：[`animation/stdm_curved_space_explainer_ZYX_261216.mp4`](./animation/stdm_curved_space_explainer_ZYX_261216.mp4)（1080p 30fps，5 分 26 秒，带 44.1 kHz 中文神经语音旁白与逐句同步字幕）
> **文件更新日志**：[`CHANGELOG_ZYX_261216.md`](./CHANGELOG_ZYX_261216.md)

---

## 一、这项工作的故事脉络：我们在问什么物理问题？

本工作旨在解决量子多体非平衡动力学与弯曲时空量子纠缠交叉领域中的**双重结构性瓶颈**：

1. **高温非平衡热流淹没量子几何信号**：在 $`1+1`$ 维量子多体临界系统或非均匀驱动共形场论（如 Floquet / 正弦平方形变驱动 CFT，见 Erdmenger 等 `2508.18350`、Miyata–Nozaki–Zhang `2612.12873`）中，若系统初始处于高温热态 $`\rho_0 \propto e^{-\beta H_0}`$（$`\beta \ll 1`$）并在 $`t = 0^+`$ 经历非均匀全局淬火，单时刻纠缠熵会被正比于温度 $`T = \beta^{-1}`$ 的海量 $`\mathcal{O}(\beta^{-1})`$ 准粒子弹道体积律支配。由量子迹反常（Weyl anomaly）诱导的 $`\mathcal{O}(\beta^{0})`$ 内禀时空曲率项被压低数个数量级，无法从等时纠缠熵中直接读出。
2. **一般含时弯曲流形缺乏全局欧氏解析延拓**：近年兴起的“类时纠缠熵”（Doi 等 `2210.09457`, `2302.11695`）通常通过对欧氏空间扭曲算符关联函数做 Wick 旋转 $`\tau \to i t`$ 来定义。然而对于具有任意光滑非解析时间依赖的一般洛伦兹弯曲度规 $`g_{\mu\nu}(t,x)`$，全局欧氏截面根本不存在。
3. **算符化实时间时空密度矩阵（STDM）与因果求和律的契机**：2025–2026 年发展起来的算符化时空密度矩阵框架（Milekhin–Adamska–Preskill `2502.12240`、Guo `2508.20397`、Gong–Guo–Xu `2508.05158`、Guo–He–Liu `2512.19955`、Wang–Guo `2609.10967`）完全基于实时间 Schwinger–Keldysh 演化算符 $`U(t_1, t_0)`$ 在不等时柯西切片之间定义约化时空密度矩阵 $`T_{A_0 A_1}`$。此前在平直闵氏时空中，Guo–He–Zhang (`2402.00268`) 发现类时复纠缠熵可由初切片上的类空纠缠熵及其时间导数通过一维波动方程柯西积分**零残差重构**。

我们的核心突破在于**将这一因果重构关系反演到含时弯曲背景中**：在弯曲度规下，自由传播的手征热准粒子依然严格沿弯曲零测地线运动，唯独量子 Weyl 迹反常 $`\langle T^\mu{}_\mu\rangle = -\frac{c}{12}R[g]`$ 阻碍左右手征解耦！因此，“真实不等时时空熵”与“初切片协变柯西重构泛函”之差不再为零，而是成为一台**零参数、温度无关的非平衡时空曲率蒸馏器**。

在此基础上，我们将整套理论进一步推进到两个更具挑战性的前沿舞台：
- **空间圆周拓扑 $`S^1_L`$ 与大 $`c`$ 全息三维 BTZ 黑洞**：当高温参数 $`\beta < L`$ 触发直连测地线与视界缠绕测地线的实时间鞍点切换时，相变折痕如何修正曲率蒸馏定律？
- **跨切片双有限区间四点扭曲关联与多体算符谱分辨**：全息 CFT、$`c=1`$ 自由无质量狄拉克费米子与 $`c=1`$ 紧致化自由玻色子在不等时因果菱形重构下呈现怎样的普适类分野？又如何用时空互信息恢复普适曲率？

---

## 二、四大核心非平庸发现与技术细节

### 发现 1（无限直线高温淬火）：Beltrami–Weyl 速度包络内禀曲率与高温光锥相变
- **淬火协议与隐藏速度曲率**：考虑中心荷 $`c_L = c_R = c`$ 的非手征二维 CFT，$`t \le 0`$ 处于均匀平直热态 $`\rho_0 = e^{-\beta H_0}/\operatorname{Tr}(e^{-\beta H_0})`$，$`t = 0^+`$ 突然淬火至一般 Beltrami–Weyl 洛伦兹度规（面积元 $`dA_g = \frac{1}{2}e^{2\rho}(v+\bar{v})\,dt\,dx`$，$`v+\bar{v}>0`$）：
```math
ds^2 = g_{\mu\nu}dx^\mu dx^\nu = e^{2\rho(t,x)}\bigl(dx + v(t,x)\,dt\bigr)\bigl(dx - \bar{v}(t,x)\,dt\bigr).
```
量子实时间演化由反常修饰的非均匀哈密顿量 $`H^S(t) \doteq \frac{1}{2\pi}\int dx\,[v(t,x)\tilde{T}(ix) + \bar{v}(t,x)\tilde{\bar{T}}(-ix)]`$ 生成（标量 c 数反常相位在 $`U\rho_0 U^\dagger`$ 与 $`T_{C_0 C_1}`$ 中精确抵消）。极易被忽视的几何事实是：**即便 $`\rho(t,x) = 0`$（纯哈密顿量速度包络淬火），空间非均匀波速本身就会产生非零内禀里奇标量曲率**（约定二维 de Sitter 曲率 $`R > 0`$）：
```math
R_{\rho=0}(t,x) = \frac{2}{N_0}\bigl[-\partial_t Z + \partial_x(\beta^x Z) - \partial_x^2 N_0\bigr], \qquad N_0 = \frac{v+\bar{v}}{2},\quad \beta^x = \frac{v-\bar{v}}{2},\quad Z = \frac{\partial_x\beta^x}{N_0},
```
在静态手征对称 $`v(x)=\bar{v}(x)`$ 时退化为 $`R_{\rho=0}(x) = -2v''(x)/v(x)`$；一般 $`\rho \neq 0`$ 时满足 $`R[g] = e^{-2\rho}R_{\rho=0} - 2\Box_{\rho=0}\rho`$。
- **特征线回溯与精确协变时空雷尼熵**：借助热场双态净化 $`|\mathrm{TFD}_\beta\rangle \in \mathcal{H}_S \otimes \mathcal{H}_{\mathrm{aux}}`$ 取互补半线分割 $`A_0 = (-\infty, x_0)_{C_0}\cup\mathrm{aux}`$ 与 $`A_1 = (x_1, \infty)_{C_1}`$，沿零特征方程 $`(\partial_t - v\partial_x)X^+ = 0`$、$`(\partial_t + \bar{v}\partial_x)X^- = 0`$（初值 $`X^\pm(0,x) = x`$）将度规化为共形规范 $`ds^2 = e^{2\sigma}dX^+\,dX^-`$，其中有效 Weyl 因子为 $`\sigma(t,x) = \rho(t,x) - \frac{1}{2}\ln[(\partial_x X^+)(\partial_x X^-)]`$。结合微分同胚不变的测地固有紫外截断 $`a_0, a_1`$（Estienne–Lin `2501.19014`），得到任意温度与任意光滑背景下的精确协变时空雷尼熵（记 $`K_n \equiv \frac{c}{12}(1 + n^{-1})`$，$`\epsilon_{01} \equiv \epsilon_0 - \epsilon_1 \to 0^+`$）：
```math
S_n^{\mathrm{cov}}(p_0; p_1) = K_n\biggl\{\sigma(p_0) + \sigma(p_1) + \ln\frac{\beta^2}{\pi^2 a_0 a_1} + \operatorname{Log}\sinh\!\frac{\pi(\Delta X^+ + i\epsilon_{01})}{\beta} + \operatorname{Log}\sinh\!\frac{\pi(\Delta X^- - i\epsilon_{01})}{\beta}\biggr\}.
```
- **高温流坐标光锥交叉律**：定义流坐标 $`x_{\mathrm{new}} = (X^+ + X^-)/2`$、$`t_{\mathrm{new}} = (X^+ - X^-)/2`$。当 $`\beta \ll |\Delta X^\pm|`$ 时，弯曲光锥外（$`\Delta X^+\Delta X^- > 0`$）遵循实数流空间体积律 $`S_{\mathrm{ST}}^{\mathrm{cov}} \simeq \frac{\pi c}{3\beta}|\Delta x_{\mathrm{new}}|`$；一旦跨入弯曲未来光锥（$`\Delta X^+ > 0 > \Delta X^-`$），领头项切换为流时间线性增长 $`\frac{\pi c}{3\beta}\Delta t_{\mathrm{new}}`$，并伴随精确因果虚部跳变 $`-i\pi c/6`$。

### 发现 2（协变因果菱形滤波）：湮灭任意温度热流的 Weyl 反常曲率蒸馏与极点速度约化
- **非齐次协变波动方程**：作用协变达朗贝尔算符 $`\Box_g \Phi = (-g)^{-1/2}\partial_\mu(\sqrt{-g}g^{\mu\nu}\partial_\nu\Phi) = 4e^{-2\sigma}\partial_{X^+}\partial_{X^-}\Phi`$。在任意有限调节器 $`0 < \epsilon_{01} < \beta/2`$ 与任意温度 $`\beta > 0`$ 下，左右两项热对数仅依赖单一特征坐标而被恒等湮灭，唯独有效 Weyl 因子满足恒等式 $`-2\Box_g\sigma = R[g]`$（经 Wolfram 14.3 三阶射流展开精确符号证明），给出：
```math
\Box_g^{(p_1)} S_n^{\mathrm{cov}}(p_0; p_1) = -\frac{K_n}{2}\,R[g](p_1), \qquad \Box_g^{(p_0)} S_n^{\mathrm{cov}}(p_0; p_1) = -\frac{K_n}{2}\,R[g](p_0).
```
- **移位矢量修正的协变柯西重构泛函与曲率蒸馏定理**：从 $`p_1=(t_1,x_1)`$ 沿过去零测地线 $`\gamma_\pm`$ 追踪至初切片 $`C_0`$（$`t=t_0`$）交于 $`q_\pm = (t_0, x_\pm)`$，围成弯曲因果菱形 $`\mathcal{D}_1 \equiv \mathcal{D}(p_1; C_0)`$。由 Stokes 定理构造初面协变柯西重构泛函：
```math
S_n^{\mathrm{Cauchy,(1)}}(p_0; p_1) = \frac{1}{2}\bigl[S_n^{\mathrm{cov}}(p_0; q_-) + S_n^{\mathrm{cov}}(p_0; q_+)\bigr] + \frac{1}{2}\int_{x_-}^{x_+} dy\,\frac{2\partial_t S_n^{\mathrm{cov}} + (\bar{v}-v)\partial_y S_n^{\mathrm{cov}}}{v+\bar{v}}\Bigg|_{q=(t_0,y)}.
```
  - **移位倾斜项的必要性检验**：在平直但左右波速不对称的测试背景（$`v=1.25, \bar{v}=0.9, R[g]=0`$）中，完整协变泛函残差低于 $`10^{-50}`$；若朴素使用平直时间导数而漏掉移位倾斜项 $`(\bar{v}-v)\partial_y`$，即便在零曲率平直时空也会产生 $`0.168`$ 的 $`\mathcal{O}(1)`$ 伪残差！
  - 取 $`\epsilon_{01} \to 0^+`$ 后，单端点与双端点柯西重构残差精确蒸馏出因果菱形内的积分标量曲率：
```math
\Delta S_n^{\mathrm{rec,(1)}}(p_0; p_1) = \frac{c}{48}\left(1 + \frac{1}{n}\right)\int_{\mathcal{D}_1} R[g]\,dA_g, \qquad \Delta S_n^{\mathrm{rec,(2)}}(p_0; p_1) = \frac{K_n}{4}\left(\int_{\mathcal{D}(p_0;C_{0^+})} + \int_{\mathcal{D}(p_1;C_{0^+})}\right)R[g]\,dA_g.
```
- **接触极点速度恒等约化与厄米/反厄米解耦**：在初面重合奇点 $`y = x_0 + z`$ 处，将 $`\partial_t X^+ = v J_+`$、$`\partial_t X^- = -\bar{v} J_-`$ 代入协变法向通量算符，分子分母中的局部波速 $`v(t_0,x_0)`$ 与 $`\bar{v}(t_0,x_0)`$ 在积分前**恒等约化**：
```math
\sqrt{\gamma_{C_0}}\,n^\mu\partial_\mu X^\pm\Big|_{p_0} = \frac{\pm 2v_\pm J_\pm + (\bar{v}-v)J_\pm}{v+\bar{v}} = \pm J_\pm.
```
洛伦兹极点积分在 $`\epsilon_{01}\to 0^+`$ 下精确给出 $`-i\pi K_n`$，证明曲率对反厄米换位子虚部**零重整化**（$`\mathrm{Im}\,\Delta S_n^{\mathrm{rec}} \equiv 0`$），全部 Weyl 反常曲率纯粹驻留于对称通道（对应沿 $`\partial\mathcal{D}_1`$ 的洛伦兹 Gauss–Bonnet 快度绕数）。Stage I 在 50 位 `mpmath` 精度下对 4 套背景协议（平直非均匀坐标、精确常曲率 $`\mathrm{dS}_2/\mathrm{AdS}_2`$、非对称速度包络、非可积动力学背景）、6 个温度（$`\beta \in [0.05, 2.0]`$）共 11,520 组构型完成双独立路径交叉核验，最大重构残差偏差为 $`4.91 \times 10^{-25}`$（外推至 $`\epsilon_{01}=0`$ 达 $`10^{-48}`$）。

### 发现 3（空间圆周拓扑与大 $`c`$ 全息）：分片 Stokes 相变折痕边界势定理与复副本干涉零点
- **空间圆周 $`S^1_L`$ 上的双鞍点竞争**：当 $`x \sim x + L`$ 且处于高温解禁闭相 $`\beta < L`$ 时，升腾特征坐标满足 $`X^\pm(t,x+L) = X^\pm(t,x) + L`$。大 $`c`$ 全息两点扭曲块按 $`\min\mathrm{Re}\,S`$ 在直连分支 $`S_{\mathrm{dir}}`$ 与互补视界缠绕分支 $`S_{\mathrm{wrap}}`$（将 $`\Delta X^\pm \pm i\epsilon_{01} \mapsto L - \Delta X^\pm \mp i\epsilon_{01}`$ 并附加 Bekenstein–Hawking 热熵 $`S_{\mathrm{BH}} = \frac{\pi c L}{3\beta}`$）之间切换。
- **分片 Stokes 相变折痕边界势定理**：因两支鞍点共享完全相同的端点 Weyl 因子 $`\sigma(p_i)`$ 与紫外截断 $`a_i`$，鞍点差 $`\delta S \equiv S_{\mathrm{wrap}} - S_{\mathrm{dir}} = D(u,v) + i J(u,v)`$ 保持手征可分：$`D(u,v) = f(u) + g(v)`$，$`(u,v) \equiv (X^+, X^-)`$。当正则切换缝 $`\gamma_{\mathrm{PT}} = \{D(u,v)=0\}`$ 横穿因果菱形 $`\mathcal{D}_1`$ 时，利用外微分 1-形式 $`\omega[\delta S] = d\mathcal{P}`$ 与相变缝切向恒等式 $`d(f+g)|_{\gamma_{\mathrm{PT}}} = 0`$，分布跳变沿任意弯曲相变缝的线积分**精确积分为初等边界势差**：
```math
\Delta S_{\mathrm{holo}}^{\mathrm{rec,(1)}} = \frac{c}{24}\int_{\mathcal{D}_1} R[g]\,dA_g + \mathcal{I}_{\mathrm{crease}}\bigl[\gamma_{\mathrm{PT}}\cap\mathcal{D}_1\bigr], \qquad \mathrm{Re}\,\mathcal{I}_{\mathrm{crease}} = \int_{\mathcal{D}_1}\delta(D)\,f'(u)g'(v)\,du\,dv = \left[\frac{f(u) - g(v)}{2}\right]_{P_{\mathrm{in}}}^{P_{\mathrm{out}}},
```
（当 $`J \neq 0`$ 时包含跨越 $`\partial\mathcal{D}_1`$ 的精确边界脉冲权重，见主文 End Matter 式 (15)）。
  - **内部共形扰动免疫性实证**：在固定边界处为零的内部局部凸起 $`\delta\rho(t,x)`$ 扰动下，曲率项改变而折痕项保持不变，55–235 位高精度检验残差为 $`3.08 \times 10^{-58}`$！
- **有限 $`N_c`$ 激波平滑与异相位副本相消干涉零点**：当两竞争鞍点虚部相同时，有限 $`N_c`$ 软极小 $`-N_c^{-1}\ln(e^{-N_c S_{\mathrm{I}}} + e^{-N_c S_{\mathrm{II}}})`$ 将尖锐折痕平滑为厚度 $`\mathcal{O}(N_c^{-1})`$ 的 $`\frac{N_c}{4}\operatorname{sech}^2(N_c D/2)`$ 激波层（顶点恰落在相变缝上时满足普适渐近常数 $`N_c|\Delta_{N_c}-\Delta_\infty| \to \ln 2`$）；但当两鞍点因果相位不同（如类时直连 $`J = -\pi/6`$ 竞争类空缠绕 $`J = 0`$）时，未投影复副本和在 $`D=0`$ 上只要满足 $`N_c J \equiv \pi \pmod{2\pi}`$（即 $`N_c \equiv 6 \pmod{12}`$）就会遭遇**精确相消干涉零点**，产生对数支点奇异性。
- **周期圆柱四类全局同调鞍点与四点虚部坍缩**：圆周双区间全息 RT 曲面由四类非交叉全局同调类竞争（含正反视界绕数精确抵消为零视界惩罚的外间隙连通鞍点 H，见 Ben-Ami–Carmi–Sonnenschein `1409.6305`）；高温双区间跨越临界时刻 $`t_* \simeq 1.5725`$ 从连通 $`t`$ 道（$`14|23`$）切换至非连通 $`s`$ 道（$`12|34`$）时，不仅产生 $`\mathcal{O}(c/\beta)`$ 实部斜率折痕，更使因果虚部从 $`-\pi c/3`$ 瞬间坍缩至 $`0`$。

### 发现 4（跨切片双区间 CFT 二分性）：不等时打破 $`\eta_{\mathrm{Lut}} = 1`$ 自对偶玻色—费米简并与时空互信息几何恢复
- **四点外尔协变分解**：对于 $`A_0 = [x_{0L}, x_{0R}] \subset C_0`$（端点 $`p_1, p_2`$）与 $`A_1 = [x_{1L}, x_{1R}] \subset C_1`$（端点 $`p_3, p_4`$），定义调节热弦长 $`s_{jk}^\pm = \frac{\beta}{\pi}\sinh[\frac{\pi}{\beta}(X_j^\pm - X_k^\pm + i\sigma_{jk}^\pm\epsilon_{01})]`$ 与独立洛伦兹手征交比 $`\eta^\pm = (s_{21}^\pm s_{43}^\pm)/(s_{31}^\pm s_{42}^\pm)`$，四点协变熵分解为单区间边缘熵减去紫外有限且严格外尔不变的时空互信息 $`I_n(A_0 : A_1) = (n-1)^{-1}\operatorname{Log}\mathcal{G}_n(\eta^+, \eta^-)`$：
```math
S_n^{\mathrm{4pt,cov}}(A_0 \cup A_1) = S_n^{\mathrm{cov}}(A_0) + S_n^{\mathrm{cov}}(A_1) - I_n(\eta^+, \eta^-), \qquad \Delta S_n^{\mathrm{4pt,rec,(1)}}(p_4; C_0) = \frac{K_n}{4}\int_{\mathcal{D}_4} R[g]\,dA_g + \Delta_\times^{(n)},
```
其中 $`\Delta_\times^{(n)} = -\frac{1}{n-1}\int_{\mathcal{D}_4} du\,dv\,\partial_u\partial_v\operatorname{Log}\mathcal{G}_n(\eta^+(u), \eta^-(v))`$ 完全独立于共形因子 $`\rho(t,x)`$。
- **自由狄拉克费米子 vs 紧致化玻色子的鲜明二分性**：
  1. **$`c=1`$ 自由无质量狄拉克费米子**：$`\mathcal{G}_n^{\mathrm{Dirac}}(\eta^+, \eta^-) = [(1-\eta^+)(1-\eta^-)]^{-2h_n}`$ 对一切 $`n`$ 手征因子化，故 $`\Delta_\times^{(n),\mathrm{Dirac}} \equiv 0`$（数值残差 $`\le 1.32 \times 10^{-50}`$），且虚部形成精确量子化光锥台阶 $`\mathrm{Im}\,S_n^{\mathrm{4pt}}/(\pi K_n) = T_{31}+T_{42}-T_{41}-T_{32} \in \{0, \pm 1, +2\}`$。
  2. **$`c=1`$ 紧致化自由玻色子（$`n=2`$）**：双副本环面配分函数给出左右手征维数的正定连通协方差（严格满足 T 对偶 $`\eta_{\mathrm{Lut}} \leftrightarrow \eta_{\mathrm{Lut}}^{-1}`$，数值对拍残差 $`1.17 \times 10^{-59}`$）：
```math
\frac{\partial^2\ln\mathcal{G}_2(\eta^+, \eta^-; \eta_{\mathrm{Lut}})}{\partial\eta^+\,\partial\eta^-} = \frac{\pi^4\,\operatorname{Cov}_{(q_+, q_-)}(p_L^2, p_R^2)}{16\,\eta^+(1-\eta^+)\eta^-(1-\eta^-)K(\eta^+)^2 K(\eta^-)^2} > 0 \qquad (\forall\,\eta_{\mathrm{Lut}} > 0).
```
  3. **自对偶半径 $`\eta_{\mathrm{Lut}} = 1`$ 的非对角闭式定律与破简并效应**：记 $`\mathcal{G}_2(\eta^+,\eta^-;1) = [(1-\eta^+)(1-\eta^-)]^{-1/8}\mathcal{F}_2(\eta^+,\eta^-;1)`$，通过晶格奇偶拆分与 Jacobi $`\theta`$ 倍角恒等式严格导出：
```math
\mathcal{F}_2(\eta^+, \eta^-; 1) = \cos\!\left(\frac{\arcsin\sqrt{\eta^+} - \arcsin\sqrt{\eta^-}}{2}\right), \qquad \frac{\partial^2\ln\mathcal{F}_2(\eta^+, \eta^-; 1)}{\partial\eta^+\,\partial\eta^-} = \frac{\bigl[\eta^+(1-\eta^+)\eta^-(1-\eta^-)\bigr]^{-1/2}}{16\,\mathcal{F}_2(\eta^+, \eta^-; 1)^2}.
```
在**任意单时刻等时切片**上（$`\eta^+ = \eta^- = x`$），恒有 $`\mathcal{F}_2(x,x;1) = 1`$，导致自对偶玻色子与自由狄拉克费米子的等时双区间 $`n=2`$ 雷尼熵**完全重合**（Headrick–Lawrence–Roberts `1209.2428` 经典结论）；然而**跨不等时切片**时 $`\eta^+`$ 与 $`\eta^-`$ 独立演化，对角线上混合导数 $`\partial_{\eta^+}\partial_{\eta^-}\ln\mathcal{F}_2|_{\eta^+=\eta^-=x} = [16x(1-x)]^{-1} \neq 0`$ 激活非零外尔不变信号 $`\Delta_\times^{(2)}(1) \neq 0`$（在 $`\rho_{\mathrm{amp}} \in \{0, 1, 2.5\}`$ 三组共形振幅下数值一致至 $`2.61 \times 10^{-59}`$），无需升至 $`n \ge 3`$ 即可在 $`n=2`$ 直接区分两类理论！
- **时空互信息普适曲率恢复**：由 $`S_n^{\mathrm{4pt,cov}} + I_n = S_n^{\mathrm{cov}}(A_0) + S_n^{\mathrm{cov}}(A_1)`$，对补偿组合做柯西重构即同步消去 $`\Delta_\times^{(n)}`$ 与区间间 $`s \leftrightarrow t`$ 相变折痕，使全息、自由费米子与紧致玻色子全部坍缩回纯标量曲率积分（在圆周晚期若单区间 $`A_1`$ 自身跨越单区间 BTZ 阈值，则精确分离出单区间边缘折痕 $`\mathcal{I}_{\mathrm{marginal}}[S(A_1)]`$）。

---

## 三、技术复现指南与环境要求

- **Mathematica 符号证明环境**：Wolfram 14.3（`/usr/local/bin/wolframscript`），运行 `code_mathematica/` 下两个脚本：
  - `derive_quench_stdm_ZYX_261216.wl`（Stage I：64/64 项符号恒等式检验通过）；
  - `derive_circle_4pt_ZYX_261216.wl`（Stage II：77/77 项符号恒等式检验通过）。
- **Python 科研与动画环境**：Python 3.14+，依赖 `numpy`、`scipy`、`sympy`、`mpmath`（`dps = 50–235`）、`matplotlib`、`Pillow`（渲染动画另需 `libcairo`、`xelatex`、`gs`、`edge-tts` 与 `ffmpeg`）。`code_python/` 中跨模块导入已全部同步适配 `_ZYX_261216` 后缀，直接对应归档文件名。
- **PRL 手稿、补充材料与投稿信独立编译**（已在干净目录验证 0 报错编译通过）：
  ```bash
  cd ZYX/manuscript_prl
  pdflatex stdm-curvature-prl-letter_ZYX_261216.tex
  bibtex stdm-curvature-prl-letter_ZYX_261216
  pdflatex stdm-curvature-prl-letter_ZYX_261216.tex
  pdflatex stdm-curvature-prl-letter_ZYX_261216.tex

  pdflatex supplemental_ZYX_261216.tex
  bibtex supplemental_ZYX_261216
  pdflatex supplemental_ZYX_261216.tex
  pdflatex supplemental_ZYX_261216.tex

  pdflatex cover-letter_ZYX_261216.tex
  ```

---

## 四、本目录（`ZYX/`）文件导航

| 路径 | 类别 | 核心内容 |
|---|---|---|
| `README_HUMAN_ZYX_261216.md` | 导读 | 本文件：面向人类读者的故事脉络、四大核心定理/发现与技术复现说明 |
| `CHANGELOG_ZYX_261216.md` | 更新日志 | 全量文件清单、文件大小、SHA-256 摘要与日后更新登记模板 |
| `manuscript_prl/` | PRL 手稿包 | 匿名占位版 PRL 主文（含 End Matter）、独立 S 编号补充材料、PRL 投稿信（全部 `.tex` 与编译 `.pdf`）、`biblio_ZYX_261216.bib` 及 2 幅出版级通栏矢量 PDF 原图 |
| `code_mathematica/` | 符号证明 | Stage I Beltrami–Weyl 曲率/极点约化证明（`derive_quench_stdm`）与 Stage II 分片 Stokes 折痕势/自对偶玻色子环面恒等式证明（`derive_circle_4pt`） |
| `code_python/` | 数值与动画 | 14 个 Python 脚本：Stage I 弯曲特征线与 11,520 点柯西滤波对拍、Stage II 圆周 BTZ 折痕/全局同调/狄拉克费米子/紧致玻色子 55–235 位高精度验证、PRL 矢量图生成以及 1080p 3Blue1Brown 语音动画渲染器 |
| `animation/` | 科普讲解动画 | 1080p 30fps 中文神经语音讲解 MP4（5 分 26 秒，逐句同步字幕 + 真实计算数据与彩色 LaTeX 驱动） |
| `verification_summaries/` | 科研档案 | Stage I 与 Stage II 全套文献查新报告（`00_LIT_SURVEY`）、研究方案书（`01_SPEC_PLAN`）、独立审稿核验清单（`02_AUDIT_CHECKLIST`）、交付报告（`03_DELIVERY_REPORT`）以及机器可读全量检验数据集 `results_*.json` / `symbolic_*.json` |
