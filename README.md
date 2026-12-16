# STDM and Curved Space

> **弯曲时空高温淬火下的时空密度矩阵（STDM）、Weyl 反常曲率蒸馏与多区间 CFT 二分性**
> *Distilling Spacetime Curvature from High-Temperature Quenches via Spacetime Density Matrices*

欢迎来到 `STDM-and-Curved-Space` 科研工作区。本仓库记录了我们将 **实时间时空密度矩阵**（Spacetime Density Matrix, STDM，彻底摆脱全局欧氏解析延拓）、**二维共形场论高温非均匀/弯曲度规全局淬火**（Beltrami–Weyl 弯曲背景）与 **因果菱形柯西重构、全息 BTZ 相变折痕及跨切片多区间算符谱分辨** 打通的完整理论推导、50–235 位高精度数值验算、APS PRL 论文手稿（含 End Matter、Supplemental Material 与 Cover Letter）以及 3Blue1Brown 风格中文语音讲解动画。

---

## 快速入口

- 📖 **面向人类读者的完整中文导读（故事脉络 + 全部技术细节）**：[ZYX/README_HUMAN_ZYX_261216.md](./ZYX/README_HUMAN_ZYX_261216.md)
- 📋 **文件更新日志与全量目录清单（方便日后追踪每次改动）**：[ZYX/CHANGELOG_ZYX_261216.md](./ZYX/CHANGELOG_ZYX_261216.md)
- 📄 **PRL 论文手稿（PDF / LaTeX / 补充材料 / 投稿信）**：[ZYX/manuscript_prl/stdm-curvature-prl-letter_ZYX_261216.pdf](./ZYX/manuscript_prl/stdm-curvature-prl-letter_ZYX_261216.pdf) · [LaTeX 源码](./ZYX/manuscript_prl/stdm-curvature-prl-letter_ZYX_261216.tex) · [Supplemental Material (PDF)](./ZYX/manuscript_prl/supplemental_ZYX_261216.pdf) · [Cover Letter (PDF)](./ZYX/manuscript_prl/cover-letter_ZYX_261216.pdf)
- 🎬 **3Blue1Brown 风格中文语音讲解动画（1080p MP4, 5分26秒）**：[ZYX/animation/stdm_curved_space_explainer_ZYX_261216.mp4](./ZYX/animation/stdm_curved_space_explainer_ZYX_261216.mp4)

---

## 一分钟看懂这项工作的核心故事

在高温多体量子系统或远平衡驱动 CFT 中，经典热涨落激发出海量的 $`\mathcal{O}(\beta^{-1})`$ 弹道准粒子流，将微弱的 $`\mathcal{O}(\beta^{0})`$ 量子几何效应彻底淹没；与此同时，一般的含时弯曲洛伦兹流形根本不存在全局欧氏截面，使得依赖欧氏关联函数解析延拓的传统“类时纠缠熵”失去内禀定义。本工作利用纯实时间 Schwinger–Keldysh 演化的时空密度矩阵 $`T_{A_0 A_1}`$，将平直时空的因果柯西求和律反演并推广为**非平衡弯曲几何与多体算符内容的精密滤镜**：

```math
t \le 0 \;(\text{flat thermal }\rho_0 \propto e^{-\beta H_0}) \;\xrightarrow[ds^2 = e^{2\rho}(dx + v\,dt)(dx - \bar{v}\,dt)]{t = 0^+\text{ curved quench}}\; T_{A_0 A_1} \;\xrightarrow[\Box_g\text{ Cauchy filter on }\mathcal{D}_1]{\text{annihilates }\mathcal{O}(\beta^{-1})\text{ flow}}\; \frac{c}{48}\!\left(1+\frac{1}{n}\right)\!\int_{\mathcal{D}_1} R[g]\,dA_g
```

四个打破传统直觉的非平庸结论：
1. **速度包络内禀曲率与完美高温滤波定理**：即便共形因子 $`\rho(t,x) = 0`$（纯粹空间非均匀哈密顿量速度包络淬火），Beltrami–Weyl 度规也携带真实的内禀里奇标量曲率 $`R_{\rho=0} = \frac{2}{N_0}[-\partial_t Z + \partial_x(\beta^x Z) - \partial_x^2 N_0]`$（静态对称时 $`R = -2v''/v`$）。作用含局域移位矢量倾斜项 $`\frac{2\partial_t + (\bar{v}-v)\partial_y}{v+\bar{v}}`$ 的协变因果菱形柯西泛函后，一切 $`\mathcal{O}(\beta^{-1})`$ 弹道热流、坐标雅可比伪影、紫外固有截断 $`a_i`$ 与因果虚部相位 $`-i\pi K_n`$（初面接触极点处局部速度 $`v, \bar{v}`$ 恒等约化）在**任意温度**下精确对消，唯一蒸馏出量子 Weyl 迹反常注入的积分标量曲率 $`\frac{c}{48}(1+n^{-1})\int_{\mathcal{D}_1} R[g]\,dA_g`$。
2. **圆周 BTZ 全息相变折痕的分片 Stokes 边界势定理**：在高温空间圆周 $`S^1_L`$（$`\beta < L`$）或多区间全息 CFT 中，当直连与视界缠绕 RT 测地线的切换缝 $`\gamma_{\mathrm{PT}} = \{D(u,v)=0\}`$（$`D = f(u)+g(v)`$）横穿因果菱形时，手征可分性在相变缝上分布破缺，产生精确闭式折痕势 $`\mathrm{Re}\,\mathcal{I}_{\mathrm{crease}} = [\frac{f(u)-g(v)}{2}]_{P_{\mathrm{in}}}^{P_{\mathrm{out}}}`$——仅由菱形边界入点与出点决定，对菱形内部任意共形形变 $`\rho(t,x)`$ 严格免疫；且当两鞍点携带不同因果虚部（如 $`J = -\pi/6`$）时，未投影复副本求和在 $`N_c \equiv 6 \pmod{12}`$ 处出现相消干涉零点。
3. **不等时时空密度矩阵打破 $`c=1`$ 自对偶玻色—费米简并**：跨切片双有限区间四点重构残差分离出外尔不变的手征交比耦合源 $`\Delta_\times^{(n)}`$: 自由无质量狄拉克费米子满足 $`\Delta_\times^{(n),\mathrm{Dirac}} \equiv 0`$，而紧致化自由玻色子（$`n=2`$）因双副本环面动量—绕数协方差满足 $`\partial_{\eta^+}\partial_{\eta^-}\ln\mathcal{G}_2 \propto \operatorname{Cov}(p_L^2, p_R^2) > 0`$（$`\forall\,\eta_{\mathrm{Lut}} > 0`$）。在 $`SU(2)_1`$ 自对偶半径 $`\eta_{\mathrm{Lut}} = 1`$ 处，我们导出闭式律 $`\mathcal{F}_2(\eta^+,\eta^-;1) = \cos[\frac{1}{2}(\arcsin\sqrt{\eta^+}-\arcsin\sqrt{\eta^-})]`$——它在任意单时刻等时切片（$`\eta^+ = \eta^-`$）上恒为 $`1`$（二阶双区间雷尼熵与自由费米子完全不可区分），但跨不等时切片独立演化左右交比立刻激活 $`\partial_{\eta^+}\partial_{\eta^-}\ln\mathcal{F}_2|_{\eta^+=\eta^-=x} = [16x(1-x)]^{-1} \neq 0`$，一举分辨两类 $`c=1`$ CFT！
4. **时空互信息普适几何恢复协议**：将四点时空熵与重构后的时空互信息 $`I_n(A_0 : A_1)`$ 相加，可同步精确消除四点交比耦合 $`\Delta_\times^{(n)}`$ 与区间间 $`s \leftrightarrow t`$ 全息相变折痕，使全息大 $`c`$ 理论、自由狄拉克费米子与紧致化玻色子跨越 5 个数量级坍缩回同一条普适外尔反常曲率直线（圆周晚期若单区间自身越过 BTZ 阈值，则仅保留单区间边缘折痕）。

---

## 目录结构

```text
STDM-and-Curved-Space/
├── README.md                                           # 本仓库首页概览
└── ZYX/                                                # 所有归档文件统一带 _ZYX_yymmdd 后缀
    ├── README_HUMAN_ZYX_261216.md                      # 面向人类读者的详尽中文导读与技术说明
    ├── CHANGELOG_ZYX_261216.md                         # 文件更新日志与后续更新登记模板
    ├── manuscript_prl/                                 # PRL 论文 LaTeX 源码、End Matter、补充材料、投稿信、编译 PDF、BibTeX 与双栏矢量图
    ├── code_mathematica/                               # Mathematica (.wl) Wolfram 14.3 符号证明脚本（141/141 项恒等检验通过）
    ├── code_python/                                    # Python (.py) 50–235 位 mpmath 高精度验证、绘图与 3Blue1Brown 动画渲染脚本
    ├── animation/                                      # 1080p 3Blue1Brown 风格中文配音讲解动画 (.mp4)
    └── verification_summaries/                         # 两阶段文献查新、方案书、独立审稿清单、交付报告与机器可读 results/symbolic JSON
```
