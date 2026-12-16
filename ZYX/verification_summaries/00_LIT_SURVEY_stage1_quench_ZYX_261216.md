# 曲时空二维 CFT 中的时空密度矩阵与曲率效应

**阶段 ⓪ 查新 · 2026-12-16 · `stdm_curved_2dcft`**

- [ ] 🔴 撞车预警
- [x] 🟡 部分重叠
- [ ] 🟢 高新颖度

**结论**　给定两张 Cauchy 面之间的幺正演化，Guo 的时空密度矩阵（STDM）定义已可使用。两时 Schwinger–Keldysh（SK）复本、曲背景类时熵的实部、欧氏分歧覆盖的 Weyl 变换、黑洞外短距离曲率项均有先例。此次未找到同时从 **Guo 有序约化矩、二维场论的弯曲背景、固定固有尺度** 出发，分离局域 $R$、态与截断贡献并保留复相位的论文。单独给平面 twist 两点函数乘端点因子，增量很小。

**快速抽查**　[两时核 (9)](../../data/stdm_curved_2dcft/papers/2508.20397/spacetime_DM.tex#L136) 136–148 → [复本矩 (9)](../../data/stdm_curved_2dcft/papers/2512.19955/v4_arxiv.tex#L382) 382–396 → [Weyl 变换 (3.62–63)](../../data/stdm_curved_2dcft/papers/2508.18350/Draft_Virasoro_CFT_V2.tex#L964) 964–974 → [曲率约定 (A.9–10)](../../data/stdm_curved_2dcft/papers/2612.12873/Manuscript-submission.tex#L2234) 2234–2248。相位以 [2611.25634 (4.2) 后无编号式](../../data/stdm_curved_2dcft/papers/2611.25634/STDM_complexity_arXiv.tex#L1135) 1135–1144 交叉检查。

**建议问题**　在共形真空中，Guo–He–Zhang 的类时熵重建公式能否在曲背景上成立？用双切片矩的协变短距离展开，判别重建残差中是否存在可独立识别的 $R$ 项。允许结果为零或依赖方案。只作查新，未开始推导或数值计算。

## 1. 检索范围与检索式

- 三轮 `lit_scout.py` 按 `hep-th, gr-qc, quant-ph, cond-mat*` 搜索。依次为 Guo 的观测量、Zhang 的曲背景方法、其他作者的类时熵和相邻构造。INSPIRE 命中 6、5、17 条，合并 arXiv 后各返回 8、11、39 条，无接口警告。三轮去重为 [54 条原始记录](../../data/stdm_curved_2dcft/queries/scout_merged.json)，补入和校正核心文献后为 [70 条候选](../../data/stdm_curved_2dcft/literature_candidates.json)。宽检索有同名及无关结果。
- 不限分类复核 [Guo 1261668](https://inspirehep.net/authors/1261668) 的 44 条和 [Zhang 1778858](https://inspirehep.net/authors/1778858) 的 11 条记录，按署名、合作者与领域去歧义。另查 Wuzhong 拼写、摘要、[MAP](../../data/stdm_curved_2dcft/queries/cites_map.json)、[Guo](../../data/stdm_curved_2dcft/queries/cites_guo.json)、[淬火论文](../../data/stdm_curved_2dcft/queries/cites_cft.json) 的施引文献（79、20、10 条，有交集）及其他[引文链](../../data/stdm_curved_2dcft/queries/cites_early.json)。补搜 `Weyl / Liouville / FLRW / Ricci / Riemann normal / geodesic / sum rule / pseudo-density / superdensity`。结论限于可检出的公开版本。
- [检索快照](../../data/stdm_curved_2dcft/queries/)保留各查询和返回元数据。[22 篇源码索引](../../data/stdm_curved_2dcft/source_index.json)含版本、路径、SHA-256、PDF 和 INSPIRE ID。下表链接直达本地 `data/stdm_curved_2dcft/papers/<ID>/<文件名>`，旧 ID 的斜杠换为下划线。年份按 arXiv 首投，引用数为当日 INSPIRE 快照，0 表示库中计数为零。公式按对应 arXiv PDF 核号，**不套用 HTML 自动编号**。例如 2611.25634 第 11 行、2607.21030 第 57 行启用了 `showonlyrefs`。

<details>
<summary>实际检索与三篇主文的下载命令</summary>

```sh
py=/Users/yuxuanzhang/Desktop/CodexNote/.venv/bin/python
scout=/Users/yuxuanzhang/.agents/skills/theo-phys-codex-flow/scripts/lit_scout.py
root=/Users/yuxuanzhang/Desktop/STDM-curved-space
slug=stdm_curved_2dcft
"$py" "$scout" search --query 'a Guo, Wu-Zhong and (t spacetime or t space-time or t timelike or abs "spacetime density" or abs "spacetime entanglement")' --arxiv-query 'Guo spacetime density matrix' --workspace "$root" --slug "$slug" --limit 40
"$py" "$scout" search --query 'a Zhang, Yu-Xuan and (t curved or t CFT or t entanglement or abs "curved spacetime" or a Guo, Wu-Zhong)' --arxiv-query 'Zhang curved CFT' --workspace "$root" --slug "$slug" --limit 40
"$py" "$scout" search --query 't "spacetime density" or t "space-time density" or ((abs "timelike entanglement" or abs "pseudo-density matrix" or abs superdensity or abs "spacetime entanglement") and (abs curvature or abs curved or abs Weyl or abs "de Sitter" or abs black-hole))' --arxiv-query 'spacetime density matrix curved' --workspace "$root" --slug "$slug" --limit 60
for id in 2508.20397 2512.19955 2612.12873; do
  "$py" "$scout" fetch-tex --arxiv "$id" --workspace "$root" --slug "$slug"
done
```

另从 arXiv 的 `/src/<ID>` 解包其余 19 篇 TeX。补查使用同一工具的 `query_inspire` 及 INSPIRE 单篇记录，具体检索式见各 JSON 的 `query`。手动抽查示例为 `nl -ba data/stdm_curved_2dcft/papers/2512.19955/v4_arxiv.tex | sed -n '382,396p'`。

</details>

## 2. 核心工作对照表

### 2.1 两时算符的来源、Guo 的五篇直接工作、一篇全息应用与两篇前置工作

| 文献与 arXiv 版本 | INSPIRE TeX key · 引用数 | 已有结果、对象及适用范围 | 本地 TeX 与行号 |
|---|---|---|---|
| Milekhin–Adamska–Preskill [2502.12240v2](https://arxiv.org/pdf/2502.12240v2) | [`Milekhin:2025ycm`](https://inspirehep.net/literature/2890962) · 79 | (4–5, 9, 11) Wightman 定义和逆序，(12–17) 割线延拓、边缘态、矩界。(40–42) 平面双区间二阶矩化到环面。先于 Guo 的两时构造。 | [v2.tex](../../data/stdm_curved_2dcft/papers/2502.12240/v2.tex) 338–350, 374–389, 394–405, 455–472, 763–778 |
| Gong–Guo–Xu [2508.05158v1](https://arxiv.org/pdf/2508.05158v1) | [`Gong:2025pnu`](https://inspirehep.net/literature/2958283) · 20 | (3, 9–11) 两区 SK 核，(14–19) 半直线两点与多端点关联函数。讨论复极值面、部分转置与负性。在所考察全息真空及热态构型中，(111) 得 $S_R=2E_W$（引力领先阶），一般非厄米纯化仍有歧义。 | [Timelike_measure_arxiv.tex](../../data/stdm_curved_2dcft/papers/2508.05158/Timelike_measure_arxiv.tex) 537–542, 663–674, 682–688, 701–711, 718–734, 770–783, 1596–1617 |
| Guo [2508.20397v1](https://arxiv.org/pdf/2508.20397v1) | [`Guo:2025dtq`](https://inspirehep.net/literature/2964597) · 20 | (3–5, 9–13, 19–21) 全切片算符、逆序和 SK，(22–26, 34–39) 多时与约化。(48, 65–67, 89–91) 演化和矩。一般量子系统，未指定二维弯曲度规。 | [spacetime_DM.tex](../../data/stdm_curved_2dcft/papers/2508.20397/spacetime_DM.tex) 100–116, 136–148, 155–165, 184–203, 245–264, 312–328, 332–341, 409–413, 524–529, 546–555, 686–712 |
| Guo–He–Liu [2512.19955v3](https://arxiv.org/pdf/2512.19955v3) | [`Liu:2025ctb`](https://inspirehep.net/literature/3095338) · 10 | (3–10) 平直线、相反半线的 SK 与 twist。(12, 23) 边界态全局淬火，(50–53) 有理 CFT 局域淬火，(55–59, 66) 检验简化和规则。含时的是态。 | [v4_arxiv.tex](../../data/stdm_curved_2dcft/papers/2512.19955/v4_arxiv.tex) 285–304, 308–315, 330–338, 353–365, 382–395, 404–416, 447–455, 744–767, 1435–1454, 1458–1478, 1570–1574, 1680–1688 |
| Wang–Guo [2609.10967v2](https://arxiv.org/pdf/2609.10967v2) | [`Wang:2026hxj`](https://inspirehep.net/literature/3202405) · 1 | (1–6) 圆上两段四点，条带端接边界两点。(10–14, S34–S35) 实标量高斯谱、整数矩与熵为实数的时间窗。另与有质量形状因子比较，检验模与相位。 | [Timelike_EE_Lattice.tex](../../data/stdm_curved_2dcft/papers/2609.10967/Timelike_EE_Lattice.tex) 137–154, 158–173, 224–240, 245–257, 346–365, 449–465, 539–559, 565–577, 1161–1187, 1926–1941 |
| Guo [2611.25634v1](https://arxiv.org/pdf/2611.25634v1) | [`Guo:2026qsc`](https://inspirehep.net/literature/3231308) · 0 | (2.2, 2.4–2.5) 分量与同向循环，(3.2, 4.2) 缺陷回返振幅与半线相位。另有有限区间 Dirac、三维平面切口。文中所称熵的曲率指时间二阶导数。 | [STDM_complexity_arXiv.tex](../../data/stdm_curved_2dcft/papers/2611.25634/STDM_complexity_arXiv.tex) 235–255, 275–298, 300–322, 403–422, 822–838, 887–894, 1112–1124, 1125–1144 |
| Guo，全息应用 [2607.21030v2](https://arxiv.org/pdf/2607.21030v2) | [`Guo:2026vkl`](https://inspirehep.net/literature/3182787) · 5 | p.3 两个无编号式写出 $S_n$ 和 $Z[\mathcal B_n]$。式 (1) 是 KSW 度规容许条件。在指定复曲面族中筛选轮廓，未计算边界 $R$。 | [KSW_Complex.tex](../../data/stdm_curved_2dcft/papers/2607.21030/KSW_Complex.tex) 121–127, 138–142, 168–175 |
| Guo–He–Zhang [2402.00268v2](https://arxiv.org/pdf/2402.00268v2) | [`Guo:2024lrr`](https://inspirehep.net/literature/2753931) · 39 | (2–4) 平面真空相位，(8, 18) 从等时熵、两端一阶和混合时间导数重建，(19–20) 热态。§V (33–34) 用 OPE 说明一般态限制。v2 追述 STDM。 | [relation_PRD.tex](../../data/stdm_curved_2dcft/papers/2402.00268/relation_PRD.tex) 478, 510–535, 579–589, 703–712, 735–745, 919–937 |
| Guo–Xu [2410.22684v2](https://arxiv.org/pdf/2410.22684v2) | [`Xu:2024yvf`](https://inspirehep.net/literature/2843857) · 34 | (5–7) 正反时间序，(51) 归一化 twist 时间导数对易子接触项，(60–62) 标量 OPE 的非整数权可增加态依赖相位。 | [v7.tex](../../data/stdm_curved_2dcft/papers/2410.22684/v7.tex) 155–166, 170–180, 470–476, 556–569 |

**归属边界**　Milekhin、Adamska 与 Preskill（MAP）在 Guo 系列之前给出了此处采用的两时有序构造。Guo 系列系统化了全切片、多时约化、场论缝合及应用。另见 [Fullwood 2611.40134](https://arxiv.org/abs/2611.40134) 对量子信道与 Kirkwood–Dirac 态的伴随关系。Guo 的 [2502.16774](https://arxiv.org/abs/2502.16774)、[2505.09878](https://arxiv.org/abs/2505.09878) 侧重视界内外重建，[2406.06961](https://arxiv.org/abs/2406.06961) 讨论广义热场双态，[2608.05535](https://arxiv.org/abs/2608.05535) 讨论信息损失，均未计为物理曲背景上的 STDM 计算。

### 2.2 曲背景、反常与容易混淆的先例

| 文献与 arXiv 版本 | INSPIRE TeX key · 引用数 | 已有结果、对象及适用范围 | 本地 TeX 与行号 |
|---|---|---|---|
| Miyata–Nozaki–Zhang [2612.12873v1](https://arxiv.org/pdf/2612.12873v1) | [`Miyata:2026euo`](https://inspirehep.net/literature/3239816) · 0 | (2.1–2.2, 3.55–57) 周长 $L$ 的光滑 Floquet 驱动，热初态、高温区间熵和 Jacobian。附录 A 给曲圆柱、反常与初级场演化，观测量为单时约化态。 | [Manuscript-submission.tex](../../data/stdm_curved_2dcft/papers/2612.12873/Manuscript-submission.tex) 148–165, 935–949, 962–977, 980–988, 2147–2152, 2172–2183, 2185–2204, 2234–2251, 2252–2262, 2418–2430, 2462–2472, 2517–2534 |
| He–Sun–Zhao–Zhang [2110.07598v3](https://arxiv.org/pdf/2110.07598v3) | [`He:2021mst`](https://inspirehep.net/literature/1944959) · 80 | (9) 双侧永恒黑洞 Kruskal 真空的物质熵，$D\ge3$ 用 s 波近似，含翘曲因子及绝对值。求岛与视界位置，无复相位。 | [IslandinEternalBH_1015.tex](../../data/stdm_curved_2dcft/papers/2110.07598/IslandinEternalBH_1015.tex) 143–146, 174–179 |
| Reddy [2211.14893v1](https://arxiv.org/pdf/2211.14893v1) | [`Reddy:2022zgu`](https://inspirehep.net/literature/2601353) · 9 | (2.1–2.2) JT FLRW 中明确将共形真空端点公式用于类时区间，主动舍弃虚部。最接近的曲背景类时先例，未构造 Guo 复矩。 | [jhepexample.tex](../../data/stdm_curved_2dcft/papers/2211.14893/jhepexample.tex) 129–133, 142–150, 276–288 |
| Estienne–Lin [2501.19014v1](https://arxiv.org/pdf/2501.19014v1) | [`Estienne:2025uhh`](https://inspirehep.net/literature/2874487) · 3 | (1.1–1.2)、命题 6.3 证明闭欧氏曲面分歧覆盖的归一化比值在 Weyl 变换下的精确权重，含多分支点。未处理实时间折返。 | [QFT_short.tex](../../data/stdm_curved_2dcft/papers/2501.19014/QFT_short.tex) 341–353, 1539–1551 |
| Erdmenger–Kastikainen–Schuhmann [2508.18350v2](https://arxiv.org/pdf/2508.18350v2) | [`Erdmenger:2025chu`](https://inspirehep.net/literature/2964076) · 9 | (3.62–63, 3.69–71, 3.81) 由正规化 Liouville 作用量得到等时复本、测地截断变换和方案依赖。端点平移已有直接推导。 | [Draft_Virasoro_CFT_V2.tex](../../data/stdm_curved_2dcft/papers/2508.18350/Draft_Virasoro_CFT_V2.tex) 964–974, 997–1010, 1071–1077 |
| Ori–Hao [2609.21370v1](https://arxiv.org/pdf/2609.21370v1) | [`Ori:2026lyk`](https://inspirehep.net/literature/3205160) · 1 | (S20–S25) 全局 $\mathrm{dS}_2$ 上保留两端时间的物质熵，作岛计算输入。可检验常曲率下的实分支，未指定 Guo 次序。 | [main.tex](../../data/stdm_curved_2dcft/papers/2609.21370/main.tex) 496–505, 518–529 |
| Solodukhin [hep-th/0606205v3](https://arxiv.org/pdf/hep-th/0606205v3) | [`Solodukhin:2006xv`](https://inspirehep.net/literature/719814) · 77 | (4) 二维静态黑洞外小盒，单视界熵的 $c/6$ 括号内印作 $-R(x_+)L_{\rm inv}^2/36$。 | [EntPrep.tex](../../data/stdm_curved_2dcft/papers/hep-th_0606205/EntPrep.tex) 196–205, 211–225 |
| Solodukhin 综述 [1104.3712v1](https://arxiv.org/pdf/1104.3712v1) | [`Solodukhin:2011gn`](https://inspirehep.net/literature/896627) · 609 | (221) 同类视界几何下的小盒项印作 $+R(x_+)L_{\rm inv}^2/24$，(222) 给出 dS 例。两文系数不一致，仅说明显式曲率先例，不作双端点基准。 | [Entropy-review.tex](../../data/stdm_curved_2dcft/papers/1104.3712/Entropy-review.tex) 2388–2396, 2404–2409 |
| Harper 等 [2512.13800v2](https://arxiv.org/pdf/2512.13800v2) | [`Harper:2025lav`](https://inspirehep.net/literature/3093267) · 29 | (10–12) 两时非厄米矩阵与对易子，(A12) Liouville 项中的 $R$ 属覆盖曲面 $\Sigma$。须区分底流形与辅助几何。 | [NHpaper.tex](../../data/stdm_curved_2dcft/papers/2512.13800/NHpaper.tex) 452–468, 584–587, 1960–1969 |
| Bernamonti 等 [2607.14012v1](https://arxiv.org/pdf/2607.14012v1) | [`Bernamonti:2026pxo`](https://inspirehep.net/literature/3180782) · 9 | (2.11–14) 平直真空正序与反序的相反绕行，支持分支核验。研究复测地线的体对偶。 | [TemporalEntanglment.tex](../../data/stdm_curved_2dcft/papers/2607.14012/TemporalEntanglment.tex) 392–405, 410–426 |
| Lim–Parihar–Yoon [2610.23514v1](https://arxiv.org/pdf/2610.23514v1) | [`Lim:2026qps`](https://inspirehep.net/literature/3215956) · 0 | (2.1–3, 2.7–10) $c_L\ne c_R$ 时 twist 有自旋，引力反常引出方向依赖，与无手征不平衡时的迹反常有别。 | [HTEE-anomaly-complexified-arXiv-v1.tex](../../data/stdm_curved_2dcft/papers/2610.23514/HTEE-anomaly-complexified-arXiv-v1.tex) 192–198, 209–217, 236–249, 255–260 |
| Ladghami–Lobo–Ouali [2602.06833v1](https://arxiv.org/pdf/2602.06833v1) | [`Ladghami:2026hby`](https://inspirehep.net/literature/3117315) · 4 | (9–16) Schwarzschild 的欧氏 Kruskal 延拓得到周期性 $\sin^2(\kappa t/2)$。没有有序两切片矩。 | [main_final_grqc.tex](../../data/stdm_curved_2dcft/papers/2602.06833/main_final_grqc.tex) 176–192, 198–215 |
| Das–Phukon [2607.17874v1](https://arxiv.org/pdf/2607.17874v1) | [`Das:2026yrc`](https://inspirehep.net/literature/3181849) · 1 | (40–41) 蒸发 Schwarzschild–AdS，绝热近似用累积热相位 $\int\kappa\,dt$。未分离局域 $R$ 系数。 | [Manuscript_timelike.tex](../../data/stdm_curved_2dcft/papers/2607.17874/Manuscript_timelike.tex) 361–367, 371–384 |

**Zhang 署名核查**　[作者论文表](../../data/stdm_curved_2dcft/queries/author_zhang.json)中，近期曲背景方法最直接的是 2612.12873，另有较早的黑洞应用 2110.07598。与 Guo 合作的 2402.00268 提供平直重建基线。[2206.11818](https://arxiv.org/abs/2206.11818)、[2209.07308](https://arxiv.org/abs/2209.07308) 研究赝熵演化与实性，[2412.10735](https://arxiv.org/abs/2412.10735) 研究局域淬火下相对 Rényi 熵。未把相近题名或致谢中的姓名计作曲背景合著论文。

**同名对象**　[Pauli 测量赝密度矩阵](https://arxiv.org/abs/1302.2731) 是厄米的。[超密度算符](https://arxiv.org/abs/1711.03119) 在闭时路两支都开放算符槽，见 MAP 附录 A，`v2.tex` 1082–1098。[Sorkin 时空熵](https://arxiv.org/pdf/2109.05845#page=1) (1.1) 解受限二点核的广义谱问题。三者的矩不能直接当作这里的 $\operatorname{Tr}T^n$。[高曲率引力](https://arxiv.org/abs/2509.04181) 修改体作用量，亦须与二维底度规的本征曲率区分。

## 3. 立项必要性与精确增量

**建议有条件继续。** 原问题包含三个层次。给定两个 Cauchy 面间的幺正映射，Guo 的代数定义已经可用。欧氏真空、共同光滑 Weyl 变换下的复本比值也已有定理。尚需论证的是有序实时间割线在物理曲背景上的延拓，以及从复矩中辨认几何信息的条件。

1. **对象与比较基准**　建议先限于 $c_L=c_R=c$、无边界的全局双曲二维背景，在可作共形真空制备的坐标片上取 $ds^2=e^{2\sigma(t,x)}(-dt^2+dx^2)$。在两张 Cauchy 切片上分别取开口相反的半线，明确无穷远边界条件与缝合方式。用同一态制备、同一端点固有 UV 截断 $a_i$、同一有向测地间隔比较。局部共形平坦不足以指定真空、全局拓扑或实时间轮廓。
2. **可证伪的 Delta**　先问 2501.19014 的归一化覆盖定理在两时 SK 上何时成立，特别检查端点、初态制备面和折返点。再将 2402.00268 (8, 18) 从平直初始切片搬到该背景，考察有序 $S_n$ 与从等时数据重建值之差。是否需要曲率源项，能否仅由端点截断解释，须分别回答。对不具欧氏制备的任意光滑含时背景，不能假定存在全局 Wick 转动。
3. **识别曲率**　在凸正规邻域以中点建立黎曼正规坐标，按单位切向 $u^\mu$ 和固有间隔长度 $\ell$ 组织短距项，$a_i\ll\ell$ 且 $|R|\ell^2\ll1$。区分可能的 $R\ell^2$、同阶的无迹应力投影 $\ell^2u^\mu u^\nu\langle T_{\mu\nu}^{\rm TF}\rangle$、其他低维算符与局域截断项。迹已受反常约束，避免重复计数。用同一物理态的平直非惯性坐标、常曲率背景及同几何不同态作鉴别。若仅得已知端点律的改写，应明确报告可观测量的局限。

以上是跨文献提出的待验问题。尚无据可给出通用 $R$ 系数，也不能从平直真空结果推定曲率一定改变虚部。

## 4. 可复用定义、陷阱与定量基准

### 4.1 从有序相关函数到复矩

**动机与算符。** 单切片约化态不直接给出两个时刻的算符次序。相隔两时的区域即使因果相连，也可在两个独立的希尔伯特空间因子上存储 Wightman 配对。设 $t_0<t_1$，$\operatorname{Tr}\rho_0=1$，$U=U(t_1,t_0)$。Guo 2508.20397 (3–13, 19)，在引入 UV 截断并作张量分解后唯一确定

$$
\begin{aligned}
\operatorname{Tr}_{01}[T_{01}(X\otimes Y)]
 &=\operatorname{Tr}(\rho_0 X U^\dagger YU),\\
T_{01}&=\sum_{i,j,k,l}\langle l|U\rho_0|i\rangle\langle j|U^\dagger|k\rangle
\,|j\rangle\langle i|\otimes |l\rangle\langle k|,\\
T_{AB}&=\operatorname{Tr}_{\bar A\bar B}T_{01},\qquad
\operatorname{Tr}T_{AB}=1,\quad
\operatorname{Tr}_B T_{AB}=(\rho_0)_A,\quad
\operatorname{Tr}_A T_{AB}=(U\rho_0U^\dagger)_B .
\end{aligned}
$$

$T^\dagger$ 对应相反次序。配对之差给出对易子期望。类空可交换区域在通常分解下恢复普通约化态。因果相连时一般非厄米，不能要求正谱或实熵。连续 QFT 需先规定切口与 UV 调节。多时版本用 $\operatorname{Tr}[\rho_0 X_0 X_1(t_1)\cdots X_{N-1}(t_{N-1})]$ 定义，迹掉一槽即删去相应插入，见 (22–33)，`spacetime_DM.tex` 244–264、283–302。

**SK 路径积分。** 以 2508.20397 (21) 和 2512.19955 (7)、图 1–2 为定序基准。将 $i,j,k,l$ 视为场构型，$K_{10}(l,q)=\int_{q\to l}\mathcal D\phi\,e^{iS[\phi]}$。在场基中把 (9) 写成

$$
\langle j,l|T_{01}|i,k\rangle
 =\int \mathcal Dq\, K_{10}(l,q)\rho_0(q,i)K_{10}(k,j)^* .
$$

前向核与初态相接，反向核权重 $e^{-iS}$。在 $\bar A$ 识别 $i=j$，在 $\bar B$ 识别 $k=l$，积分掉这些公共值，保留其余割口。Gong 等 2508.05158 (9) 另用各割口边界的 $\delta$ 函数，早端两侧标作 $R$，晚端跨 $R,L$。换轮廓图时以插入 $X,Y$ 后的算符次序核验。热制备需 $\rho_0=e^{-\beta H}/Z(\beta)$。若初态未归一化，矩用 $Z_n^{\rm sewn}/(Z_1)^n$，已归一的 SK 期望无需再除一次。Guo 2508.20397 (52–57)，源 442–466 的另一变体用 $|\phi_0\rangle\langle\psi_0|/\langle\psi_0|\phi_0\rangle$，要求重叠非零。

**缝合。** 2611.25634 (2.4–2.5) 取 $P_R|r_1,\ldots,r_n\rangle=|r_2,\ldots,r_n,r_1\rangle$。两保留区用同向循环。纯初态 $\Omega_n=\psi^{\otimes n}$，$U_n=U^{\otimes n}$ 时

$$
 M_n=\operatorname{Tr} T_{AB}^n
 =\langle\Omega_n|P_A U_n^\dagger P_B U_n|\Omega_n\rangle,
 \qquad S_n=\frac{\operatorname{Log}M_n}{1-n},\qquad M_1=1 .
$$

互补情形 $A=\bar R,B=R$ 可将左侧 $P_A$ 换成 $P_R^\dagger$，得到 $H_{n,D}=P_R^\dagger H_nP_R$ 与 $H_n$ 的双演化重叠。缺陷将原来跨切口的耦合接到相邻复本，见源 336–350。纯能量本征态下 (3.2) 为 $M_n=G_n^*$，$G_n$ 是减去 $nE_\psi$ 后的回返振幅。由此定义 Krylov–Rényi 复杂度，正谱测度延拓存在时考察 $\lim_{n\to1}\mathcal C_n/(n-1)$。全时复熵在文中谱条件下可用于重建，单时熵不够。一般驱动态不能直接使用定态回返公式。

**二维切口。** 2512.19955 (8–10) 选择 $A=(-\infty,x_0),B=(x_1,\infty)$，在文中的纯态与无穷远处方下，端点归一化包含在 twist 中，

$$
 M_n=\langle\Psi_0^{\otimes n}|\tilde\sigma_n(\tau_0,x_0)
 \sigma_n(\tau_1,x_1)|\Psi_0^{\otimes n}\rangle
 \Big|_{\tau_j=it_j+\epsilon_j},\qquad \epsilon_0>\epsilon_1>0 .
$$

等时、$x_0<x_1$ 时，两半线并集是中间区间的补集。纯态下两者具有相同非零谱，混态须重新核对。有限两段一般要四点函数和交比的解析延拓。圆上不能把另一端随意送到无穷远。避免把时间轴上一段直接当成独立因子。

### 4.2 分支与三个原文校核点

1. **对数**　2508.05158 (12)，源 703 漏印 $\log$。采用 2508.20397 (38–39) 与 2609.10967 (3–4)。先指定实时间路径和复对数分支，再指定 $n$ 在 1 附近的延拓。只有相容且可微时 $S=-\partial_n\operatorname{Log}M_n|_1=-\operatorname{Tr}(T\log T)$。整数矩本身不保证唯一延拓，$\operatorname{Tr}(TT^\dagger)$ 也不等于 $M_2$。
2. **权重**　2512.19955v3 (9) 下方，源码文件虽名 `v4_arxiv.tex`，第 392 行印作 $n+1/n$。应采用 $h_n=\bar h_n=c(n-1/n)/24$，$\Delta_n=2h_n$，以保证 $h_1=0$。可对照 2508.18350 (3.63)、2612.12873 源 962 和 2611.25634 源 1123。
3. **相位**　按 2402.00268 (3)、2410.22684 (5–7)、2607.14012 (2.11–14)，较早算符在左且 $\epsilon_0>\epsilon_1$ 时，时间正向间隔的真空支从负实轴下侧逼近。2508.05158 (15–17) 和 2512.19955 (10, 23) 的书面处方与所印正相位有张力。正相位可与反序基准比较，不能把它直接指定给同一个 $T$。2410.22684 (51) 在其 OPE 假设下给出 $\langle[\dot\sigma_n(x),\tilde\sigma_n(x')]\rangle/\langle\sigma_n(x)\tilde\sigma_n(x')\rangle=-8\pi i h_n\delta(x-x')$。对时间求导、积分后再去掉 $i\epsilon$，见 2512.19955 附录 D (73–75)，源 1870–1898。跨光锥、零点或多点函数割线要跟踪路径。2609.10967 补充材料源 1926–1941 还区分了超几何函数的连续延拓与格点谱对数的主支。

### 4.3 Zhang 的曲背景约定

2612.12873 (2.1–2.2, A.1–6) 用 $x\sim x+L$、$w=\tau+ix,\ \bar w=\tau-ix$。与本项目 $z=x+i\tau$ 的平直坐标对应为 $w=i\bar z,\ \bar w=-iz$，不要直接同名替换。Wick 转动取 $\tau=it$。可用 $x^\pm=t\pm x$。其度规为

$$
ds^2=e^{2\rho}(dx+v_tdt)(dx-\bar v_tdt),\qquad
v_t+\bar v_t\ne0,\qquad
2\sigma=2\rho_E-\log(\partial_xw\,\partial_x\bar w).
$$

$v_t=\bar v_t=1,\ \rho=\sigma(t,x)$ 即本题洛伦兹共形规范 $ds^2=-e^{2\sigma}dx^+dx^-$。一般驱动时流映射与 Weyl 重标度均需指明。该文 (A.9–11, A.18–19)，源 2234–2262、2310–2322，采用圆球 $R>0$，

$$
R_E=-8e^{-2\sigma}\partial_w\partial_{\bar w}\sigma,\quad
T^\mu{}_\mu=\frac{cR}{24\pi}\mathbf1,\quad
\widetilde T=-2\pi\left[T_{ww}-\frac{c}{12\pi}
\big(\partial_w^2\sigma-(\partial_w\sigma)^2\big)\right].
$$

相应洛伦兹约定 $R=-2e^{-2\sigma}(-\partial_t^2+\partial_x^2)\sigma$。$\widetilde T$ 的 OPE 首项系数 $c/2$。(A.29–30) 中 $H^S(t)$ 除实数恒等项外为 $\int dx\,[v_t\widetilde T(ix)+\bar v_t\widetilde{\bar T}(-ix)]/(2\pi)$，$U$ 为时序指数。共同标量相位在共轭演化中消去。Guo 的 Liouville–von Neumann 方程描述算符演化，Weyl 反常的 Liouville 泛函描述度规依赖。

(A.35–36, A.42–43) 给出 $\widetilde{\mathcal O}=e^{\eta\sigma}\mathcal O$，其演化带 $J^h\bar J^{\bar h}$。标量 twist 取 $\eta=\Delta_n$ 是对该方法的应用。文中 (3.56–57) 等时熵的 Jacobian 项为 $-c\log\prod_{i=1}^2(J_i\bar J_i)/12$。把两个插入分别推进到 $t_0,t_1$ 仍需核查实时间缝合和态，不能再把相同的截断换算计入第二次。

### 4.4 可直接引用的外部基准

**① 全切片与约化矩。** 2508.20397 (40–42, 48)，源 358–371、409–413，定义 $\mathcal T(X\otimes Y)=\sum_{ij}U^\dagger|i\rangle\langle j|UX\otimes|j\rangle\langle i|Y$。$T=\mathcal T(\rho_0\otimes I)$，对偶 $\mathcal T(I\otimes\rho_0)$ 与 $T^\dagger$ 要区分。定常哈密顿量下 $\partial_tT=i[H\otimes I,T]+\mathcal T(-i[H,\rho_0]\otimes I)$。对有限维全两切片，(65) 给 $M_2=1$、$\operatorname{Tr}TT^\dagger=d\operatorname{Tr}\rho_0^2$。文中 (66–67) 将一般整数矩以预期式列出，

$$
M_n=\begin{cases}\operatorname{Tr}\rho_0^n&n\ {\rm odd},\\
(\operatorname{Tr}\rho_0^{n/2})^2&n\ {\rm even},\end{cases}
\qquad \operatorname{Tr}[(TT^\dagger)^n]=d\operatorname{Tr}\rho_0^{2n}.
$$

对 $N$ 个全切片，(72)，源 587–591，二阶矩在奇数切片为 $\operatorname{Tr}\rho_0^2$，偶数为 1。对同一子系统两时约化，(89) 给
$M_2=1-2i\,\delta t\,\operatorname{Tr}[(\rho_0-\rho_A\otimes\rho_{\bar A})H]+O(\delta t^2)$。
互补两区 (91) 从 $\operatorname{Tr}\rho_0^2$ 起步。无耦合时这些矩不随时间变化，乘积初态的弱耦合一次项消失，见 (93–98, 107–110)，源 732–762、833–861。文中用双量子比特及热场双态举例。连续 QFT 的基底展开仅属形式表达，见源 866–870。

**② 平直真空与热态。** 2402.00268 (2–4, 19–20)，取共同 UV 尺度 $a$、$\epsilon_{01}=\epsilon_0-\epsilon_1>0$，略去非普适常数，

$$
 S_n=\frac{c}{12}(1+n^{-1})\operatorname{Log}
 \frac{(x_0-x_1)^2-(t_0-t_1)^2+2i\epsilon_{01}(t_0-t_1)}{a^2}.
$$

$n\to1$ 等时给 $c\log(|x_0-x_1|/a)/3$。$t_0<t_1$ 的类时反时间序支给 $\operatorname{Im}S=-\pi c/6$，交换次序变号。热态无限线同位置且 $t_1-t_0=t>0$ 时，(19) 在同一反时间序支给 $S=(c/3)\log[(\beta/\pi a)\sinh(\pi t/\beta)]-i\pi c/6$。原文 (20) 取正相位。

**③ 有限欧氏制备尺度下的相位基准。** 2611.25634 (3.2, 3.20, 4.2)，源 413–422、1051–1057、1125–1144，含 p.16 的无编号熵公式，无限线真空、同一空间切点、互补半线，$u=t/\delta$、$\delta>0$ 为欧氏制备尺度，

$$
 G_n=(1+iu)^{-2\Delta_n},\quad M_n=G_n^*,\qquad
 S_n=\frac{\Delta_n}{n-1}\big[\log(1+u^2)-2i\arctan u\big].
$$

此处 $G_n=F_n(\delta+it)/F_n(\delta)$，所以 $M_n(0)=1$。不能把有限制备尺度、空间 UV 截断和无穷小定序量混为一谈。2609.10967 (10–13, S34) 的正则高斯情形另给 $M_n=\prod_\mu\frac{(1-\xi_\mu)^n}{1-\xi_\mu^n}$，$\xi_\mu$ 为 $\det(Xz^2+Ez+X^T)$ 的单位圆内根，$X$ 是高斯二次型的非对角块，$E$ 为两个对角块之和，见源 335–351。无质量条带 $0<a_{\rm cut}<L/2$，这里 $a_{\rm cut}$ 是切点坐标。Neumann 两端在 $0<t<2a_{\rm cut}$ 有 $\operatorname{Im}S_n=-\pi(n+1)/(12n)$。Dirichlet 两端在 $2a_{\rm cut}<t<2L-2a_{\rm cut}$ 的整数矩为实，高斯态整数 Rényi 熵为实，因果联系仍存在。

**④ 非平衡对照。** 2512.19955 (12, 23) 中 $|\Psi_0\rangle\propto e^{-\tau'H}|B\rangle$。在 $t_0,\Delta t-|\Delta x|\gg\tau'$，原文省略 UV 尺度后写为
$S\simeq(c/3)\log(2\tau'/\pi)+c\pi\Delta t/(12\tau')+i\pi c/6$。
固定时间差时沿时间方向整体平移两端点不改变结果，使用时恢复长度单位并核对 4.2 的次序。局域初级算符淬火 (24–25)，源 1022–1033，另有态制备调节。其有理 CFT 极限 (50–53) 的超额熵按准粒子交叉情况取 $0$ 或 $\log d_a$，$d_a$ 是量子维数。对应的平直重建基准是 (55)，取 $t_1=t_0+d$、$d>0$，按原文记号，

$$
S(t_0,0;t_1,0)=\tfrac12\sum_{\pm}S(t_0,\pm d;t_0,0)
+\tfrac12\int_{-d}^{d}dy\,\left.\partial_t S(t,y;t_0,0)\right|_{t\to t_0}.
$$

先微分再取等时极限，并固定被微分端点的次序。原文 (55) 左边把较早端写在前面，右侧对移动端求导，检验复相位时须让两侧表示同一 Wightman 次序。两类例子均不足以保证一般态满足同一线性关系。

**⑤ 曲背景的强约束。** 2501.19014 (1.1–1.2) 在闭欧氏底面、光滑 Weyl 因子 $\omega$、全纯分歧覆盖 $f$ 与文中锥点正规化下，对 $\mathcal R_d=Z[f^*g]/Z[g]^d$ 有

$$
\mathcal R_d[e^{2\omega}g]=\exp[-\textstyle\sum_j \Delta_j\omega(w_j)]\mathcal R_d[g],
\qquad \Delta_j=\frac c{12}\sum_{z\in f^{-1}(w_j)}(e_z-e_z^{-1}),
$$

$e_z$ 为分歧指数。单个 $n$ 循环给 $\Delta_n$。该比值中光滑体反常已抵消，不宜再叠加一份体 Liouville 项。2508.18350 (3.67)，源 987–992，给出平面小截断首项 $\mathcal R_n=b(n)[a_1a_2/((w_1-w_2)(\bar w_1-\bar w_2))]^{\Delta_n}$。(3.62–63, 3.69–71) 给 $b(1)=1$、$a_i=e^{\sigma_i}\varepsilon_i$（固有与坐标截断）。(3.81) 纯 Weyl、初始 $\omega=0$ 的微分同胚不变方案有 $S_D(t)-S(0)=c(\omega_1+\omega_2)/6$，手征分拆方案在同一例中无此增量。端点因子本身不能认作局域曲率测量。

**⑥ 弯曲时空的实部与常曲率对照。** 2110.07598 (9) 给 $S_{\rm matter}=(c/6)\log|\Delta\hat u\,\Delta\hat v\sqrt{W_1W_2}|$（略去截断）。2211.14893 (2.2) 用 $ds^2=-\Omega^{-2}dy^+dy^-$，其处方为 $(c/12)\sum_{\pm}\log[(\Delta y^\pm)^2/(a^2\Omega_1\Omega_2)]$。二式均无法定出有序复相位。2609.21370 (S20, S25) 给出全局 $ds^2=L^2(-dt^2+\cosh^2 t\,d\theta^2)$ 的检验式，时间与截断以 $L$ 为单位，

$$
 S_{\rm matter}=\frac c6\log\frac{2[1+\sinh t_1\sinh t_2-\cosh t_1\cosh t_2\cos(\theta_1-\theta_2)]}{\epsilon_1\epsilon_2}.
$$

只在原文实支或相应空间极限对照。圆柱上的双区 STDM 仍须计入全部分支点。上式不能决定穿过光锥时选取的侧向极限。
