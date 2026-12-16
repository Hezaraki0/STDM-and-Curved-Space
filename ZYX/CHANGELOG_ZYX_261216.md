# 文件更新日志（Changelog & File Inventory）

> **文件标识**：`CHANGELOG_ZYX_261216.md`
> **维护目录**：`ZYX/`（仓库 `Hezaraki0/STDM-and-Curved-Space`）
> **统一命名规范**：`ZYX/` 内所有文件统一在扩展名前附加后缀 `_ZYX_yymmdd`（如 `_ZYX_261216` 表示 2026 年 12 月 16 日版本），便于跨版本并存与审阅溯源。

---

## 日后更新登记规范（给维护者 / 合作者）

每次对 `ZYX/` 目录进行任何**新增、修订、替换或归档删除**操作时，请遵循以下 3 步：
1. 新生成或修订的文件统一更新日期后缀为当天日期 `_ZYX_yymmdd`（若保留历史旧版可在说明中标注 `Superseded by ...`）；
2. 在本文件最上方（紧接本节之后）追加一个新的日期区块 `## [YYYY-MM-DD] · 版本简述 (_ZYX_yymmdd)`；
3. 按 **新增 (Added) / 更新 (Updated) / 删除或归档 (Removed)** 三个列表逐条登记受影响的相对路径与核心变动说明。

<details>
<summary>点击展开：下次更新可直接复制的 Markdown 模板</summary>

```markdown
## [YYYY-MM-DD] · <本次更新标题> (`_ZYX_yymmdd`)

- **摘要**：<一句话概括本次更新目的，例如“补充跨淬火初面 t0 < 0 < t1 的 Israel 跃变项推导并更新手稿 End Matter”>
- **新增 (Added)**
  - `ZYX/.../new_file_ZYX_yymmdd.ext` — <用途说明>
- **更新 (Updated)**
  - `ZYX/manuscript_prl/stdm-curvature-prl-letter_ZYX_yymmdd.tex`（原 `..._261216.tex`）— <修改章节与内容>
- **删除 / 归档 (Removed)**
  - 无（或列出移除的旧文件）
```

</details>

---

## [2026-12-16] · 初始完整归档发布 (`_ZYX_261216`)

- **摘要**：首次在 `STDM-and-Curved-Space` 仓库建立 `ZYX/` 子目录，完整上传匿名占位版 APS PRL 论文手稿包（含主文 + End Matter、独立 S 编号 Supplemental Material、Cover Letter 的 `.tex` 源码与编译 PDF、BibTeX 及 2 幅出版级通栏矢量图）、Stage I & Stage II 全部 Mathematica（141/141 项恒等证明）与 Python（50–235 位高精度验算、绘图与动画渲染）脚本、1080p 3Blue1Brown 风格中文神经语音讲解动画（5分26秒）、两阶段查新/方案/独立审稿/交付报告与机器可读校验数据集 `results_*.json` / `symbolic_*.json`，并配套人类导读 `README_HUMAN_ZYX_261216.md` 与本更新日志。
- **统计**：共上传 **40 个带 `_ZYX_261216` 后缀文件**（含本文件）+ 根目录 `README.md`。

### 新增文件全量清单 (Added)

| 文件路径 | 大小 | SHA-256 (前 12 位) | 内容与用途 |
|---|---:|---|---|
| `ZYX/CHANGELOG_ZYX_261216.md` | — | *(本文件)* | 文件更新日志、全量目录清点与后续更新登记模板 |
| `ZYX/README_HUMAN_ZYX_261216.md` | 20.2 KB | `3067ecf67dd1` | 面向人类读者的中文完整导读（故事脉络、四大发现、公式与技术复现） |
| `ZYX/animation/stdm_curved_space_explainer_ZYX_261216.mp4` | 23.56 MB | `d78d02081a2a` | 1080p 30fps 中文神经语音讲解动画（5分26秒，H.264 + 44.1 kHz AAC，逐句同步字幕） |
| `ZYX/code_mathematica/derive_circle_4pt_ZYX_261216.wl` | 21.3 KB | `0c1a160fb1a5` | Mathematica (Wolfram 14.3)：Stage II 分片 Stokes 折痕边界势与自对偶玻色子环面恒等式证明（77/77 通过） |
| `ZYX/code_mathematica/derive_quench_stdm_ZYX_261216.wl` | 18.8 KB | `fe81a197b39e` | Mathematica (Wolfram 14.3)：Stage I Beltrami–Weyl 曲率、-2□σ=R 与极点速度约化符号证明（64/64 通过） |
| `ZYX/code_python/boson_ZYX_261216.py` | 10.0 KB | `83211be1810a` | Python：紧致化自由玻色子 n=2 双副本环面 θ/椭圆积分、T 对偶与 η_Lut=1 自对偶闭式求解模块 |
| `ZYX/code_python/btz_ZYX_261216.py` | 11.9 KB | `d4b7449c9aca` | Python：圆周 BTZ 直连/视界缠绕测地线、分片 Stokes 折痕边界势与有限 Nc 软极小干涉模块 |
| `ZYX/code_python/cauchy_ZYX_261216.py` | 7.9 KB | `ffefd6f1f262` | Python：含移位矢量倾斜项的单菱形与双菱形协变柯西重构泛函与极点积分模块 |
| `ZYX/code_python/circle_geometry_ZYX_261216.py` | 5.8 KB | `8927531ac2fb` | Python：空间圆周 S¹_L 周期升腾特征线 X±、空间雅可比与圆周因果菱形追踪模块 |
| `ZYX/code_python/dirac_ZYX_261216.py` | 13.1 KB | `f8fcb93b9cd0` | Python：自由无质量狄拉克费米子四点扭曲关联手征因子化与量子化因果相位台阶验证模块 |
| `ZYX/code_python/geometry_ZYX_261216.py` | 11.1 KB | `29c7b1c6e8dc` | Python：一般 Beltrami–Weyl 弯曲度规特征线 ODE、有效 Weyl 因子 σ 与里奇曲率面积分模块 |
| `ZYX/code_python/holography_ZYX_261216.py` | 14.2 KB | `cfce51fc985d` | Python：双区间大 c 全息 s/t 道鞍点交换、圆周四类全局同调类与互信息补偿恢复模块 |
| `ZYX/code_python/make_prl_figures_ZYX_261216.py` | 13.2 KB | `f0f683a8c11b` | Python：出版级双栏矢量 PDF 论文插图（Fig. 1 & Fig. 2）生成脚本 |
| `ZYX/code_python/phase_map_ZYX_261216.py` | 8.3 KB | `80b40781090f` | Python：圆周与四点全息鞍点相图扫描及临界切换轨迹定位模块 |
| `ZYX/code_python/plot_circle_ZYX_261216.py` | 10.0 KB | `979315a22f54` | Python：Stage II 圆周相变折痕与多区间 CFT 二分性诊断绘图脚本 |
| `ZYX/code_python/plot_quench_ZYX_261216.py` | 10.8 KB | `edb2fa35302f` | Python：Stage I 弯曲淬火因果菱形、光锥交叉与多温度滤波诊断绘图脚本 |
| `ZYX/code_python/render_explainer_video_ZYX_261216.py` | 95.0 KB | `aad820dff472` | Python：1080p 30fps 3Blue1Brown 风格讲解动画渲染脚本（实测数据 + Computer Modern LaTeX） |
| `ZYX/code_python/verify_circle_4pt_ZYX_261216.py` | 10.9 KB | `b3073c0cd882` | Python：Stage II 55–235 位高精度全流程独立路径对拍总控验证脚本 |
| `ZYX/code_python/verify_quench_stdm_ZYX_261216.py` | 23.4 KB | `4ddf75999ad3` | Python：Stage I 50 位 mpmath 精度 11,520 组参数全网格对拍总控验证脚本 |
| `ZYX/manuscript_prl/biblio_ZYX_261216.bib` | 9.1 KB | `bac78258dd4a` | 论文核实 INSPIRE-HEP / arXiv BibTeX 参考文献库（29 条） |
| `ZYX/manuscript_prl/cover-letter_ZYX_261216.pdf` | 101.9 KB | `984843a3ebbf` | PRL 投稿信编译版 PDF（1 页，已替换为匿名占位作者信息） |
| `ZYX/manuscript_prl/cover-letter_ZYX_261216.tex` | 2.7 KB | `6736eb77c3fa` | PRL 投稿信 LaTeX 源码（匿名占位作者信息） |
| `ZYX/manuscript_prl/figures/fig1_thermal_curvature_distillation_ZYX_261216.pdf` | 30.8 KB | `9340c8f35881` | Fig. 1：弯曲因果菱形、高温光锥交叉与 40 倍温区曲率蒸馏平台矢量原图 |
| `ZYX/manuscript_prl/figures/fig2_creases_and_cft_dichotomy_ZYX_261216.pdf` | 38.9 KB | `1e58aeb35388` | Fig. 2：圆周 BTZ 相变缝、四点虚部坍缩、紧致玻色子/狄拉克二分性与 5 数量级互信息坍缩原图 |
| `ZYX/manuscript_prl/stdm-curvature-prl-letter_ZYX_261216.pdf` | 398.5 KB | `69617118fd69` | APS PRL 论文主稿编译版 PDF（7 页：正文 4 页 + 参考文献 + End Matter，匿名占位作者） |
| `ZYX/manuscript_prl/stdm-curvature-prl-letter_ZYX_261216.tex` | 29.3 KB | `d285b0ac9cce` | APS PRL 论文主稿完整 LaTeX 源码（含 End Matter，已同步 _ZYX_261216 引用并验证 0 报错编译） |
| `ZYX/manuscript_prl/supplemental_ZYX_261216.pdf` | 219.9 KB | `a97c491eebd4` | APS PRL 独立 S 编号补充材料编译版 PDF（5 页，Secs. SI–SIV） |
| `ZYX/manuscript_prl/supplemental_ZYX_261216.tex` | 14.0 KB | `5f988aa3d19a` | APS PRL 独立 S 编号补充材料 LaTeX 源码 |
| `ZYX/verification_summaries/00_LIT_SURVEY_stage1_quench_ZYX_261216.md` | 30.8 KB | `f0f8b4d43056` | Stage I 阶段 ⓪ 文献查新与 22 篇解包源码精确核对报告（70 篇候选文献） |
| `ZYX/verification_summaries/00_LIT_SURVEY_stage2_circle_4pt_ZYX_261216.md` | 4.4 KB | `2ff9dda41501` | Stage II 阶段 ⓪ 圆周 BTZ 全息折痕与双区间扭曲四点关联文献基线报告 |
| `ZYX/verification_summaries/01_SPEC_PLAN_stage1_quench_ZYX_261216.md` | 23.8 KB | `19657a38e796` | Stage I 正式研究方案书（锁定 Beltrami–Weyl 约定、4 套背景协议与物理门禁） |
| `ZYX/verification_summaries/01_SPEC_PLAN_stage2_circle_4pt_ZYX_261216.md` | 26.2 KB | `9da0f2055279` | Stage II 正式研究方案书（锁定圆周升腾特征线、分片 Stokes 折痕与三类 CFT 对照） |
| `ZYX/verification_summaries/02_AUDIT_CHECKLIST_stage1_quench_ZYX_261216.md` | 7.2 KB | `0d3f4ff4d52a` | Stage I 独立审稿、非对称移位流速测试与 50 位零依赖复算核验清单 |
| `ZYX/verification_summaries/02_AUDIT_CHECKLIST_stage2_circle_4pt_ZYX_261216.md` | 7.0 KB | `2965474213be` | Stage II 独立审稿、内部共形免疫性与自对偶玻色子解析/数值对拍核验清单 |
| `ZYX/verification_summaries/03_DELIVERY_REPORT_stage1_quench_ZYX_261216.md` | 14.0 KB | `06a4cf10625c` | Stage I 完整物理结果交付报告与多温度滤波基准汇总 |
| `ZYX/verification_summaries/03_DELIVERY_REPORT_stage2_circle_4pt_ZYX_261216.md` | 12.9 KB | `513991cd9132` | Stage II 完整物理结果交付报告与圆周折痕/多区间二分性基准汇总 |
| `ZYX/verification_summaries/results_stage1_quench_ZYX_261216.json` | 6.19 MB | `c4c4e6b59e7b` | Stage I 机器可读全量检验数据集（50 位精度 11,520 组柯西重构残差与温度扫描表） |
| `ZYX/verification_summaries/results_stage2_circle_4pt_ZYX_261216.json` | 1.71 MB | `9a366ad3f7ad` | Stage II 机器可读全量检验数据集（55–235 位圆周折痕、四类同调、费米子与紧致玻色子数据） |
| `ZYX/verification_summaries/symbolic_stage1_quench_ZYX_261216.json` | 11.2 KB | `375089e2ab6e` | Stage I Wolfram 14.3 符号证明机器可读快照（64/64 项恒等检验全通过） |
| `ZYX/verification_summaries/symbolic_stage2_circle_4pt_ZYX_261216.json` | 12.9 KB | `2cb26270d632` | Stage II Wolfram 14.3 符号证明机器可读快照（77/77 项恒等检验全通过） |
