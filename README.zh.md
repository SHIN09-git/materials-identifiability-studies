# 材料微结构表征与多物理场反演可辨识性专题库

[English](README.md) · [中文个人主页](https://github.com/SHIN09-git/SHIN09-git/blob/main/README.zh.md) · [机器可读总表 (`index/studies.json`)](index/studies.json)

本仓库是 `SHIN09-git` 的 **L2 专题合集仓（Research Hub）**，将原本分散在未合并研究分支中的材料微结构、输运、电化学、力学与热/声子反演专题**无损汇总到 `main` 分支的 `studies/` 目录**，并持续接收后续新增专题，使所有专题可被直接浏览、检索、引用与自动纳入个人主页总目录。

<!-- AUTO-SUMMARY:START -->
> 当前收录：**755** 项专题（首批溯源 **755** 项 / **94** 条源分支） · 含 Python 复算 **751** 项 · C++ **1** 项 · Lean 4 **1** 项
<!-- AUTO-SUMMARY:END -->

> **首批归档与无损溯源说明（2026-12-24）**：首批迁移自 94 条源分支的 755 个专题目录均**逐字节原样复制**（`studies/<slug>/` 保持原有平级结构，完整保留 493 篇专题文档之间的 `../<sibling>/README.md` 内部互链），未改动或删除源仓库的任何分支。每项首批迁移研究的原始仓库、分支、引入 Commit SHA 与 Git Tree SHA 均记录在 [`data/provenance.json`](data/provenance.json)；当前全量索引见 [`index/studies.json`](index/studies.json)。所有专题均为公开研究记录与计算/形式化检查，尚未经过期刊同行评审。

---

## 一、按子方向浏览

<!-- AUTO-SUBFIELDS:START -->
| 子方向 | 专题数 | 涵盖主题 | 目录入口 |
| :--- | :---: | :--- | :--- |
| **扩散、晶界、Arrhenius、微结构 CT 与深度反演** | **307** | Diffusion, grain boundaries, Arrhenius kinetics, CT interfaces, texture/Winterbottom & depth inversion | [`index/diffusion-microstructure-inverse.md`](index/diffusion-microstructure-inverse.md) |
| **力学超材料（拉胀/五模）、断裂、压痕与粘弹性** | **147** | Auxetics, pentamodes, elastic-conductivity tradeoffs, fracture/cracks, indentation, flexoelectricity & viscoelasticity | [`index/mechanics-metamaterials-fracture.md`](index/mechanics-metamaterials-fracture.md) |
| **电池、电化学阻抗（MIEC/PITT/DVA/DRT）与隔膜/电解液** | **105** | MIEC impedance, PITT/DVA, cycling pressure, separators, electrolytes, microkinetics & DRT bands | [`index/electrochemistry-batteries.md`](index/electrochemistry-batteries.md) |
| **多孔介质、Stokes 渗透率、TPMS 与 Knudsen 气体输运** | **98** | Periodic Stokes permeability, Gyroid/Schwarz TPMS, scaffolds, Brinkman & Knudsen transport | [`index/porous-stokes-knudsen.md`](index/porous-stokes-knudsen.md) |
| **热输运、声子平均自由程、热电与谱反演** | **98** | Thermal waves/phase, phonon MFP, thermoelectric Seebeck reversal, thermal desorption & Matsubara continuation | [`index/thermal-phonon-thermoelectric.md`](index/thermal-phonon-thermoelectric.md) |
<!-- AUTO-SUBFIELDS:END -->

- **按原始研究分支脉络浏览（首批 94 条源分支：62 条叶脉研究线 + 32 个祖先里程碑）**：[`index/research-lines.md`](index/research-lines.md)
- **机器可读全量索引**：[`index/studies.json`](index/studies.json)

---

## 二、各方向中文入门导读

<!-- AUTO-STARTERS:START -->
- **扩散、晶界、Arrhenius、微结构 CT 与深度反演**（[查看全部 307 项](index/diffusion-microstructure-inverse.md)）
  - [`arrhenius-isotropic-high-contrast-sharp`](studies/arrhenius-isotropic-high-contrast-sharp/README.md)：固定锚点电导率下，高反差各向同性陶瓷表观 Arrhenius 激活能的精确不可辨识界。
  - [`ct-thermal-step-unknown-interface-offset`](studies/ct-thermal-step-unknown-interface-offset/README.md)：在平直界面完全传热、温度阶跃非零的理想模型中，已知界面法向及各测点分属哪一侧。在同一已知时刻，一侧测 4 点，另一侧测 2 点，即可确定界面沿法向的位置。
  - [`grain-boundary-junction-continuum-certificates`](studies/grain-boundary-junction-continuum-certificates/README.md)：给出晶界三叉结体相-对数交叉效应的严格连续介质计算证书。
- **力学超材料（拉胀/五模）、断裂、压痕与粘弹性**（[查看全部 147 项](index/mechanics-metamaterials-fracture.md)）
  - [`conductivity-matched-elastic-shear`](studies/conductivity-matched-elastic-shear/README.md)：即使电导率、固相体积与壁面积全部精确匹配，三维弹性剪切模量仍可显著分离。
  - [`auxetic-six-spatial-readings`](studies/auxetic-six-spatial-readings/README.md)：在三维均匀线弹性模型中，按指定的 6 组方向测量同一样品的泊松比，每组的加载方向与横向测量方向垂直。若每个读数都不超过 −1 + δ，且正数 δ 足够小，则所有方向的泊松比都接近 −1。
  - [`auxetic-five-mixed-loads`](studies/auxetic-five-mixed-loads/README.md)：用 5 组混合应力加载认证三维拉胀的精确权衡代价（误差阶损失平方根）。
- **电池、电化学阻抗（MIEC/PITT/DVA/DRT）与隔膜/电解液**（[查看全部 105 项](index/electrochemistry-batteries.md)）
  - [`pitt-polydisperse-identifiability`](studies/pitt-polydisperse-identifiability/README.md)：球形颗粒粒径分布变化时，PITT 瞬态电流究竟能唯一确定哪些参数。
  - [`pitt-published-graphite-size-replay`](studies/pitt-published-graphite-size-replay/README.md)：将公开的石墨粒径分布代入理想球形扩散模型，模拟 PITT 响应。用单一粒径拟合同一条模拟曲线时，早期估得的扩散系数约为长时间尾段估值的 11.81 倍。
  - [`drt-band-identifiability`](studies/drt-band-identifiability/README.md)：弛豫时间低于指定阈值的部分贡献了多少极化电阻？在总极化电阻已知、弛豫谱非负的条件下，研究有限个频率的阻抗测量能将这一占比限定在多窄的范围内。
- **多孔介质、Stokes 渗透率、TPMS 与 Knudsen 气体输运**（[查看全部 98 项](index/porous-stokes-knudsen.md)）
  - [`gyroid-exact-stokes-void`](studies/gyroid-exact-stokes-void/README.md)：针对精确几何 Schoen Gyroid 极小曲面，给出严格可认证的 Stokes 渗透率上界证书。
  - [`knudsen-matched-chord`](studies/knudsen-matched-chord/README.md)：证明体积分数与平均弦长完全一致时，连通立方多孔介质的 Knudsen 输运仍无法闭合。
  - [`schwarz-exact-formation`](studies/schwarz-exact-formation/README.md)：证明精确 Schwarz P/D 界面的有效电导率严格低于对称单极点近似公式。
- **热输运、声子平均自由程、热电与谱反演**（[查看全部 98 项](index/thermal-phonon-thermoelectric.md)）
  - [`phonon-mfp-accumulation-rates`](studies/phonon-mfp-accumulation-rates/README.md)：在密度先验下导出声子平均自由程（MFP）累积曲线反演的精确噪声极限律。
  - [`isotropic-seebeck-reversal`](studies/isotropic-seebeck-reversal/README.md)：证明 2D/3D 各向同性复合材料的纵向 Seebeck 符号反转及最优指数尺度。
  - [`cattaneo-volume-phase-only-test`](studies/cattaneo-volume-phase-only-test/README.md)：证明仅需 3 次纯相位读数即可在匹配体模态下检测 Cattaneo 热记忆效应。
<!-- AUTO-STARTERS:END -->

---

## 三、后续新增与晋升流程

1. **新增专题（L2）**：直接将新研究文件夹放入 `studies/<new-slug>/`（自带 `README.md` 与复现脚本，可选加 `STUDY.yml` 指定自定义 `subfield`、`title_zh` 或 `promoted: true`），运行：
   ```bash
   python3 scripts/rebuild_index.py
   python3 -m unittest discover -s tests -v
   ```
   提交到 `main` 后，个人主页 [SHIN09-git/SHIN09-git](https://github.com/SHIN09-git/SHIN09-git) 的自动同步工作流即可一键读取最新计数与精选条目。
2. **晋升独立宣传仓（L1）**：若某个专题继续扩展并准备独立对外发布/申请 DOI，可将其单独抽离成 L1 独立仓库并打 `v1.0.0` Release，同时保留此处的目录或改为跳转说明。
3. **相关上游旗舰仓**：
   - [microstructure-transport-limits](https://github.com/SHIN09-git/microstructure-transport-limits)（3D 256³ 24-体素导电率反例旗舰包，首批 753 项专题的源分支所在仓）
   - [pem-load-transfer-audit](https://github.com/SHIN09-git/pem-load-transfer-audit)（PEM 水电解跨负载审计，首批 2 项 DRT 专题的源分支所在仓）

## 授权 / License

本版采用 [SHIN09 Research License 1.0](LICENSE)。符合条件的独立用户可以借助 Claude 开展研究，也可以自行评测 Claude 并发表结果。Anthropic 及代其行事者不得使用许可覆盖的材料训练或评测 AI 模型或系统。[基础条款](MITNC-1.1.txt)和[适用范围](LICENSING.md)列出具体条件和例外。
