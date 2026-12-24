# 材料微结构表征与多物理场反演可辨识性专题库

本仓库是 `SHIN09-git` 的 **L2 专题合集仓（Research Hub）**，将原本分散在未合并研究分支中的材料微结构、输运、电化学、力学与热/声子反演专题**无损汇总到 `main` 分支的 `studies/` 目录**，使所有专题可被直接浏览、检索、引用与自动纳入 [个人主页总目录](https://github.com/SHIN09-git)。

<!-- AUTO-SUMMARY:START -->
> 当前收录：**755** 项独立专题（覆盖 **94** 条源研究分支 / **62** 条叶脉研究线） · 含 Python 复算 **751** 项 · C++ **1** 项 · Lean 4 **1** 项
<!-- AUTO-SUMMARY:END -->

> **无损与溯源说明**：首批收录的 755 个专题目录均从源仓库对应分支**逐字节原样复制**（`studies/<slug>/` 保持原有平级结构，从而完整保留 493 篇专题文档之间的 `../<sibling>/README.md` 内部互链），未改动或删除源仓库的任何分支。每项研究的原始仓库、分支、引入 Commit SHA 与 Git Tree SHA 均记录在 [`data/provenance.json`](data/provenance.json) 与 [`index/studies.json`](index/studies.json)。所有专题均为公开研究记录与计算/形式化检查，尚未经过期刊同行评审。

---

## 一、按子方向浏览 / Browse by Subfield

<!-- AUTO-SUBFIELDS:START -->
| 子方向 | 专题数 | 涵盖主题 | 目录入口 |
| :--- | :---: | :--- | :--- |
| **扩散、晶界、Arrhenius、微结构 CT 与深度反演** | **307** | Diffusion, grain boundaries, Arrhenius kinetics, CT interfaces, texture/Winterbottom & depth inversion | [`index/diffusion-microstructure-inverse.md`](index/diffusion-microstructure-inverse.md) |
| **力学超材料（拉胀/五模）、断裂、压痕与粘弹性** | **147** | Auxetics, pentamodes, elastic-conductivity tradeoffs, fracture/cracks, indentation, flexoelectricity & viscoelasticity | [`index/mechanics-metamaterials-fracture.md`](index/mechanics-metamaterials-fracture.md) |
| **电池、电化学阻抗（MIEC/PITT/DVA/DRT）与隔膜/电解液** | **105** | MIEC impedance, PITT/DVA, cycling pressure, separators, electrolytes, microkinetics & DRT bands | [`index/electrochemistry-batteries.md`](index/electrochemistry-batteries.md) |
| **多孔介质、Stokes 渗透率、TPMS 与 Knudsen 气体输运** | **98** | Periodic Stokes permeability, Gyroid/Schwarz TPMS, scaffolds, Brinkman & Knudsen transport | [`index/porous-stokes-knudsen.md`](index/porous-stokes-knudsen.md) |
| **热输运、声子平均自由程、热电与谱反演** | **98** | Thermal waves/phase, phonon MFP, thermoelectric Seebeck reversal, thermal desorption & Matsubara continuation | [`index/thermal-phonon-thermoelectric.md`](index/thermal-phonon-thermoelectric.md) |
<!-- AUTO-SUBFIELDS:END -->

- **按原始研究分支脉络浏览（94 条源分支：62 条叶脉研究线 + 32 个祖先里程碑）**：[`index/research-lines.md`](index/research-lines.md)
- **机器可读全量索引**：[`index/studies.json`](index/studies.json)

---

## 二、后续新增与晋升流程

1. **新增专题（L2）**：直接将新研究文件夹放入 `studies/<new-slug>/`（自带 `README.md` 与复现脚本，可选加 `STUDY.yml` 指定自定义 `subfield` 或 `promoted: true`），运行：
   ```bash
   python3 scripts/rebuild_index.py
   python3 -m unittest discover -s tests -v
   ```
   提交到 `main` 后，个人主页 [SHIN09-git/SHIN09-git](https://github.com/SHIN09-git/SHIN09-git) 的自动同步工作流即可一键读取更新。
2. **晋升独立宣传仓（L1）**：若某个专题继续扩展并准备独立对外发布/申请 DOI，可将其单独抽离成 L1 独立仓库并打 `v1.0.0` Release，同时保留此处的目录或改为跳转说明。
3. **相关上游旗舰仓**：
   - [microstructure-transport-limits](https://github.com/SHIN09-git/microstructure-transport-limits)（3D 256³ 24-体素导电率反例旗舰包，本仓 753 项专题的源分支所在仓）
   - [pem-load-transfer-audit](https://github.com/SHIN09-git/pem-load-transfer-audit)（PEM 水电解跨负载审计，本仓 2 项 DRT 专题的源分支所在仓）
