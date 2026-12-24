#!/usr/bin/env python3
"""Rebuild index/studies.json, subfield markdown catalogs, research-lines.md, README.md (EN), and README.zh.md (ZH).

Uses Python 3.10+ standard library only. Deterministic and idempotent.
"""

from __future__ import annotations

import json
import re
from collections import defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent

# Non-study helper directories under studies/ (e.g. upstream link pointers) excluded from study counts.
AUXILIARY_DIRS = {"transport"}

# subfield -> (title_en, title_zh, scope_en)
SUBFIELD_META: dict[str, tuple[str, str, str]] = {
    "diffusion-microstructure-inverse": (
        "Diffusion, Grain Boundaries, Arrhenius & Microstructure Inverse",
        "扩散、晶界、Arrhenius、微结构 CT 与深度反演",
        "Diffusion, grain boundaries, Arrhenius kinetics, CT interfaces, texture/Winterbottom & depth inversion",
    ),
    "mechanics-metamaterials-fracture": (
        "Mechanics, Metamaterials, Fracture & Indentation",
        "力学超材料（拉胀/五模）、断裂、压痕与粘弹性",
        "Auxetics, pentamodes, elastic-conductivity tradeoffs, fracture/cracks, indentation, flexoelectricity & viscoelasticity",
    ),
    "electrochemistry-batteries": (
        "Electrochemistry, Batteries, Impedance & Separators",
        "电池、电化学阻抗（MIEC/PITT/DVA/DRT）与隔膜/电解液",
        "MIEC impedance, PITT/DVA, cycling pressure, separators, electrolytes, microkinetics & DRT bands",
    ),
    "porous-stokes-knudsen": (
        "Porous Media, Stokes Permeability, TPMS & Knudsen Transport",
        "多孔介质、Stokes 渗透率、TPMS 与 Knudsen 气体输运",
        "Periodic Stokes permeability, Gyroid/Schwarz TPMS, scaffolds, Brinkman & Knudsen transport",
    ),
    "thermal-phonon-thermoelectric": (
        "Thermal Transport, Phonon MFP, Thermoelectrics & Spectral Inverse",
        "热输运、声子平均自由程、热电与谱反演",
        "Thermal waves/phase, phonon MFP, thermoelectric Seebeck reversal, thermal desorption & Matsubara continuation",
    ),
}

# Curated bilingual starter guides: (slug, guide_en, guide_zh), strictly scope-matched to study READMEs.
STARTER_GUIDES: dict[str, list[tuple[str, str, str]]] = {
    "electrochemistry-batteries": [
        (
            "pitt-polydisperse-identifiability",
            "Identifies what parameters a spherical PITT transient determines when particle sizes vary.",
            "球形颗粒粒径分布变化时，PITT 瞬态电流究竟能唯一确定哪些参数。",
        ),
        (
            "pitt-published-graphite-size-replay",
            "Substitutes a published graphite particle-size distribution into an ideal spherical diffusion PITT model; fitting that simulated curve with a single particle size gives an early-time diffusivity estimate ~11.81× the long-time tail estimate.",
            "将公开的石墨粒径分布代入理想球形扩散模型，模拟 PITT 响应。用单一粒径拟合同一条模拟曲线时，早期估得的扩散系数约为长时间尾段估值的 11.81 倍。",
        ),
        (
            "drt-band-identifiability",
            "With known total polarization resistance and a nonnegative relaxation spectrum, bounds how tightly finite-frequency impedance measurements constrain the polarization-resistance share below a relaxation-time threshold.",
            "弛豫时间低于指定阈值的部分贡献了多少极化电阻？在总极化电阻已知、弛豫谱非负的条件下，研究有限个频率的阻抗测量能将这一占比限定在多窄的范围内。",
        ),
    ],
    "porous-stokes-knudsen": [
        (
            "gyroid-exact-stokes-void",
            "Derives a certified exact-geometry Stokes permeability upper bound for the Schoen Gyroid.",
            "针对精确几何 Schoen Gyroid 极小曲面，给出严格可认证的 Stokes 渗透率上界证书。",
        ),
        (
            "knudsen-matched-chord",
            "Constructs connected cubic porous counterexamples showing matched volume fraction and mean chord do not determine Knudsen transport.",
            "证明体积分数与平均弦长完全一致时，连通立方多孔介质的 Knudsen 输运仍无法闭合。",
        ),
        (
            "schwarz-exact-formation",
            "Certifies that the effective conductivity of exact Schwarz P and D surfaces lies strictly below the symmetric one-pole approximation.",
            "证明精确 Schwarz P/D 界面的有效电导率严格低于对称单极点近似公式。",
        ),
    ],
    "mechanics-metamaterials-fracture": [
        (
            "conductivity-matched-elastic-shear",
            "Shows that matching conductivity, solid volume fraction, and wall area still leaves 3D elastic shear modulus separated.",
            "即使电导率、固相体积与壁面积全部精确匹配，三维弹性剪切模量仍可显著分离。",
        ),
        (
            "auxetic-six-spatial-readings",
            "In a 3D homogeneous linear elastic medium, measuring Poisson's ratio along six prescribed orthogonal load/transverse direction pairs with every reading ≤ −1 + δ (for sufficiently small δ > 0) forces all directional Poisson's ratios close to −1.",
            "在三维均匀线弹性模型中，按指定的 6 组方向测量同一样品的泊松比，每组的加载方向与横向测量方向垂直。若每个读数都不超过 −1 + δ，且正数 δ 足够小，则所有方向的泊松比都接近 −1。",
        ),
        (
            "auxetic-five-mixed-loads",
            "Quantifies the sharp tradeoff when certifying 3D auxetic behavior from five mixed-stress loads (losing a square-root factor in error scaling).",
            "用 5 组混合应力加载认证三维拉胀的精确权衡代价（误差阶损失平方根）。",
        ),
    ],
    "thermal-phonon-thermoelectric": [
        (
            "phonon-mfp-accumulation-rates",
            "Derives a sharp noise rate law for recovering the phonon mean-free-path accumulation curve under a density prior.",
            "在密度先验下导出声子平均自由程（MFP）累积曲线反演的精确噪声极限律。",
        ),
        (
            "isotropic-seebeck-reversal",
            "Proves isotropic longitudinal Seebeck sign reversal in 2D and 3D composites with the optimal exponential contrast scale.",
            "证明 2D/3D 各向同性复合材料的纵向 Seebeck 符号反转及最优指数尺度。",
        ),
        (
            "cattaneo-volume-phase-only-test",
            "Shows three phase-only readings detect Cattaneo thermal memory in a matched volume eigenmode.",
            "证明仅需 3 次纯相位读数即可在匹配体模态下检测 Cattaneo 热记忆效应。",
        ),
    ],
    "diffusion-microstructure-inverse": [
        (
            "arrhenius-isotropic-high-contrast-sharp",
            "Establishes sharp high-contrast apparent Arrhenius activation-energy ambiguity for isotropic ceramics at a fixed conductivity anchor.",
            "固定锚点电导率下，高反差各向同性陶瓷表观 Arrhenius 激活能的精确不可辨识界。",
        ),
        (
            "ct-thermal-step-unknown-interface-offset",
            "In an ideal perfectly conducting planar interface model with nonzero temperature jump, known normal, and known side assignment, measuring 4 points on one side and 2 on the other at one known time determines the normal interface position.",
            "在平直界面完全传热、温度阶跃非零的理想模型中，已知界面法向及各测点分属哪一侧。在同一已知时刻，一侧测 4 点，另一侧测 2 点，即可确定界面沿法向的位置。",
        ),
        (
            "grain-boundary-junction-continuum-certificates",
            "Provides certified continuum examples for the bulk-logarithmic triple-junction crossover in grain-boundary transport.",
            "给出晶界三叉结体相-对数交叉效应的严格连续介质计算证书。",
        ),
    ],
}

SUBFIELD_ORDER = list(SUBFIELD_META.keys())


def _parse_simple_yaml(text: str) -> dict[str, Any]:
    out: dict[str, Any] = {}
    cur_list: str | None = None
    for raw in text.splitlines():
        line = raw.split("#", 1)[0].rstrip() if not re.search(r"['\"].*#", raw) else raw.rstrip()
        if not line.strip():
            continue
        if re.match(r"^\s*-\s+", line) and cur_list:
            out[cur_list].append(re.sub(r"^\s*-\s+", "", line, count=1).strip().strip("\"'"))
            continue
        if ":" not in line:
            continue
        k, v = line.split(":", 1)
        k = k.strip()
        v = v.strip()
        if v == "":
            out[k] = []
            cur_list = k
        elif v.startswith("[") and v.endswith("]"):
            inner = v[1:-1].strip()
            out[k] = [x.strip().strip("\"'") for x in inner.split(",") if x.strip()] if inner else []
            cur_list = None
        elif v.lower() in {"true", "false"}:
            out[k] = v.lower() == "true"
            cur_list = None
        else:
            out[k] = v.strip("\"'")
            cur_list = None
    return out


def _infer_subfield(slug: str) -> str:
    n = slug.lower()
    if any(k in n for k in ("stokes", "tpms", "gyroid", "schwarz", "scaffold", "knudsen", "brinkman", "nmr-pore", "wall-slip", "membrane")):
        return "porous-stokes-knudsen"
    if any(k in n for k in ("separator", "chemoelastic", "cycling", "dva", "electrode", "electrolyte", "miec", "pitt", "microkinetic", "drt")):
        return "electrochemistry-batteries"
    if any(k in n for k in ("auxetic", "bulk-shear", "elastic-shear", "cohesive", "eigenstrain", "fiber", "flexoelectric", "fracture", "indentation", "pentamode", "crack", "viscoelastic", "biot")):
        return "mechanics-metamaterials-fracture"
    if any(k in n for k in ("thermal", "thermoelectric", "phonon", "electrothermal", "matsubara", "cattaneo", "seebeck")):
        return "thermal-phonon-thermoelectric"
    return "diffusion-microstructure-inverse"


def _extract_heading(readme_path: Path, fallback: str) -> str:
    if not readme_path.exists():
        return fallback
    for line in readme_path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = line.strip()
        if s.startswith("#"):
            return s.lstrip("#").strip() or fallback
    return fallback


def _detect_artifacts(study_dir: Path) -> list[str]:
    exts = {p.suffix.lower() for p in study_dir.rglob("*") if p.is_file()}
    tags: list[str] = []
    if ".lean" in exts:
        tags.append("lean4")
    if ".cpp" in exts or ".cc" in exts or ".c" in exts:
        tags.append("cpp")
    if ".py" in exts:
        tags.append("python")
    return tags


def list_study_dirs(root: Path = ROOT) -> list[Path]:
    """Return sorted study directories under studies/, excluding dotfiles and auxiliary helper dirs."""
    studies_dir = root / "studies"
    return sorted(
        (p for p in studies_dir.iterdir() if p.is_dir() and not p.name.startswith(".") and p.name not in AUXILIARY_DIRS),
        key=lambda p: p.name,
    )


def replace_marker(text: str, name: str, replacement: str) -> str:
    start_tag = f"<!-- AUTO-{name}:START -->"
    end_tag = f"<!-- AUTO-{name}:END -->"
    pat = re.compile(rf"({re.escape(start_tag)})(.*?)({re.escape(end_tag)})", re.DOTALL)
    if not pat.search(text):
        raise ValueError(f"Missing marker {start_tag}")
    return pat.sub(rf"\1\n{replacement}\n\3", text, count=1)


def rebuild(root: Path = ROOT) -> dict[str, Any]:
    index_dir = root / "index"
    index_dir.mkdir(parents=True, exist_ok=True)
    prov_path = root / "data" / "provenance.json"
    prov = json.loads(prov_path.read_text(encoding="utf-8")) if prov_path.exists() else {"studies": {}, "branches": {}}
    prov_studies: dict[str, Any] = prov.get("studies", {})
    prov_branches: dict[str, Any] = prov.get("branches", {})

    starter_en_by_slug = {slug: en for guides in STARTER_GUIDES.values() for slug, en, _ in guides}
    starter_zh_by_slug = {slug: zh for guides in STARTER_GUIDES.values() for slug, _, zh in guides}

    records: list[dict[str, Any]] = []
    for entry in list_study_dirs(root):
        slug = entry.name
        pmeta = prov_studies.get(slug, {})
        custom_yml = entry / "STUDY.yml"
        custom = _parse_simple_yaml(custom_yml.read_text(encoding="utf-8")) if custom_yml.exists() else {}

        readme = entry / "README.md"
        heading = _extract_heading(readme, slug)
        artifacts = _detect_artifacts(entry)
        subfield = custom.get("subfield") or pmeta.get("subfield") or _infer_subfield(slug)

        rec: dict[str, Any] = {
            "id": custom.get("id") or f"mis-{slug}",
            "slug": slug,
            "path": f"studies/{slug}",
            "title": custom.get("title_en") or heading,
            "title_en": custom.get("title_en") or heading,
            "title_zh": custom.get("title_zh") or heading,
            "subfield": subfield,
            "date": custom.get("date") or pmeta.get("date") or "",
            "artifacts": artifacts,
            "promoted": bool(custom.get("promoted", False)),
            "summary_en": custom.get("summary_en") or starter_en_by_slug.get(slug) or heading,
            "summary_zh": custom.get("summary_zh") or starter_zh_by_slug.get(slug) or heading,
            "source_repo": pmeta.get("source_repo"),
            "primary_branch": pmeta.get("primary_branch"),
            "leaf_branches": pmeta.get("leaf_branches", []),
            "source_commit": pmeta.get("source_commit"),
            "tree_sha": pmeta.get("tree_sha"),
        }
        if custom.get("authors"):
            rec["authors"] = custom["authors"]
        records.append(rec)

    by_slug = {r["slug"]: r for r in records}
    by_subfield: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in records:
        by_subfield[r["subfield"]].append(r)

    all_subfields = [sf for sf in SUBFIELD_ORDER if sf in by_subfield] + sorted(
        sf for sf in by_subfield if sf not in SUBFIELD_ORDER
    )

    lean_total = sum(1 for r in records if "lean4" in r["artifacts"])
    cpp_total = sum(1 for r in records if "cpp" in r["artifacts"])
    py_total = sum(1 for r in records if "python" in r["artifacts"])
    leaf_branches_total = sum(1 for b in prov_branches.values() if b.get("is_leaf"))

    # 1. Write subfield index pages (English-primary with concise bilingual starter guides)
    for sf in all_subfields:
        items = sorted(by_subfield[sf], key=lambda x: (x.get("date", ""), x["slug"]), reverse=True)
        en_title, zh_title, en_desc = SUBFIELD_META.get(sf, (sf, sf, sf))
        lines = [
            f"# {en_title} ({len(items)} studies)",
            "",
            f"{zh_title} · [Hub Home (EN)](../README.md) · [中文总览](../README.zh.md) · [Branch Lineage](research-lines.md)",
            "",
        ]
        guides = [(slug, en, zh) for slug, en, zh in STARTER_GUIDES.get(sf, []) if slug in by_slug]
        if guides:
            lines.append("## Selected Starter Guides / 入门导读")
            lines.append("")
            for slug, en_note, zh_note in guides:
                lines.append(f"- [**`{slug}`**](../studies/{slug}/README.md): {en_note}<br>{zh_note}")
            lines.append("")
            lines.append("## All Studies")
            lines.append("")
        lines.extend(
            [
                "| Study | Title | Artifacts | Source Branch | Date |",
                "| :--- | :--- | :--- | :--- | :--- |",
            ]
        )
        for it in items:
            art = " · ".join(
                {"lean4": "Lean 4", "cpp": "C++", "python": "Python"}.get(a, a) for a in it["artifacts"]
            ) or "Docs"
            title_clean = it["title_en"].replace("|", "\\|")
            pbr = (it.get("primary_branch") or "added").removeprefix("research/")
            lines.append(
                f"| [`{it['slug']}`](../studies/{it['slug']}/README.md) | {title_clean} | {art} | `{pbr}` | {it.get('date', '')} |"
            )
        (index_dir / f"{sf}.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # 2. Write research-lines.md (English-primary)
    leaf_list = sorted((b for b in prov_branches.values() if b.get("is_leaf")), key=lambda x: (x["date"], x["branch"]), reverse=True)
    anc_list = sorted((b for b in prov_branches.values() if not b.get("is_leaf")), key=lambda x: (x["date"], x["branch"]), reverse=True)
    rl_lines = [
        f"# Source Research Branch Lineage ({len(prov_branches)} initial branches)",
        "",
        f"The initial migration covers **{len(leaf_list)} leaf research lines** and **{len(anc_list)} earlier ancestor milestone branches** (strictly contained in downstream leaf lines with zero file conflicts). [Hub Home (EN)](../README.md) · [中文总览](../README.zh.md)",
        "",
        f"## 1. Leaf Research Lines ({len(leaf_list)})",
        "",
        "| Source Repo / Branch | Subfield | Studies | Date | Tip Commit Headline |",
        "| :--- | :--- | :---: | :--- | :--- |",
    ]
    for b in leaf_list:
        short_br = b["branch"].removeprefix("research/")
        repo_short = b["repo"].split("/", 1)[1]
        sf_en = SUBFIELD_META.get(b["subfield"], (b["subfield"], "", ""))[0].split(",")[0]
        head = b["headline"].replace("|", "\\|")
        br_url = f"https://github.com/{b['repo']}/tree/{b['branch']}"
        rl_lines.append(
            f"| `{repo_short}` · [`{short_br}`]({br_url}) | [{sf_en}]({b['subfield']}.md) | {len(b['studies'])} | {b['date']} | {head} |"
        )

    rl_lines.extend(
        [
            "",
            f"## 2. Ancestor Milestone Branches ({len(anc_list)}, contained in leaf lines)",
            "",
            "| Source Branch | Studies | Contained In (Sample Leaf Lines) | Date |",
            "| :--- | :---: | :--- | :--- |",
        ]
    )
    for b in anc_list:
        short_br = b["branch"].removeprefix("research/")
        br_url = f"https://github.com/{b['repo']}/tree/{b['branch']}"
        sample_cont = ", ".join(f"`{c.removeprefix('research/')}`" for c in b["contained_in"][:3])
        if len(b["contained_in"]) > 3:
            sample_cont += f" (+{len(b['contained_in']) - 3} more)"
        rl_lines.append(f"| [`{short_br}`]({br_url}) | {len(b['studies'])} | {sample_cont} | {b['date']} |")

    (index_dir / "research-lines.md").write_text("\n".join(rl_lines) + "\n", encoding="utf-8")

    # 3. Write machine-readable index/studies.json
    studies_json = {
        "schema_version": "1.0",
        "hub_repo": "SHIN09-git/materials-identifiability-studies",
        "counts": {
            "total_studies": len(records),
            "initial_migrated_studies": len(prov_studies),
            "source_branches": len(prov_branches),
            "leaf_research_lines": leaf_branches_total,
            "with_python": py_total,
            "with_cpp": cpp_total,
            "with_lean4": lean_total,
            "by_subfield": {sf: len(by_subfield[sf]) for sf in all_subfields},
        },
        "subfields": [
            {
                "id": sf,
                "title_en": SUBFIELD_META.get(sf, (sf, sf, sf))[0],
                "title_zh": SUBFIELD_META.get(sf, (sf, sf, sf))[1],
                "count": len(by_subfield[sf]),
                "index_path": f"index/{sf}.md",
            }
            for sf in all_subfields
        ],
        "studies": records,
    }
    (index_dir / "studies.json").write_text(
        json.dumps(studies_json, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )

    # 4. Update English README.md
    en_summary = (
        f"> Indexed studies: **{len(records)}** (initial migrated lineage: **{len(prov_studies)}** studies across **{len(prov_branches)}** source branches)"
        f" · Python **{py_total}** · C++ **{cpp_total}** · Lean 4 **{lean_total}**"
    )
    en_sf_lines = [
        "| Subfield | Studies | Scope | Index |",
        "| :--- | :---: | :--- | :--- |",
    ]
    for sf in all_subfields:
        en_title, _, en_desc = SUBFIELD_META.get(sf, (sf, sf, sf))
        en_sf_lines.append(f"| **{en_title}** | **{len(by_subfield[sf])}** | {en_desc} | [`index/{sf}.md`](index/{sf}.md) |")

    en_starter_lines: list[str] = []
    for sf in all_subfields:
        guides = [(slug, en) for slug, en, _ in STARTER_GUIDES.get(sf, []) if slug in by_slug]
        if not guides:
            continue
        en_title = SUBFIELD_META.get(sf, (sf, sf, sf))[0]
        en_starter_lines.append(f"- **{en_title}** ([all {len(by_subfield[sf])} studies](index/{sf}.md))")
        for slug, note in guides:
            en_starter_lines.append(f"  - [`{slug}`](studies/{slug}/README.md): {note}")

    readme_en_path = root / "README.md"
    readme_en = readme_en_path.read_text(encoding="utf-8")
    readme_en = replace_marker(readme_en, "SUMMARY", en_summary)
    readme_en = replace_marker(readme_en, "SUBFIELDS", "\n".join(en_sf_lines))
    if "<!-- AUTO-STARTERS:START -->" in readme_en:
        readme_en = replace_marker(readme_en, "STARTERS", "\n".join(en_starter_lines))
    readme_en_path.write_text(readme_en, encoding="utf-8")

    # 5. Update Chinese README.zh.md (synchronized from the exact same source data)
    readme_zh_path = root / "README.zh.md"
    if readme_zh_path.exists():
        zh_summary = (
            f"> 当前收录：**{len(records)}** 项专题（首批溯源 **{len(prov_studies)}** 项 / **{len(prov_branches)}** 条源分支）"
            f" · 含 Python 复算 **{py_total}** 项 · C++ **{cpp_total}** 项 · Lean 4 **{lean_total}** 项"
        )
        zh_sf_lines = [
            "| 子方向 | 专题数 | 涵盖主题 | 目录入口 |",
            "| :--- | :---: | :--- | :--- |",
        ]
        for sf in all_subfields:
            _, zh_title, en_desc = SUBFIELD_META.get(sf, (sf, sf, sf))
            zh_sf_lines.append(f"| **{zh_title}** | **{len(by_subfield[sf])}** | {en_desc} | [`index/{sf}.md`](index/{sf}.md) |")

        zh_starter_lines: list[str] = []
        for sf in all_subfields:
            guides = [(slug, zh) for slug, _, zh in STARTER_GUIDES.get(sf, []) if slug in by_slug]
            if not guides:
                continue
            zh_title = SUBFIELD_META.get(sf, (sf, sf, sf))[1]
            zh_starter_lines.append(f"- **{zh_title}**（[查看全部 {len(by_subfield[sf])} 项](index/{sf}.md)）")
            for slug, note in guides:
                zh_starter_lines.append(f"  - [`{slug}`](studies/{slug}/README.md)：{note}")

        readme_zh = readme_zh_path.read_text(encoding="utf-8")
        readme_zh = replace_marker(readme_zh, "SUMMARY", zh_summary)
        readme_zh = replace_marker(readme_zh, "SUBFIELDS", "\n".join(zh_sf_lines))
        if "<!-- AUTO-STARTERS:START -->" in readme_zh:
            readme_zh = replace_marker(readme_zh, "STARTERS", "\n".join(zh_starter_lines))
        readme_zh_path.write_text(readme_zh, encoding="utf-8")

    return studies_json


if __name__ == "__main__":
    res = rebuild()
    print(f"Rebuilt hub index: {json.dumps(res['counts'], ensure_ascii=False)}")
