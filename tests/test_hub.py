#!/usr/bin/env python3
"""Integrity and idempotency tests for materials-identifiability-studies L2 hub."""

from __future__ import annotations

import json
import re
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import rebuild_index  # noqa: E402


class TestHubIntegrity(unittest.TestCase):
    def test_all_755_studies_have_readme_and_match_index(self) -> None:
        idx = json.loads((ROOT / "index" / "studies.json").read_text(encoding="utf-8"))
        fs_dirs = sorted(p.name for p in (ROOT / "studies").iterdir() if p.is_dir() and not p.name.startswith("."))
        self.assertEqual(len(fs_dirs), 755)
        self.assertEqual(idx["counts"]["total_studies"], 755)
        self.assertEqual([s["slug"] for s in idx["studies"]], fs_dirs)

        missing_readme = [d for d in fs_dirs if not (ROOT / "studies" / d / "README.md").is_file()]
        self.assertEqual(missing_readme, [])

    def test_sibling_markdown_links_remain_valid(self) -> None:
        studies_root = ROOT / "studies"
        known_dirs = {p.name for p in studies_root.iterdir() if p.is_dir()}
        broken: list[tuple[str, str]] = []
        # Only 2 historical pointers to upstream ../transport exist in edge-transport
        allowed_upstream = {"transport"}
        for md in studies_root.rglob("*.md"):
            text = md.read_text(encoding="utf-8", errors="replace")
            rel_parent = md.parent.relative_to(studies_root)
            # Only check links from top-level study READMEs (depth 1) where ../ targets sibling study dirs
            if len(rel_parent.parts) != 1:
                continue
            for m in re.finditer(r"\]\(\.\./([A-Za-z0-9_.-]+)(/[^)\s#]*)?", text):
                tgt_dir = m.group(1)
                sub_path = (m.group(2) or "").lstrip("/")
                if tgt_dir in allowed_upstream:
                    continue
                if tgt_dir not in known_dirs:
                    broken.append((str(md.relative_to(ROOT)), f"../{tgt_dir}/{sub_path}"))
                elif sub_path and not (studies_root / tgt_dir / sub_path).exists():
                    broken.append((str(md.relative_to(ROOT)), f"../{tgt_dir}/{sub_path}"))
        self.assertEqual(broken, [], f"Broken sibling markdown links found: {broken[:10]}")

    def test_root_study_yml_has_required_hub_fields(self) -> None:
        meta = rebuild_index._parse_simple_yaml((ROOT / "STUDY.yml").read_text(encoding="utf-8"))
        self.assertEqual(meta["level"], "L2-hub")
        self.assertEqual(meta["domain"], "materials-science")
        self.assertEqual(meta["catalog_file"], "index/studies.json")
        self.assertTrue((ROOT / meta["catalog_file"]).is_file())

    def test_rebuild_is_deterministic_on_temp_copy(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dst = Path(tmp) / "hub"
            dst.mkdir()
            # Symlink studies/ read-only for speed while copying mutable index/data/README
            (dst / "studies").symlink_to(ROOT / "studies")
            shutil.copytree(ROOT / "data", dst / "data")
            shutil.copy2(ROOT / "README.md", dst / "README.md")

            out1 = rebuild_index.rebuild(root=dst)
            readme1 = (dst / "README.md").read_text(encoding="utf-8")
            json1 = (dst / "index" / "studies.json").read_text(encoding="utf-8")

            out2 = rebuild_index.rebuild(root=dst)
            self.assertEqual(out1, out2)
            self.assertEqual(readme1, (dst / "README.md").read_text(encoding="utf-8"))
            self.assertEqual(json1, (dst / "index" / "studies.json").read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
