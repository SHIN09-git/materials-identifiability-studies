#!/usr/bin/env python3
"""Integrity, link, incremental-growth, and cross-platform idempotency tests for the L2 hub."""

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


def _link_or_copy_dir(src: Path, dst: Path) -> None:
    """Create a directory symlink when permitted; fall back cleanly to copytree (e.g. Windows WinError 1314)."""
    try:
        dst.symlink_to(src, target_is_directory=True)
    except OSError:
        shutil.copytree(src, dst)


def check_provenance_coverage(root: Path) -> list[str]:
    """Return sorted slugs recorded in data/provenance.json that are missing from studies/."""
    prov = json.loads((root / "data" / "provenance.json").read_text(encoding="utf-8"))
    expected = set(prov.get("studies", {}).keys())
    actual = {p.name for p in rebuild_index.list_study_dirs(root)}
    return sorted(expected - actual)


class TestHubIntegrity(unittest.TestCase):
    def test_index_matches_actual_study_directories(self) -> None:
        idx = json.loads((ROOT / "index" / "studies.json").read_text(encoding="utf-8"))
        fs_dirs = [p.name for p in rebuild_index.list_study_dirs(ROOT)]
        self.assertGreater(len(fs_dirs), 0)
        self.assertEqual(idx["counts"]["total_studies"], len(fs_dirs))
        self.assertEqual([s["slug"] for s in idx["studies"]], fs_dirs)
        # Auxiliary pointer directories must not be counted as studies
        for aux in rebuild_index.AUXILIARY_DIRS:
            self.assertNotIn(aux, fs_dirs)

        missing_readme = [d for d in fs_dirs if not (ROOT / "studies" / d / "README.md").is_file()]
        self.assertEqual(missing_readme, [])

    def test_initial_provenance_studies_preserved(self) -> None:
        missing = check_provenance_coverage(ROOT)
        self.assertEqual(missing, [], f"Original provenance study directories missing: {missing[:10]}")

    def test_sibling_markdown_links_remain_valid_without_exemptions(self) -> None:
        """Check every ../<dir>/<file> markdown link from depth-1 study docs with zero directory exemptions."""
        studies_root = ROOT / "studies"
        all_subdirs = {p.name for p in studies_root.iterdir() if p.is_dir() and not p.name.startswith(".")}
        broken: list[tuple[str, str]] = []
        verified_transport_links = 0

        for md in studies_root.rglob("*.md"):
            rel_parent = md.parent.relative_to(studies_root)
            if len(rel_parent.parts) != 1 or rel_parent.parts[0] in rebuild_index.AUXILIARY_DIRS:
                continue
            text = md.read_text(encoding="utf-8", errors="replace")
            for m in re.finditer(r"\]\(\.\./([A-Za-z0-9_.-]+)(/[^)\s#]*)?", text):
                tgt_dir = m.group(1)
                sub_path = (m.group(2) or "").lstrip("/")
                if tgt_dir == "transport":
                    verified_transport_links += 1
                if tgt_dir not in all_subdirs:
                    broken.append((str(md.relative_to(ROOT)), f"../{tgt_dir}/{sub_path}"))
                elif sub_path and not (studies_root / tgt_dir / sub_path).exists():
                    broken.append((str(md.relative_to(ROOT)), f"../{tgt_dir}/{sub_path}"))

        self.assertGreaterEqual(verified_transport_links, 2)
        self.assertEqual(broken, [], f"Broken sibling markdown links found: {broken[:10]}")

    def test_root_study_yml_has_required_hub_fields(self) -> None:
        meta = rebuild_index._parse_simple_yaml((ROOT / "STUDY.yml").read_text(encoding="utf-8"))
        self.assertEqual(meta["level"], "L2-hub")
        self.assertEqual(meta["domain"], "materials-science")
        self.assertEqual(meta["catalog_file"], "index/studies.json")
        self.assertTrue((ROOT / meta["catalog_file"]).is_file())
        # Static title should not hardcode a brittle count
        self.assertNotRegex(meta["title_zh"], r"\d+\s*项")

    def test_incremental_add_and_missing_original_detection(self) -> None:
        """Verify 3 scenarios: initial snapshot passes, +1 new study passes, -1 original study reports missing slug."""
        with tempfile.TemporaryDirectory() as tmp:
            dst = Path(tmp) / "hub"
            shutil.copytree(ROOT / "studies", dst / "studies")
            shutil.copytree(ROOT / "data", dst / "data")
            shutil.copy2(ROOT / "README.md", dst / "README.md")

            # Scenario 1: initial snapshot
            base_out = rebuild_index.rebuild(root=dst)
            base_n = base_out["counts"]["total_studies"]
            self.assertEqual(check_provenance_coverage(dst), [])

            # Scenario 2: adding a new study passes rebuild and provenance check
            new_dir = dst / "studies" / "zz-demo-next-study"
            new_dir.mkdir()
            (new_dir / "README.md").write_text("# Demo incremental study\n", encoding="utf-8")
            (new_dir / "check.py").write_text("print('ok')\n", encoding="utf-8")
            added_out = rebuild_index.rebuild(root=dst)
            self.assertEqual(added_out["counts"]["total_studies"], base_n + 1)
            self.assertEqual(check_provenance_coverage(dst), [])
            self.assertIn("zz-demo-next-study", [s["slug"] for s in added_out["studies"]])

            # Scenario 3: removing an original provenance study is caught by exact slug name
            victim = "drt-band-identifiability"
            shutil.rmtree(dst / "studies" / victim)
            missing = check_provenance_coverage(dst)
            self.assertEqual(missing, [victim])

    def test_rebuild_is_deterministic_cross_platform(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dst = Path(tmp) / "hub"
            dst.mkdir()
            _link_or_copy_dir(ROOT / "studies", dst / "studies")
            shutil.copytree(ROOT / "data", dst / "data")
            shutil.copy2(ROOT / "README.md", dst / "README.md")
            shutil.copy2(ROOT / "README.zh.md", dst / "README.zh.md")

            out1 = rebuild_index.rebuild(root=dst)
            readme_en1 = (dst / "README.md").read_text(encoding="utf-8")
            readme_zh1 = (dst / "README.zh.md").read_text(encoding="utf-8")
            json1 = (dst / "index" / "studies.json").read_text(encoding="utf-8")

            out2 = rebuild_index.rebuild(root=dst)
            self.assertEqual(out1, out2)
            self.assertEqual(readme_en1, (dst / "README.md").read_text(encoding="utf-8"))
            self.assertEqual(readme_zh1, (dst / "README.zh.md").read_text(encoding="utf-8"))
            self.assertEqual(json1, (dst / "index" / "studies.json").read_text(encoding="utf-8"))
            self.assertIn("[中文版 / Chinese](README.zh.md)", readme_en1)
            self.assertIn("[English](README.md)", readme_zh1)


if __name__ == "__main__":
    unittest.main()
