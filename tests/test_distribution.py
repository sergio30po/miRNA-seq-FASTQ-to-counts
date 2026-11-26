"""Guardrails against study-specific assumptions in the distributed package."""
from __future__ import annotations

import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


class DistributionTests(unittest.TestCase):
    def test_no_study_specific_text_in_user_facing_docs_and_config(self):
        sources = [ROOT / "README.md", ROOT / "docs/METHODS.md",
                   ROOT / "docs/VALIDATION.md", ROOT / "config/pipeline.json"]
        forbidden = ("thesis", "tesis", "caudate", "caudado", "hippocamp", "hipocamp",
                     "alzheimer", "seqplexing", "huca")
        for path in sources:
            content = path.read_text(encoding="utf-8").lower()
            for word in forbidden:
                with self.subTest(path=path.name, word=word):
                    self.assertNotIn(word, content)

    def test_runtime_assets_are_present(self):
        for path in ("Dockerfile", ".dockerignore", "main.nf", "nextflow.config",
                     "bin/run_docker.py", "env/environment.yml", "scripts/pipeline.py"):
            self.assertTrue((ROOT / path).is_file(), path)
        self.assertIsInstance(json.loads((ROOT / "config/pipeline.json").read_text()), dict)


if __name__ == "__main__":
    unittest.main()