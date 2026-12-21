"""Plink2 --score is told that the posterior file has a header row."""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

import hercules.scoring as scoring


def test_plink2_score_declares_header(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    seen = {}

    def fake_run(command, **kwargs):
        seen["c"] = [str(x) for x in command]; Path(f"{command[command.index('--out') + 1]}.sscore").write_text("x", encoding="utf-8")
        return SimpleNamespace(stdout="", stderr="")

    monkeypatch.setattr(scoring, "run_process", fake_run)
    scoring.run_plink2_score(plink2="plink2", genotype_prefix="g", score_file="s.tsv", output_prefix=tmp_path / "o", grid=False)
    i = seen["c"].index("--score"); assert "header" in seen["c"][i:i + 7]
