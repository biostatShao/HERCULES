"""Variants monomorphic in the scoring cohort must be left out of standardized scoring
(PLINK2 variance-standardize aborts on them: 'estimated allele frequency is zero or NaN, but not all dosages are zero')."""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

import hercules.scoring as scoring
from hercules.core.model.BayesPRSModel import BayesPRSModel
from hercules.workflow import _build_stage3_score_matrix


def test_grid_validation_drops_monomorphic_variants(monkeypatch: pytest.MonkeyPatch) -> None:
    import hercules.core.model.BayesPRSModel as _bpm
    monkeypatch.setattr(_bpm, "SCORE_SCALE", "standardized")  # standardized scoring is opt-in
    seen = {}

    class FakeGDL:
        phenotype_likelihood = "gaussian"
        genotype = {22: SimpleNamespace(maf=np.array([0.0, 0.2, 1.0, np.nan]))}

        def score(self, beta, standardize_genotype=False):
            seen["beta"] = beta[22]; return np.zeros(3)

    model = BayesPRSModel.__new__(BayesPRSModel)
    model.post_mean_beta = {22: np.ones((4, 2))}
    model.harmonize_data = lambda gdl=None, parameter_table=None: (None, {22: np.ones((4, 2))}, None)
    model.predict(test_gdl=FakeGDL())
    np.testing.assert_array_equal(seen["beta"], [[0, 0], [1, 1], [0, 0], [0, 0]])


def test_write_monomorphic_variants(tmp_path: Path) -> None:
    f = tmp_path / "x.afreq"
    f.write_text("#CHROM\tID\tREF\tALT\tALT_FREQS\tOBS_CT\n22\trs1\tA\tG\t0\t10\n22\trs2\tA\tG\t0.4\t10\n22\trs3\tA\tG\t1\t10\n22\trs4\tA\tG\tNaN\t0\n", encoding="utf-8")
    out = scoring.write_monomorphic_variants(f)
    assert out is not None and out.read_text().split() == ["rs1", "rs3", "rs4"]
    g = tmp_path / "y.afreq"; g.write_text("#CHROM\tID\tREF\tALT\tALT_FREQS\tOBS_CT\n22\trs2\tA\tG\t0.4\t10\n", encoding="utf-8")
    assert scoring.write_monomorphic_variants(g) is None


def test_stage3_excludes_monomorphic_variants(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    config = SimpleNamespace(chromosomes=("22",), target_ancestry="T", temporary_dir=str(tmp_path), tools=SimpleNamespace(plink2="plink2"),
                             ensemble={"include_base_score": False}, m2={"secondary_max_sample_size": None})
    (tmp_path / "HERCULES_M1.22.fit.gz").write_text("fixture", encoding="utf-8")
    (tmp_path / "HERCULES_M3.22.posterior.tsv").write_text("fixture", encoding="utf-8")
    commands = []

    def fake_run(command, **kwargs):
        command = [str(x) for x in command]; commands.append(command); out = command[command.index("--out") + 1]
        if "--freq" in command:
            Path(f"{out}.afreq").write_text("#CHROM\tID\tREF\tALT\tALT_FREQS\tOBS_CT\n22\trs1\tA\tG\t0\t10\n22\trs2\tA\tG\t0.4\t10\n", encoding="utf-8")
        else:
            Path(f"{out}.sscore").write_text("x", encoding="utf-8")
        return SimpleNamespace(stdout="", stderr="")

    monkeypatch.setattr(scoring, "run_process", fake_run)
    monkeypatch.setattr("hercules.workflow._aggregate_single_score", lambda paths, p, col: pd.DataFrame({"IID": ["s1"], col: [0.1]}))
    _build_stage3_score_matrix(config, cohort="validation", genotype="v{chrom}", freq_genotype="v{chrom}")
    scores = [c for c in commands if "--score" in c]
    assert len(scores) == 2
    for c in scores:
        assert "--exclude" in c and Path(c[c.index("--exclude") + 1]).read_text().split() == ["rs1"]
