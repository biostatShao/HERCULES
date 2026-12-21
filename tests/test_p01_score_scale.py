"""Posterior effects are on the standardized-genotype scale and must be scored on standardized genotypes."""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

import hercules.scoring as scoring
from hercules.core.model.BayesPRSModel import BayesPRSModel
from hercules.workflow import _build_stage3_score_matrix


def test_plink2_score_standardizes_with_reference_frequencies(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    seen = {}

    def fake_run(command, **kwargs):
        seen["command"] = [str(x) for x in command]
        Path(f"{command[command.index('--out') + 1]}.sscore").write_text("x", encoding="utf-8")
        return SimpleNamespace(stdout="", stderr="")

    monkeypatch.setattr(scoring, "run_process", fake_run)
    scoring.run_plink2_score(plink2="plink2", genotype_prefix="g", score_file="s.tsv", output_prefix=tmp_path / "o",
                             grid=False, standardize=True, read_freq=tmp_path / "f.afreq")
    assert "variance-standardize" in seen["command"]
    assert seen["command"][seen["command"].index("--read-freq") + 1] == str(tmp_path / "f.afreq")


def test_stage3_scores_both_cohorts_with_validation_frequencies(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    config = SimpleNamespace(chromosomes=("22",), target_ancestry="TARGET", temporary_dir=str(tmp_path), tools=SimpleNamespace(plink2="plink2"),
                             ensemble={"include_base_score": False}, m2={"secondary_max_sample_size": None})
    (tmp_path / "HERCULES_M1.22.fit.gz").write_text("fixture", encoding="utf-8")
    (tmp_path / "HERCULES_M3.22.posterior.tsv").write_text("fixture", encoding="utf-8")
    calls, freqs = [], []

    def fake_freq(**kwargs):
        freqs.append(kwargs["genotype_prefix"]); out = Path(f'{kwargs["output_prefix"]}.afreq')
        out.write_text("#CHROM\tID\tREF\tALT\tALT_FREQS\tOBS_CT\n22\trs1\tA\tG\t0.3\t10\n", encoding="utf-8"); return out

    def fake_score(**kwargs):
        calls.append((kwargs.get("standardize"), kwargs.get("read_freq")))
        out = Path(f'{kwargs["output_prefix"]}.sscore'); out.write_text("x", encoding="utf-8"); return out

    def fake_aggregate(paths, intermediate_path, output_column):
        return pd.DataFrame({"IID": ["s1", "s2"], output_column: [0.1, 0.2]})

    monkeypatch.setattr("hercules.workflow.run_plink2_freq", fake_freq)
    monkeypatch.setattr("hercules.workflow.run_plink2_score", fake_score)
    monkeypatch.setattr("hercules.workflow._aggregate_single_score", fake_aggregate)
    for cohort, geno in (("validation", "val{chrom}"), ("test", "test{chrom}")):
        _build_stage3_score_matrix(config, cohort=cohort, genotype=geno, freq_genotype="val{chrom}")
    assert freqs == ["val22"]                                    # computed once, on the validation cohort
    assert all(std is True and Path(f).name == "HERCULES_stage3.freq.22.afreq" for std, f in calls) and len(calls) == 4


def test_grid_validation_prediction_uses_standardized_genotypes(monkeypatch: pytest.MonkeyPatch) -> None:
    import hercules.core.model.BayesPRSModel as _bpm
    monkeypatch.setattr(_bpm, "SCORE_SCALE", "standardized")  # standardized scoring is opt-in
    seen = {}

    class FakeGDL:
        phenotype_likelihood = "gaussian"

        def score(self, beta, standardize_genotype=False):
            seen["standardize"] = standardize_genotype; return np.zeros(3)

        def predict(self, beta):
            seen["standardize"] = False; return np.zeros(3)

    model = BayesPRSModel.__new__(BayesPRSModel)
    model.post_mean_beta = {22: np.ones((2, 1))}
    model.harmonize_data = lambda gdl=None, parameter_table=None: (None, {22: np.ones((2, 1))}, None)
    model.predict(test_gdl=FakeGDL())
    assert seen["standardize"] is True
