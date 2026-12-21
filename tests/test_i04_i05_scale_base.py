"""Scoring scale switch (raw by default) and the base score as a third Stage-3 predictor (on by default since v1.1.0)."""
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

import hercules.core.model.BayesPRSModel as bpm
from hercules.config import HerculesConfig
from hercules.workflow import _build_stage3_score_matrix, _include_base_score, _score_scale, _stage3_freq_genotype


class _GDL:
    phenotype_likelihood = "gaussian"

    def __init__(self, seen):
        self.seen = seen

    def score(self, beta, standardize_genotype=False):
        self.seen["standardize"] = standardize_genotype
        return np.zeros(3)


def _model():
    model = bpm.BayesPRSModel.__new__(bpm.BayesPRSModel)
    model.post_mean_beta = {22: np.array([0.1, 0.2])}
    model.harmonize_data = lambda gdl: (None, {22: np.array([0.1, 0.2])}, None)
    return model


def test_default_scoring_scale_is_raw():
    seen = {}
    _model().predict(test_gdl=_GDL(seen))
    assert seen["standardize"] is False
    assert _score_scale(SimpleNamespace(ensemble={})) == "raw"
    assert _stage3_freq_genotype(SimpleNamespace(ensemble={}, inputs=SimpleNamespace(target_validation_genotype="v"))) is None


def test_standardized_scale_is_opt_in(monkeypatch):
    monkeypatch.setattr(bpm, "SCORE_SCALE", "standardized")
    seen = {}
    gdl = _GDL(seen)
    gdl.genotype = {}
    _model().predict(test_gdl=gdl)
    assert seen["standardize"] is True
    cfg = SimpleNamespace(ensemble={"score_scale": "standardized"}, inputs=SimpleNamespace(target_validation_genotype="v{chrom}"))
    assert _stage3_freq_genotype(cfg) == "v{chrom}"


def test_config_validates_scale_and_base_flag():
    cfg = HerculesConfig()
    cfg.ensemble["score_scale"] = "logit"
    cfg.ensemble["include_base_score"] = "yes"
    errors = " ".join(str(e) for e in _errors(cfg))
    assert "score_scale" in errors and "include_base_score" in errors


def _errors(cfg):
    try:
        cfg.validate(check_paths=False)
    except Exception as exc:  # validate raises with all errors listed
        return [exc]
    return []


def test_base_score_is_an_optional_third_predictor(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    def fake_score(**kwargs):
        out = Path(f"{kwargs['output_prefix']}.sscore")
        value = {"target_stage1": 1.0, "calibrated_stage2": 2.0, "base_stage1": 3.0}[
            next(k for k in ("target_stage1", "calibrated_stage2", "base_stage1") if k in str(kwargs["output_prefix"]))]
        pd.DataFrame({"#FID": ["a", "b"], "IID": ["a", "b"], "SCORE1_SUM": [value, value]}).to_csv(out, sep="\t", index=False)
        return out

    import hercules.workflow as wf
    monkeypatch.setattr(wf, "run_plink2_score", fake_score)
    for stage in ("HERCULES_M1", "HERCULES_M2"):
        (tmp_path / f"{stage}.22.fit.gz").write_text("x")
    (tmp_path / "HERCULES_M3.22.posterior.tsv").write_text("x")
    base = dict(chromosomes=("22",), target_ancestry="T", temporary_dir=str(tmp_path), tools=SimpleNamespace(plink2="plink2"),
                m2={"secondary_max_sample_size": None})
    two = _build_stage3_score_matrix(SimpleNamespace(**base, ensemble={"include_base_score": False}), cohort="validation", genotype="g{chrom}")
    assert list(two.columns) == ["IID", "target_stage1_score", "calibrated_stage2_score"]
    three = _build_stage3_score_matrix(SimpleNamespace(**base, ensemble={}), cohort="validation", genotype="g{chrom}")
    assert list(three.columns) == ["IID", "target_stage1_score", "calibrated_stage2_score", "base_stage1_score"]
    assert three.base_stage1_score.tolist() == [3.0, 3.0]
    assert _include_base_score(SimpleNamespace(ensemble={})) is True
