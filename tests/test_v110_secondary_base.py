"""v1.1.0: optional secondary base-population model (m2.secondary_max_sample_size) and its Stage-3 predictors."""
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

import hercules.workflow as wf
from hercules.config import HerculesConfig, SummaryStatisticsConfig, InputConfig


def _write_sumstats(path: Path, n: list[float]) -> None:
    pd.DataFrame({"SNP": [f"rs{i}" for i in range(len(n))], "N": n}).to_csv(path, sep="\t", index=False)


def _config(tmp_path: Path, n: list[float], **m2) -> HerculesConfig:
    _write_sumstats(tmp_path / "base.22.tsv", n)
    inputs = InputConfig(summary_statistics=SummaryStatisticsConfig(base_path=str(tmp_path / "base.{chrom}.tsv")))
    return HerculesConfig(
        chromosomes=("22",),
        inputs=inputs,
        output_dir=str(tmp_path / "out"),
        temporary_dir=str(tmp_path / "out" / "tmp"),
        m2=dict(m2),
    )


def _errors(cfg: HerculesConfig) -> str:
    try:
        cfg.validate(check_paths=False)
    except Exception as exc:
        return str(exc)
    return ""


def test_secondary_model_is_on_by_default_for_large_base_gwas(tmp_path: Path) -> None:
    wf._MAX_N_CACHE.clear()
    sub = wf._secondary_base_config(_config(tmp_path, [900000.0, 1100000.0]))
    assert sub is not None
    assert sub.m2["max_sample_size"] == float(wf.DEFAULT_SECONDARY_MAX_SAMPLE_SIZE)
    assert "secondary_max_sample_size" not in sub.m2
    assert Path(sub.temporary_dir) == tmp_path / "out" / "tmp" / wf.SECONDARY_BASE_LABEL
    assert Path(sub.output_dir) == tmp_path / "out" / wf.SECONDARY_BASE_LABEL


def test_secondary_model_skipped_when_cap_does_not_bind_or_disabled(tmp_path: Path) -> None:
    wf._MAX_N_CACHE.clear()
    assert wf._secondary_base_config(_config(tmp_path, [50000.0, 80000.0])) is None
    wf._MAX_N_CACHE.clear()
    assert wf._secondary_base_config(_config(tmp_path, [900000.0], secondary_max_sample_size=None)) is None


def test_secondary_cap_is_validated() -> None:
    assert "secondary_max_sample_size" in _errors(HerculesConfig(m2={"secondary_max_sample_size": 0.5}))
    assert "secondary_max_sample_size" in _errors(HerculesConfig(m1={"secondary_max_sample_size": 100000}))
    assert "secondary_max_sample_size" not in _errors(HerculesConfig(m2={"secondary_max_sample_size": None}))


def test_stage3_adds_secondary_predictors_in_fixed_order(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    values = {"target_stage1": 1.0, "calibrated_stage2": 2.0, "base_stage1": 3.0, "calibrated_stage2_b": 4.0, "base_stage1_b": 5.0}

    def fake_score(**kwargs):
        prefix = str(kwargs["output_prefix"])
        label = Path(prefix).name.split(".")[-2]
        out = Path(f"{prefix}.sscore")
        pd.DataFrame({"#FID": ["a", "b"], "IID": ["a", "b"], "SCORE1_SUM": [values[label]] * 2}).to_csv(out, sep="\t", index=False)
        return out

    monkeypatch.setattr(wf, "run_plink2_score", fake_score)
    tmp = tmp_path / "tmp"
    sec = tmp / wf.SECONDARY_BASE_LABEL
    sec.mkdir(parents=True)
    for stage in ("HERCULES_M1", "HERCULES_M2"):
        (tmp / f"{stage}.22.fit.gz").write_text("x")
    (sec / "HERCULES_M2.22.fit.gz").write_text("x")
    (tmp / "HERCULES_M3.22.posterior.tsv").write_text("x")
    (tmp / "HERCULES_M3.22.secondary.posterior.tsv").write_text("x")
    monkeypatch.setattr(wf, "_secondary_base_config", lambda config: SimpleNamespace(temporary_dir=str(sec)))
    cfg = SimpleNamespace(chromosomes=("22",), target_ancestry="T", temporary_dir=str(tmp), tools=SimpleNamespace(plink2="plink2"), ensemble={})
    table = wf._build_stage3_score_matrix(cfg, cohort="validation", genotype="g{chrom}")
    assert list(table.columns) == [
        "IID", "target_stage1_score", "calibrated_stage2_score", "base_stage1_score",
        "calibrated_stage2_score_b", "base_stage1_score_b",
    ]
    assert table.iloc[0, 1:].tolist() == [1.0, 2.0, 3.0, 4.0, 5.0]
    cfg.ensemble = {"include_base_score": False}
    table = wf._build_stage3_score_matrix(cfg, cohort="validation", genotype="g{chrom}")
    assert list(table.columns) == ["IID", "target_stage1_score", "calibrated_stage2_score", "calibrated_stage2_score_b"]


def test_m3_runs_once_per_base_model(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    calls = []
    monkeypatch.setattr(wf, "_run_m3_for_base", lambda config, **kw: calls.append(kw["suffix"]))
    monkeypatch.setattr(wf, "_secondary_base_config", lambda config: SimpleNamespace(temporary_dir="s", output_dir="o"))
    wf._run_m3(SimpleNamespace(temporary_dir="t", output_dir="u"))
    assert calls == ["", ".secondary"]
    calls.clear()
    monkeypatch.setattr(wf, "_secondary_base_config", lambda config: None)
    wf._run_m3(SimpleNamespace(temporary_dir="t", output_dir="u"))
    assert calls == [""]
