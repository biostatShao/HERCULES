"""One (pi, sigma_epsilon) candidate selected genome-wide (manuscript Methods) instead of one per chromosome."""
from __future__ import annotations

import gzip
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

import hercules.workflow as wf
from hercules.core.model.gridsearch.HyperparameterGrid import HyperparameterGrid
from hercules.selection import candidate_metrics, read_phenotype, select_candidate, write_selected_posterior
from hercules.stages import STAGES


def test_candidate_metrics_r2_and_auc() -> None:
    rng = np.random.default_rng(1); y = rng.normal(size=200); S = np.column_stack([rng.normal(size=200), y + rng.normal(size=200), y])
    r2 = candidate_metrics(S, y, binary=False)
    np.testing.assert_allclose(r2, [np.corrcoef(S[:, j], y)[0, 1] ** 2 for j in range(3)], rtol=1e-12)
    b = (y > 0).astype(float); auc = candidate_metrics(S, b, binary=True)
    assert auc[2] == pytest.approx(1.0) and 0.3 < auc[0] < 0.7


def test_select_candidate_first_best_and_ignores_nan() -> None:
    assert select_candidate(np.array([0.1, np.nan, 0.3, 0.3])) == 2
    with pytest.raises(ValueError):
        select_candidate(np.array([np.nan, np.nan]))


def test_read_phenotype_with_and_without_header(tmp_path: Path) -> None:
    (tmp_path / "a").write_text("f1 i1 0.5\nf2 i2 1.5\n"); (tmp_path / "b").write_text("FID IID y\nf1 i1 0.5\nf2 i2 NA\n")
    assert read_phenotype(tmp_path / "a").to_dict() == {"i1": 0.5, "i2": 1.5}
    assert read_phenotype(tmp_path / "b").to_dict() == {"i1": 0.5}


def _grid_table(path: Path, chrom: int, n_snp: int, k: int, rng) -> pd.DataFrame:
    t = pd.DataFrame({"CHR": chrom, "SNP": [f"rs{chrom}_{i}" for i in range(n_snp)], "POS": np.arange(n_snp) + 1, "A1": "A", "A2": "G"})
    for kind in ("BETA", "PIP", "VAR_BETA"):
        for j in range(k):
            t[f"{kind}_{j}"] = rng.uniform(0.01, 0.1, n_snp)
    with gzip.open(path, "wt") as h:
        t.to_csv(h, sep="\t", index=False)
    return t


def test_write_selected_posterior(tmp_path: Path) -> None:
    t = _grid_table(tmp_path / "b.gz", 22, 5, 3, np.random.default_rng(0))
    write_selected_posterior(tmp_path / "b.gz", 1, tmp_path / "s.gz")
    s = pd.read_csv(tmp_path / "s.gz", sep="\t")
    assert list(s.columns) == ["CHR", "SNP", "POS", "A1", "A2", "BETA", "PIP", "VAR_BETA"]
    np.testing.assert_allclose(s.BETA, t.BETA_1); np.testing.assert_allclose(s.VAR_BETA, t.VAR_BETA_1)


def test_genome_wide_pi_grid_uses_supplied_snp_count() -> None:
    g = HyperparameterGrid(pi_steps=10, sigma_epsilon_steps=10); g.n_snps = 1_200_000; g.generate_pi_grid(steps=10)
    assert len(g.pi) == 10 and g.pi.min() == pytest.approx(1e-6) and g.pi.max() < 1


def test_select_genome_wide_scores_all_chromosomes_and_rewrites_selection(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    rng = np.random.default_rng(3); K = 3; n = 60; iids = [f"i{i}" for i in range(n)]
    tmp = tmp_path / "tmp"; out = tmp_path / "out"; tmp.mkdir(); out.mkdir()
    pre = STAGES["m1"].output_prefix; per_chrom = {}
    for c in ("1", "2"):
        _grid_table(tmp / f"{pre}.{c}.beta.gz", int(c), 4, K, rng)
        pd.DataFrame({"sigma_epsilon": [0.9, 0.95, 0.99], "pi": [0.01, 0.1, 0.5], "Validation_R2": 0.0}).to_csv(tmp / f"{pre}.{c}.validation", sep="\t", index=False)
        (tmp / f"{pre}.{c}.fit.gz").write_bytes(gzip.compress(b"per-chromosome\n"))
        per_chrom[c] = rng.normal(size=(n, K))
    y = per_chrom["1"][:, 2] + per_chrom["2"][:, 2] + 0.1 * rng.normal(size=n)   # candidate 2 is best only genome-wide
    per_chrom["1"][:, 0] += 3 * y                                                 # ...while chr1 alone would prefer candidate 0
    pheno = tmp_path / "val.pheno"; pheno.write_text("".join(f"f{i} {iid} {v}\n" for i, (iid, v) in enumerate(zip(iids, y))))
    per_chrom["2"][:, 0] -= 3 * y
    calls = []

    def fake_freq(**kw):
        p = Path(f'{kw["output_prefix"]}.afreq'); p.write_text("#CHROM\tID\tREF\tALT\tALT_FREQS\tOBS_CT\n1\trs\tA\tG\t0.3\t10\n"); return p

    def fake_score(**kw):
        calls.append(kw); c = str(kw["genotype_prefix"]).rsplit("chr", 1)[1]
        t = pd.DataFrame({"#FID": iids, "IID": iids}); t[[f"SCORE{j + 1}_SUM" for j in range(K)]] = per_chrom[c]
        p = Path(f'{kw["output_prefix"]}.sscore'); t.to_csv(p, sep="\t", index=False); return p

    monkeypatch.setattr(wf, "run_plink2_freq", fake_freq); monkeypatch.setattr(wf, "run_plink2_score", fake_score)
    config = SimpleNamespace(chromosomes=("1", "2"), temporary_dir=str(tmp), output_dir=str(out), tools=SimpleNamespace(plink2="plink2"),
                             inputs=SimpleNamespace(trait_type="quantitative"), checkpoint=SimpleNamespace(enabled=True, resume=True))
    best = wf._select_genome_wide(config, STAGES["m1"], ancestry="AFR", validation_genotype="val/chr{chrom}", validation_phenotype=str(pheno),
                                  validation_keep="", config_hash="h")
    assert best == 2 and len(calls) == 2 and all((not c["standardize"]) and c["score_col_nums"] == "6-8" for c in calls)  # raw by default since I04
    for c in ("1", "2"):
        sel = pd.read_csv(tmp / f"{pre}.{c}.fit.gz", sep="\t"); grid = pd.read_csv(tmp / f"{pre}.{c}.beta.gz", sep="\t")
        np.testing.assert_allclose(sel.BETA, grid.BETA_2)
        assert gzip.decompress((tmp / f"{pre}.{c}.per-chromosome.fit.gz").read_bytes()) == b"per-chromosome\n"
        hyp = pd.read_csv(tmp / f"{pre}.{c}.hyp", sep="\t").set_index("Parameter").Value
        assert float(hyp["Residual_variance"]) == pytest.approx(0.99) and float(hyp["Proportion_causal"]) == pytest.approx(0.5)
    rec = json.loads((out / f"{pre}.genome-wide-selection.json").read_text()); assert rec["candidate"] == 2
    calls.clear()
    assert wf._select_genome_wide(config, STAGES["m1"], ancestry="AFR", validation_genotype="val/chr{chrom}", validation_phenotype=str(pheno),
                                  validation_keep="", config_hash="h") == 2 and not calls   # resumed from the record


def test_selection_mode_validation() -> None:
    assert wf._selection_mode({}) == "genome_wide" and wf._selection_mode({"selection": "per_chromosome"}) == "per_chromosome"
    with pytest.raises(Exception):
        wf._selection_mode({"selection": "other"})
