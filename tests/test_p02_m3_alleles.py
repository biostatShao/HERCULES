"""M3 must harmonize base alleles to the target alleles (swap / strand complement) instead of aborting."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from hercules.m3 import integrate_posterior_tables


def _posteriors(tmp_path: Path, n: int = 40):
    rng = np.random.default_rng(1)
    pairs = [("A", "C"), ("A", "G"), ("C", "T"), ("G", "T")]
    a = [pairs[i % 4] for i in range(n)]
    keys = dict(CHR=22, SNP=[f"rs{i}" for i in range(n)], POS=1000 + 10 * np.arange(n), A1=[x[0] for x in a], A2=[x[1] for x in a])
    t = pd.DataFrame({**keys, "BETA": rng.normal(0, 0.02, n), "PIP": 0.5, "VAR_BETA": rng.uniform(1e-5, 1e-4, n)})
    b = pd.DataFrame({**keys, "BETA": t.BETA * 0.8 + rng.normal(0, 0.005, n), "PIP": 0.5, "VAR_BETA": rng.uniform(1e-5, 1e-4, n)})
    return t, b


def _run(tmp_path: Path, t: pd.DataFrame, b: pd.DataFrame, tag: str) -> pd.DataFrame:
    t.to_csv(tmp_path / f"t{tag}.tsv", sep="\t", index=False); b.to_csv(tmp_path / f"b{tag}.tsv", sep="\t", index=False)
    integrate_posterior_tables(tmp_path / f"t{tag}.tsv", tmp_path / f"b{tag}.tsv", tmp_path / f"o{tag}.tsv")
    return pd.read_csv(tmp_path / f"o{tag}.tsv", sep="\t")


def test_swapped_base_alleles_give_the_same_calibrated_posterior(tmp_path: Path) -> None:
    t, b = _posteriors(tmp_path); ref = _run(tmp_path, t, b, "ref")
    s = b.copy(); f = np.arange(len(s)) % 3 == 0
    s.loc[f, ["A1", "A2"]] = s.loc[f, ["A2", "A1"]].to_numpy(); s.loc[f, "BETA"] *= -1
    out = _run(tmp_path, t, s, "swap")
    np.testing.assert_allclose(out.BETA.to_numpy(), ref.BETA.to_numpy(), rtol=0, atol=1e-12)


def test_strand_complement_base_alleles_are_harmonized(tmp_path: Path) -> None:
    t, b = _posteriors(tmp_path); ref = _run(tmp_path, t, b, "ref")
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}; c = b.copy(); f = np.arange(len(c)) % 4 == 1
    c.loc[f, "A1"] = c.loc[f, "A1"].map(comp); c.loc[f, "A2"] = c.loc[f, "A2"].map(comp)
    out = _run(tmp_path, t, c, "comp")
    np.testing.assert_allclose(out.BETA.to_numpy(), ref.BETA.to_numpy(), rtol=0, atol=1e-12)


def test_truly_incompatible_alleles_still_raise(tmp_path: Path) -> None:
    t, b = _posteriors(tmp_path)
    assert (t.loc[0, "A1"], t.loc[0, "A2"]) == ("A", "C")
    b.loc[0, ["A1", "A2"]] = ["A", "G"]                    # neither the same, swapped nor a strand complement of A/C
    with pytest.raises(ValueError, match="Incompatible target/base alleles"):
        _run(tmp_path, t, b, "bad")
