"""A base SNP with BETA = VAR_BETA = 0 (float32 PIP underflow) must not abort M3."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from hercules.m3 import integrate_posterior_tables
from test_p02_m3_alleles import _posteriors


def test_zero_variance_base_snp_keeps_target_posterior(tmp_path: Path) -> None:
    t, b = _posteriors(tmp_path); b.loc[:2, ["BETA", "VAR_BETA"]] = 0.0
    t.to_csv(tmp_path / "t.tsv", sep="\t", index=False); b.to_csv(tmp_path / "b.tsv", sep="\t", index=False)
    integrate_posterior_tables(tmp_path / "t.tsv", tmp_path / "b.tsv", tmp_path / "o.tsv")
    out = pd.read_csv(tmp_path / "o.tsv", sep="\t")
    assert len(out) == len(t) and np.isfinite(out.BETA).all() and (out.VAR_BETA > 0).all()
    np.testing.assert_allclose(out.BETA.to_numpy()[:3], t.BETA.to_numpy()[:3], rtol=1e-12, atol=1e-15)


def test_negative_base_variance_still_raises(tmp_path: Path) -> None:
    t, b = _posteriors(tmp_path); b.loc[0, "VAR_BETA"] = -1e-6
    t.to_csv(tmp_path / "t.tsv", sep="\t", index=False); b.to_csv(tmp_path / "b.tsv", sep="\t", index=False)
    with pytest.raises(ValueError, match="VAR_BETA"):
        integrate_posterior_tables(tmp_path / "t.tsv", tmp_path / "b.tsv", tmp_path / "o.tsv")
