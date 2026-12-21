"""Target SNPs absent from the base posterior must stay in the calibrated posterior."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from hercules.m3 import integrate_posterior_tables
from test_p02_m3_alleles import _posteriors


def test_target_only_snps_keep_their_target_posterior(tmp_path: Path) -> None:
    t, b = _posteriors(tmp_path)
    t.to_csv(tmp_path / "t.tsv", sep="\t", index=False); b.iloc[5:].to_csv(tmp_path / "b.tsv", sep="\t", index=False)
    integrate_posterior_tables(tmp_path / "t.tsv", tmp_path / "b.tsv", tmp_path / "o.tsv")
    out = pd.read_csv(tmp_path / "o.tsv", sep="\t")
    assert out.SNP.tolist() == t.SNP.tolist()                      # all target SNPs, target order
    np.testing.assert_allclose(out.BETA.to_numpy()[:5], t.BETA.to_numpy()[:5], rtol=1e-12, atol=1e-15)
    np.testing.assert_allclose(out.VAR_BETA.to_numpy()[:5], t.VAR_BETA.to_numpy()[:5], rtol=1e-12, atol=1e-15)
