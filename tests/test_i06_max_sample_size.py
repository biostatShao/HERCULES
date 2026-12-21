"""Max_sample_size caps N while keeping the standardized marginal effect z/sqrt(N)."""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from hercules.sumstats import prepare_fastgwa_sumstats


def _write(path: Path) -> Path:
    pd.DataFrame({"CHR": [1, 1], "SNP": ["rs1", "rs2"], "POS": [10, 20], "A1": ["A", "C"], "A2": ["G", "T"],
                  "N": [900000, 50000], "AF1": [0.3, 0.2], "BETA": [0.01, -0.02], "SE": [0.002, 0.008], "P": [1e-6, 0.01]}).to_csv(path, sep="\t", index=False)
    return path


def test_cap_keeps_standardized_effect(tmp_path: Path) -> None:
    src = _write(tmp_path / "s.tsv")
    out = pd.read_csv(prepare_fastgwa_sumstats(src, tmp_path / "o.tsv", max_sample_size=100000).path, sep="\t")
    raw = pd.read_csv(src, sep="\t")
    np.testing.assert_allclose(out["N"], [100000, 50000])
    np.testing.assert_allclose(out["BETA"] / out["SE"] / np.sqrt(out["N"]), raw["BETA"] / raw["SE"] / np.sqrt(raw["N"]), rtol=1e-12)
    assert out.loc[1, "SE"] == pytest.approx(0.008)


def test_no_cap_is_unchanged(tmp_path: Path) -> None:
    src = _write(tmp_path / "s.tsv")
    out = pd.read_csv(prepare_fastgwa_sumstats(src, tmp_path / "o.tsv").path, sep="\t")
    raw = pd.read_csv(src, sep="\t")
    np.testing.assert_allclose(out["N"], raw["N"]); np.testing.assert_allclose(out["SE"], raw["SE"])


def test_invalid_cap_rejected(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="max_sample_size"):
        prepare_fastgwa_sumstats(_write(tmp_path / "s.tsv"), tmp_path / "o.tsv", max_sample_size=0)
