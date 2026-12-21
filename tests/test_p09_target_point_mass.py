"""A target SNP whose posterior collapsed to a point mass at zero (BETA = VAR_BETA = 0) must not abort M3."""
from pathlib import Path

import pandas as pd
import pytest

from hercules.m3 import integrate_posterior_tables


def _write(path: Path, beta, var) -> Path:
    pd.DataFrame({"CHR": [1, 1, 1], "SNP": ["rs1", "rs2", "rs3"], "POS": [10, 20, 30], "A1": ["A", "C", "G"],
                  "A2": ["G", "T", "A"], "BETA": beta, "PIP": [0.5, 0.0, 0.5], "VAR_BETA": var}).to_csv(path, sep="\t", index=False)
    return path


def test_target_point_mass_passes_through_with_zero_effect(tmp_path: Path) -> None:
    target = _write(tmp_path / "t.tsv", [0.02, 0.0, -0.01], [1e-4, 0.0, 2e-4])
    base = _write(tmp_path / "b.tsv", [0.03, 0.01, -0.02], [1e-5, 1e-5, 1e-5])
    out = integrate_posterior_tables(target, base, tmp_path / "o.tsv", diagnostics_path=tmp_path / "d.tsv")
    table = pd.read_csv(out, sep="\t")
    assert table["SNP"].tolist() == ["rs1", "rs2", "rs3"]
    row = table.set_index("SNP").loc["rs2"]
    assert row["BETA"] == 0.0 and row["VAR_BETA"] == 0.0
    assert pd.read_csv(tmp_path / "d.tsv", sep="\t").set_index("SNP").loc["rs2", "ITERATIONS"] == 0


def test_target_zero_variance_with_nonzero_effect_still_raises(tmp_path: Path) -> None:
    target = _write(tmp_path / "t.tsv", [0.02, 0.01, -0.01], [1e-4, 0.0, 2e-4])
    base = _write(tmp_path / "b.tsv", [0.03, 0.01, -0.02], [1e-5, 1e-5, 1e-5])
    with pytest.raises(ValueError, match="VAR_BETA"):
        integrate_posterior_tables(target, base, tmp_path / "o.tsv")
