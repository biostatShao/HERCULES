"""Duplicate SNP identifiers in a FastGWA input are rejected (as the README states)."""
from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from hercules.sumstats import prepare_fastgwa_sumstats
from test_sumstats import _table


def test_duplicate_snp_identifiers_are_rejected(tmp_path: Path) -> None:
    t = _table(); t = pd.concat([t, t.iloc[[0]]], ignore_index=True); src = tmp_path / "dup.tsv"
    t.to_csv(src, sep="\t", index=False)
    with pytest.raises(ValueError, match="duplicate SNP"):
        prepare_fastgwa_sumstats(src, tmp_path / "out.tsv")
