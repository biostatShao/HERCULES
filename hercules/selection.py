"""Genome-wide selection of one Stage-1 grid candidate.

The manuscript (Methods, "Hyperparameter grid and validation-based model selection") describes ONE 10 x 10 grid of
(pi, sigma_epsilon) per ancestry-specific analysis and retains the single combination with the largest validation R2
(quantitative) or AUC (binary). The 1.0.2 workflow fitted and selected every chromosome separately, so each chromosome
received its own (pi, sigma_epsilon) and therefore its own shrinkage level; summing such chromosome scores weights the
chromosomes inconsistently. Here all chromosomes share one grid (pi grid from the genome-wide M), every candidate is
scored genome-wide on the validation cohort (standardized genotypes, P01/P08), and the one candidate with the best
genome-wide metric is written as the selected posterior of every chromosome.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pandas as pd

VARIANT_COLUMNS = ["CHR", "SNP", "POS", "A1", "A2"]


def read_phenotype(path: str | Path) -> pd.Series:
    """Validation phenotype in magenpy/PLINK layout (FID IID value, whitespace separated, optional header) -> by IID."""
    table = pd.read_csv(path, sep=r"\s+", header=None, dtype=str)
    if table.shape[1] < 3:
        raise ValueError(f"Validation phenotype needs FID, IID and a phenotype column: {path}")
    if pd.to_numeric(table.iloc[:1, 2], errors="coerce").isna().all():
        table = table.iloc[1:]
    values = pd.to_numeric(table.iloc[:, 2], errors="coerce")
    series = pd.Series(values.to_numpy(dtype=np.float64), index=table.iloc[:, 1].astype(str).to_numpy())
    series = series[np.isfinite(series.to_numpy())]
    if series.index.duplicated().any():
        raise ValueError(f"Validation phenotype contains duplicate IIDs: {path}")
    return series


def candidate_metrics(scores: np.ndarray, phenotype: np.ndarray, binary: bool) -> np.ndarray:
    """Validation R2 (squared Pearson correlation) or AUC of every candidate column."""
    scores = np.asarray(scores, dtype=np.float64); y = np.asarray(phenotype, dtype=np.float64)
    if binary:
        from scipy.stats import rankdata

        cases = y == np.max(y); n1 = cases.sum(); n0 = len(y) - n1
        if n1 == 0 or n0 == 0:
            raise ValueError("Binary validation phenotype must contain cases and controls")
        out = []
        for j in range(scores.shape[1]):
            r = rankdata(scores[:, j]); out.append((r[cases].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))
        return np.asarray(out)
    sc = scores - scores.mean(0); yc = y - y.mean(); den = (sc ** 2).sum(0) * (yc ** 2).sum()
    with np.errstate(invalid="ignore", divide="ignore"):
        r2 = np.where(den > 0, (sc.T @ yc) ** 2 / den, np.nan)
    return r2


def select_candidate(metrics: np.ndarray) -> int:
    """Index of the best candidate (first one on ties); candidates without a finite metric are never selected."""
    metrics = np.asarray(metrics, dtype=np.float64)
    if not np.isfinite(metrics).any():
        raise ValueError("No grid candidate has a finite genome-wide validation metric")
    return int(np.nanargmax(np.where(np.isfinite(metrics), metrics, -np.inf)))


def write_selected_posterior(beta_path: str | Path, candidate: int, output_path: str | Path) -> Path:
    """Write candidate `candidate` of a grid posterior table (CHR SNP POS A1 A2 BETA_i PIP_i VAR_BETA_i) in the
    selected-posterior layout (CHR SNP POS A1 A2 BETA PIP VAR_BETA)."""
    table = pd.read_csv(beta_path, sep="\t")
    columns = [f"BETA_{candidate}", f"PIP_{candidate}", f"VAR_BETA_{candidate}"]
    missing = [c for c in VARIANT_COLUMNS + columns if c not in table.columns]
    if missing:
        raise ValueError(f"Grid posterior {beta_path} lacks columns: {', '.join(missing)}")
    out = table[VARIANT_COLUMNS + columns].copy(); out.columns = VARIANT_COLUMNS + ["BETA", "PIP", "VAR_BETA"]
    output_path = Path(output_path)
    with gzip.open(output_path, "wt", encoding="utf-8") as handle:
        out.to_csv(handle, sep="\t", index=False)
    return output_path
