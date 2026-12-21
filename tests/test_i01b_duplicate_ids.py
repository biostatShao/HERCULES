"""Standardized scoring of a cohort whose .bim repeats a variant ID (split multi-allelic site)."""
import shutil

import numpy as np
import pandas as pd
import pytest

from hercules.scoring import run_plink2_freq, run_plink2_score

PLINK2 = shutil.which("plink2")


def _write_bed(prefix, genotypes, bim_rows):
    # genotypes: (n_snps, n_samples) ALT dosage 0/1/2 with A1 = first allele column (counted allele)
    n_snps, n = genotypes.shape
    code = {2: 0b00, 1: 0b10, 0: 0b11}  # PLINK1 bed: 00 = hom A1, 10 = het, 11 = hom A2
    with open(f"{prefix}.bed", "wb") as handle:
        handle.write(bytes([0x6C, 0x1B, 0x01]))
        for row in genotypes:
            out = bytearray()
            for start in range(0, n, 4):
                byte = 0
                for j, g in enumerate(row[start:start + 4]):
                    byte |= code[int(g)] << (2 * j)
                out.append(byte)
            handle.write(bytes(out))
    pd.DataFrame(bim_rows).to_csv(f"{prefix}.bim", sep="\t", header=False, index=False)
    pd.DataFrame({"f": [f"s{i}" for i in range(n)], "i": [f"s{i}" for i in range(n)], "p": 0, "m": 0, "s": 1, "y": -9}).to_csv(
        f"{prefix}.fam", sep=" ", header=False, index=False)


@pytest.mark.skipif(PLINK2 is None, reason="plink2 not on PATH")
def test_frequency_and_standardized_score_tolerate_duplicate_ids(tmp_path):
    rng = np.random.default_rng(3)
    g = rng.integers(0, 3, size=(3, 40))
    bim = [[22, "rsA", 0, 100, "A", "G"], [22, "rsDUP", 0, 200, "C", "T"], [22, "rsDUP", 0, 200, "C", "A"]]
    prefix = tmp_path / "cohort"
    _write_bed(prefix, g, bim)
    freq = run_plink2_freq(plink2=PLINK2, genotype_prefix=prefix, output_prefix=tmp_path / "freq")
    ids = pd.read_csv(freq, sep="\t")["ID"]
    assert ids.is_unique and set(ids) == {"rsA", "rsDUP"}
    weights = tmp_path / "w.tsv"
    pd.DataFrame({"CHR": [22, 22], "SNP": ["rsA", "rsDUP"], "POS": [100, 200], "A1": ["A", "C"], "A2": ["G", "T"], "BETA": [0.5, -0.2]}).to_csv(
        weights, sep="\t", index=False)
    out = run_plink2_score(plink2=PLINK2, genotype_prefix=prefix, score_file=weights, output_prefix=tmp_path / "s", grid=False,
                           standardize=True, read_freq=freq)
    assert out.is_file()
