"""Per-SNP initialization on the spike-and-slab scale (pi-consistent)."""
from types import SimpleNamespace

import numpy as np
import pytest

from hercules.core.model.gridsearch.HerculesGrid import HerculesGrid
from hercules.workflow import _per_snp_prior_cli_args


def _fake(pi, sigma_epsilon, total=None):
    return SimpleNamespace(pi=np.asarray(pi, dtype=np.float32), sigma_epsilon=np.asarray(sigma_epsilon, dtype=np.float32),
                           per_snp_prior_total=total, float_precision="float32", order="F")


def test_equal_variances_reproduce_default_initialization():
    m, h2_ann = 1000, 0.2
    v = np.full(m, h2_ann / m)
    fake = _fake([1e-3, 1e-2, 0.3], [0.9, 0.8, 0.7], total=h2_ann)
    tau = HerculesGrid._pi_consistent_tau_beta(fake, {"1": (1.0 / v)[:, None]})["1"]
    expected = np.array([1e-3, 1e-2, 0.3]) * m / np.array([0.1, 0.2, 0.3])
    assert tau.shape == (m, 3)
    np.testing.assert_allclose(tau[0], expected, rtol=1e-5)
    np.testing.assert_allclose(tau[-1], expected, rtol=1e-5)


def test_annotation_weights_keep_relative_scale_and_total_variance():
    rng = np.random.default_rng(1)
    v = rng.uniform(0.5, 2.0, size=500)
    v = v / v.sum() * 0.15
    fake = _fake([1e-2], [0.85], total=0.15)
    tau = HerculesGrid._pi_consistent_tau_beta(fake, {"1": (1.0 / v)[:, None]})["1"][:, 0]
    np.testing.assert_allclose((1.0 / tau) / (1.0 / tau).mean(), v / v.mean(), rtol=1e-5)
    # expected genetic variance sum_j pi * slab_j equals the candidate h2
    np.testing.assert_allclose(1e-2 * np.sum(1.0 / tau), 0.15, rtol=1e-4)


def test_total_falls_back_to_fitted_snps():
    v = np.full(200, 1.0)  # neutral variance of one (no var_prior column)
    fake = _fake([0.01], [0.9], total=None)
    tau = HerculesGrid._pi_consistent_tau_beta(fake, {"1": (1.0 / v)[:, None]})["1"]
    np.testing.assert_allclose(tau[:, 0], 0.01 * 200 / 0.1, rtol=1e-5)


def test_cli_args_carry_scale_and_total():
    args = _per_snp_prior_cli_args({}, 0.25)
    assert args[args.index("--per-snp-prior-scale") + 1] == "unit_mean"
    assert float(args[args.index("--per-snp-prior-total") + 1]) == pytest.approx(0.25)
    legacy = _per_snp_prior_cli_args({"per_snp_prior": {"scale": "as_is"}})
    assert legacy[legacy.index("--per-snp-prior-scale") + 1] == "as_is"
    assert "--per-snp-prior-total" not in legacy


def test_unit_mean_scale_matches_neutral_initialization_scale():
    v = np.array([0.5, 1.0, 1.5, 1.0]) * 1e-6  # sums to H = 4e-6 over M = 4 SNPs -> mean 1e-6
    fake = SimpleNamespace(per_snp_prior_total=4e-6, per_snp_prior_count=4, float_precision="float64", order="F")
    tau = HerculesGrid._unit_mean_tau_beta(fake, {"1": (1.0 / v)[:, None]})["1"][:, 0]
    np.testing.assert_allclose(1.0 / tau, [0.5, 1.0, 1.5, 1.0], rtol=1e-12)


def test_cli_args_carry_count_for_unit_mean():
    args = _per_snp_prior_cli_args({"per_snp_prior": {"scale": "unit_mean"}}, (0.2, 1000))
    assert args[args.index("--per-snp-prior-scale") + 1] == "unit_mean"
    assert args[args.index("--per-snp-prior-count") + 1] == "1000"
