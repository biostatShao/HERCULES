"""Executable HERCULES orchestration around the recovered scientific runtime."""

from __future__ import annotations

import json
import os
import shutil
import sys
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from . import __version__
from .config import HerculesConfig
from .exceptions import HerculesError
from .m3 import M3_SCIENTIFIC_MODEL, integrate_posterior_tables
from .manifest import RunManifest, checkpoint_matches, checkpoint_path, configuration_hash
from .process import run_process
from .resources import ensemble_script_path
from .scoring import aggregate_score_files, run_plink2_freq, run_plink2_score, write_monomorphic_variants
from .selection import candidate_metrics, read_phenotype, select_candidate, write_selected_posterior
from .stages import STAGES, StageSpec, execution_order
from .sumstats import VARIANCE_PRIOR_COLUMN
from .sumstats import prepare_fastgwa_sumstats


STAGE3_SCIENTIFIC_MODEL = "two-score-validation-trained-superlearner-v2"
STAGE1_SELECTION_MODEL = "genome-wide-single-candidate-v1+pi-consistent-init-v1+score-scale-v1"   # genome-wide selection (manuscript Methods)


@dataclass(frozen=True, slots=True)
class WorkflowPlan:
    trait: str
    configuration_hash: str
    stages: tuple[StageSpec, ...]
    output_dir: Path

    def as_dict(self) -> dict[str, Any]:
        return {
            "trait": self.trait,
            "configuration_hash": self.configuration_hash,
            "stages": [stage.stage_id for stage in self.stages],
            "output_dir": str(self.output_dir),
        }


def plan_workflow(config: HerculesConfig, target: str = "ensemble") -> WorkflowPlan:
    stages = execution_order(target)
    return WorkflowPlan(
        trait=config.trait_name,
        configuration_hash=_configuration_hash(config),
        stages=stages,
        output_dir=Path(config.output_dir),
    )


def execute_workflow(config: HerculesConfig, target: str = "ensemble") -> None:
    """Execute M1/M2/M3 and ensemble stages through *target*.

    M1 and M2 invoke the installed HERCULES inference module. M3 retains the
    validated integration equations, including the current variance-column
    interpretation. R is used for the final SuperLearner procedure.

    The workflow is designed to preserve identified scientific defaults, but
    scientific equivalence is only established for components explicitly
    reported in ``docs/BASELINE_BEHAVIOR.md``.
    """

    output_dir = Path(config.output_dir).resolve()
    temporary_dir = Path(config.temporary_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    temporary_dir.mkdir(parents=True, exist_ok=True)
    manifest = create_manifest(config, target)
    manifest.write(output_dir / "run-manifest.json")

    for stage in execution_order(target):
        if stage.stage_id in {"m1", "m2"}:
            _run_inference_stage(config, stage.stage_id)
            if stage.stage_id == "m2":
                secondary = _secondary_base_config(config)
                if secondary is not None:
                    Path(secondary.temporary_dir).mkdir(parents=True, exist_ok=True)
                    Path(secondary.output_dir).mkdir(parents=True, exist_ok=True)
                    _run_inference_stage(secondary, "m2")
        elif stage.stage_id == "m3":
            _run_m3(config)
        elif stage.stage_id == "ensemble":
            _run_ensemble(config)
        else:  # pragma: no cover - guarded by the stage registry
            raise HerculesError(f"Unsupported workflow stage: {stage.stage_id}")


def create_manifest(config: HerculesConfig, target: str = "ensemble") -> RunManifest:
    plan = plan_workflow(config, target)
    return RunManifest.create(
        version=__version__,
        trait=config.trait_name,
        config=config.as_dict(),
        stages=tuple(stage.stage_id for stage in plan.stages),
    )


def _run_inference_stage(config: HerculesConfig, stage_id: str) -> None:
    """Run M1 or M2. When ``max_sample_size`` is a list, the stage is fitted once per sample-size
    cap and the cap is selected together with (pi, sigma_epsilon) on the same genome-wide validation metric."""

    model_config = config.m1 if stage_id == "m1" else config.m2
    caps = model_config.get("max_sample_size")
    if not isinstance(caps, (list, tuple)):
        _run_inference_stage_single(config, stage_id)
        return
    if _selection_mode(model_config) != "genome_wide":
        raise HerculesError("A list of max_sample_size values needs genome-wide selection")
    stage = STAGES[stage_id]
    records = []
    for index, cap in enumerate(caps):
        label = f"{stage.output_prefix}.samplesize{index}"
        sub_model = dict(model_config, max_sample_size=cap)
        sub = replace(
            config,
            output_dir=str(Path(config.output_dir) / label),
            temporary_dir=str(Path(config.temporary_dir) / label),
            **{stage_id: sub_model},
        )
        Path(sub.temporary_dir).mkdir(parents=True, exist_ok=True)
        Path(sub.output_dir).mkdir(parents=True, exist_ok=True)
        _run_inference_stage_single(sub, stage_id)
        record = json.loads(
            (Path(sub.output_dir) / f"{stage.output_prefix}.genome-wide-selection.json").read_text(encoding="utf-8")
        )
        records.append({"index": index, "max_sample_size": cap, "output_dir": sub.output_dir,
                        "temporary_dir": sub.temporary_dir, **{k: record[k] for k in ("candidate", "metric", "sigma_epsilon", "pi")}})
    best = max(records, key=lambda r: (r["metric"], -r["index"]))
    pd.DataFrame(records).assign(selected=lambda t: t["index"] == best["index"]).to_csv(
        Path(config.output_dir) / f"{stage.output_prefix}.sample-size-selection.tsv", sep="\t", index=False
    )
    Path(config.temporary_dir).mkdir(parents=True, exist_ok=True)
    for chromosome in config.chromosomes:
        for suffix in ("fit.gz", "beta.gz", "hyp", "validation", "per-chromosome.fit.gz"):
            source = Path(best["temporary_dir"]) / f"{stage.output_prefix}.{chromosome}.{suffix}"
            if source.is_file():
                shutil.copyfile(source, Path(config.temporary_dir) / source.name)
    for source in Path(best["output_dir"]).glob(f"{stage.output_prefix}.*"):
        if source.is_file():
            shutil.copyfile(source, Path(config.output_dir) / source.name)


def _run_inference_stage_single(config: HerculesConfig, stage_id: str) -> None:
    stage = STAGES[stage_id]
    model_config = config.m1 if stage_id == "m1" else config.m2
    ancestry = config.target_ancestry if stage_id == "m1" else config.base_ancestry
    sumstats = (
        config.inputs.summary_statistics.target_path
        if stage_id == "m1"
        else config.inputs.summary_statistics.base_path
    )
    ld_reference = config.inputs.ld_reference["target" if stage_id == "m1" else "base"]
    validation_genotype = str(
        model_config.get(
            "validation_genotype",
            config.inputs.validation_genotype
            if stage_id == "m1"
            else config.inputs.genotype_prefixes.get(
                "base_validation", config.inputs.validation_genotype
            ),
        )
    )
    validation_phenotype = str(model_config.get("validation_phenotype", config.inputs.phenotype_file))
    validation_keep = str(model_config.get("validation_keep", ""))
    config_hash = _configuration_hash(config)
    genome_wide = _selection_mode(model_config) == "genome_wide"
    genome_wide_snps = (
        _count_summary_statistics_snps(config, sumstats, ancestry) if genome_wide else None
    )
    prior_total = _per_snp_prior_total(config, sumstats, ancestry, model_config)
    selected_posteriors: list[Path] = []
    hyperparameter_tables: list[Path] = []
    selection_tables: list[Path] = []
    for chromosome in config.chromosomes:
        marker = checkpoint_path(
            config.output_dir,
            stage=stage,
            trait=config.trait_name,
            chromosome=chromosome,
        )
        stage_prefix = Path(config.temporary_dir) / f"{stage.output_prefix}.{chromosome}"
        selected_posterior = Path(f"{stage_prefix}.fit.gz")
        hyperparameters = Path(f"{stage_prefix}.hyp")
        selection = Path(f"{stage_prefix}.validation")

        complete = (
            checkpoint_matches(marker, config_hash)
            and selected_posterior.is_file()
            and hyperparameters.is_file()
            and selection.is_file()
        )
        if not (config.checkpoint.enabled and config.checkpoint.resume and complete):
            sumstats_format = str(model_config.get("sumstats_format", "fastgwa")).lower()
            source_sumstats = _format_path(
                sumstats, chromosome=chromosome, ancestry=ancestry
            )
            if sumstats_format == "fastgwa":
                prepared_sumstats = prepare_fastgwa_sumstats(
                    source_sumstats,
                    Path(config.temporary_dir)
                    / f"{stage.output_prefix}.{chromosome}.internal.fastGWA.tsv",
                    max_sample_size=model_config.get("max_sample_size"),
                )
                inference_sumstats = prepared_sumstats.path
            else:
                inference_sumstats = Path(source_sumstats)
            command: list[str | Path] = [
                *_fit_command_prefix(),
                "-l",
                _format_path(ld_reference, chromosome=chromosome, ancestry=ancestry),
                "-s",
                inference_sumstats,
                "--output-dir",
                config.temporary_dir,
                "--output-file-prefix",
                f"{stage.output_prefix}.{chromosome}",
                "--hyp-search",
                _hyperparameter_search_code(model_config),
                "--pi-steps",
                str(model_config.get("pi_steps", 10)),
                "--sigma-epsilon-steps",
                str(model_config.get("sigma_epsilon_steps", 10)),
                "--sumstats-format",
                sumstats_format,
                "--backend",
                str(model_config.get("backend", "plink")),
                "--validation-bfile",
                _format_path(validation_genotype, chromosome=chromosome, ancestry=ancestry),
                "--validation-pheno",
                _format_path(validation_phenotype, chromosome=chromosome, ancestry=ancestry),
                "--temp-dir",
                config.temporary_dir,
                "--grid-metric",
                str(model_config.get("grid_metric", "validation")),
                "--validation-metric",
                "auc" if config.inputs.trait_type == "binary" else "r2",
                "--max-iter",
                str(model_config.get("max_iter", 500)),
                "--threads",
                str(config.execution.threads),
                "--n-jobs",
                str(config.execution.parallel_jobs),
                "--seed",
                str(config.execution.seed),
            ]
            if validation_keep:
                command.extend(
                    [
                        "--validation-keep",
                        _format_path(validation_keep, chromosome=chromosome, ancestry=ancestry),
                    ]
                )
            if genome_wide_snps is not None:
                command.extend(["--pi-grid-n-snps", str(genome_wide_snps)])
            command.extend(_per_snp_prior_cli_args(model_config, prior_total))
            command.extend(["--score-scale", _score_scale(config)])
            for key, flag in (("h2_est", "--h2-est"), ("h2_se", "--h2-se"), ("lambda_min", "--lambda-min")):
                if model_config.get(key) is not None:
                    command.extend([flag, str(model_config[key])])
            result = run_process(command, env=_scientific_subprocess_environment(config))
            Path(f"{stage_prefix}.runner.stdout.log").write_text(result.stdout, encoding="utf-8")
            Path(f"{stage_prefix}.runner.stderr.log").write_text(result.stderr, encoding="utf-8")
            if not selected_posterior.is_file() or not hyperparameters.is_file() or not selection.is_file():
                raise HerculesError(
                    f"{stage.display_name} did not produce expected posterior files for chromosome "
                    f"{chromosome}: {selected_posterior}, {hyperparameters}, {selection}"
                )
            _write_checkpoint(marker, config_hash, stage_id, chromosome)

        selected_posteriors.append(selected_posterior)
        hyperparameter_tables.append(hyperparameters)
        selection_tables.append(selection)

    if genome_wide:
        _select_genome_wide(
            config,
            stage,
            ancestry=ancestry,
            validation_genotype=validation_genotype,
            validation_phenotype=validation_phenotype,
            validation_keep=validation_keep,
            config_hash=config_hash,
        )

    _concatenate_tables(
        selected_posteriors,
        Path(config.output_dir) / f"{stage.output_prefix}.selected-posterior.tsv.gz",
    )
    _concatenate_tables(
        hyperparameter_tables,
        Path(config.output_dir) / f"{stage.output_prefix}.selected-hyperparameters.tsv",
    )
    _concatenate_tables(
        selection_tables,
        Path(config.output_dir) / f"{stage.output_prefix}.selection-metrics.tsv",
    )


def _selection_mode(model_config: dict[str, Any]) -> str:
    mode = str(model_config.get("selection", "genome_wide")).lower()
    if mode not in {"genome_wide", "per_chromosome"}:
        raise HerculesError(f"Unknown Stage-1 selection mode {mode!r}; use 'genome_wide' or 'per_chromosome'")
    return mode


def _count_summary_statistics_snps(config: HerculesConfig, sumstats: str, ancestry: str) -> int:
    """Genome-wide M for the pi grid: rows of the per-chromosome summary-statistics inputs."""
    total = 0
    for chromosome in config.chromosomes:
        path = Path(_format_path(sumstats, chromosome=chromosome, ancestry=ancestry))
        opener = __import__("gzip").open if path.suffix == ".gz" else open
        with opener(path, "rt", encoding="utf-8") as handle:
            total += max(sum(1 for line in handle if line.strip()) - 1, 0)
    if total < 2:
        raise HerculesError("Genome-wide SNP count for the pi grid is smaller than 2")
    return total


def _select_genome_wide(
    config: HerculesConfig,
    stage: StageSpec,
    *,
    ancestry: str,
    validation_genotype: str,
    validation_phenotype: str,
    validation_keep: str,
    config_hash: str,
) -> int:
    """Score every grid candidate genome-wide on the validation cohort and make the best one the selected
    posterior of every chromosome."""

    temporary = Path(config.temporary_dir)
    record_path = Path(config.output_dir) / f"{stage.output_prefix}.genome-wide-selection.json"
    if config.checkpoint.enabled and config.checkpoint.resume and record_path.is_file():
        record = json.loads(record_path.read_text(encoding="utf-8"))
        if record.get("configuration_hash") == config_hash:
            return int(record["candidate"])
    score_paths: list[Path] = []
    grids: list[pd.DataFrame] = []
    n_candidates = None
    for chromosome in config.chromosomes:
        prefix = temporary / f"{stage.output_prefix}.{chromosome}"
        beta = Path(f"{prefix}.beta.gz")
        header = list(pd.read_csv(beta, sep="\t", nrows=0).columns)
        beta_columns = [c for c in header if c.startswith("BETA_")]
        if header[5 : 5 + len(beta_columns)] != beta_columns:
            raise HerculesError(f"Unexpected grid posterior layout in {beta}")
        if n_candidates is None:
            n_candidates = len(beta_columns)
        elif n_candidates != len(beta_columns):
            raise HerculesError("Chromosomes were fitted with different grids; genome-wide selection needs one grid")
        grid = pd.read_csv(f"{prefix}.validation", sep="\t")[["sigma_epsilon", "pi"]]
        grids.append(grid)
        genotype = _format_path(validation_genotype, chromosome=chromosome, ancestry=ancestry)
        keep = _format_path(validation_keep, chromosome=chromosome, ancestry=ancestry) if validation_keep else None
        standardized = _score_scale(config) == "standardized"
        freq = (
            run_plink2_freq(
                plink2=config.tools.plink2,
                genotype_prefix=genotype,
                output_prefix=temporary / f"{stage.output_prefix}.gwsel.freq.{chromosome}",
                keep=keep,
            )
            if standardized
            else None
        )
        score_paths.append(
            run_plink2_score(
                plink2=config.tools.plink2,
                genotype_prefix=genotype,
                score_file=beta,
                output_prefix=temporary / f"{stage.output_prefix}.gwsel.{chromosome}",
                grid=True,
                standardize=standardized,
                read_freq=freq,
                exclude=write_monomorphic_variants(freq) if standardized else None,
                keep=keep,
                score_col_nums=f"6-{5 + n_candidates}",
            )
        )
    for grid in grids[1:]:
        if not np.allclose(grid.to_numpy(float), grids[0].to_numpy(float), rtol=1e-9, atol=0.0):
            raise HerculesError("Chromosomes were fitted with different (pi, sigma_epsilon) grids")
    scores = pd.read_csv(
        aggregate_score_files(score_paths, temporary / f"{stage.output_prefix}.gwsel.scores.tsv"), sep="\t"
    )
    score_columns = [c for c in scores.columns if c.endswith("_SUM") and c != "NAMED_ALLELE_DOSAGE_SUM"]
    if len(score_columns) != n_candidates:
        raise HerculesError(f"Expected {n_candidates} candidate scores, found {len(score_columns)}")
    phenotype = read_phenotype(_format_path(validation_phenotype, chromosome="", ancestry=ancestry))
    scores["IID"] = scores["IID"].astype(str)
    scores = scores[scores["IID"].isin(phenotype.index)]
    if len(scores) < 10:
        raise HerculesError("Fewer than ten scored validation samples have a phenotype")
    metrics = candidate_metrics(
        scores[score_columns].to_numpy(float),
        phenotype.loc[scores["IID"]].to_numpy(float),
        config.inputs.trait_type == "binary",
    )
    best = select_candidate(metrics)
    table = grids[0].copy()
    table.insert(0, "candidate", np.arange(n_candidates))
    table["genome_wide_validation_metric"] = metrics
    table.to_csv(Path(config.output_dir) / f"{stage.output_prefix}.genome-wide-selection.tsv", sep="\t", index=False)
    for chromosome in config.chromosomes:
        prefix = temporary / f"{stage.output_prefix}.{chromosome}"
        backup = Path(f"{prefix}.per-chromosome.fit.gz")
        if not backup.is_file():
            shutil.copyfile(f"{prefix}.fit.gz", backup)
        write_selected_posterior(f"{prefix}.beta.gz", best, f"{prefix}.fit.gz")
        pd.DataFrame(
            {
                "Parameter": ["Residual_variance", "Proportion_causal", "Genome_wide_candidate", "Genome_wide_validation_metric"],
                "Value": [float(table.sigma_epsilon[best]), float(table.pi[best]), best, float(metrics[best])],
                "Chromosome": chromosome,
            }
        ).to_csv(f"{prefix}.hyp", sep="\t", index=False)
    record_path.write_text(
        json.dumps({"configuration_hash": config_hash, "candidate": best, "metric": float(metrics[best]),
                    "sigma_epsilon": float(table.sigma_epsilon[best]), "pi": float(table.pi[best])}, indent=1),
        encoding="utf-8",
    )
    return best


def _run_m3(config: HerculesConfig) -> None:
    _run_m3_for_base(config, base_dir=Path(config.temporary_dir), suffix="", output_dir=Path(config.output_dir))
    secondary = _secondary_base_config(config)
    if secondary is not None:
        _run_m3_for_base(
            config,
            base_dir=Path(secondary.temporary_dir),
            suffix=".secondary",
            output_dir=Path(secondary.output_dir),
        )


def _run_m3_for_base(config: HerculesConfig, *, base_dir: Path, suffix: str, output_dir: Path) -> None:
    """Calibrate the target posterior against one base-population posterior (M3)."""

    stage = STAGES["m3"]
    config_hash = _configuration_hash(config)
    posterior_paths: list[Path] = []
    diagnostic_paths: list[Path] = []
    for chromosome in config.chromosomes:
        marker = checkpoint_path(
            output_dir,
            stage=stage,
            trait=config.trait_name,
            chromosome=chromosome,
        )
        m1 = Path(config.temporary_dir) / f"{STAGES['m1'].output_prefix}.{chromosome}.fit.gz"
        m2 = base_dir / f"{STAGES['m2'].output_prefix}.{chromosome}.fit.gz"
        m3 = Path(config.temporary_dir) / f"{stage.output_prefix}.{chromosome}{suffix}.posterior.tsv"
        diagnostics = Path(config.temporary_dir) / f"{stage.output_prefix}.{chromosome}{suffix}.diagnostics.tsv"
        complete = (
            checkpoint_matches(marker, config_hash)
            and m3.is_file()
            and diagnostics.is_file()
        )
        if not (config.checkpoint.enabled and config.checkpoint.resume and complete):
            if not m1.is_file() or not m2.is_file():
                raise HerculesError(f"M3 requires M1/M2 posterior files: {m1}, {m2}")
            integrate_posterior_tables(
                m1,
                m2,
                m3,
                diagnostics_path=diagnostics,
                max_iter=int(config.m3.get("max_iter", 1000)),
                tol=float(config.m3.get("tol", 1e-6)),
                quadrature_points=int(config.m3.get("quadrature_points", 32)),
            )
            _write_checkpoint(marker, config_hash, "m3", chromosome)
        posterior_paths.append(m3)
        diagnostic_paths.append(diagnostics)

    output_dir.mkdir(parents=True, exist_ok=True)
    _concatenate_tables(
        posterior_paths,
        output_dir / f"{stage.output_prefix}.calibrated-posterior.tsv.gz",
    )
    _concatenate_tables(
        diagnostic_paths,
        output_dir / f"{stage.output_prefix}.convergence-diagnostics.tsv",
    )


def _run_ensemble(config: HerculesConfig) -> None:
    stage = STAGES["ensemble"]
    config_hash = _configuration_hash(config)
    marker = checkpoint_path(
        config.output_dir,
        stage=stage,
        trait=config.trait_name,
        chromosome=None,
    )
    output_prefix = Path(config.output_dir) / stage.output_prefix
    predictions = Path(f"{output_prefix}.predictions.tsv")
    metrics = Path(f"{output_prefix}.metrics.tsv")
    model_path = Path(f"{output_prefix}.model.rds")
    if (
        config.checkpoint.enabled
        and config.checkpoint.resume
        and checkpoint_matches(marker, config_hash)
        and predictions.is_file()
        and model_path.is_file()
        and (not config.inputs.target_test_phenotype or metrics.is_file())
    ):
        return

    validation_predictors = _build_stage3_score_matrix(
        config,
        cohort="validation",
        genotype=config.inputs.target_validation_genotype,
        freq_genotype=_stage3_freq_genotype(config),
    )
    test_predictors = _build_stage3_score_matrix(
        config,
        cohort="test",
        genotype=config.inputs.target_test_genotype,
        freq_genotype=_stage3_freq_genotype(config),
    )
    _ensure_disjoint_iids(validation_predictors, test_predictors)
    validation_path = Path(config.output_dir) / f"{stage.output_prefix}.validation-scores.tsv"
    test_path = Path(config.output_dir) / f"{stage.output_prefix}.test-scores.tsv"
    validation_predictors.to_csv(validation_path, sep="\t", index=False)
    test_predictors.to_csv(test_path, sep="\t", index=False)

    result = run_process(
        [
            config.tools.rscript,
            ensemble_script_path(),
            validation_path,
            config.inputs.target_validation_phenotype,
            test_path,
            config.inputs.target_test_phenotype,
            config.inputs.phenotype_column,
            config.inputs.trait_type,
            output_prefix,
            str(config.execution.seed),
        ]
    )
    Path(f"{output_prefix}.stdout.log").write_text(result.stdout, encoding="utf-8")
    Path(f"{output_prefix}.stderr.log").write_text(result.stderr, encoding="utf-8")
    if not predictions.is_file() or not model_path.is_file():
        raise HerculesError("Stage 3 completed without producing predictions and a fitted model")
    if config.inputs.target_test_phenotype and not metrics.is_file():
        raise HerculesError("Stage 3 completed without producing the requested test metric")
    _write_checkpoint(marker, config_hash, "ensemble", None)


def _build_stage3_score_matrix(
    config: HerculesConfig,
    *,
    cohort: str,
    genotype: str,
    freq_genotype: str | None = None,
) -> pd.DataFrame:
    """Score the two manuscript predictors in one target-population cohort.

    With ``freq_genotype`` the posterior effects (standardized-genotype scale) are applied to
    genotypes standardized with that cohort's allele frequencies."""

    secondary = _secondary_base_config(config)
    extra_columns: list[str] = []
    if _include_base_score(config):
        extra_columns.append("base_stage1_score")
    if secondary is not None:
        extra_columns.append("calibrated_stage2_score_b")
        if _include_base_score(config):
            extra_columns.append("base_stage1_score_b")
    collected: dict[str, list[Path]] = {
        column: [] for column in ("target_stage1_score", "calibrated_stage2_score", *extra_columns)
    }
    for chromosome in config.chromosomes:
        genotype_prefix = _format_path(
            genotype,
            chromosome=chromosome,
            ancestry=config.target_ancestry,
        )
        freq_path = None
        if freq_genotype is not None:
            freq_path = Path(config.temporary_dir) / f"HERCULES_stage3.freq.{chromosome}.afreq"
            if not freq_path.is_file():
                freq_path = run_plink2_freq(
                    plink2=config.tools.plink2,
                    genotype_prefix=_format_path(
                        freq_genotype, chromosome=chromosome, ancestry=config.target_ancestry
                    ),
                    output_prefix=Path(config.temporary_dir) / f"HERCULES_stage3.freq.{chromosome}",
                )
        exclude_path = write_monomorphic_variants(freq_path) if freq_path is not None else None
        tmp = Path(config.temporary_dir)
        posteriors = {
            "target_stage1_score": tmp / f"{STAGES['m1'].output_prefix}.{chromosome}.fit.gz",
            "calibrated_stage2_score": tmp / f"{STAGES['m3'].output_prefix}.{chromosome}.posterior.tsv",
            "base_stage1_score": tmp / f"{STAGES['m2'].output_prefix}.{chromosome}.fit.gz",
        }
        if secondary is not None:
            posteriors["calibrated_stage2_score_b"] = (
                tmp / f"{STAGES['m3'].output_prefix}.{chromosome}.secondary.posterior.tsv"
            )
            posteriors["base_stage1_score_b"] = (
                Path(secondary.temporary_dir) / f"{STAGES['m2'].output_prefix}.{chromosome}.fit.gz"
            )
        for column, collector in collected.items():
            posterior = posteriors[column]
            if not posterior.is_file():
                raise HerculesError(f"Stage 3 scoring posterior is missing: {posterior}")
            label = column[: -len("_score")] if column.endswith("_score") else column.replace("_score_", "_")
            collector.append(
                run_plink2_score(
                    plink2=config.tools.plink2,
                    genotype_prefix=genotype_prefix,
                    score_file=posterior,
                    output_prefix=tmp / f"HERCULES_stage3.{cohort}.{label}.{chromosome}",
                    grid=False,
                    standardize=freq_path is not None,
                    read_freq=freq_path,
                    exclude=exclude_path,
                )
            )

    tables = {
        column: _aggregate_single_score(
            paths,
            Path(config.temporary_dir) / f"HERCULES_stage3.{cohort}.{column}.tsv",
            column,
        )
        for column, paths in collected.items()
    }
    target = tables["target_stage1_score"]
    calibrated = tables["calibrated_stage2_score"]
    target_iids = set(target["IID"])
    calibrated_iids = set(calibrated["IID"])
    if target_iids != calibrated_iids:
        target_only = sorted(str(value) for value in target_iids - calibrated_iids)
        calibrated_only = sorted(str(value) for value in calibrated_iids - target_iids)
        raise HerculesError(
            f"Stage 3 {cohort} target/calibrated score sample sets differ; "
            f"target_only={len(target_only)}"
            f"{f' (example {target_only[0]})' if target_only else ''}, "
            f"calibrated_only={len(calibrated_only)}"
            f"{f' (example {calibrated_only[0]})' if calibrated_only else ''}"
        )
    combined = target.merge(
        calibrated,
        on="IID",
        how="inner",
        sort=False,
        validate="one_to_one",
    )
    if combined.empty:
        raise HerculesError(f"Stage 3 {cohort} score intersection is empty")
    for column in extra_columns:
        extra = tables[column]
        if set(extra["IID"]) != set(combined["IID"]):
            raise HerculesError(f"Stage 3 {cohort} {column} sample set differs from the target scores")
        combined = combined.merge(extra, on="IID", how="inner", sort=False, validate="one_to_one")
    return combined.loc[:, ["IID", "target_stage1_score", "calibrated_stage2_score", *extra_columns]]


def _aggregate_single_score(
    paths: list[Path],
    intermediate_path: Path,
    output_column: str,
) -> pd.DataFrame:
    aggregate_score_files(paths, intermediate_path)
    table = pd.read_csv(intermediate_path, sep="\t")
    score_columns = [column for column in table.columns if column != "IID"]
    if len(score_columns) != 1:
        raise HerculesError(
            f"Expected exactly one score column for {output_column}; found {score_columns}"
        )
    return table.rename(columns={score_columns[0]: output_column})


def _ensure_disjoint_iids(
    validation_predictors: pd.DataFrame,
    test_predictors: pd.DataFrame,
) -> None:
    overlap = set(validation_predictors["IID"]).intersection(test_predictors["IID"])
    if overlap:
        example = sorted(str(value) for value in overlap)[0]
        raise HerculesError(
            "Target validation and test samples must be disjoint; "
            f"overlapping IID detected: {example}"
        )


def _concatenate_tables(paths: list[Path], output_path: Path) -> Path:
    if not paths:
        raise HerculesError(f"No tables were provided for {output_path}")
    tables = [pd.read_csv(path, sep="\t") for path in paths]
    expected = list(tables[0].columns)
    for path, table in zip(paths[1:], tables[1:]):
        if list(table.columns) != expected:
            raise HerculesError(f"Table schemas differ while creating {output_path}: {path}")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    pd.concat(tables, ignore_index=True).to_csv(output_path, sep="\t", index=False)
    return output_path


def _configuration_hash(config: HerculesConfig) -> str:
    return configuration_hash(
        {
            "package_version": __version__,
            "stage2_scientific_model": M3_SCIENTIFIC_MODEL,
            "stage3_scientific_model": STAGE3_SCIENTIFIC_MODEL,
            "stage1_selection_model": STAGE1_SELECTION_MODEL,
            "configuration": config.as_dict(),
        }
    )


def _format_path(value: str, *, chromosome: str, ancestry: str) -> str:
    try:
        return value.format(chrom=chromosome, chromosome=chromosome, ancestry=ancestry)
    except KeyError as exc:
        raise HerculesError(f"Unknown placeholder in configured path {value!r}: {exc}") from exc


def _score_scale(config: HerculesConfig) -> str:
    """Genotype scale for scoring posterior effects: 'raw' (default, v1.0.2) or 'standardized'."""

    return str((getattr(config, "ensemble", None) or {}).get("score_scale", "raw"))


def _stage3_freq_genotype(config: HerculesConfig) -> str | None:
    """Cohort whose allele frequencies standardize every Stage-3 cohort (only for standardized scoring)."""

    if _score_scale(config) == "standardized":
        return config.inputs.target_validation_genotype
    return None


def _include_base_score(config: HerculesConfig) -> bool:
    """Stage-3 predictor X * b_base (on by default since v1.1.0; set ensemble.include_base_score: false for the two-predictor Stage 3)."""

    return bool((getattr(config, "ensemble", None) or {}).get("include_base_score", True))


DEFAULT_SECONDARY_MAX_SAMPLE_SIZE = 100000
SECONDARY_BASE_LABEL = "HERCULES_M2.secondary"
_MAX_N_CACHE: dict[tuple[str, str, tuple[str, ...]], float] = {}


def _max_summary_statistics_n(config: HerculesConfig, sumstats: str, ancestry: str) -> float:
    """Largest per-SNP sample size N across the configured chromosomes of one summary-statistics input."""

    key = (sumstats, ancestry, tuple(str(c) for c in config.chromosomes))
    if key not in _MAX_N_CACHE:
        import pandas as pd

        largest = 0.0
        for chromosome in config.chromosomes:
            path = _format_path(sumstats, chromosome=chromosome, ancestry=ancestry)
            values = pd.to_numeric(pd.read_csv(path, sep=r"\s+", usecols=["N"])["N"], errors="coerce")
            largest = max(largest, float(values.max()))
        _MAX_N_CACHE[key] = largest
    return _MAX_N_CACHE[key]


def _secondary_base_config(config: HerculesConfig) -> HerculesConfig | None:
    """Configuration of the additional base-population model, or None when it is off or would equal the main one."""

    m2 = getattr(config, "m2", None) or {}
    cap = m2.get("secondary_max_sample_size", DEFAULT_SECONDARY_MAX_SAMPLE_SIZE)
    if cap is None:
        return None
    cap = float(cap)
    if not _max_summary_statistics_n(config, config.inputs.summary_statistics.base_path, config.base_ancestry) > cap:
        return None
    sub_model = {key: value for key, value in m2.items() if key != "secondary_max_sample_size"}
    sub_model["max_sample_size"] = cap
    return replace(
        config,
        output_dir=str(Path(config.output_dir) / SECONDARY_BASE_LABEL),
        temporary_dir=str(Path(config.temporary_dir) / SECONDARY_BASE_LABEL),
        m2=sub_model,
    )


def _hyperparameter_search_code(config: dict[str, Any]) -> str:
    value = str(config.get("hyperparameter_search", "grid")).lower()
    return {"grid": "GS", "gs": "GS", "em": "EM", "bma": "BMA", "bo": "BO"}.get(
        value, value.upper()
    )


def _per_snp_prior_scale(model_config: dict[str, Any]) -> str:
    return str(model_config.get("per_snp_prior", {}).get("scale", "unit_mean"))


def _per_snp_prior_total(
    config: HerculesConfig, sumstats: str, ancestry: str, model_config: dict[str, Any]
) -> tuple[float, int] | None:
    """Genome-wide sum of the per-SNP prior variances (var_prior; 1 per SNP when absent), for I03."""

    prior = model_config.get("per_snp_prior", {})
    if not prior.get("enabled", True) or _per_snp_prior_scale(model_config) not in {"pi_consistent", "unit_mean"}:
        return None
    if str(prior.get("input_type", "variance")) != "variance":
        return None
    import pandas as pd

    total, count = 0.0, 0
    for chromosome in config.chromosomes:
        path = _format_path(sumstats, chromosome=chromosome, ancestry=ancestry)
        header = pd.read_csv(path, sep=r"\s+", nrows=0).columns
        if VARIANCE_PRIOR_COLUMN in header:
            values = pd.read_csv(path, sep=r"\s+", usecols=[VARIANCE_PRIOR_COLUMN])[VARIANCE_PRIOR_COLUMN]
            total += float(pd.to_numeric(values, errors="coerce").sum())
            count += int(len(values))
        else:
            n = int(len(pd.read_csv(path, sep=r"\s+", usecols=[header[0]])))
            total += float(n)
            count += n
    if not total > 0:
        raise HerculesError("Genome-wide sum of the per-SNP prior variances must be positive")
    return (total, count)


def _per_snp_prior_cli_args(
    model_config: dict[str, Any], prior_total: float | tuple[float, int] | None = None
) -> list[str]:
    """Translate the stage-specific tau_beta initialization for fit_cli."""

    prior = model_config.get("per_snp_prior", {})
    if not prior.get("enabled", True):
        return []
    args = [
        "--initial-per-snp-prior-column",
        str(prior.get("column", "PVAL")),
        "--per-snp-prior-input-type",
        str(prior.get("input_type", "variance")),
        "--per-snp-prior-scale",
        _per_snp_prior_scale(model_config),
    ]
    if prior_total is not None:
        total, count = prior_total if isinstance(prior_total, tuple) else (prior_total, None)
        args.extend(["--per-snp-prior-total", repr(float(total))])
        if count is not None:
            args.extend(["--per-snp-prior-count", str(int(count))])
    return args


def _fit_command_prefix() -> tuple[str, ...]:
    """Run the installed module without allowing the checkout to shadow it."""

    return (sys.executable, "-P", "-m", "hercules.fit_cli")


def _scientific_subprocess_environment(config: HerculesConfig) -> dict[str, str]:
    """Expose configured genotype tools to nested magenpy subprocesses."""

    environment = os.environ.copy()
    configured_directories: list[str] = []
    for executable in (config.tools.plink, config.tools.plink2):
        resolved = shutil.which(executable) or executable
        path = Path(resolved).expanduser()
        if path.is_file():
            directory = str(path.resolve().parent)
            if directory not in configured_directories:
                configured_directories.append(directory)
    existing_path = environment.get("PATH", "")
    environment["PATH"] = os.pathsep.join(
        [*configured_directories, *([existing_path] if existing_path else [])]
    )
    return environment


def _write_checkpoint(path: Path, config_hash: str, stage_id: str, chromosome: str | None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(
            {
                "status": "complete",
                "configuration_hash": config_hash,
                "stage": stage_id,
                "chromosome": chromosome,
                "package_version": __version__,
                "stage2_scientific_model": M3_SCIENTIFIC_MODEL,
                "stage3_scientific_model": STAGE3_SCIENTIFIC_MODEL,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
