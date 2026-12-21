"""A list of max_sample_size values is fitted per cap and the cap is selected on the genome-wide validation metric."""
import json
from pathlib import Path

import pandas as pd

import hercules.workflow as wf
from hercules.config import HerculesConfig


def test_best_cap_selected_and_copied(tmp_path: Path, monkeypatch) -> None:
    metric = {None: 0.010, 100000: 0.020, 50000: 0.015}
    seen = []

    def fake_single(config, stage_id):
        cap = config.m2["max_sample_size"]; seen.append(cap)
        tmp, out = Path(config.temporary_dir), Path(config.output_dir)
        for c in config.chromosomes:
            (tmp / f"HERCULES_M2.{c}.fit.gz").write_text(f"cap={cap}")
            (tmp / f"HERCULES_M2.{c}.hyp").write_text(f"cap={cap}")
        (out / "HERCULES_M2.genome-wide-selection.json").write_text(json.dumps(
            {"candidate": 3, "metric": metric[cap], "sigma_epsilon": 0.9, "pi": 0.01}))

    monkeypatch.setattr(wf, "_run_inference_stage_single", fake_single)
    config = HerculesConfig(chromosomes=("21", "22"), output_dir=str(tmp_path / "out"), temporary_dir=str(tmp_path / "out" / "tmp"),
                            m2={"max_sample_size": [None, 100000, 50000]})
    Path(config.output_dir).mkdir(parents=True)
    wf._run_inference_stage(config, "m2")
    assert seen == [None, 100000, 50000]
    assert (tmp_path / "out" / "tmp" / "HERCULES_M2.22.fit.gz").read_text() == "cap=100000"
    table = pd.read_csv(tmp_path / "out" / "HERCULES_M2.sample-size-selection.tsv", sep="\t")
    assert table.loc[table.selected, "index"].tolist() == [1]


def test_scalar_cap_runs_single_stage(tmp_path: Path, monkeypatch) -> None:
    calls = []
    monkeypatch.setattr(wf, "_run_inference_stage_single", lambda config, stage_id: calls.append(config.m1.get("max_sample_size")))
    wf._run_inference_stage(HerculesConfig(m1={"max_sample_size": 50000}), "m1")
    assert calls == [50000]
