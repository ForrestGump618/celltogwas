"""Exercise priority model export and the ranking CLI independently of GWAS data."""

import json

import numpy as np
import pandas as pd

from celltogwas.cli import main
from celltogwas.ranking import program_features


def test_rank_cli_model_and_validation(tmp_path):
    rng = np.random.default_rng(300)
    frame = pd.DataFrame(
        dict(
            gene=np.arange(100),
            pos=np.arange(100),
            chrom=np.repeat(np.arange(10), 10),
            z=rng.normal(size=100),
            A=rng.uniform(size=100),
            B=rng.uniform(size=100),
        )
    )
    features = program_features(frame, cell_types=["A", "B"])
    path = tmp_path / "input.tsv"
    frame.to_csv(path, index=False, sep="\t")
    model = tmp_path / "ranker.json"
    model.write_text(
        json.dumps(
            {
                "schema": "celltogwas-priority-v1",
                "model": {
                    "features": list(features.columns),
                    "coefficients": [1] + [0] * (len(features.columns) - 1),
                    "training_families": ["train"],
                },
            }
        )
    )
    out = tmp_path / "out.tsv"
    log = tmp_path / "report.json"
    args = [
        "rank-gene",
        "--model",
        str(model),
        "--genes",
        str(path),
        "--cell-types",
        "B",
        "A",
        "--output",
        str(out),
        "--report",
        str(log),
    ]
    assert main(args) == 0
    table = pd.read_csv(out, sep="\t")
    assert list(table) == ["cell_type", "priority", "rank"]
    assert table.cell_type.iloc[0] == features.w1_dense.idxmax()
    assert json.loads(log.read_text())["training_families"] == ["train"]
    for bad in ({}, {"schema": "unknown"}, {"schema": "celltogwas-priority-v1", "model": {}}):
        model.write_text(json.dumps(bad))
        assert main(args) == 2
