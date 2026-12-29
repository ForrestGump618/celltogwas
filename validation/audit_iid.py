"""Fixed follow-up calibration after inspecting two smaller IID experiments.

No tuning, optional stopping, or pooling with the first two batches.
"""

from __future__ import annotations

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from celltogwas import file_sha256, run_block_gene_enrichment
from validation.benchmark_adaptive import wilson
from validation.benchmark_block import CELLS, generate

SEED = 51337711
N = 10000


def batch(start):
    results = []
    for i in range(start, start + 25):
        rng = np.random.default_rng([SEED, i])
        frame, _ = generate(rng, "null_iid")
        row = {"iteration": i}
        for method, scale in (("block", None), ("distance", 100000)):
            d = run_block_gene_enrichment(
                frame,
                cell_types=CELLS,
                covariates=["x"],
                correlation_bp=scale,
                exact_p=True,
                n_permutations=99,
                random_state=i,
            ).table.set_index("cell_type")
            row[method] = d.loc["A", "p_block"]
            row["family_" + method] = d.p_holm.min()
        results.append(row)
    return results


def run(output, workers):
    output.mkdir(exist_ok=True, parents=True)
    protocol = {
        "n": N,
        "seed": SEED,
        "primary": "A and Holm family",
        "exact_p": True,
        "alpha": 0.05,
        "scenario": "null_iid",
        "criterion": "each Wilson 95% upper limit <= .075",
        "purpose": "fixed post hoc diagnostic after second IID batch missed tolerance",
        "runner_sha256": file_sha256(__file__),
        "block_sha256": file_sha256(Path(__file__).parents[1] / "celltogwas/block.py"),
    }
    (output / "protocol.json").write_text(json.dumps(protocol, indent=2) + "\n")
    rows = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for group in pool.map(batch, range(0, N, 25)):
            rows.extend(group)
            if len(rows) % 1000 == 0:
                print(len(rows), flush=True)
    d = pd.DataFrame(rows).set_index("iteration")
    d.to_csv(output / "replicates.tsv.gz", sep="\t")
    summary = []
    for col in d.columns:
        count = int((d[col] <= 0.05).sum())
        lo, hi = wilson(count, N)
        summary.append(
            dict(
                method=col, n=N, rejected=count, rate=count / N, low=lo, high=hi, passed=hi <= 0.075
            )
        )
    table = pd.DataFrame(summary)
    print(table.to_string(index=False))
    table.to_csv(output / "summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--output", type=Path, required=True)
    run(**vars(parser.parse_args()))
