"""Paired chromosome simulations with independent designs on every replicate."""

from __future__ import annotations

import argparse
import json
import platform
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from celltogwas import file_sha256, run_adaptive_gene_enrichment, run_block_gene_enrichment
from validation.benchmark_adaptive import wilson

SCENARIOS = (
    "null_iid",
    "null_ar",
    "null_heterogeneous",
    "null_skew",
    "null_heavy",
    "null_block",
    "dense",
    "sparse",
    "binary",
    "heavy_dense",
    "heterogeneous_dense",
    "one_chromosome",
)
METHODS = ["block", "distance", "adaptive", "continuous", "binary", "linear"]
CELLS = ["A", "B", "C"]


def generate(rng, scenario, blocks=16, size=64):
    """AR(1) with ends (not a ring), fresh weights, covariates and response."""
    n = blocks * size

    def ar(rho):
        v = rng.normal(size=(blocks, size))
        for j in range(1, size):
            v[:, j] = rho * v[:, j - 1] + np.sqrt(1 - rho**2) * v[:, j]
        return v.ravel()

    x = ar(0.6)
    w = np.column_stack([ar(0.65), ar(0.45), ar(0.65)]) + 0.35 * x[:, None]
    w[:, 1] += 0.5 * w[:, 0]
    w = (np.argsort(np.argsort(w, axis=0), axis=0) / (n - 1)) ** 2
    a = w[:, 0]
    g = (a - a.mean()) / a.std()
    e = ar(0 if scenario == "null_iid" else 0.55)
    if scenario in {"null_heterogeneous", "heterogeneous_dense"}:
        sd = 0.4 + 2.0 * a**2
        e *= sd / np.sqrt(np.mean(sd**2))
    elif scenario == "null_skew":
        e = (e**2 - 1) / np.sqrt(2)
    elif scenario in {"null_heavy", "heavy_dense"}:
        e += rng.normal(size=n) * rng.binomial(1, 0.025, size=n) * 7
    elif scenario == "null_block":
        e += np.repeat(rng.normal(size=n // 8), 8) * 1.5
    signal = np.zeros(n)
    slope = 0.0
    if scenario in {"dense", "heavy_dense", "heterogeneous_dense"}:
        signal = 0.10 * g
        slope = 0.10 / a.std()
    elif scenario == "sparse":
        signal = 1.8 * (a >= np.quantile(a, 0.98))
        slope = np.nan
    elif scenario == "binary":
        signal = 0.36 * (a >= np.quantile(a, 0.9))
        slope = np.nan
    elif scenario == "one_chromosome":
        signal[:size] = 2.0 * g[:size]
        slope = np.nan
    chrom = np.repeat(np.arange(1, blocks + 1), size)
    y = (
        e
        + signal
        + x * np.repeat(rng.normal(size=blocks), size)
        + np.repeat(rng.normal(size=blocks), size)
    )
    frame = pd.DataFrame(
        dict(
            gene=np.arange(n),
            chrom=chrom,
            pos=50_000 * np.tile(np.arange(size), blocks),
            z=y,
            A=a,
            B=w[:, 1],
            C=w[:, 2],
            x=x,
        )
    )
    return frame, slope


def evaluate(job):
    name, start, stop, seed, draws = job
    rows = []
    for i in range(start, stop):
        rng = np.random.default_rng([seed, SCENARIOS.index(name), i])
        frame, truth = generate(rng, name)
        kwargs = dict(
            cell_types=CELLS,
            covariates=["x"],
            n_permutations=draws,
            random_state=int(rng.integers(2**31)),
        )
        b = run_block_gene_enrichment(frame, exact_p=True, **kwargs)
        distance = run_block_gene_enrichment(frame, exact_p=True, correlation_bp=100_000, **kwargs)
        a = run_adaptive_gene_enrichment(frame, **kwargs)
        t = b.table.set_index("cell_type").loc["A"]
        s = a.table.set_index("cell_type").loc["A"]
        parts = a.components[a.components.cell_type == "A"].set_index("kernel")
        linear = b.components.loc[
            (b.components.cell_type == "A") & (b.components.kernel == "linear"),
            "p_component_uncorrected",
        ].iloc[0]
        row = dict(
            scenario=name,
            iteration=i,
            block=t.p_block,
            distance=distance.table.set_index("cell_type").loc["A", "p_block"],
            adaptive=s.p_adaptive,
            continuous=parts.loc["power1:dense", "p_component_uncorrected"],
            binary=parts.loc["binary0.1:dense", "p_component_uncorrected"],
            linear=linear,
            family_block=b.table.p_holm.min(),
            family_distance=distance.table.p_holm.min(),
            family_adaptive=a.table.p_holm.min(),
            beta=t.linear_beta,
            truth=truth,
            covered=(t.linear_ci_low <= truth <= t.linear_ci_high)
            if np.isfinite(truth)
            else np.nan,
        )
        rows.append(row)
    return rows


def summarize(df):
    summary = []
    for name, d in df.groupby("scenario", sort=False):
        b = d.block.to_numpy() <= 0.05
        for method in METHODS + ["family_block", "family_distance", "family_adaptive", "covered"]:
            if d[method].isna().all():
                continue
            hit = (
                d[method].astype(bool).to_numpy()
                if method == "covered"
                else d[method].to_numpy() <= 0.05
            )
            lo, hi = wilson(int(hit.sum()), len(hit))
            row = {
                "scenario": name,
                "method": method,
                "n": len(d),
                "rate": hit.mean(),
                "low": max(0, lo),
                "high": min(1, hi),
            }
            if method in METHODS:
                diff = b.astype(int) - hit
                radius = 1.96 * diff.std(ddof=1) / np.sqrt(len(hit))
                row.update(
                    delta=diff.mean(),
                    delta_low=diff.mean() - radius,
                    delta_high=diff.mean() + radius,
                    only_block=int((diff > 0).sum()),
                    only_other=int((diff < 0).sum()),
                )
            summary.append(row)
    return pd.DataFrame(summary)


def run(output, replicates=1000, draws=999, seed=20261230, workers=4):
    if replicates < 2 or workers < 1:
        raise ValueError("Need >=2 replicates and >=1 worker.")
    output.mkdir(parents=True, exist_ok=True)
    protocol = dict(
        scenarios=SCENARIOS,
        seed=seed,
        replicates=replicates,
        draws=draws,
        chromosomes=16,
        exact_p=True,
        distance_bp=100000,
        genes_per_chromosome=64,
        alpha=0.05,
        primary="A",
        n_cells=len(CELLS),
        null_gate="For every null, upper Wilson 95% bound <=.075 for A and Holm family",
        software=dict(
            python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__
        ),
        runner=file_sha256(__file__),
        modules={
            name: file_sha256(Path(__file__).parents[1] / "celltogwas" / name)
            for name in ("block.py", "_sign.py", "adaptive.py")
        },
    )
    (output / "protocol.json").write_text(json.dumps(protocol, indent=2) + "\n")
    jobs = [
        (s, k, min(k + 25, replicates), seed, draws)
        for s in SCENARIOS
        for k in range(0, replicates, 25)
    ]
    start = time.perf_counter()
    rows = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for chunk in pool.map(evaluate, jobs):
            rows.extend(chunk)
            if len(rows) % replicates == 0:
                print(chunk[0]["scenario"], len(rows), time.perf_counter() - start, flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(output / "replicates.tsv.gz", sep="\t", index=False)
    summary = summarize(df)
    summary.to_csv(output / "summary.tsv", sep="\t", index=False)
    gate = {}
    for method in ("block", "distance", "adaptive"):
        null = summary[
            summary.scenario.str.startswith("null_")
            & summary.method.isin([method, "family_" + method])
        ]
        gate[method] = bool((null.high <= 0.075).all())
    (output / "gate.json").write_text(json.dumps(gate, indent=2) + "\n")
    print(gate, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--replicates", type=int, default=1000)
    parser.add_argument("--draws", type=int, default=999)
    parser.add_argument("--seed", type=int, default=20261230)
    parser.add_argument("--workers", type=int, default=4)
    run(**vars(parser.parse_args()))
