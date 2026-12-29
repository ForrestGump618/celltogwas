"""Verify paired simulations, roster matching and held-out rankings from result tables."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from validation.benchmark_adaptive import wilson
from validation.benchmark_block import METHODS, SCENARIOS, summarize
from validation.compare_block import correct


def load(path):
    return pd.read_csv(path, sep="\t")


def audit(root: Path, output: Path):
    output.mkdir(exist_ok=True, parents=True)
    reps = []
    seeds = []
    for folder in ["simulation", "confirmation"]:
        protocol = json.loads((root / folder / "protocol.json").read_text())
        seeds.append(protocol["seed"])
        data = load(root / folder / "replicates.tsv.gz")
        if data.duplicated(["scenario", "iteration"]).any() or set(data.scenario) != set(SCENARIOS):
            raise ValueError("Unexpected scenario or repeated observation")
        if not data.groupby("scenario").size().eq(1000).all():
            raise ValueError("Incomplete simulation")
        if not ((data[METHODS] > 0) & (data[METHODS] <= 1)).all().all():
            raise ValueError("Invalid P")
        # Recompute reported rejection rates directly from the raw simulation.
        summary = load(root / folder / "summary.tsv")
        for row in summary.itertuples():
            values = data.loc[data.scenario == row.scenario, row.method]
            rate = (values.astype(bool) if row.method == "covered" else values <= 0.05).mean()
            if not np.isclose(rate, row.rate):
                raise ValueError("Summary mismatch")
        reps.append(data)
    if len(set(seeds)) != 2:
        raise ValueError("Seeds must differ")
    all_sim = pd.concat(reps, ignore_index=True)
    total = summarize(all_sim)
    total.to_csv(output / "pooled.tsv", sep="\t", index=False)
    paired = []
    for name, g in all_sim.groupby("scenario"):
        for method in ["block", "distance"]:
            hit = g[method].to_numpy() <= 0.05
            other = g.adaptive.to_numpy() <= 0.05
            delta = hit.astype(float) - other
            err = 1.96 * delta.std(ddof=1) / np.sqrt(len(g))
            paired.append(
                dict(
                    scenario=name,
                    method=method,
                    delta=delta.mean(),
                    lo=delta.mean() - err,
                    hi=delta.mean() + err,
                    new_only=(hit & ~other).sum(),
                    old_only=(other & ~hit).sum(),
                )
            )
    pd.DataFrame(paired).to_csv(output / "paired.tsv", sep="\t", index=False)
    rosters = {}
    for folder, n, m in [
        ("exact", 74, 54),
        ("seismic", 2, 50),
        ("breast", 8, 32),
        ("ref_final", 8, 32),
    ]:
        d = load(root / folder / ("reference.tsv" if folder == "ref_final" else "comparisons.tsv"))
        counts = d.groupby("trait").cell_type.nunique()
        if (
            len(counts) != n
            or not counts.eq(m).all()
            or len(d) != n * m
            or d.cell_type.nunique() != m
        ):
            raise ValueError("Invalid panel roster")
        rosters[folder] = len(d)
        recomputed = d.copy()
        correct(recomputed)
        columns = [c for c in recomputed if c.startswith(("holm_", "by_"))]
        np.testing.assert_allclose(d[columns], recomputed[columns], rtol=1e-8, atol=1e-11)
    primary = load(root / "breast/comparisons.tsv")
    reference = load(root / "ref_final/reference.tsv")
    idx = ["trait", "cell_type"]
    pd.testing.assert_series_equal(
        primary.set_index(idx).p_magma.sort_index(), reference.set_index(idx).p_magma.sort_index()
    )
    folds = json.loads((root / "ranking/folds.json").read_text())["models"]
    family_sets = [set(v["training_families"]) for v in folds.values()]
    if len(folds) != 11 or any(
        set(folds) - {name} != members for name, members in zip(folds, family_sets, strict=True)
    ):
        raise ValueError("Family leakage")
    ranks = load(root / "ranking/ranks.tsv")
    if not ranks.groupby("code").cell_type.nunique().eq(54).all() or len(ranks) != 38 * 54:
        raise ValueError("Incomplete prediction roster")
    metric = load(root / "ranking/metrics.tsv")
    family = metric.groupby(["family", "method"]).top1.mean().unstack()
    ix = np.random.default_rng(86240).integers(len(family), size=(10000, len(family)))
    details = []
    for method in family:
        diff = (family.learned - family[method]).to_numpy()
        interval = np.quantile(diff[ix].mean(axis=1), [0.025, 0.975])
        details.append(
            dict(
                method=method,
                family_top1=family[method].mean(),
                learned_minus=diff.mean(),
                delta_lo=interval[0],
                delta_hi=interval[1],
                trait_credit=metric.loc[metric.method == method, "top1"].sum(),
            )
        )
    pd.DataFrame(details).to_csv(output / "top1.tsv", sep="\t", index=False)
    checks = {}
    for method in ("block", "distance", "adaptive"):
        null = total[
            total.scenario.str.startswith("null_") & total.method.isin([method, "family_" + method])
        ]
        checks[method] = all(
            wilson(round(r.n * r.rate), r.n)[1] <= 0.075 for r in null.itertuples()
        )
    record = dict(
        seeds=seeds,
        paired_replicates=len(all_sim),
        rosters=rosters,
        folds=len(folds),
        pooled_gate=checks,
    )
    (output / "audit.json").write_text(json.dumps(record, indent=2) + "\n")
    print(record)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    audit(**vars(p.parse_args()))
