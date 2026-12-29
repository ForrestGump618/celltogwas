"""Paired trait-level comparison on common gene inputs, with no fitting on anchors."""

from __future__ import annotations

import argparse
import json
import platform
import time
from pathlib import Path

import numpy as np
import pandas as pd

from celltogwas import (
    benjamini_hochberg,
    file_sha256,
    run_adaptive_gene_enrichment,
    run_block_gene_enrichment,
)
from celltogwas.adaptive import _holm

METHODS = ["block", "distance", "adaptive", "continuous", "binary", "linear", "ols", "spearman"]


def correlations(frame, cells, covars):
    matrix = frame[["z", *cells]].to_numpy(float)
    x = np.column_stack([np.ones(len(frame)), frame[covars].to_numpy(float)])
    residual = matrix - x @ np.linalg.lstsq(x, matrix, rcond=None)[0]

    def corr(a):
        a = a - a.mean(axis=0)
        norms = np.linalg.norm(a, axis=0)
        a = np.divide(a, norms, out=np.zeros_like(a), where=norms > 0)
        return a[:, 0] @ a[:, 1:]

    return pd.DataFrame(
        {
            "cell_type": cells,
            "ols": corr(residual),
            "spearman": corr(pd.DataFrame(matrix).rank().to_numpy()),
        }
    )


def compare(frame, cells, covars, draws, seed=137):
    kwargs = dict(cell_types=cells, covariates=covars, n_permutations=draws, random_state=seed)
    t = time.perf_counter()
    new = run_block_gene_enrichment(frame, exact_p=True, **kwargs)
    t1 = time.perf_counter()
    old = run_adaptive_gene_enrichment(frame, **kwargs)
    t2 = time.perf_counter()
    distance = run_block_gene_enrichment(frame, exact_p=True, correlation_bp=100_000, **kwargs)
    times = dict(
        block_seconds=t1 - t, adaptive_seconds=t2 - t1, distance_seconds=time.perf_counter() - t2
    )
    table = new.table.drop(columns=["q_by", "q_bh_exploratory", "p_holm"])
    old_p = old.components.pivot(
        index="cell_type", columns="kernel", values="p_component_uncorrected"
    )
    pairs = [
        distance.table[["cell_type", "p_block"]].rename(columns={"p_block": "p_distance"}),
        old.table[["cell_type", "p_adaptive"]],
        old_p[["power1:dense", "binary0.1:dense"]]
        .rename(columns={"power1:dense": "p_continuous", "binary0.1:dense": "p_binary"})
        .reset_index(),
        new.components.loc[
            new.components.kernel == "linear", ["cell_type", "p_component_uncorrected"]
        ].rename(columns={"p_component_uncorrected": "p_linear"}),
        correlations(frame, cells, covars),
    ]
    for pair in pairs:
        table = table.merge(pair, on="cell_type", validate="one_to_one")
    if len(table) != len(cells):
        raise ValueError("Dropped program")
    return table, times


def correct(frame):
    for col in [key for key in frame if key.startswith("p_")]:
        p = frame[col].to_numpy()
        if not (np.isfinite(p) & (p >= 0) & (p <= 1)).all():
            raise ValueError(f"Missing or invalid P in {col}")
        frame["holm_" + col[2:]] = _holm(p)
        frame["by_" + col[2:]] = np.minimum(
            1, benjamini_hochberg(p) * np.sum(1 / np.arange(1, len(p) + 1))
        )


def anchor_scores(table, meta, output):
    rows = []
    for trait, cells in meta["anchors"].items():
        d = table[table.trait == trait].set_index("cell_type")
        mask = d.index.isin(cells)
        if mask.sum() != len(cells) or mask.all() or d.index.has_duplicates:
            raise ValueError("Incomplete challenge cell roster")
        for method in METHODS:
            # All methods are scored via their primary P, except correlation-only rankings.
            signal = d[method] if method in {"ols", "spearman"} else -d["p_" + method]
            if not np.isfinite(signal).all():
                raise ValueError("Nonfinite ranking")
            diff = signal.to_numpy()[mask, None] - signal.to_numpy()[None, ~mask]
            rows.append(
                dict(
                    code=meta["trait_codes"][trait],
                    family=meta["anchor_families"][trait],
                    method=method,
                    pair_win=float(((diff > 0) + 0.5 * (diff == 0)).mean()),
                    mean_rank=signal.rank(ascending=False)[mask].mean(),
                    best_rank=signal.rank(ascending=False)[mask].min(),
                )
            )
    details = pd.DataFrame(rows)
    details.to_csv(output / "anchors.tsv", sep="\t", index=False)
    families = details.groupby(["family", "method"]).pair_win.mean().unstack()
    families.to_csv(output / "families.tsv", sep="\t")
    ix = np.random.default_rng(7241).integers(len(families), size=(10000, len(families)))
    summary = []
    for method in METHODS:
        vals = families[method].to_numpy()
        delta = families.block.to_numpy() - vals
        bounds = np.quantile(delta[ix].mean(axis=1), [0.025, 0.975])
        summary.append(
            {
                "method": method,
                "family_win": vals.mean(),
                "trait_win": details.loc[details.method == method, "pair_win"].mean(),
                "block_minus_method": delta.mean(),
                "delta_low": bounds[0],
                "delta_high": bounds[1],
                "block_better_families": int((delta > 1e-12).sum()),
            }
        )
    result = pd.DataFrame(summary)
    result.to_csv(output / "ranking.tsv", sep="\t", index=False)
    print(result.to_string(index=False), flush=True)


def run(root, output, panel, draws, seed):
    output.mkdir(parents=True, exist_ok=True)
    public = panel == "public"
    meta_path = root / ("manifest.json" if public else "metadata.json")
    meta = json.loads(meta_path.read_text())
    cells = meta["cell_types" if public else "cells"]
    covars = meta["covariates"]
    if public:
        matrix = root / "panel.tsv.gz"
        if meta["panel_sha256"] != file_sha256(matrix):
            raise ValueError("Public matrix digest mismatch")
        dataset = pd.read_csv(matrix, sep="\t", keep_default_na=False)
    protocol = {
        "panel": panel,
        "n_permutations": draws,
        "exact_p": True,
        "distance_bp": 100000,
        "random_state": seed,
        "methods": METHODS,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "primary": "block (mixture), p values adjusted globally per method per panel",
        "ranking": "Mean anchor-vs-other pairwise win, half ties, equal trait weights within equal-weight families. No anchor fitting.",
        "meta_sha256": file_sha256(meta_path),
        "runner_sha256": file_sha256(__file__),
        "modules": {
            p.name: file_sha256(p) for p in (Path(__file__).parents[1] / "celltogwas").glob("*.py")
        },
    }
    (output / "protocol.json").write_text(json.dumps(protocol, indent=2) + "\n")
    tables, timings = [], []
    for trait in meta["traits"]:
        if public:
            frame = dataset[["gene", "chrom", "pos", *cells, *covars]].assign(z=dataset[trait])
        else:
            path = root / meta["traits"][trait]
            if meta["input_sha256"][trait] != file_sha256(path):
                raise ValueError(f"Digest mismatch {trait}")
            frame = pd.read_csv(path, sep="\t", dtype={"gene": str}, keep_default_na=False)
        table, times = compare(frame, cells, covars, draws, seed)
        table.insert(0, "trait", trait)
        tables.append(table)
        timings.append(dict(trait=trait, **times))
        print(len(tables), trait, times, flush=True)
    all_rows = pd.concat(tables, ignore_index=True)
    pd.DataFrame(timings).to_csv(output / "timing.tsv", sep="\t", index=False)
    if not public:
        comparator = pd.read_csv(
            root / ("magma.tsv" if panel == "breast" else "seismic.tsv"), sep="\t"
        )
        all_rows = all_rows.merge(
            comparator, how="outer", on=["trait", "cell_type"], validate="one_to_one"
        )
    correct(all_rows)
    all_rows.to_csv(output / "comparisons.tsv", sep="\t", index=False)
    if public:
        anchor_scores(all_rows, meta, output)
    else:
        ref = "p_magma" if panel == "breast" else "p_seismic"
        rows = []
        for trait, part in all_rows.groupby("trait"):
            for method in METHODS:
                s = -part[method] if method in {"ols", "spearman"} else part["p_" + method]
                rows.append(
                    dict(
                        trait=trait, method=method, rho=s.rank().corr(part[ref].rank()), n=len(part)
                    )
                )
        pd.DataFrame(rows).to_csv(output / "concordance.tsv", sep="\t", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--panel", choices=["public", "breast", "seismic"], required=True)
    parser.add_argument("--draws", type=int, default=9999)
    parser.add_argument("--seed", type=int, default=137)
    run(**vars(parser.parse_args()))
