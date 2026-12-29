"""Exploratory family-held-out ranking. Keep separate from confirmatory P values."""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pandas as pd

from celltogwas import file_sha256
from celltogwas.ranking import fit_program_ranker, program_features


def run(root, tests, output):
    meta = json.loads((root / "manifest.json").read_text())
    if file_sha256(root / "panel.tsv.gz") != meta["panel_sha256"]:
        raise ValueError("Unexpected input hash")
    output.mkdir(parents=True, exist_ok=True)
    panel = pd.read_csv(root / "panel.tsv.gz", sep="\t", keep_default_na=False)
    base = pd.read_csv(tests / "comparisons.tsv", sep="\t")
    families = meta["anchor_families"]
    cols = meta["cell_types"]
    anchored = meta["anchors"]
    features = {
        key: program_features(
            panel[["gene", "chrom", "pos", *cols, *meta["covariates"]]].assign(z=panel[key]),
            cell_types=cols,
            covariates=meta["covariates"],
        )
        for key in families
    }
    results, metrics, models = [], [], {}
    for held_out in sorted(set(families.values())):
        train = {k: v for k, v in features.items() if families[k] != held_out}
        model = fit_program_ranker(
            train, {k: anchored[k] for k in train}, {k: families[k] for k in train}
        )
        if held_out in model.training_families:
            raise AssertionError("Family leakage")
        models[held_out] = dict(training_traits=sorted(train), **asdict(model))
        for trait in sorted(set(features) - set(train)):
            s = model.score(features[trait])
            ref = base[base.trait == trait].set_index("cell_type").loc[s.index]
            ranks = pd.DataFrame(
                {
                    "learned": s,
                    "ols": ref.ols,
                    "block": -ref.p_block,
                    "distance": -ref.p_distance,
                    "adaptive": -ref.p_adaptive,
                    "spearman": ref.spearman,
                }
            )
            if ranks.isna().any().any():
                raise ValueError("Incomplete result table.")
            mask = s.index.isin(anchored[trait])
            code = meta["trait_codes"][trait]
            r = ranks.rank(ascending=False)
            results.append(
                r.assign(code=code, family=held_out, anchor=mask, priority=s).reset_index()
            )
            for method in ranks:
                v = ranks[method].to_numpy()
                delta = v[mask, None] - v[None, ~mask]
                meanwin = ((delta > 0) + 0.5 * (delta == 0)).mean()
                # Fractional credit for ties at rank 1.
                best = v == v.max()
                metrics.append(
                    dict(
                        code=code,
                        family=held_out,
                        method=method,
                        pair_win=meanwin,
                        top1=mask[best].mean(),
                        anchor_rank=r.loc[mask, method].mean(),
                    )
                )
    d = pd.DataFrame(metrics)
    family = d.groupby(["method", "family"])[["pair_win", "top1", "anchor_rank"]].mean()
    summary = family.groupby("method").mean()
    ix = np.random.default_rng(86240).integers(len(models), size=(10000, len(models)))
    for method in summary.index:
        dif = (family.loc["learned", "pair_win"] - family.loc[method, "pair_win"]).to_numpy()
        summary.loc[method, ["delta", "lo", "hi"]] = [
            dif.mean(),
            *np.quantile(dif[ix].mean(axis=1), [0.025, 0.975]),
        ]
    summary.to_csv(output / "summary.tsv", sep="\t")
    d.to_csv(output / "metrics.tsv", sep="\t", index=False)
    pd.concat(results).to_csv(output / "ranks.tsv", sep="\t", index=False)
    # Fit a separate deployment model only AFTER out-of-family predictions.
    # Never use this in the reported 38-trait benchmark.
    final = fit_program_ranker(features, anchored, families)
    full = {
        "model": asdict(final),
        "schema": "celltogwas-priority-v1",
        "training_traits": sorted(features),
        "panel_sha256": meta["panel_sha256"],
        "penalty": 0.05,
        "use": "Exploratory priority only. All 38 anchored traits in training.",
    }
    (output / "ranker.json").write_text(json.dumps(full, indent=2) + "\n")
    payload = {
        "assessment": "exploratory; designed after aggregate baseline evaluation; no calibrated P values",
        "panel_sha256": meta["panel_sha256"],
        "script": file_sha256(__file__),
        "ranking": file_sha256(Path(__file__).parents[1] / "celltogwas/ranking.py"),
        "tests": file_sha256(tests / "comparisons.tsv"),
        "penalty": 0.05,
        "models": models,
    }
    (output / "folds.json").write_text(json.dumps(payload, indent=2) + "\n")
    print(summary.to_string())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("root", "tests", "output"):
        parser.add_argument("--" + arg, type=Path, required=True)
    run(**vars(parser.parse_args()))
