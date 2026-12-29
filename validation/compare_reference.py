"""Secondary analysis using matched MAGMA gene correlations and exact signs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from celltogwas import file_sha256, run_block_gene_enrichment
from validation.compare_block import correct


def run(root, output):
    meta = json.loads((root / "metadata.json").read_text())
    output.mkdir(exist_ok=True, parents=True)
    runs, tables = {}, []
    for trait, name in meta["traits"].items():
        source = meta["sources"][f"{trait}.raw"]
        if (
            file_sha256(root / name) != meta["input_sha256"][trait]
            or file_sha256(source["path"]) != source["sha256"]
        ):
            raise ValueError("Input hash mismatch.")
        frame = pd.read_csv(root / name, sep="\t", dtype={"gene": str}, keep_default_na=False)
        result = run_block_gene_enrichment(
            frame,
            cell_types=meta["cells"],
            covariates=meta["covariates"],
            exact_p=True,
            random_state=137,
            n_permutations=9999,
            magma_raw=source["path"],
        )
        runs[trait] = result.diagnostics
        t = result.table[
            ["cell_type", "p_block", "linear_beta", "linear_ci_low", "linear_ci_high"]
        ].copy()
        t["trait"] = trait
        tables.append(t.rename(columns={"p_block": "p_reference"}))
    combined = pd.concat(tables).merge(
        pd.read_csv(root / "magma.tsv", sep="\t"),
        on=["trait", "cell_type"],
        how="outer",
        validate="one_to_one",
    )
    correct(combined)
    rho = combined.groupby("trait")[["p_reference", "p_magma"]].rank()
    rho = (
        rho.assign(trait=combined.trait)
        .groupby("trait")
        .corr()
        .loc[(slice(None), "p_reference"), "p_magma"]
    )
    print(rho, flush=True)
    combined.to_csv(output / "reference.tsv", sep="\t", index=False)
    rho.droplevel(1).rename("rho").to_csv(output / "concordance.tsv", sep="\t")
    payload = {
        "runner": file_sha256(__file__),
        "runs": runs,
        "modules": {
            p.name: file_sha256(p) for p in (Path(__file__).parents[1] / "celltogwas").glob("*.py")
        },
    }
    (output / "protocol.json").write_text(json.dumps(payload, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    run(**vars(parser.parse_args()))
