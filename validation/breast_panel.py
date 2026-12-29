"""Matched breast program benchmark from existing gene summaries, no participant data.

See docs/BREAST_PANEL.md. Requires pyarrow for the transformation summary.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

TRAITS = [
    "BMI_Control",
    "HER2_enriched",
    "LuminalA",
    "LuminalB",
    "LuminalB_HER2neg",
    "Menopause_ANM",
    "Overall_BC",
    "TNBC",
]
COVARS = ["log_length", "log_nsnp", "log_nparam", "log_n"]
CONTINUOUS = [
    "TNBC_R_SR",
    "TNBC_absSR",
    "TNBC_absWSR",
    "HRp_R_SR",
    "HRp_absSR",
    "HRp_absWSR",
    "DNAm_absZ",
]


def digest(path: Path) -> str:
    with path.open("rb") as stream:
        sha = hashlib.sha256()
        for block in iter(lambda: stream.read(1048576), b""):
            sha.update(block)
    return sha.hexdigest()


def by_gene(frame: pd.DataFrame, column: str) -> pd.DataFrame:
    if frame[column].isna().any() or frame[column].astype(str).str.strip().eq("").any():
        raise ValueError(f"Missing {column}")
    if frame[column].duplicated().any():
        raise ValueError(f"Duplicate {column}")
    return frame.set_index(column)


def measured(frame: pd.DataFrame, columns: list[str]) -> pd.DataFrame:
    return frame.loc[np.isfinite(frame[columns]).all(axis=1)]


def load_programs(paths: dict[str, Path]) -> tuple[pd.DataFrame, dict]:
    """Intersect actual measurements first, since the exported DNAm matrix is zero-filled."""
    gene = pd.read_csv(
        paths["locations"],
        sep=r"\s+",
        header=None,
        names=["gene", "chrom", "start", "end", "strand", "symbol"],
        dtype={"gene": str, "chrom": str},
        keep_default_na=False,
    )
    gene = by_gene(gene, "gene")
    gene = gene.loc[gene.chrom.isin([str(i) for i in range(1, 23)])].copy()
    if gene.symbol.duplicated().any() or (gene.start < 1).any() or (gene.start > gene.end).any():
        raise ValueError("Ambiguous gene locations")
    counts = {"autosomal_locations": len(gene)}
    covars = by_gene(pd.read_csv(paths["properties"], sep="\t", dtype={"GENE": str}), "GENE")
    gene = gene.join(covars[CONTINUOUS], how="inner", validate="1:1")
    for k in ["TNBC", "HRp"]:
        rna = by_gene(pd.read_csv(paths[k], sep="\t"), "gene")
        rna = measured(
            rna,
            ["R_SR", "SR", "WSR", "beta_tot", "q_age", *[s for s in rna if s.startswith("mu_S")]],
        )
        gene = gene.loc[gene.symbol.isin(rna.index)]
        for score in ["R_SR", "SR", "WSR"]:
            key = k + ("_" if score == "R_SR" else "_abs") + score
            np.testing.assert_allclose(gene[key], rna.loc[gene.symbol, score].abs(), atol=1e-12)
    counts["rna"] = len(gene)
    normal = by_gene(pd.read_parquet(paths["transformation"]), "gene")
    normal = measured(
        normal, ["q_Normal", "q_HRp", "q_TNBC", "q_diff", "beta_HRp", "beta_TNBC", "beta_Normal"]
    )
    gene = gene.loc[gene.symbol.isin(normal.index)]
    counts["rna_and_transformation"] = len(gene)
    dna = pd.read_csv(paths["methylation"], sep="\t")
    dna = measured(by_gene(dna, dna.columns[0]), ["z_meta", "fdr_meta"])
    gene = gene.loc[gene.symbol.isin(dna.index)].copy()
    np.testing.assert_allclose(gene.DNAm_absZ, dna.loc[gene.symbol, "z_meta"].abs(), atol=1e-12)
    if (gene[CONTINUOUS] < 0).any().any() or not np.isfinite(gene[CONTINUOUS]).all().all():
        raise ValueError("Invalid program weights")
    counts["all_assays"] = len(gene)
    sizes = {}
    for line in paths["sets"].read_text().splitlines():
        name, *ids = line.split()
        if name in gene or len(ids) != len(set(ids)):
            raise ValueError(f"Duplicate set or ID in {name}")
        sizes[name] = len(ids)
        gene[name] = gene.index.isin(ids).astype(int)
    if len(sizes) != 25:
        raise ValueError("Expected 25 supplied sets")
    return gene, {"background": counts, "original_sizes": sizes}


def read_scores(table: Path, raw: Path) -> pd.DataFrame:
    """Check the published text and MAGMA covariance inputs refer to the same test."""
    scores = by_gene(pd.read_csv(table, sep=r"\s+", dtype={"GENE": str, "CHR": str}), "GENE")
    with raw.open() as stream:
        if (
            stream.readline().strip() != "# VERSION = 110"
            or stream.readline().strip() != "# COVAR = NSAMP MAC"
        ):
            raise ValueError("Expected MAGMA v1.10 NSAMP MAC raw layout")
        header = [line.split(maxsplit=9)[:9] for line in stream if line.strip()]
    data = by_gene(
        pd.DataFrame(
            header, columns=["GENE", "CHR", "START", "STOP", "NSNPS", "NPARAM", "N", "MAC", "ZSTAT"]
        ),
        "GENE",
    )
    if not scores.index.equals(data.index) or not scores.CHR.equals(data.CHR):
        raise ValueError("Raw file gene order or chromosome mismatch")
    for col in ["START", "STOP", "NSNPS", "NPARAM", "N"]:
        np.testing.assert_array_equal(scores[col], data[col].astype(int))
    z = data.ZSTAT.astype(float)
    if not np.isfinite(z).all() or (scores[["NSNPS", "NPARAM", "N"]] <= 0).any().any():
        raise ValueError("Invalid gene statistics")
    np.testing.assert_allclose(scores.ZSTAT, z, rtol=6e-5, atol=1e-9)
    # The raw file contains more significant digits than the human-readable table.
    scores["ZSTAT"] = z
    return scores


def design(genes: pd.DataFrame, scores: pd.DataFrame, cells: list[str]) -> pd.DataFrame:
    aligned = scores.loc[genes.index]
    if not (
        (genes.chrom == aligned.CHR)
        & ((genes.start - 10000).clip(lower=0) == aligned.START)
        & (genes.end + 10000 == aligned.STOP)
    ).all():
        raise ValueError("Expected NCBI37.3 positions with a 10 kb window")
    out = pd.DataFrame(
        {
            "gene": genes.index,
            "chrom": genes.chrom,
            "pos": genes.start - 1,
            "z": aligned.ZSTAT,
            "log_length": np.log1p(genes.end - genes.start + 1),
            "log_nsnp": np.log1p(aligned.NSNPS),
            "log_nparam": np.log1p(aligned.NPARAM),
            "log_n": np.log1p(aligned.N),
        }
    )
    out[cells] = genes[cells]
    if not np.isfinite(out[["pos", "z", *COVARS, *cells]]).all().all():
        raise ValueError("Nonfinite values")
    return out.reset_index(drop=True)


def prepare(projects: Path, dst: Path) -> dict:
    import pyarrow

    epi = projects / "Breast_Age_Atlas_GWAS_Epi"
    sets = epi / "01_genesets"
    bb = projects / "BrainBreastCrossTraitGWAS"
    paths = {
        "executable": bb / "tools/MAGMA/magma",
        "locations": bb / "data/raw/functional/NCBI37.3.gene.loc",
        "sets": sets / "breast_age_atlas_sets.magma.txt",
        "properties": sets / "breast_age_atlas_covars.magma.txt",
        "transformation": projects
        / "Breast_Age_Atlas_v4/02_round2_transformation/genomewide_normal_to_tumor_transformation.parquet",
        "methylation": projects
        / "breast_cancer_multiomics/data_bank/analyses/ybc_multiomics_discovery_20261209/results/pan_cohort_methylation_cis_age_meta.tsv",
        "provenance": epi / "00_scripts/p0_01_gwas_sr_wsr_epi_pipeline.py",
        **{k: sets / f"gene_level_SR_WSR_{k}.tsv" for k in ["TNBC", "HRp"]},
    }
    dst.mkdir(parents=True, exist_ok=True)
    genes, audit = load_programs(paths)
    scores = {}
    for trait in TRAITS:
        for suffix in ["raw", "out"]:
            paths[f"{trait}.{suffix}"] = epi / "02_magma_genes" / f"{trait}.genes.{suffix}"
        scores[trait] = read_scores(paths[f"{trait}.out"], paths[f"{trait}.raw"])
    audit["input_gene_counts"] = {k: len(v) for k, v in scores.items()}
    audit["matched_per_trait"] = {
        k: int(genes.index.isin(v.index).sum()) for k, v in scores.items()
    }
    for frame in scores.values():
        genes = genes.loc[genes.index.isin(frame.index)]
    genes = genes.sort_values(["chrom", "start"], kind="stable")
    audit["common_genes"] = len(genes)
    audit["chromosome_counts"] = genes.chrom.value_counts().to_dict()
    if len(audit["chromosome_counts"]) != 22 or min(audit["chromosome_counts"].values()) < 20:
        raise ValueError("Insufficient chromosome coverage")
    binary = list(audit["original_sizes"])
    audit["matched_sizes"] = {k: int(genes[k].sum()) for k in binary}
    if any(min(n, len(genes) - n) < 20 for n in audit["matched_sizes"].values()):
        raise ValueError("Fewer than 20 genes in a binary group")
    cells = [*binary, *CONTINUOUS]
    traits = {t: f"{t}.input.tsv.gz" for t in TRAITS}
    for trait, name in traits.items():
        frame = design(genes, scores[trait], cells)
        # A concurrent reader of a validated panel should never see a partial file.
        import gzip

        tmp = dst / (name + ".tmp")
        with (
            tmp.open("wb") as raw,
            gzip.GzipFile(filename=name, fileobj=raw, mode="wb", mtime=0) as buf,
        ):
            frame.to_csv(buf, sep="\t", index=False)
        tmp.replace(dst / name)
    meta = {
        "cells": cells,
        "continuous": CONTINUOUS,
        "covariates": COVARS,
        "traits": traits,
        "audit": audit,
        "build": "NCBI37.3",
        "pos": "gene start, 0-based",
        "z_source": "MAGMA 1.10 .genes.raw, matched to .genes.out before rounding",
        "script_sha256": digest(Path(__file__)),
        "packages": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "pyarrow": pyarrow.__version__,
        },
        "sources": {k: {"path": str(p), "sha256": digest(p)} for k, p in paths.items()},
        "input_sha256": {t: digest(dst / p) for t, p in traits.items()},
    }
    temp = dst / "metadata.json.tmp"
    temp.write_text(json.dumps(meta, indent=2) + "\n")
    temp.replace(dst / "metadata.json")
    print(json.dumps(audit, indent=2), flush=True)
    return meta


def check_results(path: Path, cells: list[str], n: int) -> pd.DataFrame:
    table = pd.read_csv(path, sep=r"\s+", comment="#")
    # MAGMA shortens longer VARIABLE names. FULL_NAME retains the original header.
    if "FULL_NAME" in table:
        table["VARIABLE"] = table.pop("FULL_NAME")
    if (
        sorted(table.VARIABLE) != sorted(cells)
        or not table.NGENES.eq(n).all()
        or not np.isfinite(table[["BETA", "SE", "P"]]).all().all()
        or not table.P.between(0, 1).all()
        or not (table.SE > 0).all()
    ):
        raise ValueError("Incomplete or unmatched MAGMA output")
    return table.rename(
        columns={
            "VARIABLE": "cell_type",
            "BETA": "beta_magma",
            "SE": "se_magma",
            "P": "p_magma",
            "NGENES": "n_genes",
            "BETA_STD": "beta_std_magma",
        }
    )


def compare(meta: dict, dst: Path) -> None:
    tables, runs = [], {}
    for trait, name in meta["traits"].items():
        frame = pd.read_csv(dst / name, sep="\t", dtype={"gene": str})
        prefix = dst / f"{trait}.properties"
        cov = dst / f"{trait}.covariates.tsv"
        nuisance = [c for c in meta["covariates"] if frame[c].nunique() > 1]
        frame[["gene", *nuisance, *meta["cells"]]].to_csv(cov, sep="\t", index=False)
        command = [
            meta["sources"]["executable"]["path"],
            "--gene-results",
            meta["sources"][f"{trait}.raw"]["path"],
            "--gene-covar",
            str(cov),
            "missing-values=drop",
            "--model",
            "direction-covar=greater",
            "condition-residualize=" + ",".join(nuisance),
            "--settings",
            "gene-info",
            "--out",
            str(prefix),
        ]
        with (dst / f"{trait}.console.log").open("w") as stream:
            subprocess.run(
                command,
                stdout=stream,
                stderr=subprocess.STDOUT,
                check=True,
                env={
                    **os.environ,
                    "OPENBLAS_NUM_THREADS": "1",
                    "MKL_NUM_THREADS": "1",
                    "OMP_NUM_THREADS": "1",
                },
            )
        log = Path(f"{prefix}.log").read_text()
        if "End time is" not in log or "one-sided, positive (covar" not in log:
            raise RuntimeError(f"Check MAGMA run {trait} for completion and direction")
        out = Path(f"{prefix}.gsa.out")
        result = check_results(out, meta["cells"], len(frame))
        info = pd.read_csv(f"{prefix}.gsa.genes.out", sep=r"\s+", comment="#", dtype={"GENE": str})
        if sorted(info.GENE) != sorted(frame.gene):
            raise ValueError(f"Gene IDs differ for {trait}")
        tables.append(result.assign(trait=trait))
        runs[trait] = {
            "command": command,
            "matched_gene_ids": len(info),
            "covariate_sha256": digest(cov),
            "result_sha256": digest(out),
        }
        print(f"{trait}: {len(result)} matched MAGMA tests", flush=True)
    combined = pd.concat(tables, ignore_index=True)
    combined.to_csv(dst / "magma.tsv", sep="\t", index=False)
    (dst / "magma_runs.json").write_text(json.dumps(runs, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--projects", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    output = args.output.resolve()
    compare(prepare(args.projects.resolve(), output), output)
