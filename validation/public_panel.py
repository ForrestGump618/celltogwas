"""Build a complete-case scDRS MAGMA / HPA panel with fixed plausibility anchors."""

from __future__ import annotations

import argparse
import gzip
import io
import json
import platform
import shutil
import tempfile
import urllib.request
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd

from celltogwas import file_sha256

SOURCES = {
    "gene_annotation.zip": (
        "https://ndownloader.figshare.com/files/34300892",
        "e44d5e89ac35bef428d4ed0b2d709e63bfa07b1a8a92656836dac5ababd60cc4",
    ),
    "supp_table.zip": (
        "https://ndownloader.figshare.com/files/34300931",
        "a04f755becb7cb0a5360c3474bcc2dfdc34cd2a7812154435341fa67655cac7d",
    ),
    "rna_single_cell_type_group.tsv.zip": (
        "https://www.proteinatlas.org/download/tsv/rna_single_cell_type_group.tsv.zip",
        "a37464a82398bc7d2342bb5290161fa87daac493f7b624187f21bd866884a947",
    ),
    "refGene.txt.gz": (
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz",
        "28e7fe22cf1923a6887c7b60e6004c75987f810b8374d4d396021a34ac0410d1",
    ),
}

# Hand-specified from trait names and HPA group labels before association analysis.
# No implied negatives. Some groups are intentionally broad and overlapping.
ANCHORS = {
    "erythroid": (["MCH", "RBC", "RDW"], ["erythrocytes"]),
    "platelet": (["PLT"], ["megakaryocytes", "platelets"]),
    "lymphocyte": (["LYM"], ["b-cells", "t-cells", "nk-cells"]),
    "monocyte": (["MONO"], ["mononuclear phagocytes"]),
    "immune": (
        ["CD", "Celiac", "IBD", "SLE", "MS", "PBC", "RA", "UC", "AIT", "T1D"],
        ["b-cells", "t-cells", "dendritic cells", "mononuclear phagocytes"],
    ),
    "neuronal": (["ADHD", "BP", "MDD", "SCZ", "Intel", "VNR", "Reaction time"], ["neuronal cells"]),
    "vascular": (["DBP", "SBP", "HTN"], ["smooth muscle cells", "endothelial cells"]),
    "hepatic": (["ALT", "TC", "HDL", "LDL", "SHBG", "TBIL", "TG"], ["hepatocytes"]),
    "glycaemic": (["FG", "Glucose", "T2D"], ["pancreatic islet cells"]),
    "pigment": (["Hair color"], ["pigment cells"]),
    "adipose": (["WHR"], ["adipocytes"]),
}


def anchor_maps(codes: dict[str, str], cells: list[str]) -> tuple[dict, dict]:
    by_code = {v: k for k, v in codes.items()}
    if len(by_code) != len(codes):
        raise ValueError("Trait codes must be unique.")
    anchors, families = {}, {}
    for family, (traits, groups) in ANCHORS.items():
        if not set(groups).issubset(cells):
            raise ValueError(f"Missing HPA group for {family}")
        for trait in traits:
            if trait not in by_code or by_code[trait] in families:
                raise ValueError(f"Missing or repeated anchor trait {trait}")
            anchors[by_code[trait]] = groups
            families[by_code[trait]] = family
    return anchors, families


def check_files(root: Path, download: bool) -> None:
    for name, (url, digest) in SOURCES.items():
        path = root / name
        if download and not path.exists():
            with tempfile.TemporaryDirectory(dir=root) as tmp:
                target = Path(tmp) / name
                with urllib.request.urlopen(url, timeout=120) as remote, target.open("wb") as out:
                    shutil.copyfileobj(remote, out)
                if file_sha256(target) != digest:
                    raise ValueError(
                        f"Unexpected SHA256 for downloaded {name}. Check release version."
                    )
                target.replace(path)
        if file_sha256(path) != digest:
            raise ValueError(f"Unexpected SHA256 for cached {name}. Check release version.")


def expression_frame(hpa: pd.DataFrame, counts: dict) -> pd.DataFrame:
    ids = hpa[["Gene", "Gene name"]].drop_duplicates()
    if ids["Gene"].duplicated().any() or ids.isna().any().any():
        raise ValueError("HPA IDs must have one symbol each.")
    counts["hpa_ids"] = len(ids)
    expression = hpa.pivot(index="Gene", columns="Cell type group", values="nCPM")
    counts["missing_hpa_by_group"] = {k: int(n) for k, n in expression.isna().sum().items() if n}
    ids = ids[~ids["Gene name"].duplicated(keep=False)].set_index("Gene")
    counts["hpa_unique_symbols"] = len(ids)
    expression = expression.loc[ids.index].rename(index=ids["Gene name"]).dropna()
    counts["hpa_complete_unique_symbols"] = len(expression)
    if not np.isfinite(expression.to_numpy()).all() or (expression < 0).any().any():
        raise ValueError("Invalid expression.")
    return expression.loc[expression.max(axis=1) > 0].sort_index(axis=1)


def coordinates(ref: pd.DataFrame) -> pd.DataFrame:
    """Collapse isoforms only for unambiguous, connected autosomal loci."""
    ref = ref.loc[ref.chrom.isin({f"chr{i}" for i in range(1, 23)})].copy()
    if (ref.start < 0).any() or (ref.end <= ref.start).any():
        raise ValueError("Invalid refGene interval.")
    ref = ref.sort_values(["gene", "start"])
    prev_end = ref.groupby("gene").end.cummax().groupby(ref.gene).shift()
    ref["gap"] = ref.start > prev_end
    groups = ref.groupby("gene")
    frame = groups.agg(chrom=("chrom", "first"), pos=("start", "min"), end=("end", "max"))
    frame = frame.loc[
        (groups.chrom.nunique() == 1) & (groups.strand.nunique() == 1) & ~groups.gap.any()
    ].copy()
    frame["chrom"] = frame.chrom.str[3:].astype(int)
    frame["log_length"] = np.log1p(frame.pop("end") - frame.pos)
    return frame


def build(root: Path, download: bool = False) -> dict:
    root.mkdir(parents=True, exist_ok=True)
    check_files(root, download)
    counts = {}
    with ZipFile(root / "supp_table.zip") as zf, zf.open("supp_table/trait_info.tsv") as stream:
        info = pd.read_csv(stream, sep="\t").set_index("Trait_Identifier")
    if (
        len(info) != 74
        or not info.index.is_unique
        or info.index.isna().any()
        or info.Code.isna().any()
    ):
        raise ValueError("Expected 74 named traits.")
    codes = info.Code.to_dict()
    traits = list(codes)
    hpa = pd.read_csv(root / "rna_single_cell_type_group.tsv.zip", sep="\t", keep_default_na=False)
    expression = expression_frame(hpa, counts)
    counts["hpa_complete_unique_detected"] = len(expression)
    cells = list(expression.columns)
    if len(cells) != 54:
        raise ValueError("Expected 54 HPA groups.")
    anchors, families = anchor_maps(codes, cells)
    ref = pd.read_csv(
        root / "refGene.txt.gz",
        sep="\t",
        header=None,
        usecols=[2, 3, 4, 5, 12],
        keep_default_na=False,
    )
    ref.columns = ["chrom", "strand", "start", "end", "gene"]
    loci = coordinates(ref)
    counts["refgene_eligible"] = len(loci)
    member = "gene_annotation/MAGMA-v108/MAGMA_v108_GENE_10_ZSTAT_for_scDRS.txt"
    with ZipFile(root / "gene_annotation.zip") as zf, zf.open(member) as stream:
        # The header has no field for the first (symbol) column.
        z = pd.read_csv(stream, sep="\t", index_col=0)
    if z.index.has_duplicates or z.index.isna().any():
        raise ValueError("Duplicated or missing MAGMA symbols.")
    counts["magma_symbols"] = len(z)
    z = z[traits].replace([np.inf, -np.inf], np.nan)
    counts["magma_finite_by_trait"] = z.count().to_dict()
    z = z.dropna()
    counts["magma_complete_74"] = len(z)
    frame = loci.join(z, how="inner", validate="one_to_one")
    counts["magma_complete_with_coordinates"] = len(frame)
    frame = frame.loc[frame.index.isin(expression.index)].copy()
    frame = frame.rename_axis("gene").reset_index().sort_values(["chrom", "pos", "gene"])
    values = expression.loc[frame.gene].to_numpy(dtype=float)
    relative = values / values.max(axis=1, keepdims=True)
    tau = (1 - relative).sum(axis=1) / (len(cells) - 1)
    frame[cells] = relative * tau[:, None]
    frame["log_mean"] = np.log1p(values.mean(axis=1))
    frame["breadth"] = (values > 0).mean(axis=1)
    frame["log_mean_sq"] = frame.log_mean**2
    frame["log_length_sq"] = frame.log_length**2
    covars = ["log_length", "log_length_sq", "log_mean", "log_mean_sq", "breadth"]
    counts["panel_genes"] = len(frame)
    counts["by_chrom"] = frame.groupby("chrom").size().to_dict()
    if (
        len(counts["by_chrom"]) != 22
        or not np.isfinite(frame[covars + cells + traits].to_numpy()).all()
    ):
        raise ValueError("Incomplete panel.")
    panel = root / "panel.tsv.gz"
    with (
        panel.open("wb") as out,
        gzip.GzipFile(filename="", mode="wb", fileobj=out, mtime=0) as gz,
        io.TextIOWrapper(gz, encoding="utf-8", newline="") as f,
    ):
        frame[["gene", "chrom", "pos", *covars, *cells, *traits]].to_csv(
            f, sep="\t", index=False, lineterminator="\n", float_format="%.12g"
        )
    manifest = {
        "versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
        },
        "cell_types": cells,
        "covariates": covars,
        "traits": traits,
        "trait_codes": codes,
        "trait_names": info["Trait Name"].to_dict(),
        "trait_categories": info.Category.to_dict(),
        "anchors": anchors,
        "anchor_families": families,
        "counts": counts,
        "sources": {k: {"url": url, "sha256": digest} for k, (url, digest) in SOURCES.items()},
        "position": "hg19 refGene left edge of connected transcript span, 0-based",
        "weight": "HPA 26 nCPM relative to gene peak multiplied by Tau",
        "statistics": "scDRS release MAGMA v1.08 gene ZSTAT, no allele direction",
        "panel_sha256": file_sha256(panel),
        "runner_sha256": file_sha256(__file__),
    }
    (root / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--download", action="store_true")
    result = build(**vars(parser.parse_args()))
    print(result["counts"]["panel_genes"], "genes", len(result["anchors"]), "anchored traits")
