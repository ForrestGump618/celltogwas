"""Read MAGMA v1.10 gene correlations in *original* record order."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


def read_correlations(path: str | Path, frame: pd.DataFrame) -> dict[str, np.ndarray]:
    """Select and reorder full-background raw correlations for a sorted test frame.

    Only the explicit NSAMP MAC layout is supported. In a row with k trailing
    values those entries refer to the k immediately preceding genes, ordered
    from oldest to newest. Excluded genes still consume their original slots.
    """
    index = {}
    matrices = {}
    for chrom, group in frame.groupby("chrom", sort=True):
        matrices[chrom] = np.eye(len(group))
        for j, (gene, z) in enumerate(zip(group.gene, group.z, strict=True)):
            index[gene] = (chrom, j, z)
    seen = set()
    active = None
    closed = set()
    previous = []
    with Path(path).open(encoding="utf-8") as handle:
        if handle.readline().split() != [
            "#",
            "VERSION",
            "=",
            "110",
        ] or handle.readline().split() != ["#", "COVAR", "=", "NSAMP", "MAC"]:
            raise ValueError("Expected MAGMA v1.10 with COVAR = NSAMP MAC.")
        for line in handle:
            fields = line.split()
            if len(fields) < 9:
                raise ValueError("Incomplete MAGMA row.")
            gene, chrom = fields[:2]
            if gene in seen:
                raise ValueError("Duplicate MAGMA gene.")
            seen.add(gene)
            if chrom != active:
                if chrom in closed:
                    raise ValueError("Non-contiguous MAGMA chromosomes.")
                closed.add(chrom)
                active = chrom
                previous = []
            k = len(fields) - 9
            if k > len(previous):
                raise ValueError("Correlation crosses chromosome boundary.")
            if gene in index:
                target, i, z = index[gene]
                if chrom != target or not np.isclose(float(fields[8]), z, rtol=1e-4, atol=1e-7):
                    raise ValueError(f"Chromosome or Z mismatch for MAGMA gene {gene}.")
                if k:
                    corrs = np.asarray(fields[9:], dtype=float)
                    if not np.isfinite(corrs).all() or (np.abs(corrs) > 1).any():
                        raise ValueError("Invalid MAGMA gene correlation.")
                    matrix = matrices[chrom]
                    for other, rho in zip(previous[-k:], corrs, strict=True):
                        if other is not None:
                            matrix[i, other] = matrix[other, i] = rho
                previous.append(i)
            else:
                previous.append(None)
    if not seen.issuperset(index):
        raise ValueError("Missing test genes in MAGMA raw file.")
    return matrices


def whiten(corr: np.ndarray, design: np.ndarray, block: np.ndarray):
    """Symmetric regularized GLS working transform, equivariant to gene order."""
    eigen, v = np.linalg.eigh(corr)
    # Shrink toward I, increasing the ridge only when a near-singular or
    # numerically indefinite correlation estimate needs a larger bound.
    lower = float(eigen[0])
    alpha = max(0.10, 1 - 0.90 / (1 - lower)) if lower < 1 else 0.10
    regularized = (1 - alpha) * eigen + alpha
    transform = (v * (1 / np.sqrt(regularized))) @ v.T
    return (
        transform @ design,
        transform @ block,
        {
            "min_eigenvalue": lower,
            "shrinkage": alpha,
            "regularized_min": float(regularized[0]),
            "off_diagonal_pairs": int(np.count_nonzero(np.tril(corr, k=-1))),
        },
    )
