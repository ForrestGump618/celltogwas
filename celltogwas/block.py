"""Chromosome-level randomization of orthogonal multiscale gene scores.

See docs/BLOCK.md. The randomization unit is an entire chromosome. Exactness
requires sign invariance of its joint null score vector conditional on design.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from ._magma import read_correlations, whiten
from ._sign import exact_p as _exact_p
from .adaptive import _holm, _integer
from .enrichment import benjamini_hochberg
from .interval import normalize_chromosome
from .io import file_sha256

_KERNELS = ("linear", "bounded", "quadratic", "top10", "tail")
_MIX = np.array([0.35, 0.20, 0.15, 0.15, 0.15])


@dataclass
class BlockResult:
    """One primary test per program, fixed linear effects and audit tables."""

    table: pd.DataFrame
    components: pd.DataFrame
    blocks: pd.DataFrame
    diagnostics: dict[str, object]


def _prepare(genes, cells, covars):
    if not isinstance(genes, pd.DataFrame) or genes.empty or genes.columns.has_duplicates:
        raise ValueError("genes must be a nonempty DataFrame with unique columns.")
    columns = ["gene", "chrom", "pos", "z", *cells, *covars]
    if (
        not cells
        or len(set(columns)) != len(columns)
        or any(not isinstance(k, str) or not k.strip() for k in columns)
    ):
        raise ValueError("Use nonempty cell_types and unique, non-reserved column names.")
    if missing := set(columns).difference(genes):
        raise ValueError(f"Missing gene columns: {sorted(missing)}")
    frame = genes[columns].copy()
    if frame.gene.isna().any():
        raise ValueError("Missing gene identifiers.")
    frame["gene"] = frame.gene.astype(str).str.strip()
    # A padded numeric alias is the same randomization unit, even in a
    # categorical column. Materialize labels to drop unused categories.
    chrom = frame.chrom.astype(object).map(normalize_chromosome)
    frame["chrom"] = chrom.str.replace(r"^0+(?=[0-9]+$)", "", regex=True)
    if frame.gene.duplicated().any() or frame.gene.eq("").any() or frame.chrom.eq("").any():
        raise ValueError("Expected unique gene identifiers and nonempty chromosomes.")
    numeric = columns[2:]
    frame[numeric] = frame[numeric].astype(float)
    if not np.isfinite(frame[numeric].to_numpy()).all():
        raise ValueError("Nonfinite values in gene table.")
    if (frame.pos < 0).any() or (frame.pos % 1 != 0).any() or (frame[cells] < 0).any().any():
        raise ValueError("Positions must be nonnegative integers and weights nonnegative.")
    frame = frame.sort_values(["chrom", "pos", "gene"], kind="stable", ignore_index=True)
    if frame.chrom.nunique() < 5:
        raise ValueError("At least 5 chromosomes required for a one-sided 5% sign test.")
    return frame


def _contrasts(n, draws, seed):
    # Each row denotes the chromosomes whose signs are reversed. Row 0 is observed.
    if n <= 16 and 2**n <= draws + 1:
        idx = np.arange(2**n, dtype=np.int64)
        return ((idx[:, None] >> np.arange(n)) & 1).astype(float), True
    rng = np.random.default_rng(seed)
    return np.vstack([np.zeros(n), rng.integers(2, size=(draws, n), dtype=np.int8)]), False


def _divide(x, y):
    return np.divide(x, y, out=np.zeros_like(x, dtype=float), where=y > 0)


def _project(design, values):
    """SVD on unit columns also handles redundant covariates."""
    norms = np.linalg.norm(design, axis=0)
    u, s, _ = np.linalg.svd(_divide(design, norms), full_matrices=False)
    rank = int(np.sum(s > s[0] * max(design.shape) * np.finfo(float).eps))
    if len(values) - rank < 4:
        raise ValueError("Each chromosome needs at least four residual degrees of freedom.")
    q = u[:, :rank]
    residual = values - q @ (q.T @ values)
    # Prevent a roundoff-size residual from being normalized into a full score.
    mag = np.linalg.norm(values, axis=0)
    residual[:, np.linalg.norm(residual, axis=0) <= mag * 1e-11] = 0
    return residual, rank


def _dot(y, w):
    """Roundoff in an orthogonal product must not become a normalized vote."""
    score = y @ w
    floor = 1e-11 * np.linalg.norm(y) * np.linalg.norm(w, axis=0)
    return np.where(np.abs(score) <= floor, 0.0, score)


def _score(values):
    z = values[:, 0]
    w, w2, top, w4 = np.split(values[:, 1:], 4, axis=1)
    scale = np.median(np.abs(z)) / 0.6744897501960817
    if scale <= 1e-10 * np.max(np.abs(z)):
        scale = np.sqrt(np.mean(z**2))
    r = z / scale if scale > 0 else z
    huber = np.clip(r, -1.5, 1.5)
    tail = np.sign(r) * np.clip(np.abs(r) - 2, 0, 4)
    contribution = np.stack([_dot(z, w), _dot(huber, w), _dot(z, w2), _dot(z, top), _dot(tail, w4)])
    return contribution, np.sum(w * w, axis=0)


def _inversion(subsets, linear, info):
    """Invert both one-sided linear randomization tests without a grid."""
    denom = subsets @ info
    ratios = _divide(subsets @ linear, denom)
    # Empty subsets and those containing only uninformative chromosomes tie
    # under every hypothesized slope, in BOTH tails.
    k = int(np.floor(0.025 * len(subsets)))
    lo = np.partition(np.where(denom > 0, ratios, -np.inf), k, axis=0)[k]
    hi = np.partition(np.where(denom > 0, ratios, np.inf), -k - 1, axis=0)[-k - 1]
    return lo, hi


def _calibrate(scores, info, subsets, exact_p):
    """Compute shared-sign primary and diagnostic ranks in bounded cell batches."""
    # Normalizations use only quantities invariant under chromosome sign flips.
    normalized = _divide(scores, np.linalg.norm(scores, axis=0))
    mixture = (normalized * _MIX[None, :, None]).sum(axis=1)
    mixture[:, np.linalg.norm(mixture, axis=0) <= 1e-11] = 0
    mixture = _divide(mixture, np.linalg.norm(mixture, axis=0))
    joint = np.concatenate([mixture[:, None, :], normalized], axis=1)
    observed = joint.sum(axis=0)
    cells = joint.shape[2]
    if exact_p:
        p = _exact_p(joint.reshape(len(scores), -1)).reshape(observed.shape)
    else:
        p = np.empty_like(observed)
    low, high = np.empty(cells), np.empty(cells)
    step = max(1, 1_000_000 // len(subsets))
    for start in range(0, cells, step):
        sl = slice(start, start + step)
        a = joint[:, :, sl]
        # T(signs) >= T(observed) iff the subset contribution is <= 0.
        if not exact_p:
            diff = subsets @ a.reshape(len(a), -1)
            p[:, sl] = (diff <= 1e-11).mean(axis=0).reshape(a.shape[1:])
        low[sl], high[sl] = _inversion(subsets, scores[:, 0, sl], info[:, sl])
    return mixture, observed, p, low, high


def run_block_gene_enrichment(
    genes: pd.DataFrame,
    *,
    cell_types: Sequence[str],
    covariates: Sequence[str] = (),
    n_permutations: int = 19_999,
    random_state: int = 13,
    exact_p: bool = False,
    correlation_bp: float | None = None,
    magma_raw: str | Path | None = None,
) -> BlockResult:
    """Test a pre-specified mixture of five directional scores.

    Use a complete measured gene background. z is association strength, not
    signed allelic effect. The separate linear slope CI assumes a common
    additive slope and symmetric chromosome errors (see docs/BLOCK.md).
    exact_p counts the full orbit up to 26 chromosomes. CI precision still
    uses n_permutations. Optional correlation_bp specifies a fixed distance
    scale for working Markov whitening, not reference LD.
    magma_raw optionally supplies matched gene correlations instead of a
    distance model. Its v1.10 gene IDs, chromosomes and Z values must match.
    """
    _integer(n_permutations, "n_permutations", 19)
    _integer(random_state, "random_state", 0)
    if not isinstance(exact_p, bool):
        raise ValueError("exact_p must be boolean.")
    if correlation_bp is not None and (
        isinstance(correlation_bp, bool) or not np.isfinite(correlation_bp) or correlation_bp <= 0
    ):
        raise ValueError("correlation_bp must be finite and positive.")
    if isinstance(cell_types, str) or isinstance(covariates, str):
        raise ValueError("Supply lists of cell types and covariates.")
    cells, covars = list(cell_types), list(covariates)
    frame = _prepare(genes, cells, covars)
    if magma_raw is not None and correlation_bp is not None:
        raise ValueError("Choose either magma_raw or correlation_bp.")
    matrices = read_correlations(magma_raw, frame) if magma_raw is not None else None
    weights = frame[cells].to_numpy(dtype=float)
    maximum = weights.max(axis=0)
    w = _divide(weights, maximum)
    top = ((w >= np.quantile(w, 0.9, axis=0)) & (w > 0)).astype(float)
    values = np.column_stack([frame.z.to_numpy(), w, w * w, top, w**4])
    x = frame[covars].to_numpy(dtype=float)
    scores, information, chromosomes = [], [], []
    for chrom, rows in frame.groupby("chrom", sort=True).indices.items():
        cov = x[rows]
        cov = cov - cov[0]
        design = np.column_stack([np.ones(len(rows)), cov - cov.mean(axis=0)])
        block = values[rows]
        reference = {}
        if matrices is not None:
            design, block, reference = whiten(matrices.pop(chrom), design, block)
        if correlation_bp is not None:
            # Positive definite Markov covariance with transition depending
            # only on genomic distance. Apply the same filter to the intercept.
            gaps = np.diff(frame.pos.to_numpy()[rows])
            rho = 0.5 * np.exp(-gaps[:, None] / correlation_bp)
            for array in (design, block):
                array[1:] = (array[1:] - rho * array[:-1]) / np.sqrt(1 - rho * rho)
        residual, rank = _project(design, block)
        score, info = _score(residual)
        scores.append(score)
        information.append(info)
        chromosomes.append({"chrom": str(chrom), "n_genes": len(rows), "rank": rank, **reference})
    scores = np.stack(scores)
    info = np.stack(information)
    if not np.isfinite(scores).all() or not np.isfinite(info).all():
        raise ValueError("Numerical overflow in block contributions.")
    subsets, exact = _contrasts(len(scores), n_permutations, random_state)
    mixture, stats, p, low, high = _calibrate(scores, info, subsets, exact_p)
    n_configurations = 2 ** len(scores) if exact_p else len(subsets)
    bh = benjamini_hochberg(p[0])
    total = info.sum(axis=0)
    support = (info > 0).sum(axis=0)
    scale = np.where(total > 0, maximum, np.nan)
    beta = _divide(scores[:, 0].sum(axis=0), total) / scale
    components = pd.DataFrame(
        {
            "cell_type": np.repeat(cells, len(_KERNELS)),
            "kernel": np.tile(_KERNELS, len(cells)),
            "score": stats[1:].T.ravel(),
            "p_component_uncorrected": p[1:].T.ravel(),
        }
    )
    blocks = pd.DataFrame(
        {
            "chrom": np.repeat([d["chrom"] for d in chromosomes], len(cells)),
            "cell_type": np.tile(cells, len(scores)),
            "linear_score": scores[:, 0].ravel(),
            "linear_information": info.ravel(),
            "mixture_contribution": mixture.ravel(),
        }
    )
    table = pd.DataFrame(
        {
            "cell_type": cells,
            "p_block": p[0],
            "p_holm": _holm(p[0]),
            "q_by": np.minimum(1, bh * np.sum(1 / np.arange(1, len(cells) + 1))),
            "q_bh_exploratory": bh,
            "score": stats[0],
            "linear_beta": beta,
            "linear_ci_low": low / scale,
            "linear_ci_high": high / scale,
            "linear_chromosomes": support,
            "effective_chromosomes": _divide(total**2, (info**2).sum(axis=0)),
            "largest_info_fraction": _divide(info.max(axis=0), total),
            "min_deleted_score": stats[0] - mixture.max(axis=0),
            "informative": np.any(mixture != 0, axis=0),
        }
    ).sort_values(["p_block", "cell_type"], kind="stable", ignore_index=True)
    return BlockResult(
        table,
        components,
        blocks,
        {
            "method": "chromosome-sign-mixture-v1",
            "cell_types": cells,
            "n_genes": len(frame),
            "covariates": covars,
            "chromosomes": chromosomes,
            "kernel_weights": dict(zip(_KERNELS, _MIX.tolist(), strict=True)),
            "enumerated": exact or exact_p,
            "n_configurations": n_configurations,
            "ci_configurations": len(subsets),
            "ci_enumerated": exact,
            "correlation_bp": correlation_bp,
            "magma_raw_sha256": file_sha256(magma_raw) if magma_raw is not None else None,
            "requested_permutations": n_permutations,
            "random_state": random_state,
            "resolution": 1 / n_configurations,
            "null_assumption": "Joint sign invariance by chromosome conditional on the fixed design.",
            "effect": "Common linear slope per original weight unit. Marginal 95% sign-inversion interval.",
        },
    )
