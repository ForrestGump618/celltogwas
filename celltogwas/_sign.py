"""Finite chromosome-sign tails by counting pairs of half-subset sums."""

from __future__ import annotations

import numpy as np

_MAX_CHROMOSOMES = 26
_ELEMENTS_PER_HALF = 1 << 18  # 2 MiB per float64 workspace
_TOLERANCE = 1e-11


def _half_sums(values: np.ndarray) -> np.ndarray:
    """Rows are hypotheses. Double the subset list with each chromosome."""
    sums = np.empty((values.shape[1], 1 << len(values)), dtype=np.float64)
    sums[:, 0] = 0.0
    for i, row in enumerate(values):
        n = 1 << i
        np.add(sums[:, :n], row[:, None], out=sums[:, n : 2 * n])
    return sums


def exact_p(contributions: np.ndarray) -> np.ndarray:
    """Return the one-sided sign-randomization P for every column.

    Each row is a chromosome. Flipping a subset decreases the statistic by
    twice its sum, so count subsets with sum <= 1e-11, including the empty set.
    Each subset splits uniquely into a left and a right subset. For each
    left sum, binary search a sorted list of right sums to count the pairs.
    For n chromosomes the work per column is O(n * 2**ceil(n/2)). Only two
    batched half-lists and one row of search indices are needed at a time.
    """
    values = np.asarray(contributions)
    if values.ndim != 2 or not 1 <= values.shape[0] <= _MAX_CHROMOSOMES or not values.shape[1]:
        raise ValueError("Expected 1 to 26 chromosomes and at least one hypothesis.")
    if values.dtype.kind not in "fiu":
        raise ValueError("Chromosome contributions must be real numbers.")
    n, m = values.shape
    mid = n // 2
    batch_size = _ELEMENTS_PER_HALF // (1 << (n - mid))
    result = np.empty(m, dtype=float)
    with np.errstate(over="raise", invalid="raise"):
        for start in range(0, m, batch_size):
            batch = values[:, start : start + batch_size].astype(np.float64, copy=False)
            if not np.isfinite(batch).all():
                raise ValueError("Chromosome contributions must be finite.")
            left = _half_sums(batch[:mid])
            right = _half_sums(batch[mid:])
            np.subtract(_TOLERANCE, left, out=left)
            right.sort(axis=1)
            for i, (limits, sorted_sums) in enumerate(zip(left, right, strict=True)):
                counts = np.searchsorted(sorted_sums, limits, side="right")
                result[start + i] = counts.sum(dtype=np.int64) / (1 << n)
            del left, right
    return result
