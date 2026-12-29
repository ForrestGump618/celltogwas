"""Exact sign probabilities by independent finite-orbit calculations."""

from itertools import product
from math import comb

import numpy as np
import pytest

from celltogwas._sign import exact_p


@pytest.mark.parametrize("n", [1, 2, 5, 6, 11, 14])
def test_every_sign_and_its_multiplicity(n):
    rng = np.random.default_rng(14 + n)
    values = np.column_stack(
        [rng.normal(size=(n, 3)), rng.integers(-2, 3, size=(n, 4)), np.zeros(n), np.ones(n)]
    )
    copy = values.copy()
    signs = np.array(list(product([-1, 1], repeat=n)))
    expected = (signs @ values >= values.sum(axis=0) - 2e-11).mean(axis=0)
    np.testing.assert_array_equal(exact_p(values), expected)
    np.testing.assert_array_equal(values, copy)
    np.testing.assert_array_equal(exact_p(values[::-1, ::-1]), expected[::-1])


def test_boundary_is_inclusive_and_counts_zero_chromosomes():
    values = np.zeros((7, 5))
    values[2] = [-1, 0, 1e-11, np.nextafter(1e-11, np.inf), 1]
    np.testing.assert_array_equal(exact_p(values), [1, 1, 1, 0.5, 0.5])


@pytest.mark.parametrize("n", [21, 22, 25, 26])
def test_large_orbit_exact_integer_counts_and_batched_columns(n):
    # For m negative unit contributions, reversing the binary inclusion
    # indicators on the negative entries turns the tail into Bin(n, .5) <= m.
    negatives = np.arange(133) % (n + 1)
    values = np.where(np.arange(n)[:, None] < negatives, -1, 1)
    expected = [sum(comb(n, i) for i in range(m + 1)) / 2**n for m in negatives]
    np.testing.assert_array_equal(exact_p(values), expected)


@pytest.mark.parametrize(
    "bad",
    [
        np.ones(2),
        np.ones((3, 2, 1)),
        np.empty((2, 0)),
        np.empty((0, 2)),
        np.zeros((27, 2)),
        [[np.inf]],
        [[np.nan]],
        [[1j]],
        [["not a score"]],
    ],
)
def test_invalid_contributions(bad):
    with pytest.raises(ValueError):
        exact_p(bad)
