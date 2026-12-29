"""Independent checks of MAGMA indexing, spectral shrinkage and GLS inference."""

import numpy as np
import pandas as pd
import pytest

from celltogwas import file_sha256, run_block_gene_enrichment
from celltogwas._magma import read_correlations, whiten

HEADER = "# VERSION = 110\n# COVAR = NSAMP MAC\n"


def make_data(tmp_path):
    rng = np.random.default_rng(279)
    raw = tmp_path / "toy.genes.raw"
    lines = []
    rows = []
    for c in range(1, 8):
        for i in range(10):
            z = rng.normal()
            name = f"g{i}_{c}"
            if i != 1:
                rows.append([name, str(c), 10 - i, z, rng.uniform(), rng.uniform()])
            tail = " ".join(str(j * 0.01) for j in range(1, i + 1))
            lines.append(f"{name} {c} 10 40 2 1 100 4 {z} {tail}")
    raw.write_text(HEADER + "\n".join(lines) + "\n")
    return pd.DataFrame(rows, columns=["gene", "chrom", "pos", "z", "w", "x"]), raw


def test_magma_gls_against_full_equations(tmp_path):
    frame, path = make_data(tmp_path)
    r = run_block_gene_enrichment(
        frame, cell_types=["w"], covariates=["x"], magma_raw=path, exact_p=True, n_permutations=127
    )
    # In input order, cov[i,j] = .01*(min(i,j)+1) for off-diagonal entries.
    full = np.eye(10)
    i, j = np.tril_indices(10, -1)
    full[i, j] = full[j, i] = 0.01 * (j + 1)
    idx = [0, *range(2, 10)]
    ref = full[np.ix_(idx, idx)]
    expected = []
    for chrom, group in frame.groupby("chrom"):
        X = np.column_stack([np.ones(9), group.x])
        V = 0.9 * ref + 0.1 * np.eye(9)
        precision = np.linalg.inv(V)
        M = precision - precision @ X @ np.linalg.inv(X.T @ precision @ X) @ X.T @ precision
        expected.append([group.w @ M @ group.z, group.w @ M @ group.w])
        assert r.diagnostics["chromosomes"][int(chrom) - 1]["off_diagonal_pairs"] == 36
    num, den = np.sum(expected, axis=0)
    assert r.table.linear_beta.iloc[0] == pytest.approx(num / den)
    assert r.diagnostics["magma_raw_sha256"] == file_sha256(path)
    assert r.diagnostics["enumerated"]
    with pytest.raises(ValueError, match="either"):
        run_block_gene_enrichment(frame, cell_types=["w"], magma_raw=path, correlation_bp=50000)


@pytest.mark.parametrize(
    "mutation,pattern",
    [
        ("layout", "NSAMP"),
        ("boundary", "boundary"),
        ("mismatch", "mismatch"),
        ("missing", "Missing"),
        ("duplicate", "Duplicate"),
        ("value", "correlation"),
    ],
)
def test_reject_misaligned_raw(tmp_path, mutation, pattern):
    frame, path = make_data(tmp_path)
    lines = path.read_text().splitlines()
    if mutation == "layout":
        lines[0] = "# VERSION = 109"
    if mutation == "boundary":
        lines[2] += " 0.3"
    if mutation == "mismatch":
        frame.loc[0, "z"] += 1
    if mutation == "missing":
        lines.pop()
    if mutation == "duplicate":
        lines.append(lines[-1])
    if mutation == "value":
        lines[-1] = lines[-1].rsplit(" ", 1)[0] + " 1.02"
    path.write_text("\n".join(lines))
    with pytest.raises(ValueError, match=pattern):
        read_correlations(path, frame)


def test_symmetric_whitener_stabilizes_indefinite_input():
    corr = np.array([[1, 0.99, 0.99], [0.99, 1, -0.9], [0.99, -0.9, 1]])
    H, _, diag = whiten(corr, np.eye(3), np.ones((3, 1)))
    a = diag["shrinkage"]
    assert a > 0.1
    assert diag["regularized_min"] == pytest.approx(0.1)
    np.testing.assert_allclose(H @ ((1 - a) * corr + a * np.eye(3)) @ H.T, np.eye(3), atol=1e-11)
