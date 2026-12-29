"""Distance-weighted chromosome tests against independent dense GLS fits."""

import hashlib
import json
from itertools import product

import numpy as np
import pandas as pd
import pytest

from celltogwas.block import run_block_gene_enrichment
from celltogwas.cli import main


def fixture():
    rng = np.random.default_rng(4867)
    n = 7 * 12
    # Include arbitrary gaps and ties. Position ties are sorted by gene identifier.
    position = np.tile([1, 22, 236, 237, 237, 990, 1024, 1777, 2845, 2987, 3321, 8000], 7)
    a = rng.uniform(0, 5, n)
    x = rng.normal(size=n)
    return pd.DataFrame(
        {
            "gene": [f"g{i:03d}" for i in range(n)],
            "pos": position,
            "chrom": np.repeat(np.arange(1, 8), 12),
            "z": 0.31 * a + x + rng.normal(size=n),
            "A": a,
            "B": rng.uniform(0, 0.6, n),
            "x": x,
        }
    ).sample(frac=1, random_state=8)


def dense_gls(frame, cell, distance):
    """Explicit marginal covariance, GLS nuisance fit and raw-unit contrasts."""
    pairs = []
    for _, chrom in frame.groupby("chrom", sort=True):
        chrom = chrom.sort_values(["pos", "gene"])
        pos = chrom.pos.to_numpy()
        step = np.arange(len(pos))
        covariance = 0.5 ** np.abs(np.subtract.outer(step, step)) * np.exp(
            -np.abs(np.subtract.outer(pos, pos)) / distance
        )
        precision = np.linalg.inv(covariance)
        x = np.column_stack([np.ones(len(chrom)), chrom.x])
        residual_precision = precision - precision @ x @ np.linalg.solve(
            x.T @ precision @ x, x.T @ precision
        )
        w = chrom[cell].to_numpy()
        pairs.append((w @ residual_precision @ chrom.z, w @ residual_precision @ w))
    return np.array(pairs).T


@pytest.mark.parametrize("distance", [1.0, 750.0, 1e9])
def test_distance_whitening_matches_raw_weight_gls(distance):
    frame = fixture()
    result = run_block_gene_enrichment(
        frame,
        cell_types=["A", "B"],
        covariates=["x"],
        correlation_bp=distance,
        n_permutations=127,
        exact_p=True,
    )
    for cell in ("A", "B"):
        score, info = dense_gls(frame, cell, distance)
        peak = frame[cell].max()
        block = result.blocks.query("cell_type == @cell")
        np.testing.assert_allclose(block.linear_score * peak, score, atol=1e-10)
        np.testing.assert_allclose(block.linear_information * peak**2, info, atol=1e-10)
        row = result.table.set_index("cell_type").loc[cell]
        assert row.linear_beta == pytest.approx(score.sum() / info.sum(), abs=1e-10)
        assert row.largest_info_fraction == pytest.approx(info.max() / info.sum())
        assert row.linear_ci_low <= row.linear_beta <= row.linear_ci_high
        signs = np.array(list(product([-1, 1], repeat=7)))
        expected = ((signs @ score) >= score.sum() - 1e-10).mean()
        linear = result.components.query("cell_type == @cell and kernel == 'linear'")
        assert linear.p_component_uncorrected.iloc[0] == expected


def test_cli_exact_p_separate_from_ci_budget_and_block_audit(tmp_path):
    frame = fixture()
    source = tmp_path / "source.tsv"
    frame.to_csv(source, sep="\t", index=False)
    table, components, blocks, report = [
        tmp_path / s for s in ("table.tsv", "components.tsv", "blocks.tsv", "report.json")
    ]
    args = [
        "block-gene",
        "--genes",
        str(source),
        "--cell-types",
        "A",
        "B",
        "--covariates",
        "x",
        "--permutations",
        "39",
        "--seed",
        "891",
        "--exact-p",
        "--correlation-bp",
        "750",
        "--output",
        str(table),
        "--components-output",
        str(components),
        "--blocks-output",
        str(blocks),
        "--report",
        str(report),
    ]
    assert main(args) == 0
    meta = json.loads(report.read_text(encoding="utf-8"))
    assert meta["command"] == "block-gene"
    assert meta["input_sha256"] == hashlib.sha256(source.read_bytes()).hexdigest()
    assert meta["correlation_bp"] == 750 and meta["random_state"] == 891
    assert meta["enumerated"] and meta["n_configurations"] == 128
    assert not meta["ci_enumerated"] and meta["ci_configurations"] == 40
    assert meta["resolution"] == 1 / 128
    expected = run_block_gene_enrichment(
        frame,
        cell_types=["A", "B"],
        covariates=["x"],
        correlation_bp=750,
        n_permutations=39,
        random_state=891,
        exact_p=True,
    )
    for path, reference in [
        (table, expected.table),
        (components, expected.components),
        (blocks, expected.blocks),
    ]:
        observed = pd.read_csv(path, sep="\t", dtype={"chrom": str})
        pd.testing.assert_frame_equal(observed, reference, atol=1e-10)
    contributions = pd.read_csv(blocks, sep="\t").pivot(
        index="chrom", columns="cell_type", values="mixture_contribution"
    )
    all_signs = np.array(list(product([-1, 1], repeat=7)))
    scores = contributions.to_numpy()
    brute = (all_signs @ scores >= scores.sum(axis=0) - 1e-10).mean(axis=0)
    observed = pd.read_csv(table, sep="\t").set_index("cell_type")
    np.testing.assert_array_equal(observed.loc[contributions.columns, "p_block"], brute)


@pytest.mark.parametrize(
    "options",
    [
        {"correlation_bp": False},
        {"correlation_bp": 0},
        {"correlation_bp": -1},
        {"correlation_bp": np.inf},
        {"correlation_bp": np.nan},
        {"exact_p": 1},
    ],
)
def test_invalid_distance_options(options):
    with pytest.raises(ValueError):
        run_block_gene_enrichment(fixture(), cell_types=["A"], **options)


def test_invalid_cli_distance_writes_no_output(tmp_path, capsys):
    source, result = tmp_path / "src.tsv", tmp_path / "result.tsv"
    fixture().to_csv(source, sep="\t", index=False)
    args = [
        "block-gene",
        "--genes",
        str(source),
        "--cell-types",
        "A",
        "--output",
        str(result),
        "--correlation-bp",
        "-15",
    ]
    assert main(args) == 2
    assert "correlation_bp" in capsys.readouterr().err
    assert not result.exists()
