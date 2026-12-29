"""Reference calculations for chromosome-sign enrichment, independent of its internals."""

from itertools import product

import numpy as np
import pandas as pd
import pytest

from celltogwas.block import run_block_gene_enrichment


def genes(n_chrom=7, n_genes=24):
    rng = np.random.default_rng(27041)
    n = n_chrom * n_genes
    a = rng.uniform(0, 3, n)
    x = rng.normal(size=n)
    z = rng.normal(size=n) + 1.2 * x + 0.17 * a
    z[::n_genes] -= 5
    return pd.DataFrame(
        {
            "gene": [f"g{i}" for i in range(n)],
            "chrom": np.repeat(np.arange(1, n_chrom + 1), n_genes),
            "pos": np.tile(np.arange(n_genes), n_chrom),
            "z": z,
            "A": a,
            "B": rng.integers(0, 6, n).astype(float),
            "x": x,
        }
    )


def run(frame, **options):
    kwargs = dict(cell_types=["A", "B"], covariates=["x"], n_permutations=127)
    return run_block_gene_enrichment(frame, **{**kwargs, **options})


def residual(group, v):
    design = np.column_stack([np.ones(len(group)), group.x])
    return v - design @ np.linalg.lstsq(design, v, rcond=None)[0]


def standardize(v):
    norm = np.linalg.norm(v)
    return v / norm if norm > 1e-10 else np.zeros_like(v)


def reference_scores(frame, cell):
    """Separate least squares fits, raw weights and explicit sign enumeration."""
    cutoff = np.quantile(frame[cell], 0.9)
    scores = []
    for _, group in frame.groupby("chrom"):
        y = residual(group, group.z.to_numpy())
        x = group[cell].to_numpy()
        scaled = y * 0.6744897501960817 / np.median(abs(y))
        tail = np.clip(scaled - 2, 0, 4) - np.clip(-scaled - 2, 0, 4)
        w = residual(group, x)
        scores.append(
            [
                y @ w,
                scaled.clip(-1.5, 1.5) @ w,
                y @ residual(group, x**2),
                y @ residual(group, ((x >= cutoff) & (x > 0)).astype(float)),
                tail @ residual(group, x**4),
            ]
        )
    components = np.column_stack([standardize(v) for v in np.array(scores).T])
    mixture = standardize(components @ [0.35, 0.20, 0.15, 0.15, 0.15])
    return np.column_stack([mixture, components])


@pytest.mark.parametrize("sampled", [False, True])
def test_against_reference_sign_vectors(sampled):
    frame = genes()
    draws = 99 if sampled else 127
    result = run(frame, n_permutations=draws, random_state=9)
    if sampled:
        flips = np.random.default_rng(9).integers(2, size=(draws, 7), dtype=np.int8)
        signs = np.vstack([np.ones(7), 1 - 2 * flips])
    else:
        signs = np.array(list(product([-1, 1], repeat=7)))
    assert result.diagnostics["enumerated"] == (not sampled)
    assert result.diagnostics["n_configurations"] == len(signs)
    assert result.diagnostics["resolution"] == 1 / len(signs)
    for cell in ("A", "B"):
        scores = reference_scores(frame, cell)
        observed = scores.sum(axis=0)
        expected_p = ((signs @ scores) >= observed - 2e-11).mean(axis=0)
        row = result.table.set_index("cell_type").loc[cell]
        components = result.components.query("cell_type == @cell").set_index("kernel")
        components = components.loc[["linear", "bounded", "quadratic", "top10", "tail"]]
        np.testing.assert_allclose(np.r_[row.score, components.score], observed, atol=1e-11)
        np.testing.assert_array_equal(
            np.r_[row.p_block, components.p_component_uncorrected], expected_p
        )
        contribution = result.blocks.query("cell_type == @cell").mixture_contribution
        np.testing.assert_allclose(contribution, scores[:, 0], atol=1e-11)
        assert row.min_deleted_score == pytest.approx(
            min(np.delete(scores[:, 0], i).sum() for i in range(7))
        )


@pytest.mark.parametrize("zero_blocks", [0, 1, 2])
def test_slope_and_ci_invert_explicit_sign_tests(zero_blocks):
    frame = genes()
    frame.loc[frame.chrom <= zero_blocks, "A"] = 0.0
    row = run(frame).table.set_index("cell_type").loc["A"]
    signs = np.array(list(product([-1, 1], repeat=7)))
    ab, aa = [], []
    for _, group in frame.groupby("chrom"):
        a = residual(group, group.A.to_numpy())
        b = residual(group, group.z.to_numpy())
        ab.append(a @ b)
        aa.append(a @ a)
    ab, aa = np.array(ab), np.array(aa)
    assert row.linear_beta == pytest.approx(ab.sum() / aa.sum())
    assert row.linear_chromosomes == 7 - zero_blocks
    assert row.effective_chromosomes == pytest.approx(aa.sum() ** 2 / (aa @ aa))
    assert row.largest_info_fraction == pytest.approx(aa.max() / aa.sum())

    # Invert each tail by numerical bisection on a slope, without using
    # subset ratios, partitions or quantiles from the implementation.
    def accepted(beta, upper):
        score = ab - beta * aa
        observed = score.sum()
        simulated = signs @ score
        tail = simulated <= observed + 1e-12 if upper else simulated >= observed - 1e-12
        return tail.mean() > 0.025

    def boundary(upper):
        inside, outside = row.linear_beta, 100 if upper else -100
        if accepted(outside, upper):
            return np.inf if upper else -np.inf
        for _ in range(55):
            mid = (inside + outside) / 2
            if accepted(mid, upper):
                inside = mid
            else:
                outside = mid
        return inside

    assert row.linear_ci_low == pytest.approx(boundary(False), abs=1e-9)
    assert row.linear_ci_high == pytest.approx(boundary(True), abs=1e-9)
    if zero_blocks == 2:
        assert np.isneginf(row.linear_ci_low) and np.isposinf(row.linear_ci_high)


def test_row_order_duplicate_covariates_and_nuisance_invariance():
    frame = genes()
    original = frame.copy()
    first = run(frame)
    pd.testing.assert_frame_equal(frame, original)
    adjusted = frame.assign(
        z=frame.z + frame.chrom * (1.7 * frame.x + 2),
        twice=2 * frame.x,
        constant=7,
        chrom="chr" + frame.chrom.astype(str),
    ).sample(frac=1, random_state=7)
    second = run(adjusted, covariates=["twice", "constant", "x"], random_state=329)
    assert all(c["rank"] == 2 for c in second.diagnostics["chromosomes"])
    for name in ["table", "blocks", "components"]:
        pd.testing.assert_frame_equal(getattr(first, name), getattr(second, name), atol=1e-10)


def test_multiplicative_units_and_program_order():
    frame = genes()
    first = run(frame)
    second = run(frame.assign(A=4 * frame.A, B=0.5 * frame.B, z=2 * frame.z), cell_types=["B", "A"])
    expected = first.table.set_index("cell_type").sort_index()
    actual = second.table.set_index("cell_type").sort_index()
    for field in ("linear_beta", "linear_ci_low", "linear_ci_high"):
        expected[field] *= [0.5, 4.0]
    pd.testing.assert_frame_equal(expected, actual, atol=1e-10)


def test_zero_information_and_constant_evidence():
    frame = genes()
    result = run(frame.assign(A=0.0, B=4.0))
    assert (result.table.p_block == 1).all()
    assert (result.components.p_component_uncorrected == 1).all()
    assert not result.table.informative.any()
    assert not result.table.linear_chromosomes.any()
    assert result.table[["linear_beta", "linear_ci_low", "linear_ci_high"]].isna().all().all()
    flat = run(frame.assign(z=3 + frame.x))
    assert (flat.table.p_block == 1).all()
    assert not flat.table.informative.any()
    np.testing.assert_array_equal(flat.table.linear_beta, 0.0)


@pytest.mark.parametrize("sign", [-1, 1])
def test_exact_orthogonality_never_amplifies_roundoff(sign):
    # Within each weight class there are equally many +1 and -1 responses.
    # A tiny signed dot product repeated across chromosomes must remain zero
    # after standardizing the five score vectors.
    frame = genes(n_chrom=7, n_genes=20)
    frame["A"] = np.tile([0, 0, 1, 1], 35)
    frame["z"] = sign * np.tile([1, -1, 1, -1], 35)
    result = run(frame, cell_types=["A"], covariates=[])
    assert result.table.p_block.iloc[0] == 1
    assert not result.table.informative.iloc[0]
    assert (result.components.p_component_uncorrected == 1).all()
    assert (result.blocks.mixture_contribution == 0).all()


def test_sparse_zero_median_uses_finite_scale_and_preserves_ties():
    frame = genes(n_chrom=6, n_genes=20)
    frame["A"] = np.tile([1.0] + [0.0] * 19, 6)
    frame["z"] = np.tile([1.0, -1.0] + [0.0] * 18, 6)
    result = run(frame, cell_types=["A"], covariates=[])
    assert result.table.p_block.iloc[0] == 1 / 64
    assert (result.components.p_component_uncorrected == 1 / 64).all()
    assert np.isfinite(result.components.score).all()
    np.testing.assert_allclose(result.table.linear_beta, 20 / 19)


def test_null_sign_orbit_and_multiple_testing():
    frame = genes(n_chrom=5)
    probabilities = []
    for signs in product([-1, 1], repeat=5):
        adjusted = frame.assign(z=frame.z * np.array(signs)[frame.chrom - 1])
        table = run(adjusted).table
        probabilities.append(table.set_index("cell_type").loc["A", "p_block"])
        a, b = table.p_block
        np.testing.assert_allclose(table.p_holm, np.minimum(1, [2 * a, max(2 * a, b)]))
        np.testing.assert_allclose(table.q_by, np.minimum(1, 1.5 * np.array([min(2 * a, b), b])))
    # Upper-tail ranks must be superuniform across the full sign orbit.
    assert np.all(np.sort(probabilities) >= np.arange(1, 33) / 32)
    assert min(probabilities) == 1 / 32


@pytest.mark.parametrize(
    "options",
    [
        {"cell_types": []},
        {"cell_types": ["A", "A"]},
        {"cell_types": ["z"]},
        {"cell_types": "A"},
        {"covariates": "x"},
        {"covariates": ["A"]},
        {"covariates": ["missing"]},
        {"n_permutations": 18},
        {"n_permutations": True},
        {"random_state": -1},
    ],
)
def test_invalid_options(options):
    with pytest.raises(ValueError):
        run(genes(), **options)


@pytest.mark.parametrize(
    "field,value",
    [
        ("gene", None),
        ("gene", " g1 "),
        ("gene", " "),
        ("chrom", None),
        ("chrom", "chr"),
        ("pos", -1),
        ("pos", 0.5),
        ("z", np.inf),
        ("x", np.nan),
        ("B", -0.1),
    ],
)
def test_invalid_records(field, value):
    frame = genes().astype({"pos": float, "chrom": object})
    frame.loc[0, field] = value
    with pytest.raises(ValueError):
        run(frame)


def test_insufficient_chromosomes_or_residual_degrees_of_freedom():
    with pytest.raises(ValueError, match="chromosome"):
        run(genes(n_chrom=4))
    with pytest.raises(ValueError, match="degrees of freedom"):
        run(genes(n_genes=5))


def test_padded_aliases_do_not_create_extra_randomization_units():
    data = genes(n_chrom=5)
    labels = [f"chr{c:02d}" if i % 2 else str(c) for i, c in enumerate(data.chrom)]
    mixed = data.assign(chrom=pd.Categorical(labels, categories=sorted(set(labels)) + ["unused"]))
    plain, padded = run(data), run(mixed)
    assert padded.diagnostics["n_configurations"] == 32
    pd.testing.assert_frame_equal(plain.blocks, padded.blocks)
    pd.testing.assert_frame_equal(plain.table, padded.table)
    with pytest.raises(ValueError, match="At least 5"):
        run(mixed[data.chrom < 5])
