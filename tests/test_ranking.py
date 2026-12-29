"""Independent feature and objective checks for the descriptive ranker."""

import numpy as np
import pandas as pd
import pytest

from celltogwas.ranking import ProgramRanker, fit_program_ranker, program_features


def test_training_free_explanations_include_inactive_features():
    table = pd.DataFrame({"a": [1, 2, 7], "b": [0, 0, 0], "c": [0, -2, -3]})
    model = ProgramRanker.equal_weights(list(table))
    z = (table - table.mean()) / table.std(ddof=0)
    np.testing.assert_allclose(model.score(table), z.fillna(0).mean(axis=1))
    terms = model.contributions(table.iloc[:, ::-1])
    assert terms.b.eq(0).all()
    np.testing.assert_allclose(terms.sum(axis=1), model.score(table))


@pytest.mark.parametrize("names", [[], ["a", "a"], "abc"])
def test_equal_weights_schema(names):
    with pytest.raises(ValueError):
        ProgramRanker.equal_weights(names)


@pytest.mark.parametrize("coef", [(1,), (1, np.nan), ((1,), (2,))])
def test_bad_score_shape(coef):
    with pytest.raises(ValueError, match="coefficients"):
        ProgramRanker(("a", "b"), coef, ()).score(pd.DataFrame({"a": [1, 2], "b": [1, 2]}))


def genes():
    rng = np.random.default_rng(205)
    n = 56
    x = rng.normal(size=n)
    a = rng.uniform(0, 3, n)
    z = rng.normal(size=n) + 2 * x + 0.3 * a
    z[5] += 8
    return pd.DataFrame(
        {
            "gene": [f"g{i}" for i in range(n)],
            "chrom": np.repeat(np.arange(1, 8), 8),
            "pos": np.arange(n),
            "z": z,
            "x": x,
            "A": a,
            "B": rng.random(n),
            "C": rng.uniform(0, 8, n),
        }
    )


def test_independent_projection_and_augmented_ridge():
    frame = genes()
    cells = ["A", "B", "C"]
    features = program_features(frame, cell_types=cells, covariates=["x"])
    assert features.shape == (3, 20)
    assert list(features.index) == cells and features.index.name == "cell_type"
    x = np.column_stack([np.ones(len(frame)), frame.x])
    projector = np.eye(len(x)) - x @ np.linalg.pinv(x)
    z = projector @ frame.z.to_numpy()
    z /= z.std()
    # This continuous fixture has no ties, so double argsort gives its ranks.
    y = projector @ np.column_stack(
        [z, np.clip(z, -2, 2), np.argsort(np.argsort(z)) + 1, np.clip(z - 2, 0, 5)]
    )
    y /= np.linalg.norm(y, axis=0)
    views = ["dense", "bounded", "rank", "excess"]
    for power in (0.5, 1, 2, 4):
        weights = projector @ frame[cells].to_numpy() ** power
        weights /= np.linalg.norm(weights, axis=0)
        expected = weights.T @ y
        columns = [f"w{power:g}_{view}" for view in views]
        np.testing.assert_allclose(features[columns], expected, atol=1e-10)
        if power == 1:
            augmented = np.vstack([weights, np.eye(3)])
            responses = np.vstack([y, np.zeros((3, 4))])
            ridge = np.linalg.lstsq(augmented, responses, rcond=None)[0]
            np.testing.assert_allclose(features[[f"ridge_{v}" for v in views]], ridge, atol=1e-10)


def test_tied_ranks_are_not_split_by_projection_roundoff():
    frame = genes()
    frame["z"] = frame["B"] = np.tile([1, 1, 0, 0], 14)
    frame["A"] = np.tile([0, 1, 0, 1], 14)
    features = program_features(frame, cell_types=["A", "B"])
    np.testing.assert_allclose(features.w1_rank, [0, 1], atol=1e-12)


def test_reordering_nuisance_and_flat_profiles():
    frame = genes()
    original = program_features(frame, cell_types=["A", "B", "C"], covariates=["x"])
    shifted = frame.assign(A=500 * frame.A, z=20 + 3 * frame.x + 0.25 * frame.z)
    transformed = program_features(
        shifted.sample(frac=1, random_state=7), cell_types=["C", "A", "B"], covariates=["x"]
    )
    pd.testing.assert_frame_equal(original, transformed.loc[original.index], atol=1e-10)
    empty = program_features(frame.assign(z=frame.x), cell_types=["A", "B"], covariates=["x"])
    assert (empty == 0).all().all()
    duplicate = program_features(frame.assign(B=frame.A, C=0), cell_types=["A", "B", "C"])
    np.testing.assert_allclose(duplicate.loc["A"], duplicate.loc["B"], atol=1e-12)
    assert (duplicate.loc["C"] == 0).all()


def training():
    rng = np.random.default_rng(998)
    tables = {
        key: pd.DataFrame(rng.normal(size=(5, 3)), index=list("ABCDE"), columns=["f", "g", "h"])
        for key in ("trait1", "trait2", "trait3")
    }
    anchors = {"trait1": ["C", "D"], "trait2": ["A"], "trait3": ["B", "E"]}
    families = {"trait1": "brain", "trait2": "brain", "trait3": "blood"}
    return tables, anchors, families


def test_weighted_logistic_optimum_by_independent_finite_differences():
    tables, anchors, families = training()
    penalty = 0.17
    ranker = fit_program_ranker(tables, anchors, families, penalty=penalty)
    assert ranker.training_families == ("blood", "brain")
    assert ranker.features == ("f", "g", "h")
    standardized = {k: ((t - t.mean()) / t.std(ddof=0)).to_numpy() for k, t in tables.items()}

    def objective(beta):
        per_trait = {}
        for name, table in tables.items():
            scores = standardized[name] @ beta
            yes = table.index.isin(anchors[name])
            per_trait[name] = np.mean(
                [
                    np.log1p(np.exp(other - preferred))
                    for preferred in scores[yes]
                    for other in scores[~yes]
                ]
            )
        return (
            (per_trait["trait1"] + per_trait["trait2"]) / 4
            + per_trait["trait3"] / 2
            + penalty * (beta @ beta) / 2
        )

    beta = np.array(ranker.coefficients)
    assert objective(beta) < np.log(2)
    for dx in np.eye(3) * 1e-5:
        assert abs((objective(beta + dx) - objective(beta - dx)) / 2e-5) < 1e-7
    held_out = tables["trait1"].iloc[::-1, ::-1].rename(index=lambda s: f"test_{s}")
    result = ranker.score(held_out)
    assert result.name == "priority" and result.index.equals(held_out.index)
    np.testing.assert_allclose(result, standardized["trait1"][::-1] @ beta, atol=1e-12)


def test_equal_family_weight_preserved_under_replication_and_constant_features():
    tables, anchors, families = training()
    model = fit_program_ranker(tables, anchors, families)
    tables["replicate"] = tables["trait3"].iloc[::-1]
    families["replicate"] = "blood"
    anchors["replicate"] = anchors["trait3"]
    extended = fit_program_ranker(
        {name: t.assign(constant=1.0) for name, t in tables.items()}, anchors, families
    )
    np.testing.assert_allclose(extended.coefficients, [*model.coefficients, 0.0], atol=1e-10)
    with pytest.raises(ValueError, match="schema"):
        model.score(tables["trait1"].drop(columns=["f"]))
    with pytest.raises(ValueError):
        model.score(tables["trait1"].assign(f=np.nan))


@pytest.mark.parametrize("bad", [[], ["X"], ["A", "A"], list("ABCDE")])
def test_invalid_anchors(bad):
    tables, anchors, families = training()
    with pytest.raises(ValueError):
        fit_program_ranker(tables, {**anchors, "trait1": bad}, families)


@pytest.mark.parametrize("penalty", [0.0, -0.1, np.nan, np.inf])
def test_invalid_penalty(penalty):
    with pytest.raises(ValueError):
        fit_program_ranker(*training(), penalty=penalty)


def test_invalid_features_and_keys():
    with pytest.raises(ValueError):
        program_features(genes(), cell_types="AB")
    with pytest.raises(ValueError):
        program_features(genes(), cell_types=["A"])
    tables, anchors, families = training()
    with pytest.raises(ValueError):
        fit_program_ranker(tables, anchors, {})
    tables["trait2"] = tables["trait2"].rename(index={"A": "B"})
    with pytest.raises(ValueError):
        fit_program_ranker(tables, anchors, families)
