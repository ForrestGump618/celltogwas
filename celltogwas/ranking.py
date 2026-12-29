"""Descriptive cell-priority scores. Never feed the learned scores to gene tests."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass

import numpy as np
import pandas as pd

from .block import _divide, _prepare, _project


def program_features(
    genes: pd.DataFrame, *, cell_types: Sequence[str], covariates: Sequence[str] = ()
) -> pd.DataFrame:
    """Build cell-level features using only one trait and a full measured background.

    No cell labels or other traits are used here. The working ranking space
    combines linear, winsorized, rank and upper-tail correlations for different
    program concentrations, and ridge decorrelation across similar programs.
    """
    if isinstance(cell_types, str) or isinstance(covariates, str):
        raise ValueError("Pass sequences, not scalar names.")
    cells, covars = list(cell_types), list(covariates)
    if len(cells) < 2:
        raise ValueError("At least two cell types are needed for ranking.")
    frame = _prepare(genes, cells, covars)
    w = frame[cells].to_numpy()
    w = _divide(w, w.max(axis=0))
    x = frame[covars].to_numpy()
    x = x - x[0]
    design = np.column_stack([np.ones(len(x)), x - x.mean(axis=0)])
    z = _project(design, frame[["z"]].to_numpy())[0][:, 0]
    z = _divide(z, np.sqrt(np.mean(z**2)))
    views = ["dense", "bounded", "rank", "excess"]
    y = np.column_stack(
        [z, np.clip(z, -2, 2), pd.Series(np.round(z, 11)).rank().to_numpy(), np.clip(z - 2, 0, 5)]
    )
    y = _project(design, y)[0]
    y = _divide(y, np.linalg.norm(y, axis=0))
    features = {}
    for power in (0.5, 1, 2, 4):
        arr = _project(design, w**power)[0]
        unit = _divide(arr, np.linalg.norm(arr, axis=0))
        marginal = unit.T @ y
        for view, vector in zip(views, marginal.T, strict=True):
            features[f"w{power:g}_{view}"] = vector
        if power == 1:
            # Posterior mean of a Gaussian ridge working model, up to scale.
            conditional = np.linalg.solve(unit.T @ unit + np.eye(len(cells)), marginal)
            for view, vector in zip(views, conditional.T, strict=True):
                features[f"ridge_{view}"] = vector
    return pd.DataFrame(features, index=pd.Index(cells, name="cell_type"))


def _standardize(table):
    if (
        not isinstance(table, pd.DataFrame)
        or table.empty
        or table.columns.has_duplicates
        or table.index.has_duplicates
        or table.index.hasnans
        or len(table) < 2
    ):
        raise ValueError("Need distinct named cell rows and feature columns.")
    x = table.to_numpy(dtype=float)
    if not np.isfinite(x).all():
        raise ValueError("Features must be finite.")
    return _divide(x - x.mean(axis=0), x.std(axis=0))


@dataclass(frozen=True)
class ProgramRanker:
    """Pairwise logistic ridge ranker. Outputs relative priorities, never P values."""

    features: tuple[str, ...]
    coefficients: tuple[float, ...]
    training_families: tuple[str, ...]

    @classmethod
    def equal_weights(cls, features: Sequence[str]) -> ProgramRanker:
        """Use the mean of standardized features without any training labels."""
        names = tuple(features)
        if not names or len(set(names)) != len(names) or isinstance(features, str):
            raise ValueError("Expected distinct feature names.")
        return cls(names, (1.0 / len(names),) * len(names), ())

    def _inputs(self, table: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
        if set(table.columns) != set(self.features):
            raise ValueError("Feature schema mismatch.")
        if table.columns.has_duplicates or len(self.features) != len(table.columns):
            raise ValueError("Duplicate features.")
        beta = np.asarray(self.coefficients, dtype=float)
        if beta.shape != (len(self.features),) or not np.isfinite(beta).all():
            raise ValueError("Invalid ranker coefficients.")
        return _standardize(table[list(self.features)]), beta

    def contributions(self, table: pd.DataFrame) -> pd.DataFrame:
        """Return additive score terms in model order for this panel."""
        x, beta = self._inputs(table)
        return pd.DataFrame(x * beta, index=table.index, columns=self.features)

    def score(self, table: pd.DataFrame) -> pd.Series:
        x, beta = self._inputs(table)
        value = x @ beta
        return pd.Series(value, index=table.index, name="priority")


def fit_program_ranker(
    tables: Mapping[str, pd.DataFrame],
    anchors: Mapping[str, Sequence[str]],
    families: Mapping[str, str],
    *,
    penalty: float = 0.05,
) -> ProgramRanker:
    """Fit on training traits only, weighting families then traits equally.

    Anchors encode relative preferences, not genuine labels of other cells as
    biological negatives. Supply strictly disjoint trait families for evaluation.
    """
    if not tables or set(tables) != set(anchors) or set(tables) != set(families):
        raise ValueError("Training tables, anchors and families must have identical trait keys.")
    if not np.isfinite(penalty) or penalty <= 0:
        raise ValueError("Ridge penalty must be positive.")
    schema = tuple(next(iter(tables.values())).columns)
    groups = tuple(sorted(set(families.values())))
    blocks, weights = [], []
    for key, t in tables.items():
        if tuple(t.columns) != schema:
            raise ValueError("Feature schema mismatch.")
        x = _standardize(t)
        labels = anchors[key]
        mask = t.index.isin(labels)
        if not mask.any() or mask.all() or mask.sum() != len(labels):
            raise ValueError("Require a nonempty proper subset of distinct anchor cells.")
        d = (x[mask, None, :] - x[None, ~mask, :]).reshape(-1, x.shape[1])
        n = sum(family == families[key] for family in families.values())
        weights.append(np.full(len(d), 1 / (len(groups) * n * len(d))))
        blocks.append(d)
    d = np.concatenate(blocks)
    sample = np.concatenate(weights)

    def loss(theta):
        return sample @ np.logaddexp(0, -d @ theta) + 0.5 * penalty * (theta @ theta)

    beta = np.zeros(d.shape[1])
    for _ in range(80):
        tail = np.exp(-np.logaddexp(0, d @ beta))
        grad = penalty * beta - d.T @ (sample * tail)
        if np.linalg.norm(grad) < 1e-8:
            break
        hess = penalty * np.eye(len(beta)) + d.T @ ((sample * tail * (1 - tail))[:, None] * d)
        step = np.linalg.solve(hess, grad)
        rate = 1.0
        current = loss(beta)
        for _ in range(30):
            if loss(beta - rate * step) <= current - 1e-4 * rate * (grad @ step):
                break
            rate *= 0.5
        else:
            raise ArithmeticError("Ranking line search failed.")
        beta -= rate * step
    else:
        raise ArithmeticError("Ranking model did not converge.")
    return ProgramRanker(schema, tuple(beta.tolist()), groups)
