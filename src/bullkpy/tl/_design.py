"""Design matrices shared by ``tl.de`` and ``tl.de_glm``."""
from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from .._compat import group_labels, is_categorical_like
from ..logging import info, warn

__all__ = ["Design", "build_design", "validate_counts"]


@dataclass
class Design:
    """A full-rank design for the samples in ``keep`` and one contrast between two groups."""

    matrix: pd.DataFrame  # samples x coefficients
    contrast: np.ndarray  # one weight per coefficient
    keep: np.ndarray  # boolean mask over the input samples
    group_mask: np.ndarray  # within the kept samples
    reference_mask: np.ndarray
    scaling: dict = field(default_factory=dict)  # continuous covariate -> (mean, sd)


def _parse_terms(formula: str) -> list[str]:
    f = formula.strip()
    if not f.startswith("~"):
        raise ValueError("formula must start with '~', e.g. '~ Subtype + Batch'")
    terms = [t.strip() for t in f[1:].split("+") if t.strip()]
    if not terms:
        raise ValueError("formula has no terms")
    if len(set(terms)) != len(terms):
        raise ValueError(f"formula repeats a term: {formula!r}")
    return terms


def build_design(obs: pd.DataFrame, formula: str, contrast: tuple[str, str, str]) -> Design:
    """Design matrix for ``formula``, with the contrast's reference level as the baseline.

    - Samples with a missing value in any term are dropped, and the number is reported.
    - The contrast variable is always categorical, even when stored as numbers (e.g. 0/1).
    - Continuous covariates are centered and scaled to unit SD; this does not affect the contrast.
    - Unknown levels, non-finite covariates and rank-deficient designs raise ``ValueError``.
    """
    try:
        var, level_a, level_b = contrast
    except (TypeError, ValueError) as e:
        raise ValueError("contrast must be (variable, group, reference), e.g. ('Subtype', 'Basal', 'Luminal')") from e
    level_a, level_b = str(level_a), str(level_b)
    if level_a == level_b:
        raise ValueError(f"contrast compares {level_a!r} with itself")

    terms = _parse_terms(formula)
    for t in terms:
        if t not in obs.columns:
            hint = " Interactions are not supported; add a combined column to adata.obs." if re.search(r"[:*]", t) else ""
            raise KeyError(f"{t!r} not found in adata.obs.{hint}")
    if var not in terms:
        raise ValueError(f"contrast variable {var!r} is not in the formula {formula!r}")

    keep = obs[terms].notna().all(axis=1).to_numpy()
    n_drop = int((~keep).sum())
    if n_drop:
        info(f"Dropped {n_drop} of {len(obs)} samples with missing values in {terms}.")
    sub = obs.loc[keep, terms]

    columns = {"Intercept": np.ones(len(sub))}
    scaling: dict = {}
    masks = {}
    for t in terms:
        s = sub[t]
        if t == var or is_categorical_like(s):
            labels = group_labels(s)
            if isinstance(s.dtype, pd.CategoricalDtype):
                present = set(labels)
                levels = [str(c) for c in s.cat.categories if str(c) in present]
            else:
                levels = sorted(labels.unique())
            if t == var:
                for lev in (level_a, level_b):
                    if lev not in levels:
                        raise ValueError(f"level {lev!r} not found in {var!r}; available: {levels}")
                levels = [level_b] + [lev for lev in levels if lev != level_b]
                masks = {lev: (labels == lev).to_numpy() for lev in (level_a, level_b)}
            if len(levels) < 2:
                raise ValueError(f"{t!r} has a single level ({levels}) in the samples used; remove it from the formula")
            for lev in levels[1:]:
                columns[f"{t}[{lev}]"] = (labels == lev).to_numpy(dtype=float)
        else:
            x = pd.to_numeric(s).to_numpy(dtype=float)
            if not np.isfinite(x).all():
                raise ValueError(f"covariate {t!r} has non-finite values")
            mean, sd = float(x.mean()), float(x.std())
            if sd == 0:
                raise ValueError(f"covariate {t!r} is constant in the samples used; remove it from the formula")
            columns[t] = (x - mean) / sd
            scaling[t] = (mean, sd)

    matrix = pd.DataFrame(columns, index=sub.index.astype(str))
    rank = np.linalg.matrix_rank(matrix.to_numpy())
    if rank < matrix.shape[1]:
        raise ValueError(
            f"The design is not full rank ({rank} < {matrix.shape[1]} coefficients): some variables in {formula!r} "
            "are confounded with each other. Remove one of them."
        )
    if matrix.shape[0] <= matrix.shape[1]:
        raise ValueError(f"{matrix.shape[0]} samples are too few for {matrix.shape[1]} coefficients")
    for lev, m in masks.items():
        if m.sum() < 2:
            raise ValueError(f"Need >=2 samples per group; {var}={lev!r} has {int(m.sum())}")

    c = np.zeros(matrix.shape[1])
    c[matrix.columns.get_loc(f"{var}[{level_a}]")] = 1.0
    return Design(matrix, c, keep, masks[level_a], masks[level_b], scaling)


def validate_counts(Y: np.ndarray, *, layer: str, integer: bool = True) -> None:
    """Raise unless ``Y`` holds finite, non-negative (and, by default, whole-number) counts."""
    if not np.isfinite(Y).all():
        raise ValueError(f"layer {layer!r} has missing or infinite values; count models need raw counts")
    if (Y < 0).any():
        raise ValueError(f"layer {layer!r} has negative values; count models need raw counts")
    if not np.array_equal(Y, np.rint(Y)):
        msg = (
            f"layer {layer!r} is not integer-valued; count models need raw counts, not CPM, TPM or log values. "
            "For expected counts (RSEM, salmon), round them first."
        )
        if integer:
            raise ValueError(msg)
        warn(msg)
