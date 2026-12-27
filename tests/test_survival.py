"""Survival models: units, complete cases, the interaction test and one sample per patient."""
from __future__ import annotations

import pathlib

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import bullkpy as bk

REF = pathlib.Path(__file__).parent / "reference" / "survival"
S = dict(time_col="time", event_col="event")


@pytest.fixture
def cohort():
    obs = pd.read_csv(REF / "cohort.csv", index_col=0)
    yield ad.AnnData(np.zeros((len(obs), 1)), obs=obs, var=pd.DataFrame(index=["g"]))
    plt.close("all")


@pytest.fixture(scope="module")
def reference():
    return pd.read_csv(REF / "reference.csv").set_index("model")


# ------------------------------------------------------------ agreement with R survival
def test_hr_per_sd_matches_r(cohort, reference):
    res, _ = bk.tl.cox_univariate(
        cohort, x_keys=["x"], covariates=["age at dx"], strata="type", robust=False, standardize=True, **S
    )
    got, ref = res.iloc[0], reference.loc["univariate_per_sd"]
    assert (got["n_used"], got["events"], got["n_missing"]) == (ref["n"], ref["events"], 12)
    np.testing.assert_allclose(
        np.log(got[["HR", "HR_lower_95", "HR_upper_95"]].astype(float)), ref[["coef", "lower", "upper"]].astype(float), rtol=1e-3
    )


def test_continuous_interaction_matches_r(cohort, reference):
    bk.tl.cox_interaction(
        cohort, x_key="x", z_key="z", mode="continuous", groupby="type", strata="type", covariates=["age at dx"], **S
    )
    got, ref = cohort.uns["cox_interaction"]["interaction_test"], reference.loc["interaction"]
    assert (got["n"], got["events"]) == (ref["n"], ref["events"])
    np.testing.assert_allclose(
        [np.log(got["HR"]), np.log(got["HR_lower_95"]), np.log(got["HR_upper_95"]), got["lr_stat"], got["pval"]],
        ref[["coef", "lower", "upper", "lr_stat", "lr_p"]].astype(float),
        rtol=1e-3,
    )


# ------------------------------------------------------------ units
def test_standardizing_rescales_the_hr_and_keeps_the_p_value(cohort):
    a, _ = bk.tl.cox_univariate(cohort, x_keys=["x"], **S)
    b, _ = bk.tl.cox_univariate(cohort, x_keys=["x"], standardize=True, **S)
    assert (a.loc[0, "unit"], b.loc[0, "unit"]) == ("per unit", "per SD")
    assert b.loc[0, "coef"] == pytest.approx(a.loc[0, "coef"] * a.loc[0, "x_sd"], rel=1e-4)
    assert b.loc[0, "p"] == pytest.approx(a.loc[0, "p"], rel=1e-3)


def test_forest_axis_names_the_unit(cohort):
    bk.tl.cox_univariate(cohort, x_keys=["x", "z"], standardize=True, key_added="c", **S)
    assert "per SD" in bk.pl.cox_forest_from_uns(cohort, key="c", show=False).get_xlabel()


def test_forest_axis_has_plain_numbers_on_a_narrow_range():
    s = pd.DataFrame({"x_key": ["a", "b"], "HR": [0.95, 1.1], "HR_lower_95": [0.88, 1.02], "HR_upper_95": [1.03, 1.2], "p": [0.2, 0.01]})
    ax = bk.pl.cox_forest_from_uns(None, uns={"summary": s}, show=False)
    ax.figure.canvas.draw()
    labels = [t.get_text() for t in ax.get_xticklabels() + ax.get_xticklabels(minor=True) if t.get_text()]
    assert "1" in labels and len(labels) >= 3 and not any("10^" in x for x in labels)


def test_samples_without_follow_up_are_counted_as_missing(cohort):
    cohort.obs.iloc[20:30, cohort.obs.columns.get_loc("time")] = np.nan
    cohort.obs.iloc[30:33, cohort.obs.columns.get_loc("time")] = 0
    res, _ = bk.tl.cox_univariate(cohort, x_keys=["x"], covariates=["age at dx"], **S)
    assert (res.loc[0, "n_missing"], res.loc[0, "n_used"]) == (25, 375)
    bk.tl.cox_interaction(cohort, x_key="x", z_key="z", covariates=["age at dx"], mode="continuous", **S)
    assert cohort.uns["cox_interaction"]["params"]["n_missing"] == 25


def test_repeated_sample_names_are_rejected(cohort):
    cohort.obs_names = ["p0", "p0", *cohort.obs_names[2:]]
    with pytest.raises(ValueError, match="unique"):
        bk.tl.cox_univariate(cohort, x_keys=["x"], **S)
    with pytest.raises(ValueError, match="unique"):
        bk.tl.cox_interaction(cohort, x_key="x", z_key="z", **S)


def test_standardize_needs_a_continuous_predictor(cohort):
    with pytest.raises(ValueError, match="continuous"):
        bk.tl.cox_univariate(cohort, x_keys=["x"], x_mode="binary", standardize=True, **S)


def test_constant_predictor_gives_an_empty_row(cohort):
    cohort.obs["k"] = 1.0
    res, models = bk.tl.cox_univariate(cohort, x_keys=["k", "x"], standardize=True, **S)
    assert np.isnan(res.loc[0, "HR"]) and np.isfinite(res.loc[1, "HR"]) and list(models) == ["x"]


# ------------------------------------------------------------ interaction
def test_scaling_uses_the_fitted_samples_and_ignores_group_shifts(cohort):
    kw = dict(x_key="x", z_key="z", mode="continuous", groupby="type", strata="type", **S)
    _, df = bk.tl.cox_interaction(cohort, covariates=["age at dx"], **kw)
    assert len(df) == 388
    assert np.allclose(df.groupby("type")[["x_std", "z_std"]].mean(), 0)
    before = dict(cohort.uns["cox_interaction"]["interaction_test"])
    cohort.obs["x"] += cohort.obs["type"].map({"A": 0, "B": 5, "C": -3})
    bk.tl.cox_interaction(cohort, covariates=["age at dx"], **kw)
    assert cohort.uns["cox_interaction"]["interaction_test"]["pval"] == pytest.approx(before["pval"], rel=1e-5)


def test_penalty_does_not_change_the_interaction_test(cohort):
    p = []
    for penalizer in (0.0, 1.0):
        bk.tl.cox_interaction(cohort, x_key="x", z_key="z", mode="continuous", penalizer=penalizer, **S)
        p.append(cohort.uns["cox_interaction"]["interaction_test"]["pval"])
    assert p[0] == p[1]


def test_binned_mode_is_still_the_default(cohort):
    cph, df = bk.tl.cox_interaction(cohort, x_key="x", z_key="z", **S)
    assert list(cph.summary.index) == ["x_bin", "z_bin", "x_z"] and len(df) < 200
    assert 0 <= cohort.uns["cox_interaction"]["interaction_test"]["pval"] <= 1


def test_reserved_names_and_bad_mode_raise(cohort):
    cohort.obs["x_z"] = 1.0
    with pytest.raises(ValueError, match="used internally"):
        bk.tl.cox_interaction(cohort, x_key="x", z_key="z", covariates=["x_z"], **S)
    with pytest.raises(ValueError, match="mode"):
        bk.tl.cox_interaction(cohort, x_key="x", z_key="z", mode="linear", **S)


def test_km_2x2_labels_both_p_values(cohort):
    ax = bk.pl.km_2x2_interaction(
        cohort, x_key="x", z_key="z", q=(0.5, 0.5), min_n=5, logrank=True, interaction_p=True, show=False, **S
    )
    text = " ".join(t.get_text() for t in ax.texts)
    assert "Any difference among four groups: log-rank p" in text and "Interaction: Cox likelihood-ratio p" in text
    # the same test as tl.cox_interaction on the same four groups
    bk.tl.cox_interaction(cohort, x_key="x", z_key="z", q=(0.5, 0.5), **S)
    assert cohort.uns["km_2x2"]["interaction_test"]["pval"] == pytest.approx(
        cohort.uns["cox_interaction"]["interaction_test"]["pval"], rel=1e-6
    )


def test_km_2x2_without_all_groups_gives_no_interaction(cohort):
    bk.pl.km_2x2_interaction(cohort, x_key="x", z_key="x", min_n=5, interaction_p=True, show=False, **S)
    assert cohort.uns["km_2x2"]["interaction_test"] is None


# ------------------------------------------------------------ one sample per patient
def _tcga(names, sizes=None):
    a = ad.AnnData(np.ones((len(names), 2), dtype=float), obs=pd.DataFrame(index=names), var=pd.DataFrame(index=["a", "b"]))
    a.layers["counts"] = np.outer(sizes if sizes is not None else np.ones(len(names)), [1.0, 1.0])
    return a


def test_one_per_patient_order_of_preference():
    names = [
        "TCGA-05-0002-11A",  # normal
        "TCGA-05-0001-01B",
        "TCGA-05-0001-01A",  # A before B
        "TCGA-05-0002-01A-11R-0001-07",
        "TCGA-05-0002-01A-12R-0001-07",  # larger library
        "TCGA-05-0003-03A",  # blood
        "TCGA-05-0004-02A",  # recurrent only
        "TCGA-05-0005-01",  # no vial letter
    ]
    out = bk.pp.one_per_patient(_tcga(names, [1, 9, 1, 5, 7, 1, 1, 1]))
    assert out.obs_names.tolist() == [names[2], names[4], names[5], names[7]]


def test_one_per_patient_sample_types_and_column():
    a = _tcga(["s1", "s2"])
    a.obs["bc"] = ["TCGA-05-0001-01A", "TCGA-05-0001-02A"]
    assert bk.pp.one_per_patient(a, barcode_col="bc", sample_types=["02", "01"]).obs_names.tolist() == ["s2"]
    assert bk.pp.one_per_patient(a, barcode_col="bc", sample_types="01").obs_names.tolist() == ["s1"]
    with pytest.raises(ValueError, match="No samples"):
        bk.pp.one_per_patient(a, barcode_col="bc", sample_types=["11"])
    with pytest.raises(ValueError, match="not TCGA"):
        bk.pp.one_per_patient(a)
