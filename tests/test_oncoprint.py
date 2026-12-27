"""pl.oncoprint: missing calls, denominators, ordering and input checks."""
from __future__ import annotations

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import bullkpy as bk

M = ["TP53_mut", "RB1_mut"]


@pytest.fixture
def a():
    obs = pd.DataFrame(
        {
            #            called in both               RB1 only   not called
            "TP53_mut": [1, 1, 0, 0, 1, 0, np.nan, np.nan, np.nan, np.nan],
            "RB1_mut": [0, 1, 0, 1, 0, 0, 1, 0, np.nan, np.nan],
            "type": ["x"] * 5 + ["y"] * 5,
        },
        index=[f"s{i}" for i in range(10)],
    )
    out = ad.AnnData(np.random.default_rng(0).normal(size=(10, 3)), obs=obs, var=pd.DataFrame(index=["A", "B", "C"]))
    out.layers["log1p_cpm"] = out.X.copy()
    yield out
    plt.close("all")


def _data(a, **kw):
    fig, ax, d = bk.pl.oncoprint(a, mut_cols=M, show=False, return_data=True, **kw)
    return d


def test_frequency_uses_called_samples_only(a):
    f = _data(a)["frequency"].set_index(["group", "gene"])
    assert tuple(f.loc[("all", "TP53_mut"), ["mutated", "called"]]) == (3, 6)
    assert tuple(f.loc[("all", "RB1_mut"), ["mutated", "called"]]) == (3, 8)


@pytest.mark.parametrize("kw", [{}, {"drop_all_wt": False}, {"drop_uncalled": False}, {"max_samples": 2}])
def test_frequency_does_not_depend_on_what_is_drawn(a, kw):
    pd.testing.assert_frame_equal(_data(a)["frequency"], _data(a, **kw)["frequency"])


def test_frequency_per_group(a):
    f = _data(a, groupby="type")["frequency"].set_index(["group", "gene"])
    assert tuple(f.loc[("y", "TP53_mut"), ["mutated", "called"]]) == (0, 1)
    assert tuple(f.loc[("x", "TP53_mut"), ["mutated", "called"]]) == (3, 5)


def test_a_group_named_all_does_not_replace_the_total(a):
    a.obs["type"] = ["all"] * 5 + ["y"] * 5
    f = _data(a, groupby="type")["frequency"]
    assert f.iloc[0][["mutated", "called"]].tolist() in ([3, 6], [3, 8])


def test_which_samples_are_drawn(a):
    assert set(_data(a)["mutations"].index) == {"s0", "s1", "s3", "s4", "s6"}
    assert set(_data(a, drop_uncalled=False)["mutations"].index) == {"s0", "s1", "s3", "s4", "s6", "s8", "s9"}
    assert len(_data(a, drop_all_wt=False, drop_uncalled=False)["mutations"]) == 10


def test_missing_calls_stay_missing_and_sort_last(a):
    m = _data(a, drop_all_wt=False, drop_uncalled=False, sort_genes=False)["mutations"]
    assert m["TP53_mut"].isna().sum() == 4
    state = m["TP53_mut"].map({1.0: 0, 0.0: 1}).fillna(2)
    assert state.is_monotonic_increasing


def test_legend_appears_only_with_missing_calls(a):
    fig, _ = bk.pl.oncoprint(a, mut_cols=M, drop_uncalled=False, show=False)
    assert [t.get_text() for t in fig.legends[0].get_texts()] == ["Mutated", "Wild type", "Not called"]
    fig, _ = bk.pl.oncoprint(a[:6].copy(), mut_cols=M, show=False)
    assert not fig.legends


@pytest.mark.parametrize(
    "values, ok",
    [
        ([True, False] * 5, True),
        (["1", "0"] * 5, True),
        (["1.0", None] * 5, True),
        (pd.Categorical([1.0, 0.0] * 5), True),
        ([2, 0] * 5, False),
        (["WT", "Mut"] * 5, False),
    ],
)
def test_accepted_values(a, values, ok):
    a.obs["TP53_mut"] = values
    if ok:
        assert _data(a)["mutations"]["TP53_mut"].dropna().isin([0, 1]).all()
    else:
        with pytest.raises(ValueError, match="must hold 1"):
            _data(a)


def test_bad_options_raise_even_with_groups(a):
    with pytest.raises(ValueError, match="sort_samples"):
        _data(a, groupby="type", sort_samples="pattern")
    with pytest.raises(KeyError, match="layer"):
        _data(a, expr_genes=["A"], layer="missing")


def test_group_order_and_missing_groups(a):
    a.obs.loc["s0", "type"] = None
    d = _data(a, groupby="type", group_order=["y", "x"], drop_all_wt=False)
    assert "s0" not in d["mutations"].index
    assert list(pd.unique(d["groups"])) == ["y", "x"]


def test_expression_follows_the_sample_order_and_default_return(a):
    d = _data(a, expr_genes=["B"], groupby="type")
    expected = a[d["mutations"].index].layers["log1p_cpm"][:, 1]
    np.testing.assert_allclose(d["expression"]["B"], expected)
    assert len(bk.pl.oncoprint(a, mut_cols=M, show=False)) == 2
