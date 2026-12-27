"""Differential expression: agreement with R DESeq2, the shared result columns, design checks and consumers."""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import stats

import bullkpy as bk

DATA = Path(__file__).parent / "reference" / "deseq2"
SHARED = ["gene", "log2FC", "se_log2", "stat", "pval", "qval", "mean_norm"]
needs_deseq2 = pytest.mark.skipif(sys.version_info < (3, 12), reason="PyDESeq2 >= 0.7 needs Python 3.12")
ALL_METHODS = [pytest.param("deseq2", marks=needs_deseq2), "wilcoxon", "welch_ttest", "nb_glm"]


@pytest.fixture
def fixture():
    counts = pd.read_csv(DATA / "counts.csv", index_col=0).T
    obs = pd.read_csv(DATA / "coldata.csv", index_col=0)
    a = ad.AnnData(counts.to_numpy(float), obs=obs, var=pd.DataFrame(index=counts.columns))
    bk.pp.set_raw_counts(a)
    bk.pp.normalize_cpm(a)
    bk.pp.log1p(a)
    return a


def _de(a, method, group="beta", reference="alpha", **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        bk.tl.de(a, groupby="group", group=group, reference=reference, method=method, **kw)
    return bk.get.de(a, f"group_{group}_vs_{reference}").set_index("gene")


def _assert_matches_r(mine, name, rel=0.01):
    r = pd.read_csv(DATA / f"{name}.csv", index_col=0)
    mine = mine.loc[r.index]
    pd.testing.assert_series_equal(mine["pval"].isna(), r["pvalue"].isna(), check_names=False)
    pd.testing.assert_series_equal(mine["qval"].isna(), r["padj"].isna(), check_names=False)
    for theirs, ours in (("log2FoldChange", "log2FC"), ("lfcSE", "se_log2"), ("stat", "stat")):
        ok = r[theirs].notna()
        err = (r[theirs] - mine[ours])[ok].abs()
        bad = (err > 0.01) & (err > rel * r[theirs][ok].abs())
        assert not bad.any(), f"{name}: {ours} differs from R DESeq2 for {list(bad.index[bad])[:10]}"
    assert set(r.index[r["padj"] < 0.05]) == set(mine.index[mine["qval"] < 0.05])


@needs_deseq2
def test_two_groups_match_r(fixture):
    _assert_matches_r(_de(fixture, "deseq2", "alpha", "beta"), "two_group")


@needs_deseq2
def test_four_samples_per_group_match_r(fixture):
    keep = (fixture.obs["group"] != "gamma") & (fixture.obs.groupby("group").cumcount() < 4)
    # 2% instead of 1%: with 6 residual degrees of freedom PyDESeq2's dispersions, and so its standard
    # errors, differ from R's by up to 1.9% (measured with 0.7.0). Fold changes and gene lists are the same.
    _assert_matches_r(_de(fixture[keep.to_numpy()].copy(), "deseq2"), "small", rel=0.02)


@needs_deseq2
@pytest.mark.parametrize(
    "name, formula, a, b",
    [("covariates", "~ batch + purity + group", "beta", "alpha"), ("three_level", "~ group", "gamma", "beta")],
)
def test_designs_match_r(fixture, name, formula, a, b):
    bk.tl.de_glm(fixture, formula=formula, contrast=("group", a, b))
    _assert_matches_r(bk.get.de(fixture, f"group:{a}_vs_{b}", key="de_glm").set_index("gene"), name)


@needs_deseq2
def test_swapping_the_contrast_flips_the_sign(fixture):
    x, y = _de(fixture, "deseq2"), _de(fixture, "deseq2", "alpha", "beta")
    ok = x["stat"].notna()
    np.testing.assert_allclose(x.loc[ok, "log2FC"], -y.loc[x.index[ok], "log2FC"], atol=0.01)


@needs_deseq2
def test_gene_absent_from_both_groups_is_not_significant(fixture):
    bk.tl.de_glm(fixture, formula="~ group", contrast=("group", "beta", "alpha"))
    r = bk.get.de(fixture, "group:beta_vs_alpha", key="de_glm").set_index("gene")
    assert (r.loc[["g495", "g496", "g497"], "log2FC"] == 0).all()  # expressed only in gamma


@pytest.mark.parametrize("method", ALL_METHODS)
def test_shared_columns_and_direction(fixture, method):
    r = _de(fixture, method)
    assert set(SHARED) <= set(r.columns) | {"gene"}
    # The direction must agree with the raw CPM means for clear changes.
    cpm = pd.DataFrame(fixture.layers["cpm"], index=fixture.obs["group"], columns=fixture.var_names)
    m = cpm.groupby(level=0).mean()
    raw = np.log2(m.loc["beta"] + 1) - np.log2(m.loc["alpha"] + 1)
    clear = raw.index[(raw.abs() > 1.5) & (r["pval"].reindex(raw.index) < 0.01)]
    assert len(clear) > 10
    assert (np.sign(r.loc[clear, "stat"]) == np.sign(raw[clear])).all()
    assert (np.sign(r.loc[clear, "log2FC"]) == np.sign(raw[clear])).all()


@pytest.mark.parametrize("method", [pytest.param("deseq2", marks=needs_deseq2), "welch_ttest", "nb_glm"])
def test_se_is_on_the_log2_scale(fixture, method):
    r = _de(fixture, method).dropna(subset=["stat"])
    r = r[r["se_log2"] > 0]
    np.testing.assert_allclose(r["log2FC"] / r["se_log2"], r["stat"], rtol=1e-6, atol=1e-8)


def test_wilcoxon_matches_scipy(fixture):
    r = _de(fixture, "wilcoxon").loc[fixture.var_names]
    X = fixture.layers["log1p_cpm"]
    g = fixture.obs["group"].to_numpy()
    p = stats.mannwhitneyu(X[g == "beta"], X[g == "alpha"], axis=0, method="asymptotic").pvalue
    ok = r["pval"].notna().to_numpy()
    assert (~ok).sum() == 8  # genes with the same value in every sample
    np.testing.assert_allclose(r["pval"].to_numpy()[ok], p[ok], rtol=1e-9)


def test_method_must_be_chosen(fixture):
    with pytest.warns(FutureWarning, match="without method"):
        bk.tl.de(fixture, groupby="group", group="beta", reference="alpha")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        bk.tl.de(fixture, groupby="group", group="beta", reference="alpha", method="welch_ttest")
    with pytest.raises(ValueError, match="method must be"):
        bk.tl.de(fixture, groupby="group", group="beta", reference="alpha", method="edger")


def test_nb_glm_warns_and_uses_its_arguments(fixture):
    with pytest.warns(UserWarning, match="false discovery rate"):
        bk.tl.de(fixture, groupby="group", group="beta", reference="alpha", method="nb_glm")
    on, off, weak = (
        _de(fixture, "nb_glm", **kw)["dispersion"].sort_index()
        for kw in ({}, {"shrink_dispersion": False}, {"prior_df": 1.0})
    )
    assert not np.allclose(on, off)
    assert not np.allclose(on, weak)


@pytest.mark.parametrize("engine", [pytest.param("deseq2", marks=needs_deseq2), "nb_glm"])
def test_design_errors(fixture, engine):
    def run(formula, contrast):
        bk.tl.de_glm(fixture, formula=formula, contrast=contrast, engine=engine)

    with pytest.raises(ValueError, match="'Beta' not found"):
        run("~ group", ("group", "Beta", "alpha"))
    with pytest.raises(ValueError, match="'alfa' not found"):  # used to be taken as the reference silently
        run("~ group", ("group", "beta", "alfa"))
    with pytest.raises(ValueError, match="not in the formula"):
        run("~ batch", ("group", "beta", "alpha"))
    with pytest.raises(KeyError, match="Interactions are not supported"):
        run("~ group:batch", ("group", "beta", "alpha"))
    fixture.obs["copy"] = fixture.obs["group"].map({"alpha": "x", "beta": "y", "gamma": "z"})
    with pytest.raises(ValueError, match="not full rank"):
        run("~ group + copy", ("group", "beta", "alpha"))


@needs_deseq2
def test_count_models_reject_other_values(fixture):
    with pytest.raises(ValueError, match="not integer"):
        _de(fixture, "deseq2", layer_counts="cpm")
    fixture.layers["counts"][0, 0] = -1
    with pytest.raises(ValueError, match="negative"):
        _de(fixture, "deseq2")


@needs_deseq2
def test_missing_covariates_numeric_groups_and_saving(fixture, tmp_path):
    fixture.obs["mut"] = np.where(fixture.obs["group"] == "beta", 1.0, 0.0)
    fixture.obs.loc[fixture.obs_names[:2], "purity"] = np.nan
    bk.tl.de_glm(fixture, formula="~ purity + mut", contrast=("mut", "1.0", "0.0"))
    entry = fixture.uns["de_glm"]["mut:1.0_vs_0.0"]
    assert len(entry["samples"]) == fixture.n_obs - 2 == len(entry["design_matrix"]) == len(entry["size_factors"])
    assert not set(fixture.obs_names[:2]) & set(entry["samples"])
    fixture.write_h5ad(tmp_path / "x.h5ad")
    back = ad.read_h5ad(tmp_path / "x.h5ad")
    assert bk.get.de(back, "mut:1.0_vs_0.0")["qval"].notna().sum() > 400


@needs_deseq2
def test_plots_and_gsea_accept_genes_without_pvalues(fixture, tmp_path):
    res = _de(fixture, "deseq2").reset_index()
    assert res["qval"].isna().any()
    bk.pl.volcano(res, show=False)
    bk.pl.ma(res, show=False)
    bk.pl.rankplot(res=res, show=False)
    bk.pl.heatmap_de(fixture, contrast="group_beta_vs_alpha", sort_by="stat", show=False)
    up = res.loc[res["stat"] > 0, "gene"].head(30).str.upper().tolist()  # rankings are upper-cased
    tab, _ = bk.tl.gsea_preranked(res=res, gene_sets={"up": up}, permutation_num=20, outdir=tmp_path, processes=1)
    assert float(tab.loc[tab.index[0], [c for c in tab.columns if c.lower() == "nes"][0]]) > 0


def test_heatmap_picks_the_strongest_down_genes(fixture):
    res = _de(fixture, "welch_ttest")
    drawn = bk.pl.heatmap_de(fixture, contrast="group_beta_vs_alpha", sort_by="stat", mode="down", top_n=5, show=False)
    expected = set(res["stat"].nsmallest(5).index)
    grid = drawn[0] if isinstance(drawn, tuple) else drawn
    labels = {t.get_text() for t in grid.ax_heatmap.get_yticklabels()}
    assert labels == expected


def test_old_pydeseq2_is_refused(monkeypatch):
    import importlib.metadata as im

    from bullkpy.tl._deseq2 import require_pydeseq2

    monkeypatch.setattr(im, "version", lambda name: "0.5.4")
    with pytest.raises(ImportError, match="0.5.4 is installed"):
        require_pydeseq2()


def test_absent_genes_are_reset_before_the_multiple_testing_correction():
    pytest.importorskip("pydeseq2")
    from scipy.stats import false_discovery_control

    r = np.random.default_rng(1)
    X = r.poisson(r.lognormal(4, 1, 300) * r.gamma(8, 1 / 8, (24, 300)))
    X[:16, :5] = 0  # counts only in the third group
    X[16:, :5] = 40
    obs = pd.DataFrame({"g": np.repeat(["a", "b", "c"], 8)}, index=[f"s{i}" for i in range(24)])
    a = ad.AnnData(X.astype(float), obs=obs, var=pd.DataFrame(index=[f"g{i}" for i in range(300)]))
    a.layers["counts"] = a.X.copy()
    bk.tl.de_glm(a, formula="~ g", contrast=("g", "b", "a"))
    d = a.uns["de_glm"]["g:b_vs_a"]["results"].set_index("gene")
    assert (d.loc[[f"g{i}" for i in range(5)], ["pval", "qval"]] == 1).all(axis=None)
    d = d[d["qval"].notna()]
    np.testing.assert_allclose(d["qval"], false_discovery_control(d["pval"]))


@pytest.mark.parametrize("bad", [-1.0, np.nan])
def test_nb_glm_rejects_impossible_counts(bad):
    a = ad.AnnData(np.full((8, 5), 10.0), obs=pd.DataFrame({"g": ["a", "b"] * 4}, index=[f"s{i}" for i in range(8)]))
    a.X[0, 0] = bad
    a.layers["counts"] = a.X.copy()
    with pytest.raises(ValueError, match="need raw counts"):
        bk.tl.de(a, groupby="g", group="a", reference="b", method="nb_glm")
