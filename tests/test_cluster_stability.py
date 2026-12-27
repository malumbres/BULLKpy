"""tl.cluster_stability: measures, null data and reproducibility."""
from __future__ import annotations

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from sklearn.metrics import adjusted_rand_score

import bullkpy as bk
from bullkpy.tl.stability import _ari, _best_jaccard, _null_dataset, _null_model

KW = dict(resolutions=[0.2, 1.0], n_subsamples=8, n_top_genes=150, n_pcs=5, n_seeds=2, layer="log1p_cpm")


def _make(groups: int, n: int = 90, genes: int = 400, seed: int = 0) -> ad.AnnData:
    r = np.random.default_rng(seed)
    g = np.arange(n) % groups
    mean = r.lognormal(4, 1, genes)
    fold = np.exp(r.normal(0, 1.0, (groups, genes)) * (r.random(genes) < 0.3)) if groups > 1 else np.ones((1, genes))
    mu = mean * fold[g] * r.uniform(0.5, 2, n)[:, None]
    a = ad.AnnData(
        r.poisson(mu * r.gamma(10, 0.1, mu.shape)).astype(float),
        obs=pd.DataFrame({"type": [f"t{i}" for i in g]}, index=[f"s{i}" for i in range(n)]),
        var=pd.DataFrame(index=[f"g{i}" for i in range(genes)]),
    )
    bk.pp.set_raw_counts(a)
    bk.pp.normalize_cpm(a)
    bk.pp.log1p(a)
    return a


def test_ari_matches_sklearn_and_is_missing_for_single_clusters():
    r = np.random.default_rng(0)
    for _ in range(20):
        x, y = r.integers(0, 4, 50), r.integers(0, 3, 50)
        assert _ari(x, y) == pytest.approx(adjusted_rand_score(x, y))
    one = np.zeros(50, dtype=int)
    assert np.isnan(_ari(one, one))
    assert _ari(one, x) == pytest.approx(0)


def test_best_jaccard():
    full = np.array([0, 0, 0, 0, 1, 1, 3, 3])
    sub = np.array([0, 0, 0, 1, 1, 1, 2, 2])
    np.testing.assert_allclose(_best_jaccard(full, sub, 4), [3 / 4, 2 / 3, np.nan, 1.0])


def test_clear_groups_are_stable_and_nothing_else_is_changed():
    a = _make(3)
    before = (list(a.obs), list(a.obsm), list(a.obsp), list(a.var))
    s = bk.tl.cluster_stability(a, annotation_key="type", **KW)
    assert (list(a.obs), list(a.obsm), list(a.obsp), list(a.var)) == before
    row = s.iloc[0]
    assert row["n_clusters"] == 3 and row["ari_median"] > 0.95 and row["annotation_ari"] > 0.95
    clusters = a.uns["cluster_stability"]["clusters"].query("resolution == 0.2")
    assert clusters["n_samples"].sum() == a.n_obs and (clusters["jaccard_median"] > 0.95).all()


def test_the_null_tells_data_with_and_without_groups_apart():
    # Without groups the ARI is not near 0 (Leiden splits along any gradient), so only the null makes it readable.
    kw = {**KW, "resolutions": [1.0], "n_seeds": 0, "n_null": 4, "n_null_subsamples": 8}
    a = _make(1, seed=2)
    s = bk.tl.cluster_stability(a, **kw).iloc[0]
    null = a.uns["cluster_stability"]["null"]["ari_median"]
    assert s["n_clusters"] > 1
    assert null.min() - 0.1 < s["ari_median"] < null.max() + 0.1
    s = bk.tl.cluster_stability(_make(3, seed=2), **kw).iloc[0]
    assert s["ari_median"] > s["null_ari_max"] + 0.2


def test_null_data_keep_means_dispersion_and_library_sizes():
    a = _make(3, n=300)
    X = np.asarray(a.layers["log1p_cpm"])
    m = _null_model(a, X, "counts")
    sim = np.expm1(_null_dataset(m, 1))
    real = np.expm1(X)
    assert np.corrcoef(np.log(sim.mean(0)), np.log(real.mean(0)))[0, 1] > 0.99
    assert np.median(sim.std(0) / real.std(0)) == pytest.approx(1, abs=0.1)
    np.testing.assert_allclose(sim.sum(1), 1e6)
    # the groups are gone: correlation between genes falls to what independent genes give
    c = lambda x: np.abs(np.corrcoef(np.log1p(x), rowvar=False)[np.triu_indices(x.shape[1], 1)]).mean()  # noqa: E731
    assert c(sim) < 0.06 < c(real)


def test_null_works_after_gene_filtering_and_rejects_other_layers():
    a = _make(2)
    b = a[:, :200].copy()  # CPM values refer to the library size before filtering
    m = _null_model(b, np.asarray(b.layers["log1p_cpm"]), "counts")
    sim = np.expm1(_null_dataset(m, 0))
    assert sim.sum(1).mean() == pytest.approx(np.expm1(b.layers["log1p_cpm"]).sum(1).mean(), rel=0.02)
    a.layers["log2"] = np.log2(a.layers["cpm"] + 1)
    with pytest.raises(ValueError, match="log1p"):
        bk.tl.cluster_stability(a, n_null=1, **{**KW, "layer": "log2"})


def test_reproducible_and_independent_of_the_number_of_processes():
    a = _make(2, n=60, genes=200)
    kw = {**KW, "n_subsamples": 4, "n_null": 1, "n_null_subsamples": 3}
    one = bk.tl.cluster_stability(a, seed=3, **kw)
    pd.testing.assert_frame_equal(one, bk.tl.cluster_stability(a, seed=3, n_jobs=2, **kw))
    assert not one.equals(bk.tl.cluster_stability(a, seed=4, **kw))


def test_input_checks():
    a = _make(2, n=40, genes=100)
    for bad, match in [({"fraction": 1.0}, "fraction"), ({"fraction": 0.4}, "too few"), ({"n_subsamples": 1}, "2 subsamples")]:
        with pytest.raises(ValueError, match=match):
            bk.tl.cluster_stability(a, **{**KW, **bad})
    with pytest.raises(KeyError):
        bk.tl.cluster_stability(a, annotation_key="nope", **KW)


def test_plot_and_h5ad_round_trip(tmp_path):
    a = _make(2, n=60, genes=200)
    bk.tl.cluster_stability(a, annotation_key="type", n_null=1, n_null_subsamples=2, **{**KW, "n_subsamples": 3})
    a.write_h5ad(tmp_path / "a.h5ad")
    b = ad.read_h5ad(tmp_path / "a.h5ad")
    fig, axes = bk.pl.cluster_stability(b, show=False)
    labels = [t.get_text() for t in axes[0].get_legend().get_texts()]
    assert len(labels) == 4 and "Agreement with type" in labels
    fig, ax = plt.subplots()
    assert bk.pl.cluster_stability(b, ax=ax, show=False)[1] is ax
    plt.close("all")
