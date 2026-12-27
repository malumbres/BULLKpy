"""Stability of Leiden clusters under subsampling."""
from __future__ import annotations

from contextlib import contextmanager
from typing import Sequence

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from .._settings import settings
from ..logging import info, warn


@contextmanager
def _quiet():
    old = settings.verbosity
    settings.verbosity = 0
    try:
        yield
    finally:
        settings.verbosity = old


def _table(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Contingency table of two integer label vectors (0, 1, ...)."""
    ka, kb = int(a.max()) + 1, int(b.max()) + 1
    return np.bincount(a * kb + b, minlength=ka * kb).reshape(ka, kb)


def _ari(a: np.ndarray, b: np.ndarray) -> float:
    """Adjusted Rand index; NaN when both partitions are a single cluster (agreement is then guaranteed)."""
    t = _table(a, b).astype(float)
    rows, cols, n = t.sum(1), t.sum(0), t.sum()
    if n < 2 or ((rows > 0).sum() == 1 and (cols > 0).sum() == 1):
        return np.nan
    c2 = lambda v: float((v * (v - 1)).sum() / 2)  # noqa: E731
    both, sa, sb = c2(t), c2(rows), c2(cols)
    expected = sa * sb / (n * (n - 1) / 2)
    top = (sa + sb) / 2 - expected
    return 1.0 if top == 0 else (both - expected) / top


def _best_jaccard(full: np.ndarray, sub: np.ndarray, k: int) -> np.ndarray:
    """For each of the k clusters of `full`, the largest Jaccard index with a cluster of `sub`."""
    t = _table(np.append(full, k), np.append(sub, 0)).astype(float)  # the extra row fixes the number of rows
    t[k] = 0
    size, other = t.sum(1, keepdims=True), t.sum(0, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        j = np.where(size > 0, t / (size + other - t), np.nan)
    j = np.where(np.isnan(j) & (size > 0), 0.0, j)
    return j.max(axis=1)[:k]


def _pipeline(X, rows, resolutions, seeds, *, n_top_genes, n_pcs, n_neighbors, metric) -> np.ndarray:
    """HVG selection, PCA, neighbors and Leiden on some rows of X. Returns labels, seeds x resolutions x samples."""
    from ..pp.hvg import highly_variable_genes
    from .clustering import cluster
    from .neighbors import neighbors
    from .pca import pca

    Y = X[rows] if rows is not None else X
    with _quiet():
        a = ad.AnnData(sp.csr_matrix((Y.shape[0], Y.shape[1]), dtype=np.float32), layers={"x": Y})
        if n_top_genes is not None:
            highly_variable_genes(a, layer="x", n_top_genes=n_top_genes)
        pca(a, layer="x", n_comps=n_pcs, use_highly_variable=n_top_genes is not None)
        neighbors(a, n_neighbors=n_neighbors, n_pcs=n_pcs, metric=metric)
        out = np.empty((len(seeds), len(resolutions), a.n_obs), dtype=np.int32)
        for i, s in enumerate(seeds):
            for j, r in enumerate(resolutions):
                cluster(a, method="leiden", resolution=r, key_added="c", seed=int(s))
                out[i, j] = a.obs["c"].astype(str).astype(int).to_numpy()
    return out


def _null_model(adata, X, counts_layer: str) -> dict:
    """Gene-wise negative binomial fit that keeps means, dispersions and library sizes but no sample groups."""
    if counts_layer not in adata.layers:
        raise KeyError(f"The null needs counts in adata.layers[{counts_layer!r}]")
    counts = adata.layers[counts_layer]
    counts = np.asarray(counts.toarray() if sp.issparse(counts) else counts, dtype=float)
    total = counts.sum(1)
    cpm = np.expm1(X)
    # The library size behind the CPM values; it differs from `total` when genes were removed after normalization.
    lib = 1e6 * total / cpm.sum(1)
    if not np.allclose(counts / lib[:, None] * 1e6, cpm, rtol=1e-2, atol=1e-2):
        raise ValueError(f"The null needs a `layer` that is log1p(CPM) of adata.layers[{counts_layer!r}]")
    size = lib / lib.mean()
    q = counts / size[:, None]
    mean = q.mean(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        disp = (q.var(0, ddof=1) - mean * np.mean(1 / size)) / mean**2
    disp = np.where(np.isfinite(disp) & (disp > 1e-8), disp, 0.0)
    return {"mean": mean, "disp": disp, "size": size, "cpm_per_count": 1e6 * total / lib}


def _null_dataset(m: dict, seed) -> np.ndarray:
    rng = np.random.default_rng(seed)
    mu = m["size"][:, None] * m["mean"][None, :]
    od = m["disp"] > 0
    lam = mu.copy()
    lam[:, od] *= rng.gamma(1 / m["disp"][od], m["disp"][od], size=(len(mu), int(od.sum())))
    y = rng.poisson(lam).astype(float)
    return np.log1p(y / y.sum(1, keepdims=True) * m["cpm_per_count"][:, None])


def _draw(n: int, k: int, times: int, seed) -> tuple[list[np.ndarray], list[int]]:
    rng = np.random.default_rng(seed)
    rows = [np.sort(rng.choice(n, k, replace=False)) for _ in range(times)]
    return rows, [int(s) for s in rng.integers(0, 2**31 - 1, times)]


def _pairwise(labels: list[np.ndarray], rows: list[np.ndarray], n: int) -> np.ndarray:
    """ARI of every pair of subsamples on the samples they share; pairs x resolutions."""
    n_res = labels[0].shape[0]
    full = np.full((len(rows), n_res, n), -1, dtype=np.int64)
    for i, (lab, r) in enumerate(zip(labels, rows)):
        full[i][:, r] = lab
    present = full[:, 0] >= 0
    out = []
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            both = present[i] & present[j]
            out.append([_ari(full[i, k, both], full[j, k, both]) for k in range(n_res)])
    return np.asarray(out, dtype=float)


def _null_run(model, seed, resolutions, k, times, kw) -> tuple[np.ndarray, np.ndarray]:
    s_data, s_draw = np.random.SeedSequence(seed).spawn(2)
    X = _null_dataset(model, s_data)
    rows, seeds = _draw(len(X), k, times, s_draw)
    labels = [_pipeline(X, r, resolutions, [s], **kw)[0] for r, s in zip(rows, seeds)]
    whole = _pipeline(X, None, resolutions, [0], **kw)[0]
    return _median(_pairwise(labels, rows, len(X))), whole.max(1) + 1


def _median(x: np.ndarray) -> np.ndarray:
    """Column medians without a warning for columns that are all NaN."""
    return np.array([np.median(c[~np.isnan(c)]) if (~np.isnan(c)).any() else np.nan for c in x.T])


def _percentile(x: np.ndarray, q: float) -> np.ndarray:
    return np.array([np.percentile(c[~np.isnan(c)], q) if (~np.isnan(c)).any() else np.nan for c in x.T])


def cluster_stability(
    adata: ad.AnnData,
    *,
    resolutions: Sequence[float] = (0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0),
    n_subsamples: int = 100,
    fraction: float = 0.8,
    layer: str = "log1p_cpm",
    n_top_genes: int | None = 2000,
    n_pcs: int = 20,
    n_neighbors: int = 15,
    metric: str = "euclidean",
    annotation_key: str | None = None,
    n_seeds: int = 20,
    n_null: int = 0,
    n_null_subsamples: int = 50,
    counts_layer: str = "counts",
    seed: int = 0,
    n_jobs: int = 1,
    key_added: str = "cluster_stability",
) -> pd.DataFrame:
    """
    How reproducible are Leiden clusters when samples are left out?

    Repeatedly draws a fraction of the samples without replacement and redoes the whole analysis on each draw:
    highly variable genes, PCA, neighbors and Leiden at every resolution. Each pair of draws is compared with the
    adjusted Rand index (ARI) on the samples they share.

    This measures stability. Agreement of the clusters with a known label is a different question: clusters can match a
    label and be unstable, or be stable and match nothing. It is reported separately with `annotation_key`.

    Parameters
    ----------
    adata
        AnnData with log-transformed expression in `layer`. Existing clusters and embeddings are neither used nor changed.
    resolutions
        Leiden resolutions.
    n_subsamples, fraction
        Number of draws and the fraction of samples in each.
    layer, n_top_genes, n_pcs, n_neighbors, metric
        Settings of the analysis that is repeated; use the ones of your clustering. ``n_top_genes=None`` uses all genes.
    annotation_key
        Column of `.obs`; adds its ARI with the clusters of the full data (``annotation_ari``).
    n_seeds
        Leiden runs on the full data that differ only in the random seed (``seed_ari``). 0 to skip.
    n_null
        Number of datasets simulated without sample groups. Each gene is drawn from a negative binomial with its observed mean
        and dispersion and the observed library sizes, independently of the other genes. Leiden also splits such data, so
        this shows the ARI to expect without groups. 0 (default) to skip; 20 is a reasonable number.
        `layer` must be log1p(CPM) of `counts_layer`. Real data also have correlated genes, so an ARI above the null
        shows structure, not that the clusters are distinct types.
    n_null_subsamples
        Draws per simulated dataset.
    seed, n_jobs
        Random seed and number of parallel processes. Results do not depend on `n_jobs`. Each process holds a copy of the
        subsampled matrix.
    key_added
        Key in `adata.uns`.

    Returns
    -------
    pd.DataFrame
        One row per resolution: ``n_clusters`` (full data), ``n_clusters_median`` (draws), ``ari_median``, ``ari_p5``,
        ``ari_p95``, ``frac_one_cluster``, ``seed_ari``, ``annotation_ari``, ``null_ari_median``, ``null_ari_max``.

        Pairs of draws share samples, so the 5th and 95th percentiles describe the spread; they are not a confidence
        interval. Two partitions with a single cluster always agree, so those pairs are left out, and the ARI is missing
        when there are no others.

        `adata.uns[key_added]` holds this table as ``"summary"``; ``"clusters"`` with, for each cluster of the full data, the
        median best-match Jaccard index over the draws; ``"labels"`` with the clusters of the full data; ``"null"`` with
        one row per simulated dataset and resolution; and ``"params"``.
    """
    from joblib import Parallel, delayed

    if layer not in adata.layers:
        raise KeyError(f"layer={layer!r} not found in adata.layers")
    if annotation_key is not None and annotation_key not in adata.obs:
        raise KeyError(f"{annotation_key!r} not found in adata.obs")
    if not 0 < fraction < 1:
        raise ValueError("fraction must be between 0 and 1")
    if n_subsamples < 2 or (n_null > 0 and n_null_subsamples < 2):
        raise ValueError("At least 2 subsamples are needed")
    resolutions = sorted({float(r) for r in resolutions})
    n = adata.n_obs
    k = int(round(fraction * n))
    if k <= n_neighbors or 2 * k <= n:
        raise ValueError(f"{k} of {n} samples per draw is too few (n_neighbors={n_neighbors}; draws must overlap)")

    X = adata.layers[layer]
    X = np.asarray(X.toarray() if sp.issparse(X) else X, dtype=float)
    kw = dict(n_top_genes=n_top_genes, n_pcs=n_pcs, n_neighbors=n_neighbors, metric=metric)
    s_draw, s_null = np.random.SeedSequence(seed).spawn(2)
    model = _null_model(adata, X, counts_layer) if n_null else None

    info(f"cluster_stability: {n_subsamples} draws of {k} of {n} samples, {len(resolutions)} resolutions, {n_null} null datasets")
    rows, seeds = _draw(n, k, n_subsamples, s_draw)
    full_seeds = [seed, *(seed + 1 + i for i in range(n_seeds))]
    run = Parallel(n_jobs=n_jobs)
    whole, *labels = run(
        delayed(_pipeline)(X, r, resolutions, s, **kw) for r, s in [(None, full_seeds), *((r, [s]) for r, s in zip(rows, seeds))]
    )
    labels = [x[0] for x in labels]
    ref = whole[0].astype(np.int64)

    pairs = _pairwise(labels, rows, n)
    n_sub = np.array([x.max(1) + 1 for x in labels])
    summary = pd.DataFrame(
        {
            "resolution": resolutions,
            "n_clusters": ref.max(1) + 1,
            "n_clusters_median": np.median(n_sub, axis=0),
            "ari_median": _median(pairs),
            "ari_p5": _percentile(pairs, 5),
            "ari_p95": _percentile(pairs, 95),
            "frac_one_cluster": (n_sub == 1).mean(axis=0),
        }
    )
    summary["seed_ari"] = (
        _median(np.array([[_ari(ref[j], w[j].astype(np.int64)) for j in range(len(resolutions))] for w in whole[1:]]))
        if n_seeds
        else np.nan
    )
    summary["annotation_ari"] = np.nan
    if annotation_key is not None:
        codes = pd.factorize(adata.obs[annotation_key])[0].astype(np.int64)
        ok = codes >= 0
        summary["annotation_ari"] = [_ari(ref[j, ok], codes[ok]) if ok.any() else np.nan for j in range(len(resolutions))]

    clusters = []
    for j, r in enumerate(resolutions):
        kj = int(ref[j].max()) + 1
        best = np.array([_best_jaccard(ref[j, rw], lab[j].astype(np.int64), kj) for rw, lab in zip(rows, labels)])
        for c, m in enumerate(_median(best)):
            clusters.append((r, str(c), int((ref[j] == c).sum()), m))
    clusters = pd.DataFrame(clusters, columns=["resolution", "cluster", "n_samples", "jaccard_median"])

    null = pd.DataFrame(columns=["dataset", "resolution", "ari_median", "n_clusters"])
    summary["null_ari_median"] = summary["null_ari_max"] = np.nan
    if n_null:
        entropy = [int(s) for s in s_null.generate_state(n_null, np.uint64)]
        res = run(delayed(_null_run)(model, e, resolutions, k, n_null_subsamples, kw) for e in entropy)
        a = np.array([x[0] for x in res])
        null = pd.DataFrame(
            {
                "dataset": np.repeat(np.arange(n_null), len(resolutions)),
                "resolution": np.tile(resolutions, n_null),
                "ari_median": a.ravel(),
                "n_clusters": np.array([x[1] for x in res]).ravel(),
            }
        )
        summary["null_ari_median"], summary["null_ari_max"] = _median(a), _percentile(a, 100)

    single = summary.loc[summary["n_clusters"] == 1, "resolution"].tolist()
    if single:
        warn(f"cluster_stability: one cluster at resolution {single}; this says nothing about stability")

    adata.uns[key_added] = {
        "summary": summary,
        "clusters": clusters,
        "labels": pd.DataFrame(ref.T.astype(str), index=adata.obs_names, columns=[f"{r:g}" for r in resolutions]),
        "null": null,
        "params": {
            "n_subsamples": int(n_subsamples),
            "fraction": float(fraction),
            "layer": layer,
            **{key: v for key, v in kw.items() if v is not None},
            "annotation_key": annotation_key or "",
            "n_seeds": int(n_seeds),
            "n_null": int(n_null),
            "n_null_subsamples": int(n_null_subsamples),
            "seed": int(seed),
        },
    }
    return summary
