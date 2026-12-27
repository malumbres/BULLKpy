from __future__ import annotations
import warnings
from ._nb_utils import deseq2_size_factors, estimate_dispersion_mom, shrink_dispersion_to_trend
from typing import Literal

import numpy as np
import pandas as pd
from scipy import stats
import anndata as ad

from ..logging import info
from .._stats import bh_fdr as _bh_fdr
from .._compat import group_labels as _group_labels
from .._matrix import get_matrix as _get_matrix
from ._design import build_design, validate_counts
from ._deseq2 import run_deseq2

_LOG2 = np.log(2.0)


def warn_nb_glm() -> None:
    warnings.warn(
        "The built-in 'nb_glm' model is a fast approximation: its false discovery rate can exceed the nominal "
        "level, most clearly with few samples per group. Use 'deseq2' for results you intend to report.",
        UserWarning,
        stacklevel=3,
    )


def de(
    adata: ad.AnnData,
    *,
    groupby: str,
    group: str,
    reference: str,
    method: Literal["deseq2", "wilcoxon", "welch_ttest", "nb_glm"] | None = None,
    layer_counts: str = "counts",
    layer_expr: str = "log1p_cpm",
    key_added: str = "de",
    alpha: float = 0.05,
    shrink_dispersion: bool = True,
    prior_df: float = 10.0,
    n_cpus: int | None = 1,
) -> None:
    """
    Two-group differential expression.

    Stores the table in ``adata.uns[key_added][f"{groupby}_{group}_vs_{reference}"]["results"]``;
    read it with ``bk.get.de``. Positive ``log2FC`` and ``stat`` mean higher in `group`.

    Parameters
    ----------
    groupby, group, reference
        Column of ``adata.obs`` and the two groups to compare. Other samples are not used.
    method
        - ``"deseq2"``: DESeq2 Wald test on raw counts, run by PyDESeq2.
        - ``"wilcoxon"``: two-sided Mann-Whitney test on `layer_expr`, tie-corrected.
        - ``"welch_ttest"``: Welch t-test on `layer_expr`; fast, for exploration.
        - ``"nb_glm"``: built-in approximate negative-binomial model; its false discovery
          rate is not reliably controlled.

        If omitted, ``"welch_ttest"`` is used and a ``FutureWarning`` asks for an explicit choice.
    layer_counts
        Raw integer counts, for ``"deseq2"`` and ``"nb_glm"``.
    layer_expr
        Natural-log expression (``pp.log1p`` output), for the other two methods.
    alpha
        Significance level that DESeq2's independent filtering is optimized for.
    shrink_dispersion, prior_df
        Dispersion shrinkage of ``"nb_glm"``; ignored by the other methods.
    n_cpus
        Processes used by ``"deseq2"``.

    Notes
    -----
    Columns shared by all methods: ``gene``, ``log2FC``, ``se_log2`` (standard error of
    log2FC; NaN for ``"wilcoxon"``), ``stat`` (signed, suitable for ranking genes), ``pval``,
    ``qval`` (Benjamini-Hochberg) and ``mean_norm`` (mean normalized count, or mean of
    `layer_expr` for the tests that use it).

    With ``"deseq2"`` some genes have no p-value (no counts, or a count outlier) or no
    q-value (independent filtering). They stay ``NaN``.

    For covariates such as batch or purity, use :func:`bullkpy.tl.de_glm`.
    """
    if method is None:
        warnings.warn(
            "tl.de() was called without method=; using 'welch_ttest'. Pass method= explicitly: "
            "'deseq2' for raw counts, 'welch_ttest' to keep this result.",
            FutureWarning,
            stacklevel=2,
        )
        method = "welch_ttest"
    if method not in ("deseq2", "wilcoxon", "welch_ttest", "nb_glm"):
        raise ValueError(f"method must be 'deseq2', 'wilcoxon', 'welch_ttest' or 'nb_glm', not {method!r}")
    if groupby not in adata.obs.columns:
        raise KeyError(f"groupby='{groupby}' not found in adata.obs")

    labels = _group_labels(adata.obs[groupby])
    g_mask = labels == str(group)
    r_mask = labels == str(reference)

    if g_mask.sum() < 2 or r_mask.sum() < 2:
        raise ValueError(
            f"Need >=2 samples per group. Got {g_mask.sum()} in {group}, {r_mask.sum()} in {reference}"
        )

    contrast_key = f"{groupby}_{group}_vs_{reference}"
    adata.uns.setdefault(key_added, {})

    entry = {"method": method, "groupby": groupby, "group": str(group), "reference": str(reference)}
    if method in ("welch_ttest", "wilcoxon"):
        test = _de_welch_ttest if method == "welch_ttest" else _de_wilcoxon
        res = test(adata, g_mask, r_mask, layer=layer_expr)
        entry["layer"] = layer_expr
    elif method == "nb_glm":
        warn_nb_glm()
        validate_counts(_get_matrix(adata, layer_counts)[(g_mask | r_mask).to_numpy()], layer=layer_counts, integer=False)
        res = _de_nb_glm(
            adata, g_mask, r_mask, layer_counts=layer_counts, shrink_dispersion=shrink_dispersion, prior_df=prior_df
        )
        entry.update(layer_counts=layer_counts, shrink_dispersion=bool(shrink_dispersion), prior_df=float(prior_df))
    else:
        used = (g_mask | r_mask).to_numpy()
        design = build_design(adata.obs.loc[used], f"~ {groupby}", (groupby, group, reference))
        Y = _get_matrix(adata, layer_counts)[used]
        validate_counts(Y, layer=layer_counts)
        res, size_factors = run_deseq2(Y, adata.var_names, design, alpha=alpha, n_cpus=n_cpus)
        entry.update(
            layer_counts=layer_counts,
            alpha=float(alpha),
            formula=f"~ {groupby}",
            samples=design.matrix.index.to_numpy(dtype=str),
            coef_names=list(design.matrix.columns),
            design_matrix=design.matrix.to_numpy(),
            size_factors=size_factors,
        )
    entry["results"] = res
    adata.uns[key_added][contrast_key] = entry
    info(f"Stored DE results ({method}) in adata.uns['{key_added}']['{contrast_key}'].")


def _de_welch_ttest(
    adata: ad.AnnData,
    g_mask: np.ndarray,
    r_mask: np.ndarray,
    *,
    layer: str = "log1p_cpm",
) -> pd.DataFrame:
    info(f"DE (welch_ttest) on layer='{layer}'")
    X = _get_matrix(adata, layer)

    Xg = X[g_mask, :]
    Xr = X[r_mask, :]

    # Layers from pp.log1p use natural logs, so convert the difference in means to log2.
    mean_g = Xg.mean(axis=0)
    mean_r = Xr.mean(axis=0)
    logfc = (mean_g - mean_r) / np.log(2.0)

    # Welch t-test per gene
    t, p = stats.ttest_ind(Xg, Xr, axis=0, equal_var=False, nan_policy="omit")

    q = _bh_fdr(p)
    se = np.sqrt(np.nanvar(Xg, axis=0, ddof=1) / len(Xg) + np.nanvar(Xr, axis=0, ddof=1) / len(Xr)) / _LOG2

    res = pd.DataFrame(
        {
            "gene": adata.var_names.to_numpy(),
            "log2FC": logfc,
            "se_log2": se,
            "stat": t,
            "t": t,
            "pval": p,
            "qval": q,
            "mean_norm": np.concatenate([Xg, Xr]).mean(axis=0),
            "mean_group": mean_g,
            "mean_ref": mean_r,
        }
    ).sort_values("qval", ascending=True)

    return res


def _de_wilcoxon(adata: ad.AnnData, g_mask, r_mask, *, layer: str = "log1p_cpm") -> pd.DataFrame:
    """Two-sided Mann-Whitney test with tie and continuity corrections; ``stat`` is a signed z."""
    info(f"DE (wilcoxon) on layer='{layer}'")
    X = _get_matrix(adata, layer)
    Xg, Xr = X[np.asarray(g_mask)], X[np.asarray(r_mask)]
    n1, n2 = len(Xg), len(Xr)
    n = n1 + n2
    both = np.concatenate([Xg, Xr])
    ranks = stats.rankdata(both, axis=0)
    u = ranks[:n1].sum(axis=0) - n1 * (n1 + 1) / 2
    diff = u - n1 * n2 / 2

    ordered = np.sort(both, axis=0)
    ties = np.empty(both.shape[1])
    for j in range(both.shape[1]):
        edges = np.flatnonzero(np.r_[True, ordered[1:, j] != ordered[:-1, j], True])
        size = np.diff(edges).astype(float)
        ties[j] = (size**3 - size).sum()
    sd = np.sqrt(n1 * n2 / 12 * ((n + 1) - ties / (n * (n - 1))))
    with np.errstate(divide="ignore", invalid="ignore"):
        z = np.sign(diff) * np.maximum(np.abs(diff) - 0.5, 0) / sd
    z[sd == 0] = np.nan  # the same value in every sample: nothing to test
    p = 2 * stats.norm.sf(np.abs(z))

    mean_g, mean_r = Xg.mean(axis=0), Xr.mean(axis=0)
    return pd.DataFrame(
        {
            "gene": adata.var_names.to_numpy(),
            "log2FC": (mean_g - mean_r) / _LOG2,
            "se_log2": np.nan,
            "stat": z,
            "pval": p,
            "qval": _bh_fdr(p),
            "mean_norm": both.mean(axis=0),
            "mean_group": mean_g,
            "mean_ref": mean_r,
        }
    ).sort_values(["qval", "pval"], na_position="last")


def _de_nb_glm(
    adata: ad.AnnData,
    g_mask: np.ndarray,
    r_mask: np.ndarray,
    *,
    layer_counts: str = "counts",
    shrink_dispersion: bool = True,
    prior_df: float = 10.0,
) -> pd.DataFrame:
    """
    Approximate NB Wald test (not DESeq2):
      - size factors (median-of-ratios)
      - gene-wise dispersion (MoM) + optional shrinkage to trend
      - NB GLM with offset(log(size_factor))
    """
    try:
        import statsmodels.api as sm
    except Exception as e:
        raise ImportError(
            "nb_glm requires statsmodels. Install with:\n"
            "  pip install statsmodels\n"
            f"Original error: {e}"
        )

    info(f"DE (nb_glm, deseq2-like) on raw counts layer='{layer_counts}'")
    Yfull = _get_matrix(adata, layer_counts)  # samples x genes

    # subset samples
    mask = g_mask | r_mask
    Y = Yfull[mask, :]
    grp = np.where(g_mask[mask], 1.0, 0.0)  # 1=group, 0=reference

    # Size factors
    sf = deseq2_size_factors(Y)
    offset = np.log(sf)

    # Normalized counts for dispersion estimation
    Yn = Y / sf[:, None]

    mu, alpha_hat = estimate_dispersion_mom(Yn)
    if shrink_dispersion:
        alpha_use = shrink_dispersion_to_trend(mu, alpha_hat, prior_df=prior_df)
    else:
        alpha_use = alpha_hat

    # Design
    X = np.column_stack([np.ones_like(grp), grp])

    n_genes = Y.shape[1]
    coef = np.zeros(n_genes, dtype=float)
    se = np.zeros(n_genes, dtype=float)
    pval = np.full(n_genes, np.nan, dtype=float)

    # avoid warning spam globally
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message="Negative binomial dispersion parameter alpha not set.*",
        )

        for j in range(n_genes):
            y = Y[:, j]
            if y.sum() == 0:
                continue
            a = float(alpha_use[j])

            try:
                model = sm.GLM(
                    y,
                    X,
                    family=sm.families.NegativeBinomial(alpha=a),
                    offset=offset,
                )
                fit = model.fit(maxiter=100, disp=0)

                # group coefficient (log fold-change on natural log scale)
                coef[j] = fit.params[1]
                se[j] = fit.bse[1]

                z = coef[j] / se[j] if se[j] > 0 else 0.0
                pval[j] = 2 * stats.norm.sf(abs(z))
            except Exception:
                continue

    qval = _bh_fdr(pval)

    res = pd.DataFrame(
        {
            "gene": adata.var_names.to_numpy(),
            "log2FC": coef / _LOG2,
            "se_log2": se / _LOG2,
            "stat": np.divide(coef, se, out=np.full(n_genes, np.nan), where=se > 0),
            "se": se,
            "pval": pval,
            "qval": qval,
            "dispersion": alpha_use,
            "mean_norm": mu,
        }
    ).sort_values("qval", ascending=True)

    return res

