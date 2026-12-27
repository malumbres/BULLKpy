from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats
import anndata as ad
import warnings
from typing import Literal

from ..logging import info
from .._matrix import get_matrix as _get_matrix
from .._stats import bh_fdr as _bh_fdr
from ._design import Design, build_design, validate_counts
from ._deseq2 import run_deseq2
from ._nb_utils import deseq2_size_factors, estimate_dispersion_mom, shrink_dispersion_to_trend
from .de import warn_nb_glm


def de_glm(
    adata: ad.AnnData,
    *,
    formula: str,
    contrast: tuple[str, str, str] | None = None,
    engine: Literal["deseq2", "nb_glm"] = "deseq2",
    layer_counts: str = "counts",
    alpha: float = 0.05,
    shrink_dispersion: bool = True,
    prior_df: float = 10.0,
    key_added: str = "de_glm",
    n_cpus: int | None = 1,
) -> None:
    """
    Differential expression with covariates: a count model with a design formula and a contrast.

    Example::

        bk.tl.de_glm(adata, formula="~ Subtype + Batch + purity", contrast=("Subtype", "Basal", "Luminal"))

    Parameters
    ----------
    formula
        ``"~ A + B + ..."`` with columns of ``adata.obs``. Text, categorical and boolean columns are
        categorical, numeric columns are continuous. Interactions are not supported.
    contrast
        ``(variable, group, reference)``. The variable must be in the formula and is always
        treated as categorical, also when stored as 0/1. A level that does not exist raises an error.
    engine
        ``"deseq2"`` (default) runs DESeq2 through PyDESeq2. ``"nb_glm"`` is the approximate
        built-in model that was the only option before 0.4.
    layer_counts
        Raw integer counts.
    alpha
        Significance level that DESeq2's independent filtering is optimized for.
    shrink_dispersion, prior_df
        Dispersion shrinkage of ``"nb_glm"``; ignored by ``"deseq2"``.
    n_cpus
        Processes used by ``"deseq2"``.

    Notes
    -----
    Samples with a missing value in any formula term are dropped and the number is reported.
    All remaining samples are used to fit the model, including groups outside the contrast.

    ``adata.uns[key_added][f"{variable}:{group}_vs_{reference}"]`` holds the result table (columns as
    in :func:`bullkpy.tl.de`) with the samples, coefficient names and design matrix used.
    """
    if engine not in ("deseq2", "nb_glm"):
        raise ValueError(f"engine must be 'deseq2' or 'nb_glm', not {engine!r}")
    if layer_counts not in adata.layers:
        raise KeyError(f"layer_counts='{layer_counts}' not found in adata.layers")
    if contrast is None:
        raise ValueError("contrast is required, e.g. ('Subtype', 'Basal', 'Luminal').")

    info(f"DE GLM ({engine}) with formula={formula!r}, layer_counts={layer_counts!r}")
    design = build_design(adata.obs, formula, contrast)
    Y = _get_matrix(adata, layer_counts)[design.keep]
    validate_counts(Y, layer=layer_counts, integer=engine == "deseq2")

    if engine == "deseq2":
        res, size_factors = run_deseq2(Y, adata.var_names, design, alpha=alpha, n_cpus=n_cpus)
        params = {"alpha": float(alpha)}
    else:
        warn_nb_glm()
        res, size_factors = _fit_nb_glm(
            Y, adata.var_names, design, shrink_dispersion=shrink_dispersion, prior_df=prior_df
        )
        params = {"shrink_dispersion": bool(shrink_dispersion), "prior_df": float(prior_df)}
    res["wald_z"] = res["stat"]  # name used before 0.4

    var, level_a, level_b = (str(x) for x in contrast)
    contrast_name = f"{var}:{level_a}_vs_{level_b}"
    adata.uns.setdefault(key_added, {})
    adata.uns[key_added][contrast_name] = {
        "method": engine,
        "formula": formula,
        "contrast": {"var": var, "level_a": level_a, "level_b": level_b},
        "layer_counts": layer_counts,
        **params,
        "samples": design.matrix.index.to_numpy(dtype=str),
        "coef_names": list(design.matrix.columns),
        "design_matrix": design.matrix.to_numpy(),
        "size_factors": size_factors,
        "results": res,
    }
    info(f"Stored DE GLM results in adata.uns['{key_added}']['{contrast_name}'].")


def _fit_nb_glm(Y, genes, design: Design, *, shrink_dispersion: bool, prior_df: float):
    """Gene-wise NB GLM with moment dispersions shrunk to a trend. Approximate; see ``tl.de``."""
    import statsmodels.api as sm

    X, c = design.matrix.to_numpy(), design.contrast
    # Size factors (DESeq2-style)
    sf = deseq2_size_factors(Y)
    offset = np.log(sf)

    # Dispersion from normalized counts (MoM + optional shrink)
    Yn = Y / sf[:, None]
    mu, alpha_hat = estimate_dispersion_mom(Yn)
    alpha_use = shrink_dispersion_to_trend(mu, alpha_hat, prior_df=prior_df) if shrink_dispersion else alpha_hat

    # Fit gene-wise NB GLM and Wald test for c'beta = 0
    n_genes = Y.shape[1]
    beta = np.zeros((n_genes, X.shape[1]), dtype=float)
    se_c = np.full(n_genes, np.nan, dtype=float)
    wald = np.full(n_genes, np.nan, dtype=float)
    pval = np.full(n_genes, np.nan, dtype=float)

    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Negative binomial dispersion parameter alpha not set.*")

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

                b = fit.params
                cov = fit.cov_params()

                # Wald for contrast: (c^T b) / sqrt(c^T Cov c)
                num = float(c @ b)
                den = float(np.sqrt(c @ cov @ c))
                if den <= 0 or not np.isfinite(den):
                    continue

                z = num / den
                p = 2 * stats.norm.sf(abs(z))

                beta[j, :] = b
                se_c[j] = den
                wald[j] = z
                pval[j] = p

            except Exception:
                continue

    qval = _bh_fdr(pval)

    res = pd.DataFrame(
        {
            "gene": np.asarray(genes),
            "log2FC": (beta @ c) / np.log(2),
            "se_log2": se_c / np.log(2),
            "stat": wald,
            "pval": pval,
            "qval": qval,
            "mean_norm": mu,
            "dispersion": alpha_use,
        }
    ).sort_values("qval", ascending=True)
    return res, sf
