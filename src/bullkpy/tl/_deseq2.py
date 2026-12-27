"""DESeq2 through PyDESeq2 (Muzellec et al. 2023), returning BULLKpy's result columns."""
from __future__ import annotations

import numpy as np
import pandas as pd

from ..logging import info
from ._design import Design

__all__ = ["run_deseq2", "require_pydeseq2"]

MIN_VERSION = (0, 7)


def require_pydeseq2() -> None:
    """Raise ``ImportError`` unless a PyDESeq2 release that reproduces R DESeq2 is installed."""
    from importlib.metadata import PackageNotFoundError, version

    advice = (
        "The 'deseq2' method needs PyDESeq2 >= 0.7.0, which requires Python 3.12 or newer. Earlier releases give wrong "
        "standard errors for low-count genes. Install it with: pip install 'pydeseq2>=0.7.0', or export the data and "
        "run DESeq2 in R."
    )
    try:
        found = version("pydeseq2")
    except PackageNotFoundError as e:
        raise ImportError(f"PyDESeq2 is not installed. {advice}") from e
    if tuple(int(x) for x in found.split(".")[:2]) < MIN_VERSION:
        raise ImportError(f"PyDESeq2 {found} is installed. {advice}")


def run_deseq2(
    Y: np.ndarray, genes, design: Design, *, alpha: float = 0.05, n_cpus: int | None = 1
) -> tuple[pd.DataFrame, np.ndarray]:
    """Fit DESeq2 on ``Y`` (kept samples x genes); return the result table and the size factors.

    P-values are NaN for genes with no counts or an extreme count outlier (Cook's distance).
    Adjusted p-values are also NaN for genes removed by independent filtering.
    """
    require_pydeseq2()
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    genes = pd.Index(genes).astype(str)
    samples = design.matrix.index
    # Unique internal names: PyDESeq2 rejects duplicates, which some gene annotations contain.
    gene_ids = [f"g{i}" for i in range(len(genes))]
    counts = pd.DataFrame(Y.astype(np.int64), index=samples, columns=gene_ids)

    dds = DeseqDataSet(
        counts=counts,
        metadata=pd.DataFrame({"sample": samples}, index=samples),
        design=design.matrix,
        n_cpus=n_cpus,
        quiet=True,
    )
    dds.deseq2()
    st = DeseqStats(dds, contrast=design.contrast, alpha=float(alpha), n_cpus=n_cpus, quiet=True)
    # As in DESeq2's results(contrast=...): no counts in either group means no evidence of a change, whatever the
    # other groups in the model contribute. Set before the multiple-testing correction, which uses these p-values.
    both = design.group_mask | design.reference_mask
    empty = (Y[both].sum(axis=0) == 0) & (Y.sum(axis=0) > 0)
    if empty.any():
        st.run_wald_test()
        st.p_values[empty & st.p_values.notna().to_numpy()] = 1.0
        st.statistics[empty] = 0.0
    # summary() prints the whole table, so its steps' output is captured.
    import contextlib
    import io

    with contextlib.redirect_stdout(io.StringIO()):
        st.summary()
    r = st.results_df.reindex(gene_ids)

    res = pd.DataFrame(
        {
            "gene": genes.to_numpy(),
            "log2FC": r["log2FoldChange"].to_numpy(dtype=float),
            "se_log2": r["lfcSE"].to_numpy(dtype=float),
            "stat": r["stat"].to_numpy(dtype=float),
            "pval": r["pvalue"].to_numpy(dtype=float),
            "qval": r["padj"].to_numpy(dtype=float),
            "mean_norm": r["baseMean"].to_numpy(dtype=float),
        }
    )

    res.loc[empty, "log2FC"] = 0.0

    zero = Y.sum(axis=0) == 0
    n_outlier = int((res["pval"].isna().to_numpy() & ~zero).sum())
    n_filtered = int((res["qval"].isna() & res["pval"].notna()).sum())
    info(
        f"DESeq2: {len(res)} genes; no p-value for {int(zero.sum())} without counts and {n_outlier} with a count outlier; "
        f"no q-value for {n_filtered} removed by independent filtering."
    )
    sf = dds.obs["size_factors"] if "size_factors" in dds.obs else dds.obsm["size_factors"]
    return res.sort_values(["qval", "pval"], na_position="last"), np.asarray(sf, dtype=float)
