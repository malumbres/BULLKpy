from __future__ import annotations

from pathlib import Path
from typing import Sequence, Literal

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.gridspec import GridSpec
import anndata as ad

from ._style import set_style
from ..logging import info, warn
from .._matrix import get_matrix as _get_matrix
from .._genes import gene_loc as _gene_loc
from .._compat import group_labels as _group_labels
from ._style import _savefig


def _get_expr_matrix(
    adata: ad.AnnData,
    genes: Sequence[str],
    *,
    layer: str | None = "log1p_cpm",
) -> pd.DataFrame:
    missing = [g for g in genes if g not in adata.var_names]
    if missing:
        raise KeyError(f"Genes not in adata.var_names (first 10): {missing[:10]}")

    X = _get_matrix(adata, layer)  # a missing layer raises instead of falling back to adata.X
    M = X[:, [_gene_loc(adata, g) for g in genes]]
    return pd.DataFrame(M, index=adata.obs_names.astype(str), columns=[str(g) for g in genes])


_CALLS = {"1": 1.0, "1.0": 1.0, "true": 1.0, "0": 0.0, "0.0": 0.0, "false": 0.0}
_MISSING_TEXT = {"", "nan", "na", "<na>", "none"}


def _mutation_calls(adata: ad.AnnData, cols: Sequence[str]) -> pd.DataFrame:
    """Samples x genes: 1 mutated, 0 called and wild type, NaN not called. Other values raise."""
    miss = [c for c in cols if c not in adata.obs.columns]
    if miss:
        raise KeyError(f"Mutation columns not found in adata.obs (first 10): {miss[:10]}")
    if len(set(cols)) != len(cols):
        raise ValueError("mut_cols contains duplicates")

    out = {}
    for c in cols:
        s = adata.obs[c]
        text = s.astype(object).where(s.notna(), "").map(lambda v: str(v).strip().lower())
        called = ~text.isin(_MISSING_TEXT)
        bad = sorted(set(text[called]) - set(_CALLS))
        if bad:
            raise ValueError(
                f"Column {c!r} must hold 1 (mutated), 0 (wild type) or a missing value (not called); found {bad[:5]}"
            )
        out[c] = text.map(_CALLS).to_numpy(dtype=float)
    return pd.DataFrame(out, index=adata.obs_names.astype(str))


def _frequency_table(calls: pd.DataFrame, groups: pd.Series | None) -> pd.DataFrame:
    """Mutated and called samples per gene, overall ("all") and per group."""
    sets = [("all", calls)]  # a list, because a group may itself be called "all"
    if groups is not None:
        sets += [(str(g), calls.loc[(groups == g).to_numpy()]) for g in pd.unique(groups)]
    rows = []
    for name, d in sets:
        mutated, called = d.sum(axis=0), d.notna().sum(axis=0)
        for gene in d.columns:
            n = int(called[gene])
            rows.append((name, gene, int(mutated[gene]), n, float(mutated[gene]) / n if n else np.nan))
    return pd.DataFrame(rows, columns=["group", "gene", "mutated", "called", "frequency"])


def _sort_samples_mutation_first(mut_samp_x_gene: pd.DataFrame, gene_order: Sequence[str]) -> pd.Index:
    """
    cBioPortal-like:
      Sort samples so that mutants in gene_order[0] are left,
      then within those, mutants in gene_order[1] are left, etc.
    Equivalent to lex sort on the mutation bit-vectors (mutants first).
    """
    calls = mut_samp_x_gene.loc[:, list(gene_order)].to_numpy(dtype=float)  # (n_samples x n_genes)
    burden = np.nansum(calls, axis=1)
    M = np.where(np.isnan(calls), -1, calls).astype(int)  # mutated, then wild type, then not called

    # lexsort: last key is primary, so build keys reversed.
    # We want: gene0 mut first, then gene1 mut first, ... and higher burden first.
    keys = [-(burden.astype(int))]
    for j in range(M.shape[1] - 1, -1, -1):
        keys.append(-M[:, j])
    order = np.lexsort(keys)  # stable, deterministic
    return mut_samp_x_gene.index[order]


def _apply_group_contiguity(
    mut: pd.DataFrame,
    groups: pd.Series,
    *,
    group_order: Sequence[str] | None = None,
    within_group_sort: Literal["mut_first", "burden", "none"] = "mut_first",
) -> tuple[pd.DataFrame, pd.Series]:
    g = groups.loc[mut.index].astype(str)

    if group_order is not None:
        cats = [str(x) for x in group_order]
        gcat = pd.Categorical(g, categories=cats, ordered=True)
    else:
        gcat = pd.Categorical(g)

    blocks = []
    g_out = []
    for level in list(gcat.categories):
        idx = mut.index[gcat == level]
        if len(idx) == 0:
            continue
        sub = mut.loc[idx]
        if within_group_sort == "mut_first":
            gene_order = list(sub.columns)
            idx2 = _sort_samples_mutation_first(sub, gene_order)
            sub = sub.loc[idx2]
        elif within_group_sort == "burden":
            burden = sub.sum(axis=1).sort_values(ascending=False)
            sub = sub.loc[burden.index]
        elif within_group_sort == "none":
            pass
        else:
            raise ValueError("within_group_sort must be 'mut_first', 'burden', or 'none'.")
        blocks.append(sub)
        g_out.append(pd.Series([str(level)] * sub.shape[0], index=sub.index))

    mut2 = pd.concat(blocks, axis=0) if blocks else mut
    g2 = pd.concat(g_out) if g_out else g
    return mut2, g2


def oncoprint(
    adata: ad.AnnData,
    *,
    mut_cols: Sequence[str],
    expr_genes: Sequence[str] | None = None,
    layer: str | None = "log1p_cpm",
    # ordering
    sort_genes: bool = True,
    sort_samples: Literal["mut_first", "burden", "none"] = "mut_first",
    drop_all_wt: bool = True,
    max_samples: int | None = None,
    # group blocks
    groupby: str | None = None,
    group_order: Sequence[str] | None = None,
    group_blocks: bool = True,
    within_group_sort: Literal["mut_first", "burden", "none"] = "mut_first",
    drop_uncalled: bool = True,
    # styling
    show_sample_labels: bool = False,
    mut_color: str = "#222222",
    wt_color: str = "#FFFFFF",
    na_color: str = "#A9BCD3",
    grid_color: str = "0.85",
    expr_cmap: str = "viridis",
    expr_vmin: float | None = None,
    expr_vmax: float | None = None,
    expr_zscore: bool = False,
    cell_size: float | None = None,     # inches per sample (auto if None)
    row_height: float = 0.35,
    expr_row_height: float = 0.25,
    top_annotation_height: float = 0.35,
    title: str | None = None,
    figsize: tuple[float, float] | None = None,  # NEW: override auto size
    fontsize: float = 10.0,                      # NEW: base font size
    # output safety
    save_dpi: int | None = None,        # auto-reduced if needed
    max_pixels: int = 60000,            # keep < 2^16 per dimension
    save: str | Path | None = None,
    show: bool = True,
    return_data: bool = False,
):
    """
    Oncoprint from mutation columns of ``adata.obs``, with optional expression tracks.

    Parameters
    ----------
    mut_cols
        Columns with 1 (mutated), 0 (sequenced and wild type) or a missing value (not called).
        Missing calls get their own color and are never counted as wild type.
    expr_genes, layer, expr_zscore
        Genes drawn as a heatmap below the mutations, and the layer they come from. Z-scores are
        computed over the samples shown.
    drop_all_wt
        Leave out samples with at least one call and no mutation in `mut_cols`.
    drop_uncalled
        Leave out samples without any call.
    groupby, group_order, group_blocks
        Draw samples in blocks. Samples without a group, or whose group is not in `group_order`,
        are left out.
    sort_samples, within_group_sort
        ``"mut_first"``, ``"burden"`` (number of mutated genes) or ``"none"``; the second applies
        inside group blocks.
    return_data
        Also return the plotted values.

    Returns
    -------
    ``(fig, ax)``, or ``(fig, ax, data)`` with ``return_data=True``. ``data`` holds the tables
    ``"mutations"`` and ``"expression"`` in plotting order, ``"groups"``, and ``"frequency"``
    (mutated and called samples per gene, overall and per group).

    Notes
    -----
    The bars show mutated / called samples. They are computed before `drop_all_wt`,
    `drop_uncalled` and `max_samples` remove any sample, so they do not depend on those options.
    With `groupby`, they describe the groups shown: samples without a group, or not in `group_order`, do not count.
    """
    for name, value in (("sort_samples", sort_samples), ("within_group_sort", within_group_sort)):
        if value not in ("mut_first", "burden", "none"):
            raise ValueError(f"{name} must be 'mut_first', 'burden' or 'none', not {value!r}")
    set_style()

    # --- NEW: global font control for this figure ---
    fontsize = float(fontsize)

    mut = _mutation_calls(adata, mut_cols)  # samples x genes: 1, 0 or NaN
    if not mut.index.is_unique:
        raise ValueError("adata.obs_names must be unique")

    groups = None
    if groupby is not None:
        if groupby not in adata.obs.columns:
            raise KeyError(f"groupby='{groupby}' not found in adata.obs")
        groups = _group_labels(adata.obs[groupby])
        groups.index = mut.index
        ok = groups.notna()
        if group_order is not None:
            ok &= groups.isin([str(x) for x in group_order])
        if not ok.all():
            info(f"Oncoprint: left out {int((~ok).sum())} samples without a {groupby!r} group to show.")
            mut, groups = mut.loc[ok.to_numpy()], groups.loc[ok.to_numpy()]
    if mut.empty:
        raise ValueError("No samples to show.")

    # frequencies use every sample with a call, before any sample is left out of the drawing
    frequency = _frequency_table(mut, groups)
    overall = frequency[frequency["group"].eq("all").to_numpy()].head(mut.shape[1]).set_index("gene")
    if sort_genes:
        gene_order = overall["frequency"].sort_values(ascending=False, kind="stable", na_position="last").index.tolist()
        mut = mut[gene_order]
    else:
        gene_order = list(mut.columns)
    overall = overall.loc[gene_order]

    called, mutated = mut.notna().any(axis=1), mut.sum(axis=1) > 0
    n_uncalled = int((~called).sum())
    keep = pd.Series(True, index=mut.index)
    if drop_uncalled:
        keep &= called
        if n_uncalled:
            info(f"Oncoprint: left out {n_uncalled} samples without mutation calls.")
    if drop_all_wt:
        keep &= mutated | ~called
    if not keep.any():
        raise ValueError("No samples left to draw: none has a mutation in mut_cols. Try drop_all_wt=False.")
    mut = mut.loc[keep]

    # sample cap
    if max_samples is not None and mut.shape[0] > int(max_samples):
        mut = mut.iloc[: int(max_samples)].copy()
        warn(f"Truncated to first max_samples={max_samples} samples for plotting.")
    if groups is not None:
        groups = groups.loc[mut.index]

    # sample ordering (B) + group blocks (A)
    if groups is not None and group_blocks:
        # keep groups contiguous, sort inside each block
        mut, groups = _apply_group_contiguity(
            mut,
            groups,
            group_order=group_order,
            within_group_sort=within_group_sort,
        )
    else:
        if sort_samples == "none":
            pass
        elif sort_samples == "burden":
            burden = mut.sum(axis=1).sort_values(ascending=False)
            mut = mut.loc[burden.index]
            if groups is not None:
                groups = groups.loc[mut.index]
        elif sort_samples == "mut_first":
            idx = _sort_samples_mutation_first(mut, gene_order=gene_order)
            mut = mut.loc[idx]
            if groups is not None:
                groups = groups.loc[mut.index]
        else:
            raise ValueError("sort_samples must be 'mut_first', 'burden', or 'none'.")

    # expression tracks (optional)
    expr_df = None
    if expr_genes is not None and len(expr_genes) > 0:
        expr_df = _get_expr_matrix(adata, expr_genes, layer=layer).loc[mut.index]
        if expr_zscore:
            arr = expr_df.to_numpy(dtype=float)
            mu = np.nanmean(arr, axis=0, keepdims=True)
            sd = np.nanstd(arr, axis=0, keepdims=True)
            sd[sd == 0] = 1.0
            expr_df = pd.DataFrame((arr - mu) / sd, index=expr_df.index, columns=expr_df.columns)

    n_samples = mut.shape[0]
    n_genes = mut.shape[1]
    n_expr = 0 if expr_df is None else expr_df.shape[1]

    # auto cell size to avoid gigantic images (D)
    if cell_size is None:
        # target a manageable width in inches even for big n
        # (still readable, but prevents exploding pixel sizes)
        cell_size = float(np.clip(18.0 / max(n_samples, 1), 0.02, 0.22))


    # figure size (auto unless figsize provided)
    width = max(6.0, cell_size * n_samples + 2.8)
    height = (
        (top_annotation_height if groups is not None else 0.0)
        + row_height * n_genes
        + (0.35 if n_expr > 0 else 0.0)
        + expr_row_height * n_expr
        + 1.2
    )

    if figsize is not None:
        width, height = map(float, figsize)

    with mpl.rc_context({"font.size": fontsize}):
        fig = plt.figure(figsize=(width, height), constrained_layout=False)

        # apply base fontsize to this figure (matplotlib uses rcParams at draw time)
        fig.rcParams = {}  # optional safeguard; no-op in most mpl versions
        plt.rcParams.update({"font.size": fontsize})

    heights = []
    if groups is not None:
        heights.append(top_annotation_height)
    heights.append(row_height * n_genes)
    if n_expr > 0:
        heights.append(expr_row_height * n_expr + 0.35)

    gs = GridSpec(
        nrows=len(heights),
        ncols=2,
        figure=fig,
        width_ratios=[1.0, 0.10],
        height_ratios=heights,
        hspace=0.15,
        wspace=0.08,
    )

    row_i = 0

    # --- top group strip + separators (A) ---
    ax_top = None
    group_boundaries = []
    if groups is not None:
        ax_top = fig.add_subplot(gs[row_i, 0])
        row_i += 1

        cats = list(pd.Categorical(groups).categories)
        cmap = mpl.colormaps.get_cmap("tab20" if len(cats) <= 20 else "hsv")
        cols = [mpl.colors.to_hex(cmap(i / max(1, len(cats) - 1))) for i in range(len(cats))]
        m = {str(c): cols[i] for i, c in enumerate(cats)}

        g_list = groups.astype(str).tolist()
        for i, g in enumerate(g_list):
            ax_top.add_patch(mpl.patches.Rectangle((i, 0), 1, 1, facecolor=m.get(g, "#cccccc"), edgecolor="none"))

        # group boundaries for separators
        for i in range(1, len(g_list)):
            if g_list[i] != g_list[i - 1]:
                group_boundaries.append(i)

        ax_top.set_xlim(0, n_samples)
        ax_top.set_ylim(0, 1)
        ax_top.set_xticks([])
        ax_top.set_yticks([])
        for spn in ax_top.spines.values():
            spn.set_visible(False)

        # legend
        handles = [mpl.patches.Patch(color=m[str(c)], label=str(c)) for c in cats]

        ax_top.legend(
            handles=handles,
            title=groupby,
            bbox_to_anchor=(1.22, 0.0),
            loc="lower left",
            frameon=False,
            borderaxespad=0.0,
            fontsize=max(7.0, fontsize * 0.85),
            title_fontsize=max(8.0, fontsize * 0.90),
        )

    # --- mutation panel ---
    ax = fig.add_subplot(gs[row_i, 0])
    row_i += 1

    ax.set_facecolor(wt_color)

    A = mut.to_numpy(dtype=float).T  # genes x samples
    for gi in range(n_genes):
        y = n_genes - 1 - gi  # top gene at top
        for cells, color in ((A[gi] == 1, mut_color), (np.isnan(A[gi]), na_color)):
            edges = np.flatnonzero(np.diff(np.r_[0, cells.astype(int), 0]))  # starts and ends of runs
            if edges.size:
                runs = list(zip(edges[::2], edges[1::2] - edges[::2]))
                ax.broken_barh(runs, (y, 1), facecolors=color, edgecolor="none", rasterized=True)

    # grid
    ax.set_xlim(0, n_samples)
    ax.set_ylim(0, n_genes)
    ax.grid(False)
    # Lines between samples only when a cell is wide enough; on large cohorts they would tint the
    # wild-type cells and hide the difference from samples that were not called.
    if width * 0.55 * 72 / n_samples >= 3:
        ax.set_xticks(np.arange(0, n_samples + 1, 1), minor=True)
    ax.set_yticks(np.arange(0, n_genes + 1, 1), minor=True)

    ax.tick_params(axis="y", labelsize=max(7.0, fontsize * 0.85))
    ax.tick_params(axis="x", labelsize=max(7.0, fontsize * 0.75))

    ax.grid(which="minor", color=grid_color, linewidth=0.6)
    ax.tick_params(which="minor", bottom=False, left=False)

    # separators between group blocks
    for b in group_boundaries:
        ax.axvline(b, color="0.5", lw=1.2, alpha=0.8)

    # labels
    ax.set_yticks(np.arange(n_genes) + 0.5)
    ax.set_yticklabels(list(reversed(mut.columns.astype(str).tolist())))
    ax.set_xticks(np.arange(n_samples) + 0.5)

    ax.set_xticklabels(
        mut.index.astype(str).tolist(),
        rotation=90,
        fontsize=max(6.0, fontsize * 0.70),
    )
    if not show_sample_labels:
        ax.set_xticklabels([])
    ax.tick_params(axis="x", length=0)
    ax.tick_params(axis="y", length=0)

    has_uncalled = bool(mut.isna().any(axis=None))
    if expr_df is None:
        ax.set_xlabel(f"Samples (n={n_samples})", loc="right" if has_uncalled else "center")
    ax.set_ylabel("Mutations")
    (ax if ax_top is None else ax_top).set_title(title or "Oncoprint", pad=8, fontsize=max(10.0, fontsize * 1.15))

    # side bar: frequency
    ax_bar = fig.add_subplot(gs[(0 if ax_top is None else 1), 1])
    freq = overall["frequency"].to_numpy(dtype=float)[::-1]
    ax_bar.barh(np.arange(n_genes) + 0.5, np.nan_to_num(freq), height=0.85)
    for k, (f, n) in enumerate(zip(freq, overall["called"].to_numpy()[::-1])):
        label = f"{f:.0%} of {n}" if n else "no calls"
        ax_bar.annotate(
            label, (np.nan_to_num(f), k + 0.5), xytext=(3, 0), textcoords="offset points",
            va="center", fontsize=max(6.0, fontsize * 0.7), annotation_clip=False,
        )
    ax_bar.grid(False)
    ax_bar.set_ylim(0, n_genes)
    ax_bar.set_yticks([])
    ax_bar.set_xlabel("Freq")
    ax_bar.xaxis.set_label_position("top")
    ax_bar.xaxis.tick_top()

    ax_bar.set_xlabel("Freq", fontsize=max(8.0, fontsize * 0.85))
    ax_bar.tick_params(axis="x", labelsize=max(7.0, fontsize * 0.75))


    for spn in ["right", "bottom", "left"]:
        ax_bar.spines[spn].set_visible(False)

    # expression panel
    if expr_df is not None and n_expr > 0:
        ax_expr = fig.add_subplot(gs[row_i, 0])

        X = expr_df.to_numpy(dtype=float).T  # genes x samples
        vmin = float(np.nanmin(X)) if expr_vmin is None else float(expr_vmin)
        vmax = float(np.nanmax(X)) if expr_vmax is None else float(expr_vmax)

        im = ax_expr.imshow(
            X,
            aspect="auto",
            interpolation="nearest",
            cmap=expr_cmap,
            vmin=vmin,
            vmax=vmax,
        )
        for b in group_boundaries:
            ax_expr.axvline(b - 0.5, color="0.5", lw=1.2, alpha=0.8)

        ax_expr.grid(False)
        ax_expr.set_yticks(np.arange(n_expr))
        ax_expr.set_yticklabels(expr_df.columns.astype(str).tolist(), fontsize=max(7.0, fontsize * 0.85))
        ax_expr.set_xticks([])
        ax_expr.set_xlabel(f"Samples (n={n_samples})", loc="right" if has_uncalled else "center")
        ax_expr.tick_params(axis="y", length=0)

        # compact colorbar
        cax = fig.add_axes([0.92, 0.12, 0.015, 0.16])
        cb = fig.colorbar(im, cax=cax)
        cb.set_label(("Z-score" if expr_zscore else "Expression"), rotation=90, fontsize=max(8.0, fontsize * 0.85))
        cb.ax.tick_params(labelsize=max(7.0, fontsize * 0.75))

    fig.subplots_adjust(left=0.26, right=0.86, top=0.90, bottom=0.12)

    if has_uncalled:
        states = [("Mutated", mut_color), ("Wild type", wt_color), ("Not called", na_color)]
        fig.legend(
            handles=[mpl.patches.Patch(facecolor=c, edgecolor="0.6", label=s) for s, c in states],
            loc="upper left", bbox_to_anchor=(0.25, 0.095), ncol=3, frameon=False, fontsize=max(7.0, fontsize * 0.8),
        )

    # ---- SAFE SAVE (D): avoid matplotlib 2^16 px limit ----
    if save is not None:
        # estimate current dpi
        current_dpi = int(mpl.rcParams.get("savefig.dpi", mpl.rcParams.get("figure.dpi", 150)))
        dpi_use = current_dpi if save_dpi is None else int(save_dpi)

        # enforce pixel limits
        px_w = int(width * dpi_use)
        px_h = int(height * dpi_use)
        if px_w > int(max_pixels) or px_h > int(max_pixels):
            dpi_w = int(max(20, max_pixels // max(width, 1e-6)))
            dpi_h = int(max(20, max_pixels // max(height, 1e-6)))
            dpi_use = int(max(20, min(dpi_use, dpi_w, dpi_h)))
            warn(f"Reducing save DPI to {dpi_use} to avoid huge image ({px_w}x{px_h}px).")

        # save directly with dpi override
        save = Path(save)
        save.parent.mkdir(parents=True, exist_ok=True)
        _savefig(fig, save, dpi=dpi_use)

    if show:
        plt.show()

    if return_data:
        return fig, ax, {"mutations": mut, "expression": expr_df, "groups": groups, "frequency": frequency}
    return fig, ax
