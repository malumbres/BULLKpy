from __future__ import annotations

from pathlib import Path
from typing import Literal, Sequence

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from ._style import set_style, _savefig, _apply_clustergrid_style

try:
    import seaborn as sns
except Exception:  # pragma: no cover
    sns = None

import anndata as ad
from .._genes import gene_indexer as _gene_indexer
from .._compat import group_labels as _group_labels
from .._matrix import get_matrix as _get_matrix



def corr_heatmap(
    adata: ad.AnnData,
    *,
    layer: str | None = "log1p_cpm",
    method: Literal["pearson", "spearman"] = "pearson",
    use: Literal["samples", "genes"] = "samples",
    groupby: str | None = None,
    groups: Sequence[str] | None = None,
    col_colors: str | Sequence[str] | None = None,
    cmap: str = "vlag",
    center: float = 0.0,
    vmin: float | None = None,
    vmax: float | None = None,
    figsize: tuple[float, float] | None = None,
    show_labels: bool = False,
    dendrogram: bool = True,
    # NEW:
    add_col_color_legend: bool = True,
    legend_title: str | None = None,
    legend_fontsize: float = 8,
    legend_title_fontsize: float = 9,
    legend_max_cols: int = 1,
    remove_cbar_label: bool = True,
    dendrogram_gap: float = 0.004,   # smaller = closer
    right_margin: float = 0.82,      # room for legend on right
    save: str | Path | None = None,
    show: bool = True, ax: plt.Axes | None = None,
):
    """
    Correlation heatmap for sample QC (or gene-gene if use="genes").

    Improvements:
      - removes vertical colorbar label (optional)
      - pulls left dendrogram closer to heatmap
      - adds legend for col_colors categories on the right
      - fixes cg undefined for dendrogram=False branch
    """
    set_style()
    if sns is None:
        raise ImportError("corr_heatmap requires seaborn. Please install seaborn.")

    import numpy as np
    import pandas as pd
    import matplotlib as mpl

    X = _get_matrix(adata, layer)

    # --- choose axis for correlation ---
    if use == "samples":
        data = X  # samples x genes
        names = adata.obs_names.astype(str).tolist()
        axis_name = "samples"
    else:
        data = X.T  # genes x samples
        names = adata.var_names.astype(str).tolist()
        axis_name = "genes"

    # --- optional subsetting/ordering by groupby (samples only) ---
    if use == "samples" and groupby is not None:
        if groupby not in adata.obs.columns:
            raise KeyError(f"groupby='{groupby}' not found in adata.obs")

        g = _group_labels(adata.obs[groupby])

        mask = np.ones(adata.n_obs, dtype=bool)
        if groups is not None:
            groups = [str(x) for x in groups]
            mask = g.isin(groups).to_numpy()

        data = data[mask, :]
        g = g[mask]
        names = adata.obs_names[mask].astype(str).tolist()

        if groups is None:
            cat_order = sorted(pd.unique(g.dropna()))
        else:
            cat_order = [x for x in groups if x in set(g)]

        order = np.argsort(pd.Categorical(g, categories=cat_order, ordered=True))
        data = data[order, :]
        names = [names[i] for i in order]
    else:
        g = None

    # --- correlation ---
    if method == "spearman":
        df = pd.DataFrame(data, index=names)
        corr = df.T.corr(method="spearman")
    else:
        corr = np.corrcoef(data)
        corr = pd.DataFrame(corr, index=names, columns=names)

    # --- col_colors mapping for samples + keep LUTs for legend ---
    col_colors_df = None
    legend_luts: dict[str, dict[str, tuple]] = {}

    if use == "samples" and col_colors is not None:
        if isinstance(col_colors, str):
            col_colors = [col_colors]

        obs_sub = adata.obs.loc[corr.index]
        ann = {}

        for key in col_colors:
            if key not in obs_sub.columns:
                raise KeyError(f"col_colors obs key '{key}' not found in adata.obs")

            vals = obs_sub[key].astype(str)
            cats = list(pd.Categorical(vals).categories)
            pal = sns.color_palette("tab20", n_colors=len(cats))
            lut = {str(cat): pal[i] for i, cat in enumerate(cats)}
            ann[key] = vals.map(lut)
            legend_luts[key] = lut

        col_colors_df = pd.DataFrame(ann, index=corr.index)

    # --- autosize ---
    if dendrogram and ax is not None:
        raise ValueError("ax= cannot be combined with dendrogram=True: a clustermap creates its own figure.")

    if figsize is None:
        n = corr.shape[0]
        w = min(max(6.0, 0.18 * n + 2.0), 18.0)
        h = min(max(6.0, 0.18 * n + 2.0), 18.0)
        figsize = (w, h)

    # --- plot ---
    if dendrogram:
        cbar_kws = {}
        if not remove_cbar_label:
            cbar_kws["label"] = f"{method} correlation ({axis_name})"

        cg = sns.clustermap(
            corr,
            cmap=cmap,
            center=center,
            vmin=vmin,
            vmax=vmax,
            row_cluster=True,
            col_cluster=True,
            xticklabels=show_labels,
            yticklabels=show_labels,
            figsize=figsize,
            col_colors=col_colors_df,
            cbar_kws=cbar_kws,
        )

        _apply_clustergrid_style(cg)

        # (a) remove vertical label (and any leftover)
        if remove_cbar_label and hasattr(cg, "cax") and cg.cax is not None:
            cg.cax.set_ylabel("")
            cg.cax.set_title("")

        # (a) tighten layout + make room for legend on the right
        cg.fig.subplots_adjust(right=right_margin)

        # (a) bring left dendrogram closer to heatmap
        # Move heatmap left so x0 touches dendrogram x1 + small gap
        try:
            row_pos = cg.ax_row_dendrogram.get_position()
            heat_pos = cg.ax_heatmap.get_position()

            new_heat_x0 = row_pos.x1 + float(dendrogram_gap)
            dx = new_heat_x0 - heat_pos.x0

            cg.ax_heatmap.set_position([heat_pos.x0 + dx, heat_pos.y0, heat_pos.width - dx, heat_pos.height])

            # keep top dendrogram and col_colors aligned with the heatmap
            if hasattr(cg, "ax_col_dendrogram") and cg.ax_col_dendrogram is not None:
                p = cg.ax_col_dendrogram.get_position()
                cg.ax_col_dendrogram.set_position([p.x0 + dx, p.y0, p.width - dx, p.height])
            if hasattr(cg, "ax_col_colors") and cg.ax_col_colors is not None:
                p = cg.ax_col_colors.get_position()
                cg.ax_col_colors.set_position([p.x0 + dx, p.y0, p.width - dx, p.height])

            # move colorbar too (if present), but keep it on the left area
            if hasattr(cg, "cax") and cg.cax is not None:
                p = cg.cax.get_position()
                cg.cax.set_position([p.x0, p.y0, p.width, p.height])
        except Exception:
            pass

        # (b) legend for cluster/groupby colors (col_colors)
        if add_col_color_legend and legend_luts:
            # make a dedicated right-side legend area
            # (use fig.legend so it sits outside axes cleanly)
            handles_all = []
            labels_all = []
            # If multiple keys, we prefix labels with "key: category"
            multi = len(legend_luts) > 1

            for key, lut in legend_luts.items():
                for cat, color in lut.items():
                    lab = f"{key}: {cat}" if multi else f"{cat}"
                    handles_all.append(mpl.patches.Patch(facecolor=color, edgecolor="none"))
                    labels_all.append(lab)

            cg.fig.legend(
                handles_all,
                labels_all,
                title=(legend_title or ("Annotations" if multi else (col_colors[0] if isinstance(col_colors, list) else str(col_colors)))),
                loc="upper left",
                bbox_to_anchor=(right_margin + 0.01, 0.98),
                frameon=False,
                fontsize=legend_fontsize,
                title_fontsize=legend_title_fontsize,
                ncol=int(max(1, legend_max_cols)),
                borderaxespad=0.0,
                handlelength=1.2,
                handletextpad=0.4,
                labelspacing=0.3,
            )

        # final
        cg.fig.tight_layout()
        if save is not None:
            _savefig(cg.fig, save)
        if show:
            plt.show()
        return cg

    # --- non-clustered heatmap ---
    else:
        if ax is None:
            fig, ax = plt.subplots(figsize=figsize)
        else:
            fig = ax.figure
        sns.heatmap(
            corr,
            cmap=cmap,
            center=center,
            vmin=vmin,
            vmax=vmax,
            square=True,
            xticklabels=show_labels,
            yticklabels=show_labels,
            cbar_kws={"label": ""} if remove_cbar_label else {"label": f"{method} correlation ({axis_name})"},
            ax=ax,
        )
        if remove_cbar_label:
            try:
                cbar = ax.collections[0].colorbar
                if cbar is not None:
                    cbar.set_label("")
            except Exception:
                pass

        ax.set_title("")  # avoid big title
        fig.tight_layout()
        if save is not None:
            _savefig(fig, save)
        if show:
            plt.show()
        return fig, ax



def _place_clustermap_colorbar(g, *, width_in: float = 0.16, gap_in: float = 0.18) -> None:
    """Put a clustermap's colour bar to the right of the heatmap *and* its row labels.

    The labels are measured after drawing, so long gene names never run under the bar. If the bar
    would fall outside the figure, the figure is widened and every axes is rescaled so that sizes in
    inches (heatmap, dendrograms, label fonts) stay exactly as they were.
    """
    fig = g.fig
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    fig_w, _ = fig.get_size_inches()

    right_edge = fig.transFigure.inverted().transform(g.ax_heatmap.get_tightbbox(renderer).get_points())[1, 0]
    hm = g.ax_heatmap.get_position()
    x0 = right_edge + gap_in / fig_w
    w = width_in / fig_w
    g.cax.set_position([x0, hm.y0 + 0.10 * hm.height, w, 0.55 * hm.height])

    # The bar's own tick labels count too; their width depends on the font size in use.
    bar_right = fig.transFigure.inverted().transform(g.cax.get_tightbbox(renderer).get_points())[1, 0]
    needed = max(x0 + w, bar_right) + 0.05 / fig_w  # in old figure fractions
    if needed > 1.0:
        scale = needed
        fig.set_size_inches(fig_w * scale, fig.get_size_inches()[1])
        for a in fig.axes:
            pos = a.get_position()
            a.set_position([pos.x0 / scale, pos.y0, pos.width / scale, pos.height])


def gene_panel_correlation_heatmap(
    adata,
    *,
    genes: Sequence[str],
    layer: str | None = "log1p_cpm",
    method: Literal["pearson", "spearman"] = "pearson",
    use_abs: bool = False,
    figsize: tuple[float, float] | None = None,
    cmap: str = "vlag",
    vmin: float | None = -1.0,
    vmax: float | None = 1.0,
    annotate: bool = False,
    annot_fontsize: float = 7.0,
    tick_fontsize: float = 8.0,
    title: str | None = None,
    cluster: bool = False,          # uses seaborn.clustermap if True
    dendrogram_ratio: float = 0.12, # only for cluster=True
    cbar_pos: tuple[float, float, float, float] | None = None,
    save: str | None = None,
    show: bool = True, ax: plt.Axes | None = None,
):
    """
    Pairwise correlation heatmap for a gene panel.

    With ``cluster=True`` the colour bar is placed automatically to the right of the row labels
    (the figure is widened if needed). Pass ``cbar_pos=(x, y, w, h)`` in figure fractions to set it yourself.

    Returns
    -------
    dfC : pd.DataFrame (gene x gene correlation)
    fig, ax_or_grid : matplotlib figure + axis (or seaborn ClusterGrid if cluster=True)
    """
    # --- expression matrix ---
    genes = [str(g) for g in genes if str(g) in adata.var_names]
    if len(genes) < 2:
        raise ValueError("Need at least 2 genes present in adata.var_names.")

    X = adata.layers[layer] if (layer is not None and layer in getattr(adata, "layers", {})) else adata.X
    gidx = _gene_indexer(adata, genes)
    M = X[:, gidx]
    M = M.toarray() if hasattr(M, "toarray") else np.asarray(M, dtype=float)

    # --- correlation ---
    if method == "spearman":
        Mr = np.apply_along_axis(lambda x: pd.Series(x).rank(method="average").to_numpy(), 0, M)
        C = np.corrcoef(Mr, rowvar=False)
    elif method == "pearson":
        C = np.corrcoef(M, rowvar=False)
    else:
        raise ValueError("method must be 'pearson' or 'spearman'.")

    C = np.nan_to_num(C, nan=0.0, posinf=0.0, neginf=0.0)
    if use_abs:
        C = np.abs(C)
        if vmin is None:
            vmin = 0.0
        if vmax is None:
            vmax = 1.0

    dfC = pd.DataFrame(C, index=genes, columns=genes)

    if cluster and ax is not None:
        raise ValueError("ax= cannot be combined with cluster=True: a clustermap creates its own figure.")

    # --- size ---
    if figsize is None:
        s = max(4.5, 0.28 * len(genes) + 2.0)
        figsize = (s, s)


    # --- clustered heatmap (optional) ---
    if cluster:
        # NB: do not import matplotlib.pyplot here -- a function-local import
        # would make `plt` local to the whole function and break the
        # non-clustered branch below with UnboundLocalError.
        try:
            import seaborn as sns
        except Exception as e:
            raise ImportError(f"cluster=True requires seaborn. ({e})")

        g = sns.clustermap(
            dfC,
            cmap=cmap,
            row_cluster=True,
            col_cluster=True,
            xticklabels=True,
            yticklabels=True,
            figsize=figsize,
            dendrogram_ratio=float(dendrogram_ratio),
            vmin=vmin,
            vmax=vmax,
        )

        # --- title ---
        if title is None:
            title = f"Gene–gene correlation ({method}{', abs' if use_abs else ''})"
        g.fig.suptitle(title, y=1.0, va="bottom")  # above the dendrogram, not over it

        # --- ticks ---
        for lab in g.ax_heatmap.get_xticklabels():
            lab.set_rotation(90)
            lab.set_fontsize(float(tick_fontsize))
        for lab in g.ax_heatmap.get_yticklabels():
            lab.set_fontsize(float(tick_fontsize))

        # --- spacing (leave room for labels + the cbar) ---
        # (do this BEFORE final cbar placement)
        g.fig.subplots_adjust(bottom=0.22)

        # IMPORTANT in seaborn 0.11.x:
        # Force layout to settle, THEN force the colorbar position at the end.
        if cbar_pos is None:
            _place_clustermap_colorbar(g)
        else:
            g.fig.canvas.draw()
            g.cax.set_position(cbar_pos)
        g.fig.canvas.draw()

        # if you want df in plotted order:
        row_order = [dfC.index[i] for i in g.dendrogram_row.reordered_ind]
        col_order = [dfC.columns[i] for i in g.dendrogram_col.reordered_ind]
        dfC_plot_order = dfC.loc[row_order, col_order]

        if save is not None:
            # NOTE: bbox_inches="tight" can override manual axis positions.
            # Use bbox_inches=None to preserve exact cbar_pos.
            _savefig(g.fig, save, dpi=300)
        if show:
            plt.show()

        return dfC_plot_order, g.fig, g

    # --- plain matplotlib heatmap ---
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure
    im = ax.imshow(dfC.to_numpy(), aspect="auto", vmin=vmin, vmax=vmax, cmap=cmap)

    ax.set_xticks(np.arange(len(genes)))
    ax.set_xticklabels(genes, rotation=90, fontsize=float(tick_fontsize))
    ax.set_yticks(np.arange(len(genes)))
    ax.set_yticklabels(genes, fontsize=float(tick_fontsize))

    if title is None:
        title = f"Gene–gene correlation ({method}{', abs' if use_abs else ''})"
    ax.set_title(title, pad=12)

    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label(f"{'| ' if use_abs else ''}{method} corr")

    if annotate and len(genes) <= 35:
        arr = dfC.to_numpy()
        for i in range(arr.shape[0]):
            for j in range(arr.shape[1]):
                ax.text(j, i, f"{arr[i, j]:.2f}", ha="center", va="center", fontsize=float(annot_fontsize))

    fig.tight_layout()

    if save is not None:
        _savefig(fig, save, dpi=300)
    if show:
        plt.show()

    return dfC, fig, ax