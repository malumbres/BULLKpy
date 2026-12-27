"""Exchange data with R: export counts for DESeq2/edgeR/limma and read their result tables."""
from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path
from typing import Literal, Mapping

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from .logging import info, warn

_NA = "__NA__"  # missing values in the exported tables; "NA" can be a real label

_LOADER = '''# Written by bullkpy.io.to_r. Loads the exported data into R.
#
#   source("path/to/this/folder/load_into_r.R", chdir = TRUE)
#
# Creates counts (genes x samples), col_data and row_data and, for the packages that are installed, se
# (SummarizedExperiment), dge (edgeR) and, if a design was given, dds (DESeq2).
suppressPackageStartupMessages(library(Matrix))

.read_table <- function(file, names, spec) {
  # File positions are used, not column names, so that R does not rename anything.
  x <- read.csv(file, header = FALSE, skip = 1, colClasses = "character", na.strings = "@NA@",
                quote = "\\"", comment.char = "", strip.white = FALSE, encoding = "UTF-8")
  stopifnot(identical(x[[1]], names), ncol(x) == length(spec) + 1)
  out <- data.frame(row.names = names)
  for (i in seq_along(spec)) {
    s <- spec[[i]]
    v <- x[[i + 1]]
    out[[s$name]] <- switch(s$type,
      factor = factor(v, levels = s$levels),
      numeric = as.numeric(v),
      integer = as.integer(v),
      logical = as.logical(v),
      v)
  }
  out
}
.read_names <- function(file) readLines(file, encoding = "UTF-8", warn = FALSE)

genes <- .read_names("genes.txt")
samples <- .read_names("samples.txt")
counts <- as(readMM(gzfile("counts.mtx.gz")), "CsparseMatrix")
dimnames(counts) <- list(genes, samples)
stopifnot(identical(dim(counts), c(@N_GENES@L, @N_SAMPLES@L)), sum(counts) == @TOTAL@)

col_data <- .read_table("col_data.csv", samples, list(@COL_SPEC@))
row_data <- .read_table("row_data.csv", genes, list(@ROW_SPEC@))

.dense <- as.matrix(counts)
storage.mode(.dense) <- "integer"
if (requireNamespace("SummarizedExperiment", quietly = TRUE)) {
  se <- SummarizedExperiment::SummarizedExperiment(list(counts = .dense), colData = S4Vectors::DataFrame(col_data, check.names = FALSE),
                                                   rowData = S4Vectors::DataFrame(row_data, check.names = FALSE))
}
if (requireNamespace("edgeR", quietly = TRUE)) dge <- edgeR::DGEList(counts = .dense)  # sample data stay in col_data
@DESIGN@'''


def _r_str(x: str) -> str:
    return json.dumps(str(x), ensure_ascii=False)


def _check_names(names: pd.Index, what: str) -> list[str]:
    out = [str(x) for x in names]
    dup = pd.Index(out)[pd.Index(out).duplicated()].unique()
    if len(dup):
        raise ValueError(f"{what} names must be unique; {len(dup)} are repeated, e.g. {dup[:3].tolist()}")
    bad = [x for x in out if x == "" or x != x.strip() or any(c in x for c in "\n\r\t\0")]
    if _NA in out:
        raise ValueError(f"{what} name {_NA!r} is reserved: it marks missing values in the export")
    if bad:
        raise ValueError(f"{what} names cannot be empty or contain tabs, line breaks or surrounding spaces: {bad[:3]}")
    return out


def _column(s: pd.Series, *, in_design: bool, reference: str | None) -> tuple[pd.Series, dict]:
    """A column as text, and what R should make of it."""
    name = str(s.name)
    missing = s.isna()
    spec: dict = {"name": name}
    if isinstance(s.dtype, pd.CategoricalDtype) or (in_design and not pd.api.types.is_numeric_dtype(s)):
        cat = s if isinstance(s.dtype, pd.CategoricalDtype) else s.astype("string").astype("category")
        levels = [str(x) for x in cat.cat.categories]
        text = s.astype(object).where(~missing, None).map(lambda v: None if v is None else str(v))
        if in_design:  # an unused level would make the design matrix rank deficient
            used = set(text.dropna())
            levels = [x for x in levels if x in used]
        if reference is not None:
            if reference not in levels:
                raise ValueError(f"reference {reference!r} is not a level of {name!r}: {levels}")
            levels = [reference, *(x for x in levels if x != reference)]
        spec.update(type="factor", levels=levels)
    elif reference is not None:
        raise ValueError(f"references: {name!r} is numeric; convert it to a category first")
    elif pd.api.types.is_bool_dtype(s):
        spec["type"] = "logical"
        text = s.astype(object).map(lambda v: None if pd.isna(v) else ("TRUE" if v else "FALSE"))
    elif pd.api.types.is_numeric_dtype(s):
        v = s.dropna()
        small = pd.api.types.is_integer_dtype(s) and (len(v) == 0 or int(v.abs().max()) < 2**31)
        spec["type"] = "integer" if small else "numeric"
        text = s.astype(object).map(lambda v: None if pd.isna(v) else (str(int(v)) if small else repr(float(v))))
    else:
        spec["type"] = "character"
        text = s.astype(object).where(~missing, None).map(lambda v: None if v is None else str(v))
    if (text == _NA).any() or _NA in spec.get("levels", []):
        raise ValueError(f"Column {name!r} contains the text {_NA!r}, which marks missing values in the export")
    return text.where(~missing, _NA), spec


def _text_table(df: pd.DataFrame, names: list[str], design_vars=(), references=None) -> tuple[pd.DataFrame, list[dict]]:
    """The table as text, with one specification per column."""
    references = references or {}
    if df.columns.astype(str).duplicated().any():
        raise ValueError(f"Column names must be unique: {df.columns[df.columns.astype(str).duplicated()].tolist()}")
    cols, spec = [], []
    for c in df.columns:
        text, s = _column(df[c], in_design=str(c) in design_vars, reference=references.get(str(c)))
        cols.append(text.to_numpy(dtype=object))
        spec.append(s)
    out = pd.DataFrame(dict(enumerate([names, *cols])))
    out.columns = ["name", *(s["name"] for s in spec)]
    return out, spec


def _r_spec(spec: list[dict]) -> str:
    items = []
    for s in spec:
        levels = f", levels = c({', '.join(map(_r_str, s['levels']))})" if s.get("levels") else ", levels = character(0)"
        items.append(f"list(name = {_r_str(s['name'])}, type = {_r_str(s['type'])}{levels if s['type'] == 'factor' else ''})")
    return ",\n  ".join(items)


def to_r(
    adata: ad.AnnData,
    outdir: str | Path,
    *,
    layer: str = "counts",
    design: str | None = None,
    references: Mapping[str, str] | None = None,
    overwrite: bool = False,
) -> Path:
    """
    Export counts and annotations for DESeq2, edgeR or limma in R.

    Writes a folder with the counts as a compressed MatrixMarket file (genes x samples), gene and sample names,
    `.obs` and `.var` as tables, a JSON manifest (checksums, column types, factor levels, design) and
    ``load_into_r.R``, which rebuilds everything in R with the same names, types and factor levels::

        source("export/load_into_r.R", chdir = TRUE)
        dds <- DESeq2::DESeq(dds)

    Parameters
    ----------
    adata
        AnnData with raw integer counts in `layer`.
    outdir
        Folder to write. It must be new or empty, unless ``overwrite=True``.
    layer
        Layer with raw counts.
    design
        R model formula with columns of `.obs`, e.g. ``"~ batch + type"``. The script then also builds the
        ``DESeqDataSet``. These columns must be complete; text columns become factors and unused levels are dropped.
    references
        Reference (first) level of factors, e.g. ``{"type": "normal"}``.
    overwrite
        Replace the files of a previous export.

    Returns
    -------
    pathlib.Path
        The folder.

    See Also
    --------
    bullkpy.io.read_r_results : bring the results back.
    """
    from formulaic import Formula

    if layer not in adata.layers:
        raise KeyError(f"layer={layer!r} not found in adata.layers")
    genes, samples = _check_names(adata.var_names, "Gene"), _check_names(adata.obs_names, "Sample")

    m = sp.csr_matrix(adata.layers[layer])
    if not np.isfinite(m.data).all() or (m.data < 0).any() or (m.data != np.round(m.data)).any():
        raise ValueError(f"adata.layers[{layer!r}] must hold raw counts: whole numbers, none negative or missing")
    if m.nnz and m.data.max() > 2**31 - 1:
        raise ValueError(f"adata.layers[{layer!r}] has counts above {2**31 - 1}, the largest integer in R")
    m = m.astype(np.int64)
    m.eliminate_zeros()

    references = {str(k): str(v) for k, v in (references or {}).items()}
    design_vars: list[str] = []
    if design is not None:
        if "~" not in design or design.split("~")[0].strip():
            raise ValueError("design must be a one-sided formula such as '~ batch + type'")
        design_vars = sorted(str(v) for v in Formula(design.split("~", 1)[1]).required_variables)
    columns = set(map(str, adata.obs.columns))
    unknown = [c for c in [*design_vars, *references] if c not in columns]
    if unknown:
        raise KeyError(f"Not found in adata.obs: {sorted(set(unknown))}")
    for c in design_vars:
        n_missing = int(adata.obs[c].isna().sum())
        if n_missing:
            raise ValueError(f"{c!r} is in the design and is missing for {n_missing} samples; drop them first")

    col_table, col_spec = _text_table(adata.obs, samples, design_vars, references)
    row_table, row_spec = _text_table(adata.var, genes)

    # Everything has been checked; only now touch the disk
    outdir = Path(outdir)
    if outdir.exists() and any(outdir.iterdir()) and not overwrite:
        raise FileExistsError(f"{outdir} is not empty; use another folder or overwrite=True")
    outdir.mkdir(parents=True, exist_ok=True)

    for name, table in (("col_data.csv", col_table), ("row_data.csv", row_table)):
        table.to_csv(outdir / name, index=False, quoting=1, encoding="utf-8", lineterminator="\n")
    for name, values in (("genes.txt", genes), ("samples.txt", samples)):
        (outdir / name).write_text("\n".join(values) + "\n", encoding="utf-8", newline="\n")
    # mtime=0 keeps the checksum of identical data identical
    with open(outdir / "counts.mtx.gz", "wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as fh:
        scipy.io.mmwrite(fh, m.T.tocoo(), field="integer", symmetry="general")

    dds = ""
    if design is not None:
        dds = (
            'if (requireNamespace("DESeq2", quietly = TRUE)) {\n'
            f"  dds <- DESeq2::DESeqDataSetFromMatrix(.dense, col_data, design = {design.strip()})\n}}\n"
        )
    script = _LOADER
    for key, value in {
        "@NA@": _NA,
        "@N_GENES@": str(len(genes)),
        "@N_SAMPLES@": str(len(samples)),
        "@TOTAL@": str(int(m.sum())),
        "@COL_SPEC@": _r_spec(col_spec),
        "@ROW_SPEC@": _r_spec(row_spec),
        "@DESIGN@": dds,
    }.items():
        script = script.replace(key, value)
    (outdir / "load_into_r.R").write_text(script, encoding="utf-8", newline="\n")

    from . import __version__

    files = ["counts.mtx.gz", "genes.txt", "samples.txt", "col_data.csv", "row_data.csv", "load_into_r.R"]
    manifest = {
        "bullkpy_version": __version__,
        "n_genes": len(genes),
        "n_samples": len(samples),
        "total_counts": int(m.sum()),
        "layer": layer,
        "design": design,
        "references": references,
        "missing_value": _NA,
        "col_data": col_spec,
        "row_data": row_spec,
        "sha256": {f: hashlib.sha256((outdir / f).read_bytes()).hexdigest() for f in files},
    }
    (outdir / "manifest.json").write_text(json.dumps(manifest, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    info(f"Exported {len(samples)} samples x {len(genes)} genes to {outdir}; in R: source('load_into_r.R', chdir = TRUE)")
    return outdir


# engine -> canonical column -> R column; "optional" columns may be absent
_ENGINES = {
    "deseq2": {"log2FC": "log2FoldChange", "se_log2": "lfcSE", "stat": "stat", "pval": "pvalue", "qval": "padj", "mean_norm": "baseMean"},
    "edger": {"log2FC": "logFC", "pval": "PValue", "qval": "FDR", "mean_norm": "logCPM"},
    "limma": {"log2FC": "logFC", "stat": "t", "pval": "P.Value", "qval": "adj.P.Val", "mean_norm": "AveExpr"},
}


def read_r_results(
    adata: ad.AnnData,
    path: str | Path,
    *,
    engine: Literal["deseq2", "edger", "limma"],
    contrast: tuple[str, str, str],
    design: str | None = None,
    sep: str | None = None,
    key_added: str = "de",
) -> pd.DataFrame:
    """
    Read a differential-expression table made in R into the columns used by :func:`bullkpy.tl.de`.

    Accepts tables saved with ``write.csv`` from ``DESeq2::results``, ``edgeR::topTags(..., n = Inf)$table`` or
    ``limma::topTable(..., number = Inf)``, with gene names as row names. The result works with the plotting and
    enrichment functions like any other.

    Parameters
    ----------
    adata
        AnnData the table belongs to; every gene in the table must be in `var_names`.
    path
        CSV or tab-separated file.
    engine
        ``"deseq2"``, ``"edger"`` or ``"limma"``.
    contrast
        ``(column, group, reference)``. Positive ``log2FC`` must mean higher in `group`. The file does not record this, so the
        direction is compared with the expression values in `adata` and a warning appears if it looks reversed.
    design
        Model formula used in R, kept as a record.
    sep
        Column separator; by default a tab for ``.tsv`` and ``.txt`` files and a comma for others.
    key_added
        The table is stored in ``adata.uns[key_added][f"{column}_{group}_vs_{reference}_{engine}_R"]``.

    Returns
    -------
    pd.DataFrame
        Columns ``gene, log2FC, se_log2, stat, pval, qval, mean_norm``, then any other columns of the file (with ``_R``
        added if the name is already used). edgeR and limma do not report a standard error, so
        ``se_log2`` is missing. For edgeR, ``stat`` is the signed square root of F or LR. ``mean_norm`` is the mean of normalized
        counts for DESeq2, and counts per million (``2**logCPM`` or ``2**AveExpr``) for edgeR and limma.
    """
    if engine not in _ENGINES:
        raise ValueError(f"engine must be one of {sorted(_ENGINES)}, not {engine!r}")
    var, group, reference = (str(x) for x in contrast)
    if var not in adata.obs:
        raise KeyError(f"{var!r} not found in adata.obs")
    labels = adata.obs[var].astype("string")
    absent = [x for x in (group, reference) if not (labels == x).any()]
    if absent or group == reference:
        raise ValueError(f"contrast needs two different levels of {var!r}; not found: {absent}")

    path = Path(path)
    sep = sep or ("\t" if any(s in (".tsv", ".txt") for s in path.suffixes) else ",")
    # Only empty fields and NA are missing: a gene can be called "nan" or "null"
    raw = pd.read_csv(path, sep=sep, index_col=0, keep_default_na=False, dtype=str)
    raw.index = raw.index.astype(str)

    names = _ENGINES[engine]
    lacking = [c for k, c in names.items() if c not in raw.columns and not (engine == "deseq2" and k == "stat")]
    if lacking:
        raise ValueError(f"{path.name} does not look like {engine} results: missing columns {lacking}; found {raw.columns.tolist()}")
    if raw.index.has_duplicates:
        raise ValueError(f"{path.name} has repeated gene names, e.g. {raw.index[raw.index.duplicated()][:3].tolist()}")
    unknown = raw.index.difference(adata.var_names.astype(str))
    if len(unknown):
        raise ValueError(f"{len(unknown)} genes of {path.name} are not in adata.var_names, e.g. {unknown[:3].tolist()}")

    def number(c: str) -> np.ndarray:
        return pd.to_numeric(raw[c].where(~raw[c].isin(["NA", "", "NaN"]))).to_numpy(float)

    res = pd.DataFrame({"gene": raw.index})
    for k in ("log2FC", "se_log2", "stat", "pval", "qval", "mean_norm"):
        res[k] = number(names[k]) if k in names and names[k] in raw.columns else np.nan
    if engine == "edger":
        test = next((c for c in ("F", "LR") if c in raw.columns), None)
        if test:
            res["stat"] = np.sign(res["log2FC"]) * np.sqrt(np.clip(number(test), 0, None))
    if engine != "deseq2":
        res["mean_norm"] = 2 ** res["mean_norm"]
    extra = [c for c in raw.columns if c not in names.values()]
    for c in extra:  # engine-specific columns (F, LR, B, gene annotation) stay after the common ones
        text = raw[c].mask(raw[c].isin(["NA", "", "NaN"]))
        as_number = pd.to_numeric(text, errors="coerce")
        name = f"{c}_R" if c in res.columns else c  # e.g. an annotation column called "gene"
        res[name] = (as_number if as_number.notna().sum() == text.notna().sum() else raw[c].mask(raw[c].isin(["NA", ""]))).to_numpy()
    if extra:
        info(f"{path.name}: kept additional columns {extra}")
    if res["stat"].isna().all():
        warn(f"{path.name} has no test statistic; ranking genes for enrichment will need score_col='log2FC'")

    _check_direction(adata, res, labels, group, reference)

    key = f"{var}_{group}_vs_{reference}_{engine}_R"
    adata.uns.setdefault(key_added, {})[key] = {
        "method": f"{engine}_R",
        "groupby": var,
        "group": group,
        "reference": reference,
        "design": design or "",
        "file": path.name,
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "results": res,
    }
    info(f"Read {len(res)} of {adata.n_vars} genes ({engine}) into adata.uns[{key_added!r}][{key!r}]")
    return res


def _check_direction(adata, res, labels, group, reference) -> None:
    """Warn when the signs of a table are opposite to the difference in the data."""
    layer = next((x for x in ("log1p_cpm", "counts") if x in adata.layers), None)
    top = res.dropna(subset=["log2FC", "pval"]).nsmallest(200, "pval")
    if layer is None or len(top) < 10:
        return
    X = adata.layers[layer][:, adata.var_names.get_indexer(top["gene"])]
    X = np.asarray(X.toarray() if sp.issparse(X) else X, dtype=float)
    if layer == "counts":
        total = np.asarray(adata.layers[layer].sum(axis=1)).ravel().astype(float)
        X = np.log1p(X / total[:, None] * 1e6)
    a, b = ((labels == x).fillna(False).to_numpy(bool) for x in (group, reference))
    same = np.sign(X[a].mean(0) - X[b].mean(0)) == np.sign(top["log2FC"].to_numpy())
    if same.mean() < 0.3:
        warn(
            f"Only {same.mean():.0%} of the {len(top)} top genes change in the direction of {group} vs {reference}: "
            "the contrast is probably reversed"
        )
