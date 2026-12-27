"""io + pp: loading, QC, normalisation, filtering, sanitising."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import bullkpy as bk


# --------------------------------------------------------------------- io
def test_read_counts_orientation(counts_file, counts_df):
    adata = bk.io.read_counts(counts_file, orientation="genes_by_samples")
    assert adata.n_obs == counts_df.shape[1]  # samples
    assert adata.n_vars == counts_df.shape[0]  # genes
    assert list(adata.obs_names) == list(counts_df.columns)
    assert list(adata.var_names) == list(counts_df.index)


def test_read_counts_rejects_bad_orientation(counts_file):
    with pytest.raises(ValueError, match="orientation"):
        bk.io.read_counts(counts_file, orientation="nonsense")


def test_add_metadata_merges_on_index(adata_raw):
    for col in ("Subtype", "Batch", "age", "OS_time"):
        assert col in adata_raw.obs.columns
    assert adata_raw.obs["Subtype"].notna().all()


def test_add_metadata_rejects_missing_index_col(adata_raw, metadata_file):
    with pytest.raises(ValueError, match="index_col"):
        bk.io.add_metadata(adata_raw, metadata_file, index_col="not_a_column")


def test_add_metadata_reads_excel(tmp_path, adata_raw, counts_df):
    """Excel input previously crashed: read_excel has no `low_memory` parameter."""
    meta = pd.DataFrame(
        {"sample_id": list(counts_df.columns), "grp": ["a", "b"] * (counts_df.shape[1] // 2)}
    )
    p = tmp_path / "meta.xlsx"
    meta.to_excel(p, index=False)

    bk.io.add_metadata(adata_raw, p, index_col="sample_id")
    assert "grp" in adata_raw.obs.columns


# --------------------------------------------------------------------- pp
def test_set_raw_counts_and_layers(adata):
    assert "counts" in adata.layers
    assert "cpm" in adata.layers
    assert "log1p_cpm" in adata.layers


def test_qc_metrics_adds_expected_columns(adata):
    for col in ("total_counts", "n_genes_detected", "pct_counts_mt", "pct_counts_ribo"):
        assert col in adata.obs.columns, f"{col} missing from adata.obs"


def test_qc_metrics_percentages_are_in_range(adata):
    for col in ("pct_counts_mt", "pct_counts_ribo"):
        v = adata.obs[col].to_numpy(dtype=float)
        assert np.nanmin(v) >= 0.0
        assert np.nanmax(v) <= 100.0


def test_qc_metrics_honours_compute_flags(adata_raw):
    """compute_pct_mt=False used to be ignored."""
    bk.pp.set_raw_counts(adata_raw)
    bk.pp.qc_metrics(adata_raw, compute_pct_mt=False, compute_pct_ribo=False)
    assert "pct_counts_mt" not in adata_raw.obs.columns
    assert "pct_counts_ribo" not in adata_raw.obs.columns
    assert "total_counts" in adata_raw.obs.columns


def test_normalize_cpm_rows_sum_to_1e6(adata):
    cpm = np.asarray(adata.layers["cpm"])
    assert np.allclose(cpm.sum(axis=1), 1e6, rtol=1e-6)


def test_log1p_is_log_of_cpm(adata):
    cpm = np.asarray(adata.layers["cpm"])
    assert np.allclose(np.asarray(adata.layers["log1p_cpm"]), np.log1p(cpm))


def test_highly_variable_genes(adata):
    bk.pp.highly_variable_genes(adata, n_top_genes=50, layer="log1p_cpm")
    assert "highly_variable" in adata.var.columns
    assert adata.var["highly_variable"].sum() == 50


def test_filter_genes_reduces_features(adata):
    out = bk.pp.filter_genes(adata.copy(), min_samples=2)
    assert out.n_vars <= adata.n_vars
    assert out.n_obs == adata.n_obs


def test_filter_samples_keeps_features(adata):
    out = bk.pp.filter_samples(adata.copy())
    assert out.n_vars == adata.n_vars


def test_batch_correct_combat_writes_layer(adata):
    a = adata.copy()
    bk.pp.batch_correct_combat(a, batch_key="Batch", layer="log1p_cpm")
    assert "combat" in a.layers
    assert np.asarray(a.layers["combat"]).shape == a.shape


def test_sanitize_metadata_takes_a_dataframe(adata):
    out = bk.pp.sanitize_metadata(adata.obs.copy(), verbose=False)
    assert isinstance(out, pd.DataFrame)
    assert len(out) == adata.n_obs


def test_obs_map_categories(adata):
    a = adata.copy()
    bk.pp.obs_map_categories(a, key="Subtype", mapping={"Basal": "B"}, key_added="Subtype2")
    assert "B" in set(a.obs["Subtype2"].astype(str))


def test_h5ad_safety_helpers_roundtrip(tmp_path, adata):
    a = adata.copy()
    bk.pp.make_obs_h5ad_safe_strict(a)
    bk.pp.make_var_h5ad_safe_strict(a)
    p = tmp_path / "out.h5ad"
    a.write_h5ad(p)
    assert p.exists() and p.stat().st_size > 0


# ------------------------------------------------- read_counts truncation guard
def test_read_counts_does_not_truncate_float_input(tmp_path):
    """A float matrix must never be silently cast to int.

    UCSC Xena distributes log2(count+1) matrices under a *_counts.tsv name;
    casting those to int64 turned 10.77 into 10 and 0.9999 into 0.
    """
    df = pd.DataFrame(
        [[10.7698, 10.7211], [3.5, 0.9999], [0.0, 15.25]],
        index=["G1", "G2", "G3"],
        columns=["S1", "S2"],
    )
    p = tmp_path / "log2.tsv"
    df.to_csv(p, sep="\t")

    adata = bk.io.read_counts(p, orientation="genes_by_samples")
    X = np.asarray(adata.X)

    assert not np.issubdtype(X.dtype, np.integer), "float input was cast to an integer dtype"
    assert np.allclose(X, df.to_numpy().T), "values changed while reading"


def test_read_counts_still_casts_genuine_counts(tmp_path):
    df = pd.DataFrame([[10, 7], [3, 1], [0, 15]], index=["G1", "G2", "G3"], columns=["S1", "S2"])
    p = tmp_path / "counts.tsv"
    df.to_csv(p, sep="\t")

    adata = bk.io.read_counts(p, orientation="genes_by_samples")
    assert np.issubdtype(np.asarray(adata.X).dtype, np.integer)


def test_read_counts_dtype_none_never_casts(tmp_path):
    df = pd.DataFrame([[1.5, 2.5]], index=["G1"], columns=["S1", "S2"])
    p = tmp_path / "f.tsv"
    df.to_csv(p, sep="\t")

    adata = bk.io.read_counts(p, orientation="genes_by_samples", dtype=None)
    assert np.allclose(np.asarray(adata.X).ravel(), [1.5, 2.5])


# ------------------------------------------------------- h5ad key sanitisation
def _adata_with_illegal_keys(adata):
    a = adata.copy()
    a.obs["GP4_MES/ECM"] = np.arange(a.n_obs, dtype=float)
    a.obs["GP1_Prolif/DNA_repair"] = np.arange(a.n_obs, dtype=float)
    a.var["source/db"] = "x"
    a.uns["gsea/hallmark"] = {"res/table": 1}
    a.obsm["X_pca/50"] = np.zeros((a.n_obs, 3))
    a.layers["cpm/raw"] = np.asarray(a.X, dtype=float)
    return a


def test_write_h5ad_fails_on_slash_keys(tmp_path, adata):
    """Baseline: this is the failure make_h5ad_safe exists to prevent.

    The exception type depends on the anndata version — newer releases raise
    ValueError("Forward slashes are not allowed in keys"), older ones surface
    the underlying h5py TypeError — so assert only that writing fails.
    """
    a = _adata_with_illegal_keys(adata)
    with pytest.raises((ValueError, TypeError)):
        a.write(tmp_path / "bad.h5ad", compression="gzip")


def test_make_h5ad_safe_allows_write(tmp_path, adata):
    a = _adata_with_illegal_keys(adata)
    n_obs_cols = a.obs.shape[1]

    bk.pp.make_h5ad_safe(a, verbose=False)
    p = tmp_path / "good.h5ad"
    a.write(p, compression="gzip")

    back = ad_read(p)
    assert back.n_obs == a.n_obs
    assert back.obs.shape[1] == n_obs_cols, "columns were lost, not renamed"
    assert not [c for c in back.obs.columns if "/" in c]
    assert "GP4_MES_ECM" in back.obs.columns


def test_make_h5ad_safe_reports_renames(adata):
    a = _adata_with_illegal_keys(adata)
    rep = bk.pp.make_h5ad_safe(a, verbose=False)
    assert rep["obs"]["GP4_MES/ECM"] == "GP4_MES_ECM"
    assert set(rep) >= {"obs", "var", "uns", "obsm", "layers"}


def test_make_h5ad_safe_preserves_values(adata):
    a = _adata_with_illegal_keys(adata)
    expected = a.obs["GP4_MES/ECM"].to_numpy(copy=True)
    bk.pp.make_h5ad_safe(a, verbose=False)
    assert np.allclose(a.obs["GP4_MES_ECM"].to_numpy(), expected)


def test_make_h5ad_safe_is_a_noop_when_clean(adata):
    rep = bk.pp.make_h5ad_safe(adata.copy(), verbose=False)
    assert rep == {}


def test_make_h5ad_safe_avoids_collisions(adata):
    """Renaming must never merge two columns into one."""
    a = adata.copy()
    a.obs["A/B"] = 1.0
    a.obs["A_B"] = 2.0
    bk.pp.make_h5ad_safe(a, verbose=False)
    assert len(set(a.obs.columns)) == len(a.obs.columns)
    assert a.obs.shape[1] == adata.obs.shape[1] + 2


def test_make_h5ad_safe_copy_leaves_original_untouched(adata):
    a = _adata_with_illegal_keys(adata)
    out = bk.pp.make_h5ad_safe(a, copy=True, verbose=False)
    assert "GP4_MES/ECM" in a.obs.columns       # original untouched
    assert "GP4_MES_ECM" in out.obs.columns     # copy fixed


def ad_read(p):
    import anndata
    return anndata.read_h5ad(p)


# ------------------------------------------- make_h5ad_safe: dtype repair
def test_make_h5ad_safe_fixes_object_column_with_non_string_values(tmp_path, adata):
    """The real failure: an object column holding numbers plus float('nan')."""
    a = adata.copy()
    vals = [1.0] * (a.n_obs - 1) + [np.nan]
    a.obs["mixed_numeric"] = pd.Series(vals, index=a.obs_names, dtype=object)

    with pytest.raises((TypeError, ValueError)):
        a.write(tmp_path / "before.h5ad", compression="gzip")

    bk.pp.make_h5ad_safe(a, verbose=False)
    a.write(tmp_path / "after.h5ad", compression="gzip")

    back = ad_read(tmp_path / "after.h5ad")
    assert back.obs["mixed_numeric"].isna().sum() == 1, "missing value was not preserved"


def test_make_h5ad_safe_leaves_writable_string_columns_alone(adata):
    """object/str columns of strings already write correctly; do not touch them."""
    a = adata.copy()
    a.obs["vital_status"] = pd.Series(
        ["Alive"] * (a.n_obs - 2) + [np.nan, "Dead"], index=a.obs_names, dtype=object
    )
    rep = bk.pp.make_h5ad_safe(a, verbose=False)
    assert "obs.vital_status" not in rep.get("dtypes", {})


def test_make_h5ad_safe_keeps_numeric_columns_numeric(adata):
    """A column that is numeric apart from gaps must not become a string."""
    a = adata.copy()
    vals = np.arange(a.n_obs, dtype=float)
    a.obs["mostly_numeric"] = pd.Series(vals, index=a.obs_names, dtype=object)
    a.obs.loc[a.obs_names[0], "mostly_numeric"] = np.nan

    bk.pp.make_h5ad_safe(a, verbose=False)
    assert pd.api.types.is_numeric_dtype(a.obs["mostly_numeric"])
    assert a.obs["mostly_numeric"].isna().sum() == 1
    assert a.obs["mostly_numeric"].iloc[-1] == vals[-1]


def test_make_h5ad_safe_handles_bool_with_missing(tmp_path, adata):
    """bool + NaN becomes object, which h5py cannot write."""
    a = adata.copy()
    a.obs["is_ffpe"] = pd.Series([True] * (a.n_obs - 1) + [np.nan], index=a.obs_names, dtype=object)
    bk.pp.make_h5ad_safe(a, verbose=False)
    a.write(tmp_path / "b.h5ad", compression="gzip")
    assert ad_read(tmp_path / "b.h5ad").obs["is_ffpe"].isna().sum() == 1


def test_make_h5ad_safe_reports_dtype_repairs(adata):
    """A genuinely un-writable column is reported with the conversion applied."""
    a = adata.copy()
    a.obs["mixed"] = pd.Series(
        [True] * (a.n_obs - 1) + [np.nan], index=a.obs_names, dtype=object
    )
    rep = bk.pp.make_h5ad_safe(a, verbose=False)
    assert "obs.mixed" in rep["dtypes"]
    assert "->" in rep["dtypes"]["obs.mixed"]


def test_make_h5ad_safe_leaves_clean_dtypes_alone(adata):
    """Numeric and clean categorical columns must not be touched."""
    a = adata.copy()
    before = {c: str(a.obs[c].dtype) for c in ("age", "purity", "OS_time")}
    bk.pp.make_h5ad_safe(a, verbose=False)
    for c, dt in before.items():
        assert str(a.obs[c].dtype) == dt, f"{c} dtype changed from {dt}"


def test_make_h5ad_safe_can_skip_dtype_repair(adata):
    a = adata.copy()
    a.obs["mixed"] = ["x"] * (a.n_obs - 1) + [np.nan]
    rep = bk.pp.make_h5ad_safe(a, dtypes=False, verbose=False)
    assert "dtypes" not in rep


def test_add_metadata_does_not_leave_the_obs_table_fragmented(counts_file, tmp_path):
    import warnings

    import numpy as np
    import pandas as pd

    import bullkpy as bk

    a = bk.io.read_counts(counts_file, orientation="genes_by_samples")
    wide = pd.DataFrame({f"c{i}": np.arange(a.n_obs, dtype=float) for i in range(300)}, index=a.obs_names)
    p = tmp_path / "wide.tsv"
    wide.to_csv(p, sep="\t", index_label="sample")
    bk.io.add_metadata(a, p, index_col="sample")
    with warnings.catch_warnings():
        warnings.simplefilter("error", pd.errors.PerformanceWarning)
        for i in range(5):
            a.obs[f"added{i}"] = 1.0


def test_sparse_and_dense_counts_normalize_alike(adata_raw):
    import scipy.sparse as sp

    dense, sparse = adata_raw.copy(), adata_raw.copy()
    sparse.X = sp.csr_matrix(sparse.X.astype(np.float32))
    for a in (dense, sparse):
        bk.pp.set_raw_counts(a)
        bk.pp.normalize_cpm(a)
        bk.pp.log1p(a)
    np.testing.assert_allclose(sparse.layers["log1p_cpm"].toarray(), dense.layers["log1p_cpm"], rtol=1e-12)


# ------------------------------------------------- HTSeq summary rows
HTSEQ_SUMMARY = ["__no_feature", "__ambiguous", "__too_low_aQual", "__not_aligned", "__alignment_not_unique"]


@pytest.mark.parametrize("orientation", ["genes_by_samples", "samples_by_genes"])
def test_read_counts_removes_htseq_summary_rows(tmp_path, monkeypatch, orientation):
    messages = []
    monkeypatch.setattr("bullkpy.io.warn", messages.append)
    table = pd.DataFrame(
        {"s1": [10, 0] + [500] * 5, "s2": [3, 7] + [900] * 5},
        index=pd.Index(["g1", "g2"] + HTSEQ_SUMMARY, name="gene"),
    )
    path = tmp_path / "htseq.tsv"
    (table if orientation == "genes_by_samples" else table.T).to_csv(path, sep="\t")

    adata = bk.io.read_counts(path, orientation=orientation)

    assert list(adata.var_names) == ["g1", "g2"]
    assert list(adata.obs_names) == ["s1", "s2"]
    assert adata.X.tolist() == [[10, 0], [3, 7]]
    assert any("HTSeq summary" in m for m in messages)


def test_read_counts_keeps_other_underscore_genes(tmp_path):
    path = tmp_path / "counts.tsv"
    pd.DataFrame({"s1": [1, 2]}, index=pd.Index(["__custom", "g1"], name="gene")).to_csv(path, sep="\t")
    assert list(bk.io.read_counts(path).var_names) == ["__custom", "g1"]
