"""io.to_r and io.read_r_results. The round trip runs when an R with DESeq2, edgeR and limma is available."""
from __future__ import annotations

import json
import os
import pathlib
import subprocess

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.io
import scipy.sparse as sp

import bullkpy as bk

ROOT = pathlib.Path(__file__).resolve().parents[1]
_LOCAL_R = ROOT / "benchmarks/r/.pixi/envs/default/bin/Rscript"
RSCRIPT = os.environ.get("BULLKPY_RSCRIPT") or (str(_LOCAL_R) if _LOCAL_R.exists() else None)


@pytest.fixture
def a():
    r = np.random.default_rng(5)
    n, g = 16, 300
    kind = np.array(["a", "b"] * (n // 2))
    mu = r.lognormal(4, 1.2, g) * np.where((np.arange(g) < 60) & (kind == "b")[:, None], 3.0, 1.0)
    X = r.poisson(mu * r.gamma(8, 1 / 8, (n, g)))
    obs = pd.DataFrame(
        {
            "type": pd.Categorical(kind, categories=["b", "a", "unused"]),
            "free text": ['say "hi", ok', "NA", "back\\slash", "two\nlines", " padded ", "", None, "ñ µ"] * 2,
            "stage": pd.Categorical(["II", "I", None, "10"] * 4, categories=["I", "II", "10"], ordered=True),
            "age": [61.123456789012345, np.nan, 1e-17, 3.0] * 4,
            "n": np.arange(n),
            "flag": [True, False] * (n // 2),
        },
        index=[f"{i}-sample x" for i in range(n)],  # R would rename these
    )
    names = [f"g{i}" for i in range(g)]
    names[:6] = ["HLA-A", "1-Mar", "7SK", "nan", "NA", "if"]
    out = ad.AnnData(sp.csr_matrix(X.astype(np.float32)), obs=obs, var=pd.DataFrame({"gene id": [f"ENSG{i}" for i in range(g)]}, index=names))
    bk.pp.set_raw_counts(out)
    bk.pp.normalize_cpm(out)
    bk.pp.log1p(out)
    return out


# ------------------------------------------------------------ export
def test_export_files_and_manifest(a, tmp_path):
    d = bk.io.to_r(a, tmp_path / "x", design="~ type", references={"type": "a"})
    m = json.loads((d / "manifest.json").read_text(encoding="utf-8"))
    assert (m["n_genes"], m["n_samples"], m["design"]) == (300, 16, "~ type")
    assert m["col_data"][0] == {"name": "type", "type": "factor", "levels": ["a", "b"]}  # reference first, unused level gone
    assert m["col_data"][2]["levels"] == ["I", "II", "10"]
    back = scipy.io.mmread(d / "counts.mtx.gz").toarray().T
    np.testing.assert_array_equal(back, a.layers["counts"].toarray())
    again = json.loads((bk.io.to_r(a, tmp_path / "y", design="~ type", references={"type": "a"}) / "manifest.json").read_text(encoding="utf-8"))
    assert again["sha256"] == m["sha256"]


@pytest.mark.parametrize(
    "change, kwargs, error, match",
    [
        (lambda a: a.layers.__setitem__("counts", a.layers["cpm"]), {}, ValueError, "raw counts"),
        (lambda a: a.layers.__setitem__("counts", a.layers["counts"].astype(float) * 2**31), {}, ValueError, "largest integer"),
        (lambda a: setattr(a, "var_names", ["g"] * a.n_vars), {}, ValueError, "unique"),
        (lambda a: setattr(a, "obs_names", ["a\tb", *a.obs_names[1:]]), {}, ValueError, "tabs"),
        (lambda a: setattr(a, "var_names", ["__NA__", *a.var_names[1:]]), {}, ValueError, "reserved"),
        (None, {"design": "~ stage"}, ValueError, "missing for 4 samples"),
        (None, {"design": "~ nope"}, KeyError, "nope"),
        (None, {"design": "type"}, ValueError, "one-sided"),
        (None, {"references": {"type": "zzz"}}, ValueError, "not a level"),
        (None, {"references": {"age": "3"}}, ValueError, "numeric"),
    ],
)
def test_export_guards(a, tmp_path, change, kwargs, error, match):
    if change:
        change(a)
    with pytest.raises(error, match=match):
        bk.io.to_r(a, tmp_path / "x", **kwargs)
    assert not (tmp_path / "x").exists()


def test_export_does_not_overwrite(a, tmp_path):
    (tmp_path / "mine.txt").write_text("x")
    with pytest.raises(FileExistsError):
        bk.io.to_r(a, tmp_path)
    bk.io.to_r(a, tmp_path, overwrite=True)
    assert (tmp_path / "mine.txt").exists()


# ------------------------------------------------------------ import
def _deseq2_table(a):
    X = np.log2(a.layers["cpm"].toarray() + 1)
    b = (a.obs["type"] == "b").to_numpy()
    lfc = X[b].mean(0) - X[~b].mean(0)
    return pd.DataFrame(
        {"baseMean": 10.0, "log2FoldChange": lfc, "lfcSE": 0.1, "stat": lfc / 0.1, "pvalue": np.exp(-np.abs(lfc) * 9), "padj": 0.5},
        index=a.var_names,
    )


def test_read_deseq2(a, tmp_path, capfd):
    t = _deseq2_table(a)
    t.iloc[7, 5] = np.nan
    t.iloc[::-1].to_csv(tmp_path / "r.csv", na_rep="NA")
    res = bk.io.read_r_results(a, tmp_path / "r.csv", engine="deseq2", contrast=("type", "b", "a"), design="~ type")
    assert list(res.columns) == ["gene", "log2FC", "se_log2", "stat", "pval", "qval", "mean_norm"]
    assert {"NA", "nan", "1-Mar"} <= set(res["gene"]) and res["qval"].isna().sum() == 1
    np.testing.assert_allclose(res.set_index("gene")["log2FC"][a.var_names], t["log2FoldChange"])
    entry = a.uns["de"]["type_b_vs_a_deseq2_R"]
    assert entry["design"] == "~ type" and len(entry["sha256"]) == 64
    pd.testing.assert_frame_equal(bk.get.de(a, "type_b_vs_a_deseq2_R"), res)
    assert "reversed" not in capfd.readouterr().err


def test_additional_columns_are_kept(a, tmp_path):
    t = _deseq2_table(a)
    t["gene"] = [f"ENSG{i}" for i in range(len(t))]
    t["score"] = ["NaN", "NA", *map(str, range(2, len(t)))]
    t.to_csv(tmp_path / "r.csv")
    res = bk.io.read_r_results(a, tmp_path / "r.csv", engine="deseq2", contrast=("type", "b", "a"))
    assert res["gene"].tolist() == a.var_names.tolist() and res["gene_R"].iloc[3] == "ENSG3"
    assert res["score"].dtype == float and res["score"].isna().sum() == 2


def test_reversed_contrast_is_noticed(a, tmp_path, monkeypatch):
    import bullkpy._r_bridge as bridge

    seen = []
    monkeypatch.setattr(bridge, "warn", seen.append)
    _deseq2_table(a).to_csv(tmp_path / "r.csv")
    bk.io.read_r_results(a, tmp_path / "r.csv", engine="deseq2", contrast=("type", "a", "b"))
    assert any("reversed" in m for m in seen)


def test_read_guards(a, tmp_path):
    f, kw = tmp_path / "r.csv", dict(engine="deseq2", contrast=("type", "b", "a"))
    t = _deseq2_table(a)
    t.to_csv(f)
    with pytest.raises(ValueError, match="does not look like edger"):
        bk.io.read_r_results(a, f, engine="edger", contrast=("type", "b", "a"))
    with pytest.raises(ValueError, match="two different levels"):
        bk.io.read_r_results(a, f, engine="deseq2", contrast=("type", "b", "unused"))
    t.rename(index={"HLA-A": "HLA.A"}).to_csv(f)
    with pytest.raises(ValueError, match="not in adata.var_names"):
        bk.io.read_r_results(a, f, **kw)
    pd.concat([t, t.iloc[:1]]).to_csv(f)
    with pytest.raises(ValueError, match="repeated"):
        bk.io.read_r_results(a, f, **kw)


# ------------------------------------------------------------ Python -> R -> Python
@pytest.mark.skipif(RSCRIPT is None, reason="needs R with DESeq2, edgeR and limma (benchmarks/r, or BULLKPY_RSCRIPT)")
def test_round_trip_through_r(a, tmp_path):
    d = bk.io.to_r(a, tmp_path / "export", design="~ type", references={"type": "a"})
    run = subprocess.run([RSCRIPT, str(ROOT / "tests/roundtrip.R"), str(d), str(tmp_path)], capture_output=True, text=True, encoding="utf-8")
    assert run.returncode == 0, run.stderr[-3000:]
    r = json.loads((tmp_path / "r.json").read_text(encoding="utf-8"))

    assert r["genes"] == a.var_names.tolist() and r["samples"] == a.obs_names.tolist()
    np.testing.assert_array_equal(np.array(r["counts"]).T, a.layers["counts"].toarray())
    assert r["col_names"] == a.obs.columns.tolist() == list(r["col_data"]) and r["row_names"] == ["gene id"]
    col = r["col_data"]
    assert col["type"]["levels"] == ["a", "b"] and col["stage"]["levels"] == ["I", "II", "10"]
    for c in ("type", "free text", "stage"):
        expected = [None if pd.isna(v) else str(v) for v in a.obs[c].astype(object)]
        assert col[c]["values"] == expected, c
    assert [v and v == "TRUE" for v in col["flag"]["values"]] == a.obs["flag"].tolist() and col["flag"]["class"] == ["logical"]
    assert col["n"]["class"] == ["integer"] and col["age"]["class"] == ["numeric"]
    np.testing.assert_allclose([np.nan if v is None else float(v) for v in col["age"]["values"]], a.obs["age"], rtol=1e-14)

    tables = {e: bk.io.read_r_results(a, tmp_path / f"{e}.csv", engine=e, contrast=("type", "b", "a")) for e in ("deseq2", "edger", "limma")}
    cpm = np.asarray(a.layers["cpm"].mean(axis=0)).ravel()
    for e, t in tables.items():
        t = t.set_index("gene").loc[a.var_names]
        assert t["log2FC"].iloc[:60].median() == pytest.approx(np.log2(3), abs=0.4), e
        assert {"deseq2": "gene", "edger": "F", "limma": "B"}[e] in tables[e].columns, e
        assert (np.sign(t["stat"]) == np.sign(t["log2FC"])).all(), e
        if e != "deseq2":
            assert np.corrcoef(np.log(t["mean_norm"]), np.log(cpm + 1))[0, 1] > 0.98, e
