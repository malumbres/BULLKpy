#!/usr/bin/env python
"""Build the two TCGA data records (lung, version 2, and pan-cancer) from public files.

Counts come from the UCSC Xena table ``GDC-PANCAN.htseq_counts.tsv``, which holds log2(count + 1).
Every annotation column comes from an open-access file of the GDC PanCanAtlas pages, or from the UCSC
Xena gene-level version of the MC3 mutation calls. The five HTSeq summary rows of the Xena table
(``__no_feature``, ``__ambiguous``, ...) are not genes and are removed.

``--record lung``       the LUAD and LUSC samples of version 1 (primary, recurrent and normal), named by ``--samples``
``--record pancancer``  primary tumors (sample type 01; 03 for LAML), one sample per patient

Mutation columns: 1 = a non-silent MC3 PASS call in the gene; 0 = at least one PASS call in the tumor
and no non-silent one in the gene; missing = everything else.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

GENES = (
    "TP53 RB1 KRAS EGFR KEAP1 NFE2L2 STK11 PIK3CA SMARCA4 BRAF PTEN CDKN2A CCND1 NOTCH1 CREBBP EP300 KMT2D KMT2C "
    "NOTCH2 NOTCH3 SLIT2 MYC MYCL MYCN SOX2 ASCL1 NEUROD1 POU2F3 YAP1"
).split()
SURVIVAL = ["OS", "OS.time", "DSS", "DSS.time", "DFI", "DFI.time", "PFI", "PFI.time"]
AGE = "Age at Diagnosis in Years"
#: Samples with a redaction notice at the GDC (genotype mismatch or unknown specimen identity).
REDACTED = {"TCGA-E9-A1NC-01A", "TCGA-EM-A2CS-01A", "TCGA-E8-A2JQ-01A"}
CHUNK = 1000  # genes per block; fixed, because it determines the bytes of the compressed file
MAX_RESIDUAL = 0.01

_KEEP: np.ndarray | None = None


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _init(keep: np.ndarray) -> None:
    global _KEEP
    _KEEP = keep


def _convert(lines: list[bytes]):
    """Back-transform one block of genes and return it as a compressed block of text."""
    ids = [line.split(b"\t", 1)[0].decode() for line in lines]
    logs = np.array([np.array(line.rstrip(b"\r\n").split(b"\t")[1:], dtype="float64")[_KEEP] for line in lines])
    raw = np.power(2.0, logs) - 1.0
    # Snap to exact halves first, so that floating-point noise does not decide how a half is rounded.
    halves = np.rint(2.0 * raw) / 2.0
    counts = np.rint(halves)  # half to even, which avoids a directional bias
    if not np.isfinite(raw).all() or counts.min() < 0:
        raise ValueError("missing or negative values")
    fraction = np.abs(raw - counts)
    # distance from the nearest whole or half-integer
    residual = np.abs(raw - halves)
    counts = counts.astype("int64")
    kept = counts.sum(axis=1) > 0
    text = "".join(f"{i}\t" + "\t".join(map(str, row)) + "\n" for i, row, k in zip(ids, counts.tolist(), kept) if k)
    block = gzip.compress(text.encode(), compresslevel=6, mtime=0) if text else b""
    kept_ids = [i for i, k in zip(ids, kept) if k]
    return kept_ids, block, counts.sum(axis=0), fraction.max(axis=0), residual.max(axis=0)


def write_counts(source: Path, samples: list[str], dest: Path, workers: int):
    with open(source, "rb") as fh:
        header = fh.readline().decode().rstrip("\r\n").split("\t")
        position = {s: i for i, s in enumerate(header[1:])}
        keep = np.array([position[s] for s in samples])
        library, fraction, residual = (np.zeros(len(samples)) for _ in range(3))
        genes: list[str] = []
        summary: list[str] = []

        def blocks():
            block: list[bytes] = []
            for line in fh:
                if line.startswith(b"__"):
                    summary.append(line.split(b"\t", 1)[0].decode())
                    continue
                block.append(line)
                if len(block) == CHUNK:
                    yield block
                    block = []
            if block:
                yield block

        with ProcessPoolExecutor(workers, initializer=_init, initargs=(keep,)) as pool, open(dest, "wb") as out:
            out.write(gzip.compress(("\t".join([header[0], *samples]) + "\n").encode(), mtime=0))
            for ids, data, lib, frac, resid in pool.map(_convert, blocks()):
                genes += ids
                out.write(data)
                library += lib
                fraction = np.maximum(fraction, frac)
                residual = np.maximum(residual, resid)
    print(f"summary rows removed: {summary}")
    if len(summary) != 5:
        raise SystemExit("Expected five HTSeq summary rows")
    print(f"genes with counts: {len(genes)}; library size min {library.min():,.0f} median {np.median(library):,.0f}")
    qc = pd.DataFrame({"max_fraction": fraction, "max_residual": residual}, index=pd.Index(samples, name="sample"))
    return genes, qc


def annotate(samples: list[str], refs: Path, *, tutorial_columns: bool = False) -> pd.DataFrame:
    atlas, mc3 = refs / "tcga_pancanatlas", refs / "tcga_mc3"
    out = pd.DataFrame({"sample": samples})
    out["Patient_ID"] = out["sample"].str[:12]
    barcode = out["sample"].str[:15]

    cdr = pd.read_excel(atlas / "TCGA-CDR-SupplementalTableS1.xlsx", sheet_name="TCGA-CDR")
    cdr = cdr.set_index("bcr_patient_barcode").reindex(out["Patient_ID"])
    out["Project_ID"] = cdr["type"].values
    code = out["sample"].str[13:15]
    names = {"01": "Primary Tumor", "02": "Recurrent Tumor", "11": "Solid Tissue Normal"}
    names["03"] = "Primary Blood Derived Cancer - Peripheral Blood"
    out["sample_type"] = code.map(names)
    if tutorial_columns:
        out["gender"] = cdr["gender"].values
        subtypes = pd.read_csv(atlas / "TCGASubtype.20170308.tsv", sep="\t").set_index("pan.samplesID")
        for col in ("Subtype_mRNA", "Subtype_DNAmeth"):
            out[col] = subtypes[col].reindex(out["Patient_ID"]).values
    out[AGE] = pd.to_numeric(cdr["age_at_initial_pathologic_diagnosis"], errors="coerce").values
    for col in SURVIVAL:
        out[col] = pd.to_numeric(cdr[col], errors="coerce").values
    out["cdr_redacted"] = cdr["Redaction"].notna().values

    absolute = pd.read_csv(atlas / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt", sep="\t")
    out["purity"] = absolute.drop_duplicates("array").set_index("array")["purity"].reindex(barcode).values
    # Where a sample has more than one array, the first in the file is used.
    leuk = pd.read_csv(atlas / "TCGA_all_leuk_estimate.masked.20170107.tsv", sep="\t", header=None)
    leuk = leuk.assign(b=leuk[1].str[:15]).drop_duplicates("b").set_index("b")[2]
    out["Leuk"] = leuk.reindex(barcode).values

    calls = pd.read_csv(mc3 / "mc3.v0.2.8.PUBLIC.nonsilentGene.xena.gz", sep="\t", index_col=0)
    calls = calls.loc[GENES].T.reindex(barcode)
    for gene in GENES:
        out[f"{gene}_mut"] = calls[gene].astype("Int64").values
    return out


def select(record: str, available: list[str], refs: Path) -> pd.DataFrame:
    meta = annotate(available, refs, tutorial_columns=record == "lung")
    if record == "lung":
        return meta[meta["Project_ID"].isin(["LUAD", "LUSC"])]
    code = meta["sample"].str[13:15]
    steps = [("primary tumors", (code == "01") | (code == "03"))]
    steps.append(("with a tumor type", meta["Project_ID"].notna()))
    steps.append(("not marked as redacted in the TCGA-CDR", ~meta["cdr_redacted"]))
    steps.append(("without a GDC redaction notice", ~meta["sample"].isin(REDACTED)))
    keep = pd.Series(True, index=meta.index)
    for name, rule in steps:
        keep &= rule
        print(f"{name}: {keep.sum()} samples, {meta.loc[keep, 'Patient_ID'].nunique()} patients")
    meta = meta[keep]
    if not ((meta["sample"].str[13:15] == "03") == (meta["Project_ID"] == "LAML")).all():
        raise SystemExit("Sample type 03 is expected for LAML and only for LAML")
    # One per patient: the lowest vial letter (no patient has two samples with the same vial letter).
    first = meta.sort_values("sample").drop_duplicates("Patient_ID").index
    meta = meta.loc[meta.index.isin(first)]
    print(f"one sample per patient: {len(meta)}")
    return meta


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--record", choices=["lung", "pancancer"], required=True)
    parser.add_argument("--counts", type=Path, default=Path("data/external/GDC-PANCAN.htseq_counts.tsv"))
    parser.add_argument("--biomart", type=Path, default=Path("data/external/251224_biomart_human.tsv"))
    parser.add_argument("--refs", type=Path, required=True, help="folder with tcga_pancanatlas/ and tcga_mc3/")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--samples", type=Path, help="table with a 'sample' column; only these samples are used")
    args = parser.parse_args()
    if args.record == "lung" and args.samples is None:
        parser.error("--record lung needs --samples (the metadata table of version 1)")
    args.outdir.mkdir(parents=True, exist_ok=True)
    prefix = {"lung": "TCGA_lung", "pancancer": "TCGA_pancancer"}[args.record]

    with open(args.counts) as fh:
        available = fh.readline().rstrip("\r\n").split("\t")[1:]
    if args.samples:
        wanted = set(pd.read_csv(args.samples, sep="\t", usecols=["sample"])["sample"])
        if wanted - set(available):
            raise SystemExit("Some requested samples are not in the counts table")
        available = [s for s in available if s in wanted]
    meta = select(args.record, available, args.refs).drop(columns="cdr_redacted")
    samples = meta["sample"].tolist()

    genes, qc = write_counts(args.counts, samples, args.outdir / f"{prefix}_counts.tsv.gz", args.workers)
    if qc["max_residual"].max() > MAX_RESIDUAL:
        raise SystemExit("Values are not whole or half-integers")
    averaged = qc[qc["max_fraction"] > MAX_RESIDUAL]
    print(f"samples with half-integer values: {len(averaged)}")
    (args.outdir / f"{prefix}_half_integer_samples.txt").write_text("\n".join(averaged.index) + "\n")

    columns = ["Gene stable ID", "Gene name", "Gene type", "Chromosome/scaffold name"]
    biomart = pd.read_csv(args.biomart, sep="\t", usecols=columns, low_memory=False)
    biomart = biomart.drop_duplicates("Gene stable ID").set_index("Gene stable ID")
    table = biomart.reindex(pd.Index(genes).str.split(".").str[0])
    table = pd.DataFrame(
        {
            "ensembl_id": genes,
            "gene_name": table["Gene name"].values,
            "gene_type": table["Gene type"].values,
            "chromosome": table["Chromosome/scaffold name"].values,
        }
    )
    table.to_csv(args.outdir / f"{prefix}_genes.tsv", sep="\t", index=False)
    meta.to_csv(args.outdir / f"{prefix}_metadata.tsv", sep="\t", index=False)
    print(f"metadata: {meta.shape[0]} samples, {meta.shape[1]} columns")

    names = [f"{prefix}_{n}" for n in ("counts.tsv.gz", "genes.tsv", "metadata.tsv", "half_integer_samples.txt")]
    rows = [{"file": n, "bytes": (args.outdir / n).stat().st_size, "sha256": sha256(args.outdir / n)} for n in names]
    manifest = pd.DataFrame(rows)
    manifest.to_csv(args.outdir / f"{prefix}_MANIFEST.tsv", sep="\t", index=False)
    print(manifest.to_string(index=False))


if __name__ == "__main__":
    main()
