# tcga_lung

```{eval-rst}
.. autofunction:: bullkpy.datasets.tcga_lung
```

The TCGA lung cancer data used by the three tutorials: 1,108 open-access samples (567 LUAD and 541 LUSC) with
**integer counts**, gene annotation and the clinical metadata.

Data DOI: [10.5281/zenodo.23966459](https://doi.org/10.5281/zenodo.23966459) (always the latest version; version 2.0 is
[10.5281/zenodo.25686454](https://doi.org/10.5281/zenodo.25686454), the one `bk.datasets.tcga_lung()` downloads).

**Do not use the counts of version 1.0**, which BULLKpy 0.3.0 downloads. They include three HTSeq summary rows
(reads without a feature, ambiguous reads and multi-mapped reads) as if they were genes. These rows hold 23-80% of each
library (median 33%), so CPM values are too low by a factor that differs between samples.

## Where the counts come from

UCSC Xena distributes the GDC Pan-Cancer RNA-seq table (`GDC-PANCAN.htseq_counts.tsv`) as
log2(count + 1). Integer counts were recovered as `2**x - 1` by `scripts/make_tcga_records.py` in the
repository, and the five HTSeq summary rows at the end of the table were removed.
After the back-transform every value was an integer to within floating-point precision
(largest deviation 2.4e-7), except for 10 samples whose values were all half-integers; those were rounded half
to even, and their barcodes are listed in `TCGA_lung_half_integer_samples.txt` in the data record (you can drop them
without changing any conclusion). The data are therefore consistent with the original GDC HTSeq counts, but were
not compared with the raw GDC files.

## Files

| File | Contents |
| --- | --- |
| `TCGA_lung_counts.tsv.gz` | integer counts, genes x samples, Ensembl IDs |
| `TCGA_lung_genes.tsv` | Ensembl ID, gene name, gene type, chromosome |
| `TCGA_lung_metadata.tsv` | 47 columns: survival, age, sex, purity, leukocyte fraction, published subtypes and mutation calls |
| `TCGA_lung_half_integer_samples.txt` | barcodes of the 10 samples whose counts were rounded from half-integers |

The files are downloaded once into `~/.cache/bullkpy` (set `BULLKPY_DATA` to change it) and verified with SHA-256.

## Mutation columns

The 29 `<gene>_mut` columns come from the public MC3 calls (Ellrott et al. 2018). 1 = a non-silent call in the gene that passes
the MC3 filters; 0 = the tumor has at least one passing call, and no non-silent one in this gene; missing = no
information, which does **not** mean wild type. Calls are available for 970 of the 1,000 primary tumors. They cover
substitutions and small indels, not copy-number changes.

## Examples

```python
import bullkpy as bk

adata = bk.datasets.tcga_lung()                     # downloads once, then reads the cache
adata = bk.datasets.tcga_lung(primary_only=True)    # primary tumours only
adata = bk.datasets.tcga_lung(path="my/folder")     # from files you already have
```

`Sample_type` (Primary, Recurrent, Normal) is derived from the sample barcode. Use primary tumours for tumour
comparisons and for survival analysis, since survival is recorded per patient.
