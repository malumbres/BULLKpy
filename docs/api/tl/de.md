# Differential expression

```{eval-rst}
.. autofunction:: bullkpy.tl.de

```

Two-group differential expression analysis for bulk RNA-seq data.

This function performs **gene-wise differential expression** between two groups
defined by a categorical column in `adata.obs`. It is designed for **bulk RNA-seq**
and integrates tightly with the BULLKpy workflow and `AnnData`.

Results are stored in `adata.uns` in a Scanpy-like structure and can be visualized
with downstream plotting functions such as `pl.volcano`, `pl.rankplot`, or used
for GSEA.

## Which method

| `method=` | Data | Use |
|---|---|---|
| `"deseq2"` | raw integer counts | DESeq2 Wald test, run by [PyDESeq2](https://github.com/scverse/PyDESeq2). Needs Python 3.12 or newer. |
| `"wilcoxon"` | log expression | Mann-Whitney rank test. Makes no distributional assumption; needs more than a few samples per group. |
| `"welch_ttest"` | log expression | Welch *t*-test. Fast, for exploration. |
| `"nb_glm"` | raw counts | Built-in approximate model. Its false discovery rate can exceed the nominal level; not for reported results. |

Always pass `method=`. Without it the function uses `"welch_ttest"` and warns.

## Result table

`bk.get.de(adata, contrast)` returns the same columns for every method:

| Column | Meaning |
|---|---|
| `gene` | gene name |
| `log2FC` | log2 fold change, positive when higher in `group` |
| `se_log2` | standard error of `log2FC` (`NaN` for `"wilcoxon"`) |
| `stat` | signed test statistic; use it to rank genes for GSEA |
| `pval`, `qval` | p-value and Benjamini-Hochberg q-value |
| `mean_norm` | mean normalized count (count models) or mean of `layer_expr` |

Extra columns depend on the method (`mean_group`, `mean_ref`, `dispersion`). `t` and natural-log `se` keep their
names from before 0.4 and will be removed in a later release.

With `"deseq2"`, genes without counts or with a count outlier have no p-value, and genes removed by independent
filtering have no q-value. They stay `NaN`; plots leave them out or show them as not significant.

## Examples

```python
bk.tl.de(adata, groupby="Project_ID", group="LUSC", reference="LUAD", method="deseq2")
res = bk.get.de(adata, "Project_ID_LUSC_vs_LUAD")
```

To adjust for batch, purity or other covariates, use [`tl.de_glm`](de_glm.md).

## Plot results

```python
bk.pl.volcano(
    res,
    title="RB1 mutant vs WT",
)

bk.pl.rankplot(
    res=res,
    direction="both",
)
```

## Notes

- At least two samples per group are required.
- Several contrasts can be stored under the same `key_added`.

## See also
	•	pl.volcano
	•	pl.rankplot
	•	tl.rank_genes_categorical
	•	tl.gsea_preranked