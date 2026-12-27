# Differential expression with covariates

```{eval-rst}
.. autofunction:: bullkpy.tl.de_glm

```

Compare two groups with a count model while adjusting for other variables, such as batch, sex or tumor purity.

```python
bk.tl.de_glm(
    adata,
    formula="~ Subtype + Batch + purity",
    contrast=("Subtype", "Basal", "Luminal"),   # Basal minus Luminal
)
res = bk.get.de(adata, "Subtype:Basal_vs_Luminal")
```

## Engines

- `engine="deseq2"` (default): DESeq2 through PyDESeq2. Needs Python 3.12 or newer.
- `engine="nb_glm"`: the approximate built-in model, the only option before 0.4. Its false discovery rate can exceed
  the nominal level.

## Design rules

- The reference in `contrast` is the baseline, whatever the order of the categories.
- The contrast variable is always categorical, also when stored as 0/1: use `("RB1_mut", "1.0", "0.0")`.
- Numeric covariates are centered and scaled. This does not change the contrast.
- Samples with a missing value in any term are dropped, and the number is reported.
- Misspelled levels, confounded variables and non-integer counts raise an error.
- Interactions are not supported.

## Result

The table has the columns described in [`tl.de`](de.md). The entry in
`adata.uns["de_glm"]["Subtype:Basal_vs_Luminal"]` also stores the samples used, the design matrix, the coefficient
names and the size factors.
