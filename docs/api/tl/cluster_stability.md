# Cluster stability

```{eval-rst}
.. autofunction:: bullkpy.tl.cluster_stability
```

## Example

```python
bk.tl.cluster_stability(adata, annotation_key="Project_ID", n_null=20, n_jobs=8)
bk.pl.cluster_stability(adata)

# Which clusters are found again when samples are left out?
adata.uns["cluster_stability"]["clusters"].query("resolution == 0.4")
```
