# oncoprint

```{eval-rst}
.. autofunction:: bullkpy.pl.oncoprint

```

Binary **oncoprint** (mutation vs wild-type) built from 0/1 indicator columns in `adata.obs`, with Scanpy-like conveniences:

- **Mutation matrix**: `samples × genes` from `mut_cols` (obs columns).
- **Sample ordering**: mutation-first or mutation burden.
- **Optional group blocks**: keep groups contiguous (e.g., subtype blocks) and optionally sort within each group.
- **Optional expression tracks**: add a heatmap of expression for selected `expr_genes` beneath the mutation grid.
- **Safe saving**: automatically reduces DPI if the resulting pixel dimensions would be enormous.

Returns a Matplotlib `(fig, ax)`; `ax` is the main mutation panel.


```{figure} /_static/oncoprint.png
:alt: Oncoprint
:width: 600px
:align: center
```

Example Oncoprint for mutations in the selected genes

## What it does

**Mutation panel (main oncoprint)**  
Reads mutation calls from adata.obs[mut_cols], with three states:  
- 1 = mutated, 0 = sequenced and wild type, missing (`NaN`) = not called. Any other value raises an error.  
- Do not fill missing calls with 0: a sample that was not sequenced is not wild type.  
Plots a grid:  
- Rows = genes/features (from mut_cols)
- Columns = samples
- Black (by default) = mutated (1)
- White (by default) = wild-type (0).  
- Blue-gray (by default) = not called.  
	
Adds a frequency bar at the right: mutated / called samples per gene, with the number of called samples. It is computed
before any sample is left out of the drawing, so `drop_all_wt` and `max_samples` do not change it.  

**Group strip (optional)**.   

If groupby is provided and group_blocks=True, a colored strip is drawn on top:  
- Groups are kept contiguous.
- Vertical separators are drawn at group boundaries.
- A legend is added for the groups.

**Expression tracks (optional)**.  

If expr_genes is provided:   
- Extracts expression for those genes from `layer`.
- Adds an expression heatmap below the mutation panel.
- If expr_zscore=True, expression is z-scored per gene across samples before plotting.

**Output safety (saving)**.   

When save is set, the function estimates the output image size in pixels and reduces DPI if necessary so dimensions stay under max_pixels in either direction (prevents Matplotlib “too large image” errors).  

## Parameters

### Core inputs. 

**adata**: AnnData.    
Data container. Mutation status is read from adata.obs. Expression tracks use layer/adata.X.   

**mut_cols**: Sequence[str].   
Names of adata.obs columns encoding mutation status (expected 0/1 or boolean-like).    

**expr_genes**: Sequence[str] | None.  
Optional genes to show as an expression heatmap track under the mutation panel.   

**layer**: str | None.  
Expression layer used for expr_genes (default "log1p_cpm"). A missing layer raises an error.    

#### Ordering and filtering. 

**drop_all_wt**: bool. 
If True, leaves out samples that were called and have no mutation in any of mut_cols. Raises if none remain.  

**drop_uncalled**: bool.  
If True (default), leaves out samples without a call in any of mut_cols.  

**sort_genes**: bool.   
If True, sorts genes by mutation frequency (most frequent first).    

**sort_samples**: {"mut_first", "burden", "none"}.   
How to order samples when not using group blocks:   
- "mut_first": lexicographic “mutation-first” ordering across genes (Scanpy/oncoprint-style)
- "burden": sort by total mutation count per sample (descending)
- "none": keep current order.  
	
**max_samples**: int | None.  
If set and too many samples remain, truncates to the first max_samples after filtering.  

####Group blocks. 

**groupby**: str | None. 
Categorical obs key used to define sample blocks (e.g. subtype).  

**group_order**: Sequence[str] | None.  
If provided, orders group blocks in this exact order.    

**group_blocks**: bool. 
If True (and groupby provided), keeps groups contiguous and sorts within each group using within_group_sort.   

**within_group_sort**: {"mut_first", "burden", "none"}. 
Ordering applied within each group block.  

####Styling and sizing. 

**show_sample_labels**: bool. 
If True, show sample names along the x-axis (can get crowded).  

**mut_color / wt_color**: str. 
Colors for mutated / wild-type cells.  

**grid_color**: str. 
Minor gridline color.  

**expr_cmap**: str. 
Colormap for expression track.  

**expr_vmin / expr_vmax**: float | None. 
Manual bounds for expression color scaling.  

**expr_zscore**: bool. 
If True, z-score each expression gene across samples before plotting.  

**cell_size**: float | None.  
Inches per sample (column). If None, chosen automatically to keep width manageable.    

**row_height**: float.  
Inches per mutation row (gene) in the mutation panel.   

**expr_row_height**: float.    
Inches per expression-row (gene) in the expression track.    

**top_annotation_height**: float.  
Height (in inches) of the group strip when groupby is used.    

**title**: str | None.  
Plot title (default: "Oncoprint").   

##Output

**save**: str | Path | None.  
If provided, saves the figure to this path (creates parent directories).   

**save_dpi**: int | None.  
Override DPI used for saving. If too large, may be reduced to satisfy max_pixels.    

**max_pixels**: int.  
Maximum allowed pixel dimension (width or height) when saving.   

**show**: bool.  
If True, calls plt.show().   

## Returns
- fig: matplotlib.figure.Figure
- ax: matplotlib.axes.Axes. 
The main mutation-panel axis.  
- with `return_data=True`, also a dict with the plotted tables: `mutations`, `expression`, `groups` and `frequency`.  

## Raises
- KeyError if groupby is set but not present in adata.obs.
- ValueError if drop_all_wt=True and no samples have any mutations in mut_cols.  

- ValueError if a mutation column holds anything other than 1, 0 or a missing value.  

## Examples

1) Basic oncoprint from obs mutation calls
```python
bk.pl.oncoprint(
    adata,
    mut_cols=["TP53_mut", "KRAS_mut", "EGFR_mut"],
)
```

2) Mutation-first ordering + subtype blocks
```python
bk.pl.oncoprint(
    adata,
    mut_cols=["TP53_mut", "RB1_mut", "PIK3CA_mut"],
    groupby="Subtype",
    group_blocks=True,
    within_group_sort="mut_first",
)
```

3) Add expression tracks for marker genes
```python
bk.pl.oncoprint(
    adata,
    mut_cols=["TP53_mut", "RB1_mut", "KRAS_mut"],
    expr_genes=["MKI67", "EPCAM", "VIM"],
    layer="log1p_cpm",
    expr_zscore=True,
)
```

```{figure} /_static/oncoprint_plus_expr.png
:alt: Oncoprint
:width: 600px
:align: center
```

Oncoprint plus expression of selected genes. 

4) Cap samples for very large cohorts and save safely
```python
bk.pl.oncoprint(
    adata,
    mut_cols=mut_cols,
    max_samples=300,
    save="oncoprint.png",
    save_dpi=200,
    show=False,
)
```
