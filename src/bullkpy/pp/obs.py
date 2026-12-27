from __future__ import annotations

from typing import Optional, Sequence, Tuple
import numpy as np
import pandas as pd
from anndata import AnnData
from ..logging import info, warn
from .._deprecated import renamed_kwargs


def standardize_tcga_obs(
    adata: AnnData,
    *,
    keys: Optional[Sequence[str]] = None,
    na_values: Tuple[str, ...] = ("NA", "N/A", "Unknown", "unknown", ""),
    strip: bool = True,
    lower: bool = False,
    copy: bool = False,
) -> Optional[AnnData]:
    """
    Standardize TCGA-like metadata in `adata.obs` (missing values, whitespace, casing).

    Parameters
    ----------
    adata
        AnnData with sample metadata in `.obs`.
    keys
        Which columns to standardize. If None, applies to all object/string columns.
    na_values
        Values to convert to pd.NA.
    strip
        Strip leading/trailing whitespace.
    lower
        Convert strings to lowercase (often false for TCGA labels).
    copy
        If True, returns a copy of AnnData.

    Returns
    -------
    AnnData | None
        Returns AnnData if copy=True else modifies in place and returns None.
    """
    ad = adata.copy() if copy else adata

    obs = ad.obs.copy()
    if keys is None:
        keys = [c for c in obs.columns if obs[c].dtype == object or pd.api.types.is_string_dtype(obs[c])]

    for k in keys:
        s = obs[k]
        if not (s.dtype == object or pd.api.types.is_string_dtype(s)):
            continue
        s = s.astype("string")

        if strip:
            s = s.str.strip()

        # normalize missingness
        s = s.replace(list(na_values), pd.NA)

        if lower:
            s = s.str.lower()

        obs[k] = s

    ad.obs = obs
    return ad if copy else None


@renamed_kwargs(out_key="key_added")
def obs_map_categories(
    adata: AnnData,
    *,
    key: str,
    mapping: dict,
    key_added: Optional[str] = None,
    inplace: bool = True,
) -> Optional[pd.Series]:
    """
    Map categories in `adata.obs[key]` to harmonized labels.

    Parameters
    ----------
    adata
        AnnData.
    key
        Column in `.obs` to map.
    mapping
        Dict mapping old values -> new values.
    key_added
        If provided, writes to `.obs[key_added]` instead of overwriting `key`.
    inplace
        If True, store in `.obs`; otherwise return mapped Series.

    Returns
    -------
    pd.Series | None
    """
    if key not in adata.obs:
        raise KeyError(f"{key!r} not found in adata.obs")

    s = adata.obs[key].astype("string").map(lambda x: mapping.get(x, x))
    if not inplace:
        return s

    target = key_added or key
    adata.obs[target] = pd.Categorical(s)
    return None


def one_per_patient(
    adata: AnnData,
    *,
    barcode_col: Optional[str] = None,
    sample_types: Sequence[str] = ("01", "03"),
    layer: Optional[str] = "counts",
) -> AnnData:
    """
    Keep one sample per patient, using TCGA sample barcodes.

    Survival models assume independent patients, and TCGA has normal, recurrent and replicate samples of some patients.
    The sample kept for each patient is the first by: position of its type in `sample_types`, then vial letter
    (A before B), then library size (largest first), then barcode.

    Parameters
    ----------
    adata
        AnnData with TCGA samples. Not modified.
    barcode_col
        Column of `.obs` with the barcodes (e.g. "TCGA-05-4244-01A"). Default: `obs_names`.
    sample_types
        Two-digit TCGA sample types to keep, in order of preference. The default keeps primary solid tumors (01) and
        primary blood cancers (03, used for LAML). Patients with none of these are left out.
    layer
        Layer with counts, used for the library size. Only needed when a patient has several samples with the same type
        and vial.

    Returns
    -------
    AnnData
        A copy with one sample per patient, in the original order.
    """
    if barcode_col is not None and barcode_col not in adata.obs:
        raise KeyError(f"{barcode_col!r} not found in adata.obs")
    if isinstance(sample_types, str):
        sample_types = (sample_types,)
    codes = [str(c) for c in sample_types]

    barcodes = pd.Series(adata.obs_names if barcode_col is None else adata.obs[barcode_col].to_numpy()).astype("string")
    parts = barcodes.str.extract(r"^(?P<patient>TCGA-\w{2}-\w{4})-(?P<type>\d{2})(?P<vial>[A-Z]?)(?:-|$)")
    bad = parts["patient"].isna().to_numpy()
    if bad.any():
        raise ValueError(
            f"{int(bad.sum())} of {len(barcodes)} names are not TCGA sample barcodes, e.g. {barcodes[bad].head(3).tolist()}"
        )

    rank = {c: i for i, c in reversed(list(enumerate(codes)))}
    d = parts.assign(barcode=barcodes, vial=parts["vial"].fillna(""), order=parts["type"].map(rank), size=0.0)
    d = d[d["order"].notna()]
    if d.empty:
        raise ValueError(f"No samples of type {codes}; found {sorted(parts['type'].unique())}")

    tied = d.duplicated(["patient", "type", "vial"], keep=False)
    if tied.any():
        if layer is not None and layer in adata.layers:
            rows = d.index[tied].to_numpy()
            d.loc[tied, "size"] = np.asarray(adata.layers[layer][rows].sum(axis=1)).ravel().astype(float)
        else:
            warn(f"one_per_patient: layer {layer!r} not found; samples with the same type and vial are chosen by barcode")

    d = d.assign(size=-d["size"]).sort_values(["patient", "order", "vial", "size", "barcode"], kind="stable")
    keep = np.sort(d.drop_duplicates("patient").index.to_numpy())
    info(
        f"one_per_patient: kept {len(keep)} of {adata.n_obs} samples "
        f"({adata.n_obs - len(d)} of other types, {len(d) - len(keep)} further samples of the same patients)"
    )
    return adata[keep].copy()
