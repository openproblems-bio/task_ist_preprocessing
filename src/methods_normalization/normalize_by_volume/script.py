import numpy as np
import anndata as ad
import scanpy as sc
from scipy import sparse
from scipy.sparse import issparse
from scanpy._utils import view_to_actual
from sklearn.utils import sparsefuncs

## VIASH START
par = {
  'input_spatial_aggregated_counts': 'resources_test/task_ist_preprocessing/mouse_brain_combined/spatial_aggregated_counts.h5ad',
  'input_cell_volumes': 'resources_test/task_ist_preprocessing/mouse_brain_combined/cell_volumes.h5ad',
  'output': 'spatial_norm_counts.h5ad',

  'target_volume': None,
}
meta = {
  'name': 'normalize_by_volume',
}
## VIASH END

assert par['input_cell_volumes'] is not None, 'Volume input is required for this normalization method.'


### Function definition ###

def normalize_by_volume(
    adata: ad.AnnData,
    target_volume: float | None = None,
    volume_key: str = 'volume',
    key_added: str | None = None,
    layer: str | None = None,
    inplace: bool = True,
) -> np.ndarray | sparse.spmatrix | None:
    """Normalize counts by cell volume
    
    Parameters
    ----------
    adata : AnnData
        The annotated data matrix of shape `n_obs` x `n_vars`.
        Rows correspond to cells and columns to genes.
    target_volume
        If `None`, after normalization, each observation (cell) has a
        volume equal to the median of cell volumes. Note that when providing
        a float value it is crucial to know in which spatial units the cell volume 
        was calculated.
    volume_key : str
        Name of the field in `adata.obs` where the cell volume (or area) is stored, 
        by default 'volume'
    key_added
        Name of the field in `adata.obs` where the normalization factor is
        stored.
    layer
        Layer to normalize instead of `X`. If `None`, `X` is normalized.
    inplace
        Whether to update `adata` or return dictionary with normalized copies of
        `adata.X` and `adata.layers`.
    
    
    Returns
    -------
    np.ndarray
        If ``inplace=True``, ``adata.X`` (or ``adata.layers[layer]``) is reassigned with the
        normalized values and ``None`` is returned.
        Otherwise, returns the normalized numpy array or sparse matrix
    """
    
    view_to_actual(adata)
    
    X = adata.X if (layer is None) else adata.layers[layer]
    
    assert volume_key in adata.obs.columns, f"key {volume_key} not found in adata.obs"
    assert not adata.obs[volume_key].isnull().any(), "Nan values found in adata.obs[volume_key]. All cells must have valid volumes."
    assert (adata.obs[volume_key] > 0).all(), "All cell volumes in adata.obs[volume_key] must be > 0"
    
    if target_volume is None:
        target_volume = adata.obs[volume_key].median()
    
    volumes = adata.obs[volume_key].values.copy()
    norm_factors = target_volume / volumes
    
    # Always scale a float copy and assign it back. `inplace_row_scale` only reaches `adata`
    # when it mutates the stored array itself, and that cannot be relied on: counts are
    # float32 (basic_count_aggregation) while `norm_factors` is float64, and the cast that
    # reconciles them returns a NEW matrix. Scaling that copy without writing it back made
    # this function a silent no-op -- `layers['normalized']` stayed equal to the raw counts
    # and only log1p was applied. Both branches use `norm_factors` so dense and sparse
    # inputs land on the same scale (the dense branch used to divide by `volumes` alone,
    # dropping `target_volume`, and `np.divide(..., out=X)` additionally failed on ints).
    if issparse(X):
        X_norm = X.astype(norm_factors.dtype) if X.dtype != norm_factors.dtype else X.copy()
        sparsefuncs.inplace_row_scale(X_norm, norm_factors)
    else:
        # np.asarray(..., dtype=) may return X itself when the dtype already matches; the
        # multiplication allocates a new array either way, so X is never written through.
        X_norm = np.asarray(X, dtype=norm_factors.dtype) * norm_factors[:, None]

    if key_added:
        adata.obs[key_added] = norm_factors

    if not inplace:
        return X_norm

    if layer is None:
        adata.X = X_norm
    else:
        adata.layers[layer] = X_norm


### Main function ###

print('Reading input files', flush=True)
adata = ad.read_h5ad(par['input_spatial_aggregated_counts'])
adata_volume = ad.read_h5ad(par['input_cell_volumes'])
assert adata.obs["cell_id"].astype(int).sort_values().equals(adata_volume.obs["cell_id"].astype(int).sort_values()), "Cell IDs do not match"
adata.obs["volume"] = adata_volume.obs.loc[adata.obs["cell_id"].astype(str), "volume"]

print('Normalizing by volume', flush=True)
adata.layers['normalized'] = adata.layers['counts'].copy()
normalize_by_volume(adata, layer="normalized", target_volume=par["target_volume"])

# Guard against this step silently degrading back into a no-op: if the cells do not all
# have the same volume, the scaled layer MUST differ from the counts it was copied from.
# This is checked before log1p, which is monotonic and would mask nothing but is easier to
# reason about on raw scaled values.
if adata.obs["volume"].nunique() > 1 and adata.layers["counts"].sum() > 0:
    max_abs_diff = abs(adata.layers["normalized"] - adata.layers["counts"]).max()
    assert max_abs_diff > 0, (
        "normalize_by_volume had no effect: layers['normalized'] still equals "
        "layers['counts'] even though cell volumes differ."
    )

sc.pp.log1p(adata, layer="normalized")

print('Writing output', flush=True)
adata.write(par['output'])