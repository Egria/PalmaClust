import os
import warnings
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
from .parameters import Parameters

def preprocess(params: Parameters):
    """
    Read a raw .h5ad into AnnData, ensure X is sparse CSR (cells x genes),
    set bookkeeping, and write a clean 'raw.h5ad' copy to the output folder.
    """
    # --- read ---
    try:
        adata = ad.read_h5ad(params.raw_filename, backed=None)  # load into memory
    except Exception as e:
        raise IOError(f"Failed to read h5ad file: {e}")

    if params.gene_name_column in adata.var.columns:
        names = adata.var[params.gene_name_column]
        if names.isna().any():
            raise ValueError(f"Missing gene names in var[{params.gene_name_column!r}]")
        adata.var_names = pd.Index(names.astype(str))

    # Ensure unique names (AnnData best practice)
    if not adata.var_names.is_unique:
        adata.var_names_make_unique()
    if not adata.obs_names.is_unique:
        adata.obs_names_make_unique()

    # --- ensure sparse CSR (cells x genes) & compact dtype ---
    X = adata.X
    if sp.issparse(X):
        # Prefer CSR for fast row ops; ensure compact dtypes
        X = X.tocsr(copy=False)
    else:
        # Convert dense to sparse (this can be large if X is huge and dense)
        X = sp.csr_matrix(X)
    # Use int32 if counts are integers; otherwise keep original dtype
    if np.issubdtype(X.dtype, np.integer):
        X.data = X.data.astype(np.int32, copy=False)
    adata.X = X

    # Never remove an arbitrary output tree. Explicit overwrite only replaces
    # files produced by this run; unrelated files remain intact.
    from pathlib import Path
    out = Path(params.output_folder).resolve()
    source = Path(params.raw_filename).resolve()
    if source == out or out in source.parents:
        raise ValueError("Input h5ad must not be inside the output directory")
    if out.exists() and any(out.iterdir()) and not params.overwrite_output:
        raise FileExistsError(f"Output directory is not empty: {out}; use a new folder or overwrite_output=true")
    out.mkdir(parents=True, exist_ok=True)

    print(f"Counts of {adata.n_vars:,} genes and {adata.n_obs:,} cells read from {params.raw_filename}")
    return (adata.X, adata.obs[params.cell_type_column].index,
            adata.var.index, adata.obs[params.cell_type_column])
