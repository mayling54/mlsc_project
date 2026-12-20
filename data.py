"""Loading helpers. Reads nsclc.h5ad only (never the raw .mtx files)."""
import anndata as ad
import numpy as np
import pandas as pd

from . import config

OBS_COLS = ["donor_id", "hubID", "hubType", "type_lvl1", "type_lvl2"]


def _open():
    if not config.H5AD.exists():
        raise FileNotFoundError(
            f"{config.H5AD} not found. Download the data and build it with "
            "`python -m aim2.build_h5ad` (see README), or set AIM2_DATA_DIR.")
    return ad.read_h5ad(config.H5AD, backed="r")


def load_cells() -> pd.DataFrame:
    """Cell table: donor_id, hubID, hubType, type_lvl1, type_lvl2, x, y (μm), row (index into h5ad)."""
    a = _open()
    obs = a.obs[OBS_COLS].copy()
    for c in OBS_COLS:
        obs[c] = obs[c].astype(str)
    xy = np.asarray(a.obsm["spatial"], dtype=np.float64)
    obs["x"], obs["y"] = xy[:, 0], xy[:, 1]
    obs["row"] = np.arange(len(obs))
    a.file.close()
    return obs


def load_expression(rows: np.ndarray, drop_genes=None):
    """Log-normalized expression (.X) for the given h5ad rows, as a CSR float32 matrix.

    Returns (matrix, gene_names). `drop_genes` are removed from the columns.
    """
    a = _open()
    genes = np.asarray(a.var_names)
    order = np.argsort(rows)
    X = a.X[rows[order]]                      # backed reads need sorted rows
    X = X[np.argsort(order)].astype(np.float32)
    a.file.close()
    if drop_genes:
        keep = ~np.isin(genes, list(drop_genes))
        X, genes = X[:, keep], genes[keep]
    return X.tocsr(), genes
