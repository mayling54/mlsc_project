"""Paths and constants for Aim 2 (cell graphs + GNN on stem-immunity hubs).

Paths are built with pathlib so the same code runs on macOS and Windows.
Set the environment variable AIM2_DATA_DIR to override the data folder.
"""
import os
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent


def _find_data_dir() -> Path:
    """Folder holding nsclc.h5ad. Missing data is only an error when the data is read
    (see data.py), so figures can be redrawn from the saved results without it."""
    if os.environ.get("AIM2_DATA_DIR"):
        return Path(os.environ["AIM2_DATA_DIR"]).expanduser()
    candidates = [
        PROJECT_DIR / "data",                               # default for a fresh clone
        Path.home() / "Desktop" / "nsclc",                  # macOS laptop
        Path.home() / "Documents" / "MLSCSG" / "project",   # Windows machine
    ]
    for c in candidates:
        if (c / "nsclc.h5ad").exists():
            return c
    return candidates[0]


DATA_DIR = _find_data_dir()
H5AD = DATA_DIR / "nsclc.h5ad"

FIG_DIR = PROJECT_DIR / "figures" / "aim2"
RES_DIR = PROJECT_DIR / "results" / "aim2"
CACHE_DIR = RES_DIR / "cache"          # git-ignored: graph datasets, checkpoints
for _d in (FIG_DIR, RES_DIR, CACHE_DIR):
    _d.mkdir(parents=True, exist_ok=True)

PATIENTS = ["Pt38", "Pt43", "Pt67", "Pt73"]

# Hub labels. In the korsunskylab repo, `hybrid_hub` is the stem-immunity hub
# (Figures.ipynb renames it `stem_immunity_hub`; the Fig. 5 heatmap is titled
# "Stem-immunity Hub Colocalization"), and `immune_hub` is the "Immunity Hub".
STEM_HUB = "hybrid_hub"
NONSTEM_HUB = "immune_hub"
HUB_LABEL = {STEM_HUB: 1, NONSTEM_HUB: 0}

# Colocalization (Chen et al. Methods + IntraHubLocalization.ipynb)
MAX_EDGE_UM = 30.0
N_PERM = 1000

# Genes that define the hubs (tile clustering markers). Removed for feature set B.
# Core list from the paper (CXCL9/10/11, CCL19, CCR7, TCF7) plus CCL21, the other
# CCR7 ligand on the same chemokine axis.
HUB_GENES = ["CXCL9", "CXCL10", "CXCL11", "CCL19", "CCL21", "CCR7", "TCF7"]

# Paper cell-type names -> type_lvl2 labels in this dataset
MREG = "LAMP3+CCL19+ mreg DC"
REPORTED_PAIRS = [
    # (index type, partner type, paper FDR)
    (MREG, "TCF7+ CD4 T", 8.4e-9),
    (MREG, "Treg", 1.0e-7),
    ("CXCL10+ Macrophage", "CD8 T", 0.013),   # paper: TCF7- CD8+ T == "CD8 T" here
]
