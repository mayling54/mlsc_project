"""Leiden-resolution domains for a saved zero-shot Novae run (Novae recommends resolution over
tree level in zero-shot mode). Rebuilds the zero-shot prototypes from the saved novae_latent
(k-means, fixed seed, so no recomputation of representations), then adds
obs["novae_domains_res<r>"] for each resolution and saves the file in place.

Usage:  python novae_leiden.py [donor_id]
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import novae
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

DONOR = sys.argv[1] if len(sys.argv) > 1 else "Pt43"
PATH = Path(__file__).resolve().parent / f"novae_{DONOR}.h5ad"
RESOLUTIONS = [0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0]

adata = ad.read_h5ad(PATH)
saved_leaves = adata.obs["novae_leaves"].copy()

model = novae.Novae.from_pretrained("prism-oncology/novae-human-0")
model.assign_to_kmeans_prototypes(adata, reference="all")  # same call as zero-shot inference
same = (adata.obs["novae_leaves"].astype(str) == saved_leaves.astype(str)).mean()
print(f"rebuilt prototypes reproduce {same:.4%} of the saved leaf assignments", flush=True)

ok = adata.obs["novae_leaves"].notna().to_numpy()
hub = adata.obs["hubType"].astype(str).to_numpy()[ok]
ctype = adata.obs["type_lvl1"].astype(str).to_numpy()[ok]
rows = []
for r in RESOLUTIONS:
    key = model.assign_domains(adata, resolution=r)
    lab = adata.obs[key].astype(str).to_numpy()[ok]
    adata.obs[key] = adata.obs[key].astype("category")
    rows.append({"resolution": r, "domains": len(np.unique(lab)),
                 "ARI_hubType": adjusted_rand_score(hub, lab),
                 "NMI_hubType": normalized_mutual_info_score(hub, lab),
                 "ARI_type_lvl1": adjusted_rand_score(ctype, lab)})
print(pd.DataFrame(rows).round(3).to_string(index=False), flush=True)

adata.write_h5ad(PATH)
print(f"saved {PATH.name}", flush=True)
