"""Zero-shot Novae on one MERFISH slide (default Pt43), saved for comparison against Chen's hubType.

Usage:  python novae_pt43.py [donor_id]
Output: novae_<donor>.h5ad in this folder: obs (Chen's metadata + Novae leaves/domains),
        obsm["novae_latent"] (niche embedding) and obsm["spatial"]. No expression matrix.
"""
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import novae
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

DONOR = sys.argv[1] if len(sys.argv) > 1 else "Pt43"
DATA = Path(__file__).resolve().parent.parent / "nsclc.h5ad"
OUT = Path(__file__).resolve().parent / f"novae_{DONOR}.h5ad"
RADIUS_UM = 80  # drop Delaunay edges longer than this (coordinates are in µm)
N_DOMAINS = [4, 6, 8, 10, 15]

t0 = time.time()
def stamp(msg):
    print(f"[{time.time() - t0:7.1f}s] {msg}", flush=True)

# --- Load one donor's cells with raw counts; Novae applies normalize_total + log1p itself ---
full = ad.read_h5ad(DATA, backed="r")
idx = np.where((full.obs["donor_id"] == DONOR).values)[0]
adata = ad.AnnData(
    X=full.layers["counts"][idx],
    obs=full.obs.iloc[idx].copy(),
    var=pd.DataFrame(index=full.var_names.copy()),
    obsm={"spatial": np.asarray(full.obsm["spatial"][idx])},
)
full.file.close()
stamp(f"loaded {adata.n_obs:,} cells x {adata.n_vars} genes for {DONOR}")

# --- Spatial graph ---
novae.spatial_neighbors(adata, radius=RADIUS_UM)
stamp("built spatial graph")

# --- Pretrained human model, zero-shot ---
model = novae.Novae.from_pretrained("prism-oncology/novae-human-0")
stamp("loaded novae-human-0")

model.compute_representations(adata, zero_shot=True, accelerator="cpu", num_workers=0)
stamp("computed representations")

# --- Domains at several granularities, scored against Chen's hubType ---
rows = []
for n in N_DOMAINS:
    key = model.assign_domains(adata, n_domains=n, key_added=f"novae_domains_{n}")
    lab = adata.obs[key].astype(str)
    ok = adata.obs[key].notna().values  # cells without a valid neighbourhood get NaN
    rows.append({
        "n_domains": n,
        "found": adata.obs[key].nunique(),
        "ARI_hubType": adjusted_rand_score(adata.obs["hubType"][ok], lab[ok]),
        "NMI_hubType": normalized_mutual_info_score(adata.obs["hubType"][ok], lab[ok]),
        "ARI_type_lvl1": adjusted_rand_score(adata.obs["type_lvl1"][ok], lab[ok]),
    })
stamp("assigned domains")
print(pd.DataFrame(rows).round(3).to_string(index=False), flush=True)

# --- Save without the expression matrix (it's in nsclc.h5ad) ---
out = ad.AnnData(obs=adata.obs, obsm={k: adata.obsm[k] for k in ("spatial", "novae_latent") if k in adata.obsm})
for c in out.obs.columns:
    if out.obs[c].dtype == object:
        out.obs[c] = out.obs[c].astype(str)
out.write_h5ad(OUT)
stamp(f"saved {OUT.name}")
