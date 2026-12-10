"""Embed every cell of one donor with pretrained scGPT-human (no fine-tuning, no Harmony).

Same model, input and settings as the scGPT cell in fm_clustering.ipynb: log-normalized
expression (nsclc.h5ad .X, i.e. data/data.mtx.gz), gene symbols matched to the scGPT vocab,
CPU, no flash-attention. Needed for neighbourhood averaging, which requires all cells of a slide.

Usage:  python scgpt_donor.py [donor_id] [n_threads]
Output: X_scGPT_<donor>.npy and obs_names_<donor>.npy in this folder.
"""
import json
import os
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import torch

if not hasattr(os, "sched_getaffinity"):  # Windows: scGPT's DataLoader asks for the CPU count
    os.sched_getaffinity = lambda _: set()

import scgpt as scg
import scgpt.tasks.cell_emb as cell_emb

DONOR = sys.argv[1] if len(sys.argv) > 1 else "Pt43"
torch.set_num_threads(int(sys.argv[2]) if len(sys.argv) > 2 else 8)
HERE = Path(__file__).resolve().parent


class DictVocab(dict):
    """Minimal stand-in for scgpt's torchtext-based GeneVocab (same as in the notebook)."""

    @classmethod
    def from_file(cls, path):
        with open(path) as f:
            return cls(json.load(f))

    def append_token(self, token):
        self.setdefault(token, len(self))

    def set_default_index(self, index):
        self.default_index = index

    def __getitem__(self, token):
        return self.get(token, getattr(self, "default_index", None))

    def __call__(self, tokens):
        return [self[t] for t in tokens]


cell_emb.GeneVocab = DictVocab

t0 = time.time()
full = ad.read_h5ad(HERE.parent / "nsclc.h5ad", backed="r")
idx = np.where((full.obs["donor_id"] == DONOR).values)[0]
adata = ad.AnnData(
    X=full.X[idx],
    obs=pd.DataFrame(index=full.obs_names[idx].copy()),
    var=pd.DataFrame({"gene_name": full.var_names.copy()}, index=full.var_names.copy()),
)
full.file.close()
print(f"{DONOR}: embedding {adata.n_obs:,} cells with {torch.get_num_threads()} threads", flush=True)

np.random.seed(0)
emb = scg.tasks.embed_data(
    adata,
    HERE / "scGPT_human",
    gene_col="gene_name",
    batch_size=64,
    device="cpu",
    use_fast_transformer=False,
)
EM = np.asarray(emb.obsm["X_scGPT"])
np.save(HERE / f"X_scGPT_{DONOR}.npy", EM)
np.save(HERE / f"obs_names_{DONOR}.npy", adata.obs_names.to_numpy(dtype=str))
print(f"saved X_scGPT_{DONOR}.npy {EM.shape} in {(time.time() - t0) / 60:.1f} min", flush=True)

# Consistency check: cells also in the notebook's 25,000-cell embedding should match it.
old_names = np.load(HERE / "obs_names_25000.npy")
old = pd.DataFrame(np.load(HERE / "X_scGPT_25000.npy"), index=old_names)
shared = adata.obs_names.intersection(old.index)
if len(shared):
    new = pd.DataFrame(EM, index=adata.obs_names).loc[shared].to_numpy()
    cos = (new * old.loc[shared].to_numpy()).sum(1) / (
        np.linalg.norm(new, axis=1) * np.linalg.norm(old.loc[shared].to_numpy(), axis=1))
    print(f"check vs X_scGPT_25000.npy on {len(shared):,} shared cells: "
          f"median cosine {np.median(cos):.4f}, min {cos.min():.4f}", flush=True)
