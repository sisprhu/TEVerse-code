# Merge tissue TE count matrices on the union of their feature identifiers.
from pathlib import Path

import anndata as ad
import pandas as pd
import scanpy as sc
import snapatac2 as snap

# Two columns: tissue and file. Each file contains raw counts with sample-qualified barcodes.
inputs = pd.read_table("inputs/tissue_te_files.tsv")
output_dir = Path("outputs/12_cross_tissue")
output_dir.mkdir(parents=True, exist_ok=True)
parts = []
for row in inputs.itertuples():
    data = sc.read_h5ad(row.file)
    if "counts" in data.layers:
        data.X = data.layers["counts"].copy()
    data.obs["tissue"] = row.tissue
    parts.append(data)
atlas = ad.concat(parts, join="outer", fill_value=0)
assert atlas.obs_names.is_unique
atlas.layers["counts"] = atlas.X.copy()

# Select variable TE loci and compute the shared spectral embedding.
sc.pp.normalize_total(atlas, target_sum=1e4)
sc.pp.log1p(atlas)
sc.pp.highly_variable_genes(
    atlas, flavor="seurat", n_top_genes=1300000, batch_key="sample"
)
snap.tl.spectral(atlas, features="highly_variable", n_comps=50, random_state=42)

# Integrate samples with Scanorama and compute a tissue-spanning UMAP.
snap.pp.scanorama_integrate(
    atlas, batch="sample", use_rep="X_spectral", key_added="X_spectral_scanorama"
)
snap.tl.umap(atlas, use_rep="X_spectral_scanorama",
             key_added="umap_spectral_scanorama", random_state=42)
atlas.write_h5ad(output_dir / "te_atlas.h5ad")
