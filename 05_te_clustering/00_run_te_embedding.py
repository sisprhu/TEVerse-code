# Read Stellarscope exclusive matrices and supplied cell-type labels.
from pathlib import Path

import anndata as ad
import harmonypy as hm
import pandas as pd
import scanpy as sc
import snapatac2 as snap
from scipy.io import mmread
from scipy.sparse import hstack

tissue = "adrenal"
samples = ["sample_01", "sample_02"]
input_dir = Path("inputs") / tissue
output_dir = Path("outputs/05_te_clustering") / tissue
output_dir.mkdir(parents=True, exist_ok=True)
# Representative tissue settings; use the feature counts and dimensions for your tissue.
min_cells, n_hvg, n_comps = 10, 150000, 30
joint_n_hvg = n_hvg  # Example setting; choose the variable-feature count for the combined matrix.
use_harmony = tissue not in {"bile_duct", "cortex", "retina"}

parts = []
for sample in samples:
    folder = Path("outputs/04_te_quantification") / sample
    barcodes = pd.read_table(folder / "barcodes.tsv", header=None)[0].astype(str)
    features = pd.read_table(folder / "features.tsv", header=None)[0].astype(str)
    counts = mmread(folder / "exclusive.mtx").T.tocsr()
    obs = pd.DataFrame({"sample": sample}, index=barcodes + "_" + sample)
    parts.append(ad.AnnData(counts, obs=obs, var=pd.DataFrame(index=features)))
te = ad.concat(parts, join="outer")
te = te[:, te.var_names != "__no_feature"].copy()
labels = pd.read_table(input_dir / "cell_annotations.tsv", index_col=0)
te = te[te.obs_names.intersection(labels.index)].copy()
te.obs["standard_anno"] = labels.loc[te.obs_names, "standard_anno"]

# Filter unexpressed cells and rare loci, then retain raw counts separately.
sc.pp.filter_cells(te, min_counts=1)
sc.pp.filter_genes(te, min_cells=min_cells)
te.layers["counts"] = te.X.copy()
sc.pp.normalize_total(te, target_sum=1e4)
sc.pp.log1p(te)
sc.pp.highly_variable_genes(te, flavor="seurat", n_top_genes=n_hvg, batch_key="sample")

# Calculate a TE-only spectral embedding and a two-dimensional UMAP.
snap.tl.spectral(te, n_comps=n_comps, features="highly_variable", random_state=42)
representation = "X_spectral"
if use_harmony:
    te.obsm["X_spectral_harmony"] = hm.run_harmony(
        te.obsm["X_spectral"], te.obs, vars_use=["sample"],
        max_iter_harmony=20, random_state=42,
    ).Z_corr
    representation = "X_spectral_harmony"
snap.tl.umap(te, use_rep=representation, random_state=42)
te.write_h5ad(output_dir / "te_embedding.h5ad")

# Match gene and TE count matrices for co-expression analyses.
# Supply a gene object retaining all gene counts, rather than only the selected HVGs.
gene = sc.read_h5ad(input_dir / "gene_counts.h5ad")
shared = gene.obs_names.intersection(te.obs_names)
gene_counts = gene.layers["counts"] if "counts" in gene.layers else gene.X
combined_counts = hstack([
    gene_counts[gene.obs_names.get_indexer(shared)],
    te[shared].layers["counts"],
]).tocsr()
features = pd.DataFrame(index=list(gene.var_names) + list(te.var_names))
features["feature_type"] = ["Gene Expression"] * gene.n_vars + ["TE Expression"] * te.n_vars
joint = ad.AnnData(combined_counts, obs=te.obs.loc[shared].copy(), var=features)
joint.layers["counts"] = joint.X.copy()
sc.pp.normalize_total(joint, target_sum=1e4)
sc.pp.log1p(joint)
sc.pp.highly_variable_genes(joint, flavor="seurat", n_top_genes=joint_n_hvg, batch_key="sample")
snap.tl.spectral(joint, n_comps=30, features="highly_variable", random_state=42)
representation = "X_spectral"
if use_harmony:
    joint.obsm["X_spectral_harmony"] = hm.run_harmony(
        joint.obsm["X_spectral"], joint.obs, vars_use=["sample"], max_iter_harmony=20
    ).Z_corr
    representation = "X_spectral_harmony"
snap.tl.umap(joint, use_rep=representation, random_state=42)
joint.write_h5ad(output_dir / "gene_te_embedding.h5ad")
