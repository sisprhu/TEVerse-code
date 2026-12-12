# Combine QC-passing gene counts from samples of one tissue.
from pathlib import Path

import anndata as ad
import scanpy as sc

tissue = "adrenal"
samples = ["sample_01", "sample_02"]
output_dir = Path("outputs/03_snrna_processing") / tissue
output_dir.mkdir(parents=True, exist_ok=True)
n_hvg, n_comps = 3000, 50
# Apply the same tissue exception in the TE, ATAC and joint embedding scripts.
use_harmony = tissue not in {"bile_duct", "cortex", "retina"}

parts = [sc.read_h5ad(Path("outputs/02_quality_control") / sample / "rna_qc.h5ad")
         for sample in samples]
rna = ad.concat(parts, join="outer")
rna.layers["counts"] = rna.X.copy()

# Select variable genes on counts, then normalize and compute principal components.
sc.pp.highly_variable_genes(
    rna, flavor="seurat_v3", n_top_genes=n_hvg, batch_key="sample"
)
sc.pp.normalize_total(rna, target_sum=1e4)
sc.pp.log1p(rna)
rna.raw = rna.copy()
rna = rna[:, rna.var["highly_variable"]].copy()
sc.pp.scale(rna, max_value=10)
sc.tl.pca(rna, n_comps=n_comps, random_state=42)

# Correct sample effects where applicable and construct the neighbourhood graph.
representation = "X_pca"
if use_harmony:
    sc.external.pp.harmony_integrate(
        rna, key="sample", max_iter_harmony=20, random_state=42
    )
    representation = "X_pca_harmony"
sc.pp.neighbors(rna, n_pcs=40, n_neighbors=20, use_rep=representation, random_state=42)
sc.tl.umap(rna, min_dist=0.3, random_state=42)
for resolution in [0.25, 0.5, 1.0]:
    sc.tl.leiden(rna, resolution=resolution,
                 key_added=f"leiden_res_{resolution}", random_state=42)

# Save the embedding and export a table for supplying final cell-type labels.
rna.write_h5ad(output_dir / "gene_embedding.h5ad")
rna.obs.to_csv(output_dir / "cell_metadata.tsv", sep="\t")
# Downstream scripts use supplied labels in inputs/<tissue>/cell_annotations.tsv.
# Its index must match obs_names and its annotation column is standard_anno.
