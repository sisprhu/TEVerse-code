# Read matched TE expression and accessibility matrices from the joint object.
from pathlib import Path

import anndata as ad
import mudata as mu
import numpy as np
import pandas as pd
import scanpy as sc
import SEACells
import snapatac2 as snap
from scipy import sparse

tissue = "adrenal"
output_dir = Path("outputs/09_peak_te_links") / tissue
output_dir.mkdir(parents=True, exist_ok=True)
joint = mu.read_h5mu(Path("outputs/07_joint_integration") / tissue / "te_peaks.h5mu")
rna, atac = joint.mod["rna"], joint.mod["atac"]
atac = atac[rna.obs_names].copy()
labels = pd.Series(index=rna.obs_names, dtype="object")
summary = []

# Construct metacells separately within each sample and annotated cell type.
for (sample, celltype), barcodes in rna.obs.groupby(
    ["sample", "standard_anno"], observed=True
).groups.items():
    expression, accessibility = rna[barcodes].copy(), atac[barcodes].copy()
    prefix = f"{sample}-{celltype}-"
    status = "single_small_group"
    assignment = pd.Series(prefix + "SEACell-0", index=barcodes)
    if len(barcodes) >= 100:
        try:
            sc.pp.filter_genes(expression, min_cells=2)
            sc.pp.filter_genes(accessibility, min_cells=2)
            sc.pp.highly_variable_genes(
                expression, flavor="seurat", n_top_genes=expression.n_vars // 3, batch_key="sample"
            )
            snap.pp.select_features(accessibility, n_features=accessibility.n_vars // 3)
            accessibility.obsm["X_te_joint"] = snap.tl.multi_spectral(
                [expression, accessibility], features=["highly_variable", "selected"],
                n_comps=30, weighted_by_sd=True, random_state=42,
            )[1]
            model = SEACells.core.SEACells(
                accessibility, build_kernel_on="X_te_joint",
                n_SEACells=len(barcodes) // 50 + 1, n_waypoint_eigs=4,
                convergence_epsilon=1e-5, use_gpu=False,
            )
            model.construct_kernel_matrix()
            model.initialize_archetypes()
            model.fit(min_iter=10, max_iter=500)
            assignment = prefix + accessibility.obs["SEACell"].astype(str)
            status = "SEACells"
        except Exception as error:
            # Preserve a single aggregate when the group cannot be partitioned.
            status = "single_fallback"
            print(sample, celltype, type(error).__name__)
    labels.loc[barcodes] = assignment.reindex(barcodes)
    summary.append((sample, celltype, len(barcodes), status))

# Sum raw RNA and ATAC counts using the same metacell assignments.
assert labels.notna().all()
codes, names = pd.factorize(labels, sort=True)
aggregation = sparse.csr_matrix(
    (np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(names), len(codes))
)
obs = rna.obs[["sample", "standard_anno"]].copy()
obs["metacell"] = labels
obs = obs.drop_duplicates("metacell").set_index("metacell").loc[names]
rna_mc = ad.AnnData(aggregation @ rna.layers["counts"], obs=obs.copy(), var=rna.var.copy())
atac_mc = ad.AnnData(aggregation @ atac.layers["counts"], obs=obs.copy(), var=atac.var.copy())
rna_mc.write_h5ad(output_dir / "rna_metacells.h5ad")
atac_mc.write_h5ad(output_dir / "atac_metacells.h5ad")
labels.to_csv(output_dir / "cell_to_metacell.tsv", sep="\t", header=["metacell"])
pd.DataFrame(summary, columns=["sample", "cell_type", "n_cells", "assignment"]).to_csv(
    output_dir / "metacell_groups.tsv", sep="\t", index=False
)
