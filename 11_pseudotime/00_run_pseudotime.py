# Select a lineage from a TE object with raw counts and supplied cell labels.
from pathlib import Path
import pickle

import monocle3 as m3
import numpy as np
import scanpy as sc
import snapatac2 as snap
from scipy.stats import false_discovery_control

tissue, lineage = "cortex", "excitatory"
celltypes = ["EN", "EN_Fetal_Early", "EN_Fetal_Late", "RG", "IPC"]
early_population = "RG"
# Representative lineage settings; graph parameters and early labels are lineage-specific.
min_cells, n_hvg, ncenter, nn_k = 15, 16000, 300, 30
output_dir = Path("outputs/11_pseudotime") / tissue / lineage
output_dir.mkdir(parents=True, exist_ok=True)
te = sc.read_h5ad(Path("inputs") / tissue / "te_embedding.h5ad")
lineage_data = te[te.obs["standard_anno"].isin(celltypes)].copy()
lineage_data.X = lineage_data.layers["counts"].copy()
sc.pp.filter_genes(lineage_data, min_cells=min_cells)

# Normalize, select variable loci and learn the principal trajectory graph.
m3.estimate_size_factors(lineage_data)
sc.pp.normalize_total(lineage_data, target_sum=1e4)
sc.pp.log1p(lineage_data)
sc.pp.highly_variable_genes(
    lineage_data, flavor="seurat", n_top_genes=n_hvg, batch_key="sample"
)
snap.tl.spectral(lineage_data, n_comps=50, features="highly_variable", random_state=42)
snap.tl.umap(lineage_data, random_state=42)
m3.cluster_cells(lineage_data, resolution=5e-6)
m3.learn_graph(lineage_data, use_partition=False, learn_graph_control={
    "ncenter": ncenter, "nn.k": nn_k, "prune_graph": True,
})

# Choose the graph node receiving the most cells from the designated early population.
closest = lineage_data.uns["monocle3"]["principal_graph_aux"]["UMAP"][
    "pr_graph_cell_proj_closest_vertex"
]["V1"].to_numpy()
early = lineage_data.obs["standard_anno"].astype(str).eq(early_population).to_numpy()
if not early.any():
    raise ValueError("The designated early population is absent from the lineage")
vertices, counts = np.unique(closest[early], return_counts=True)
root_node = f"Y_{int(vertices[np.argmax(counts)])}"
m3.order_cells(lineage_data, root_pr_nodes=[root_node])

# Test raw TE counts against the principal graph and adjust across loci.
lineage_data.X = lineage_data.layers["counts"].copy()
result = m3.graph_test(lineage_data, neighbor_graph="principal_graph", method="Moran_I")
ok = result["status"] == "OK"
result["q_value"] = 1.0
if ok.any():
    result.loc[ok, "q_value"] = false_discovery_control(
        result.loc[ok, "p_value"].to_numpy(), method="bh"
    )
result.to_csv(output_dir / "graph_test.tsv", sep="\t")
lineage_data.obs.to_csv(output_dir / "pseudotime_metadata.tsv", sep="\t")
# Graph objects are stored separately because they are not HDF5-serializable.
graph = lineage_data.uns.pop("monocle3")
with open(output_dir / "principal_graph.pkl", "wb") as handle:
    pickle.dump(graph, handle)
lineage_data.write_h5ad(output_dir / "trajectory.h5ad")
