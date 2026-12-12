# Read an explicit list of tissue embeddings and their metadata.
from pathlib import Path

import anndata as ad
import mudata as mu
import numpy as np
import pandas as pd
from scib_metrics.benchmark import BatchCorrection, Benchmarker

tissue = "adrenal"
# Columns: feature_set, file, modality, embedding_key. Leave modality empty for h5ad.
manifest = pd.read_table("inputs/embedding_manifest.tsv").query("tissue == @tissue")
output_dir = Path("outputs/05_te_clustering") / tissue
output_dir.mkdir(parents=True, exist_ok=True)
objects, keys = {}, {}
for row in manifest.itertuples():
    if pd.notna(row.modality):
        data = mu.read_h5mu(row.file, backed="r").mod[row.modality]
    else:
        data = ad.read_h5ad(row.file, backed="r")
    objects[row.feature_set] = data
    keys[row.feature_set] = row.embedding_key

# Use the same nuclei and cell labels for every feature set.
first = next(iter(objects.values()))
shared = first.obs_names
for data in objects.values():
    shared = shared.intersection(data.obs_names)
obs = first.obs.loc[shared, ["sample", "standard_anno"]].astype("category")
benchmark_data = ad.AnnData(np.zeros((len(shared), 1), dtype=np.float32), obs=obs)
for feature_set, data in objects.items():
    candidate = data.obs.loc[shared, ["sample", "standard_anno"]]
    assert np.array_equal(obs.astype(str).to_numpy(), candidate.astype(str).to_numpy())
    benchmark_data.obsm[feature_set] = data[shared].obsm[keys[feature_set]].copy()

# Run scIB without PCR comparison and save the unscaled metrics.
batch_metrics = None if obs["sample"].nunique() == 1 else BatchCorrection(pcr_comparison=False)
benchmark = Benchmarker(
    benchmark_data, batch_key="sample", label_key="standard_anno",
    embedding_obsm_keys=list(objects), batch_correction_metrics=batch_metrics,
    pre_integrated_embedding_obsm_key=next(iter(objects)), n_jobs=8, progress_bar=False,
)
benchmark.benchmark()
benchmark.get_results(min_max_scale=False).to_csv(output_dir / "scib_metrics.tsv", sep="\t")
for data in objects.values():
    if data.isbacked:
        data.file.close()
