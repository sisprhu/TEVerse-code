# Build a cisTopic object from metacell accessibility counts.
from pathlib import Path
import pickle

import scanpy as sc
from pycisTopic.cistopic_class import create_cistopic_object
from pycisTopic.lda_models import evaluate_models, run_cgs_models_mallet

tissue = "adrenal"
output_dir = Path("outputs/09_peak_te_links") / tissue
mallet_path = "mallet"  # Use the path to your Mallet executable.
selected_topics = 40  # Representative choice; select the model for the tissue being analysed.
atac = sc.read_h5ad(output_dir / "atac_metacells.h5ad")
cistopic = create_cistopic_object(
    fragment_matrix=atac.X.T.tocsr(), cell_names=atac.obs_names.tolist(),
    region_names=atac.var_names.tolist(), path_to_blacklist=None, min_frag=1, min_cell=1,
    tag_cells=False,
)
cistopic.cell_data["sample"] = atac.obs["sample"].reindex(cistopic.cell_names).to_numpy()
cistopic.cell_data["cell_type"] = atac.obs["standard_anno"].reindex(cistopic.cell_names).to_numpy()

# Fit candidate topic models, inspect their scores and retain the selected model.
models = run_cgs_models_mallet(
    cistopic, n_topics=[5, 20, 40, 60, 80, 100, 130, 150, 180], n_cpu=24,
    n_iter=200, random_state=42, alpha=50, alpha_by_topic=True, eta=0.1,
    mallet_path=mallet_path,
)
selected = evaluate_models(models, select_model=selected_topics, return_model=True)
cistopic.add_LDA_model(selected)
with open(output_dir / "cistopic.pkl", "wb") as handle:
    pickle.dump(cistopic, handle)
