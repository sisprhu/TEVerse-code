# Select the expression modality and its matching peak matrix.
from pathlib import Path

import harmonypy as hm
import scanpy as sc
import snapatac2 as snap
from mudata import MuData

tissue = "adrenal"
modality = "te"  # Use "gene" for gene + peak integration.
n_comps = 40 if modality == "te" else 30
use_harmony = tissue not in {"bile_duct", "cortex", "retina"}
input_dir = Path("inputs") / tissue
output_dir = Path("outputs/07_joint_integration") / tissue
output_dir.mkdir(parents=True, exist_ok=True)
expression_file = (Path("outputs/05_te_clustering") / tissue / "te_embedding.h5ad"
                   if modality == "te" else Path("outputs/03_snrna_processing") / tissue / "gene_embedding.h5ad")
expression = sc.read_h5ad(expression_file)
peaks = sc.read_h5ad(Path("outputs/06_atac_processing") / tissue / "peak_embedding.h5ad")
shared = expression.obs_names.intersection(peaks.obs_names)
rna, atac = expression[shared].copy(), peaks[shared].copy()

# Compute a multispectral representation using the selected features of each modality.
rna.X = rna.layers["counts"].copy()
sc.pp.normalize_total(rna, target_sum=1e4)
sc.pp.log1p(rna)
key = f"X_{modality}_joint"
atac.obsm[key] = snap.tl.multi_spectral(
    [rna, atac], features=["highly_variable", "selected"], n_comps=n_comps,
    weighted_by_sd=True, random_state=42,
)[1]

# Correct sample effects where applicable; calculate UMAP for either case.
representation = key
if use_harmony:
    atac.obsm[key + "_harmony"] = hm.run_harmony(
        atac.obsm[key], atac.obs, vars_use=["sample"], max_iter_harmony=20
    ).Z_corr
    representation = key + "_harmony"
snap.tl.umap(atac, use_rep=representation, random_state=42)
MuData({"rna": rna, "atac": atac}).write_h5mu(output_dir / f"{modality}_peaks.h5mu")
