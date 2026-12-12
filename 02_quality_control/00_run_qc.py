# Inputs: one sample of CellBender counts and ATAC fragments.
from pathlib import Path

import numpy as np
import scanpy as sc
import scrublet as scr
import snapatac2 as snap
from scipy.stats import median_abs_deviation

sample = "sample_01"
input_dir = Path("inputs")
output_dir = Path("outputs/02_quality_control") / sample
output_dir.mkdir(parents=True, exist_ok=True)

# Example thresholds; replace these with the sample-specific QC settings.
min_genes, min_cells, max_pct_mito, n_mads = 200, 3, 10, 5
doublet_threshold = 0.3
min_tsse, min_fragments, max_fragments = 5, 2000, 100000

# Calculate RNA metrics and remove low-quality cells.
rna = sc.read_10x_h5(input_dir / sample / "cellbender_filtered.h5")
rna.var_names_make_unique()
rna.var["mt"] = rna.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(
    rna, qc_vars=["mt"], percent_top=[20], log1p=True, inplace=True
)
exclude = np.zeros(rna.n_obs, dtype=bool)
for metric in ["log1p_total_counts", "log1p_n_genes_by_counts", "pct_counts_in_top_20_genes"]:
    values = rna.obs[metric].to_numpy()
    exclude |= np.abs(values - np.median(values)) > n_mads * median_abs_deviation(values)
exclude |= rna.obs["pct_counts_mt"].to_numpy() > max_pct_mito
rna = rna[~exclude].copy()
sc.pp.filter_cells(rna, min_genes=min_genes)
sc.pp.filter_genes(rna, min_cells=min_cells)

# Score RNA doublets; inspect the score distribution before selecting a cutoff.
detector = scr.Scrublet(rna.X)
scores, _ = detector.scrub_doublets(
    min_counts=2, min_cells=3, min_gene_variability_pctl=85, n_prin_comps=30
)
rna.obs["doublet_score"] = scores
rna = rna[scores <= doublet_threshold].copy()

# Filter ATAC fragments by fragment count, TSS enrichment and doublet score.
atac = snap.pp.import_fragments(
    input_dir / sample / "atac_fragments.tsv.gz",
    chrom_sizes=input_dir / "reference/chrom_sizes.tsv",
    sorted_by_barcode=True,
)
snap.metrics.tsse(atac, input_dir / "reference/genes.gtf")
snap.pp.filter_cells(
    atac, min_tsse=min_tsse, min_counts=min_fragments, max_counts=max_fragments
)
snap.pp.add_tile_matrix(atac, bin_size=5000)
snap.pp.select_features(atac)
snap.pp.scrublet(atac, features=atac.var["selected"].to_numpy(), random_state=42)
snap.pp.filter_doublets(atac)

# Retain matched nuclei and attach a sample-qualified index to both modalities.
rna.obs_names = rna.obs_names.str.replace(r"-1$", "", regex=True)
atac.obs_names = atac.obs_names.str.replace(r"-1$", "", regex=True)
shared = rna.obs_names.intersection(atac.obs_names)
rna, atac = rna[shared].copy(), atac[shared].copy()
for data in [rna, atac]:
    data.obs["sample"] = sample
    data.obs_names = data.obs_names.astype(str) + "_" + sample
rna.write_h5ad(output_dir / "rna_qc.h5ad")
atac.write_h5ad(output_dir / "atac_qc.h5ad")
