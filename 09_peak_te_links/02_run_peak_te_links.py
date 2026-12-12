# Define candidate regions around TE features using SCENIC+ search space.
from pathlib import Path
import pickle
import subprocess

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import false_discovery_control, t
from scenicplus.data_wrangling.gene_search_space import get_search_space

tissue = "adrenal"
output_dir = Path("outputs/09_peak_te_links") / tissue
rna_file = output_dir / "rna_metacells.h5ad"
rna = sc.read_h5ad(rna_file)
with open(output_dir / "cistopic.pkl", "rb") as handle:
    cistopic = pickle.load(handle)
# TE annotation is supplied in SCENIC+ gene-annotation format, using locus_id as Gene.
te_annotation = pd.read_table("inputs/reference/te_search_annotation.tsv")
chrom_sizes = pd.read_table("inputs/reference/chromsizes_scenicplus.tsv")
search_space = get_search_space(
    scplus_region=set(cistopic.region_names), scplus_genes=set(rna.var_names),
    gene_annotation=te_annotation, chromsizes=chrom_sizes,
    upstream=(1000, 150000), downstream=(1000, 150000),
)
search_file = output_dir / "search_space.tsv"
search_space.to_csv(search_file, sep="\t", index=False)

# Prepare paired metacell expression/accessibility and estimate GBM importance and Pearson r.
mudata_file = output_dir / "metacell_multiome.h5mu"
links_file = output_dir / "region_to_te.tsv"
subprocess.run([
    "scenicplus", "prepare_data", "prepare_GEX_ACC",
    "--cisTopic_obj_fname", str(output_dir / "cistopic.pkl"),
    "--GEX_anndata_fname", str(rna_file), "--out_file", str(mudata_file),
    "--do_not_use_raw_for_GEX_anndata",
], check=True)
subprocess.run([
    "scenicplus", "grn_inference", "region_to_gene",
    "--multiome_mudata_fname", str(mudata_file),
    "--search_space_fname", str(search_file), "--temp_dir", str(output_dir / "tmp"),
    "--out_region_to_gene_adjacencies", str(links_file),
    "--importance_scoring_method", "GBM", "--correlation_scoring_method", "PR", "--n_cpu", "24",
], check=True)

# Test correlations and adjust P values across all candidate pairs in the tissue.
links = pd.read_table(links_file)
rho = links["rho"].to_numpy(dtype=float)
assert rna.n_obs > 2 and np.isfinite(rho).all()
df = rna.n_obs - 2
statistic = rho * np.sqrt(df / np.clip(1 - rho**2, 1e-12, None))
links["p_value"] = 2 * t.sf(np.abs(statistic), df)
links["fdr"] = false_discovery_control(links["p_value"].to_numpy(), method="bh")
links.to_csv(output_dir / "peak_te_links.tsv", sep="\t", index=False)
