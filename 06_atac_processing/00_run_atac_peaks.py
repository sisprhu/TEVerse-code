# Assemble fragment-backed ATAC samples and transfer the supplied cell labels.
from pathlib import Path

import harmonypy as hm
import numpy as np
import omicverse as ov
import pandas as pd
import pyranges as pr
import snapatac2 as snap
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

tissue = "adrenal"
samples = ["sample_01", "sample_02"]
input_dir = Path("inputs") / tissue
output_dir = Path("outputs/06_atac_processing") / tissue
output_dir.mkdir(parents=True, exist_ok=True)
n_features, n_comps = 150000, 30
use_harmony = tissue not in {"bile_duct", "cortex", "retina"}

sample_files = [(sample, str(Path("outputs/02_quality_control") / sample / "atac_qc.h5ad"))
                for sample in samples]
dataset = snap.AnnDataSet(adatas=sample_files, filename=str(output_dir / "atac.h5ads"))
labels = pd.read_table(input_dir / "cell_annotations.tsv", index_col=0)
dataset.obs["cell_type"] = labels.loc[dataset.obs_names, "standard_anno"].to_numpy()

# Call cell-type peaks, merge intervals and count fragments in the merged peaks.
chrom_sizes = pd.read_table("inputs/reference/chrom_sizes.tsv", header=None, index_col=0)[1].to_dict()
snap.tl.macs3(dataset, groupby="cell_type")
merged = snap.tl.merge_peaks(dataset.uns["macs3"], chrom_sizes=chrom_sizes)
peaks = snap.pp.make_peak_matrix(dataset, use_rep=merged["Peaks"])
peaks.obs["sample"] = labels.loc[peaks.obs_names, "sample"].to_numpy()
peaks.obs["standard_anno"] = labels.loc[peaks.obs_names, "standard_anno"].to_numpy()
peaks.layers["counts"] = peaks.X.copy()
dataset.close()

# Select variable peaks, compute a spectral representation and calculate UMAP.
snap.pp.select_features(peaks, n_features=n_features)
snap.tl.spectral(peaks, n_comps=n_comps, random_state=42)
representation = "X_spectral"
if use_harmony:
    peaks.obsm["X_spectral_harmony"] = hm.run_harmony(
        peaks.obsm["X_spectral"], peaks.obs, vars_use=["sample"], max_iter_harmony=20
    ).Z_corr
    representation = "X_spectral_harmony"
snap.tl.umap(peaks, use_rep=representation, random_state=42)
peaks.write_h5ad(output_dir / "peak_embedding.h5ad")

# Identify marker peaks and compare TE overlap against all tested peaks.
ov.epi.tl.find_marker_features(peaks, group_by="standard_anno")
markers = peaks.uns["markers"].drop_duplicates(["group", "feature"]).reset_index(drop=True)
markers.to_csv(output_dir / "marker_peaks.tsv", sep="\t", index=False)
coordinates = markers["feature"].str.extract(
    r"^(?P<Chromosome>[^:]+):(?P<Start>\d+)-(?P<End>\d+)$"
).astype({"Start": int, "End": int})
background = coordinates.drop_duplicates()
universe = set(map(tuple, background.to_numpy()))
te = pr.read_gtf("inputs/reference/TEVerse_chm13v2_TE_annotation.gtf").df
te = te[te["Feature"].isin(["exon", "transcript"])]
overlaps = pr.PyRanges(background).join(
    pr.PyRanges(te[["Chromosome", "Start", "End", "subfamily_id"]])
).df
subfamily_peaks = {}
for subfamily, group in overlaps.groupby("subfamily_id", observed=True):
    subfamily_peaks[subfamily] = set(map(tuple, group[["Chromosome", "Start", "End"]].to_numpy()))

# Select marker peaks at FDR < 0.05 and log2 fold change > 0.5.
marker_mask = (markers["fdr"] < 0.05) & (markers["log2_fc"] > 0.5)
rows = []
for celltype in markers.loc[marker_mask, "group"].unique():
    selected = marker_mask & (markers["group"] == celltype)
    marker_set = set(map(tuple, coordinates.loc[selected].to_numpy()))
    for subfamily in te["subfamily_id"].dropna().unique():
        hit = subfamily_peaks.get(subfamily, set())
        both, marker_only = len(marker_set & hit), len(marker_set - hit)
        other_hit = len(hit - marker_set)
        neither = len(universe) - both - marker_only - other_hit
        odds, pvalue = fisher_exact([[both, marker_only], [other_hit, neither]], alternative="greater")
        rows.append((celltype, subfamily, both, odds, pvalue))
enrichment = pd.DataFrame(rows, columns=["cell_type", "subfamily", "overlap", "odds_ratio", "p_value"])
if not enrichment.empty:
    enrichment["fdr"] = enrichment.groupby("cell_type")["p_value"].transform(
        lambda values: multipletests(values, method="fdr_bh")[1]
    )
enrichment.to_csv(output_dir / "marker_peak_te_enrichment.tsv", sep="\t", index=False)
