# Read cell-type differential expression and the complete tissue peak-TE link table.
from pathlib import Path

import numpy as np
import pandas as pd

tissue = "adrenal"
markers = pd.read_table(Path("outputs/08_te_gene_coexpression") / tissue / "markers.tsv")
links = pd.read_table(Path("outputs/09_peak_te_links") / tissue / "peak_te_links.tsv")
output_dir = Path("outputs/10_motif_enrichment") / tissue
for folder in ["marker_te", "links", "query", "background"]:
    (output_dir / folder).mkdir(parents=True, exist_ok=True)

# Select marker TEs and positive, high-scoring peak-TE links.
is_te = markers["gene"].str.contains(r"\([+-]\)chr(?:\d+|X|Y):\d+-\d+", na=False)
markers = markers[is_te & (markers["p_val_adj"] < 0.05) & (markers["pct.1"] >= 0.01)]
positive = links[(links["fdr"] < 0.05) & (links["rho"] > 0.03)].copy()
positive["score"] = positive["importance"] * positive["rho"]
per_te = positive.groupby("target")["score"]
positive = positive[(positive["score"] > per_te.transform("quantile", 0.75))
                    | (per_te.transform("size") == 1)]
all_regions = pd.Series(links["region"].unique())

# Write a query peak set and non-query background for each cell type.
summary = []
for celltype, group in markers.groupby("cluster", observed=True):
    ranked = group.sort_values("avg_log2FC", ascending=False)
    ranked = ranked.head(int(np.ceil(len(ranked) * 0.75)))
    selected = ranked[ranked["avg_log2FC"] > 0.5].head(500)
    name = str(celltype).replace(" ", "_").replace("/", "_")
    selected[["gene"]].to_csv(output_dir / "marker_te" / f"{name}.txt", index=False, header=False)
    cell_links = positive[positive["target"].isin(selected["gene"])]
    cell_links.to_csv(output_dir / "links" / f"{name}.tsv", sep="\t", index=False)
    query = cell_links.groupby("region")["score"].max().sort_values(ascending=False).index
    if len(query) < 50:
        continue
    background = all_regions[~all_regions.isin(query)]
    if len(background) > 100000:
        background = background.sample(100000, random_state=42)
    for folder, regions in [("query", query), ("background", background)]:
        bed = pd.Series(regions).str.extract(r"^([^:]+):(\d+)-(\d+)$")
        assert bed.notna().all().all()
        bed.to_csv(output_dir / folder / f"{name}.bed", sep="\t", index=False, header=False)
    summary.append((celltype, len(query), len(background)))
pd.DataFrame(summary, columns=["cell_type", "query_peaks", "background_peaks"]).to_csv(
    output_dir / "peak_sets.tsv", sep="\t", index=False
)
