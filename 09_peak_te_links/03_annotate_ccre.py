# Read significant peak-TE links and a tissue-matched cCRE interval table.
from pathlib import Path

import numpy as np
import pandas as pd
import pyranges as pr

tissue = "adrenal"
output_dir = Path("outputs/09_peak_te_links") / tissue
links = pd.read_table(output_dir / "peak_te_links.tsv")
# cCRE fields: Chromosome, Start, End, group; coordinates are BED-style intervals.
ccre = pr.PyRanges(pd.read_table(Path("inputs") / tissue / "ccre.tsv"))
classes = ["dELS", "pELS", "PLS", "CA-CTCF", "CA-H3K4me3", "CA-TF", "CA-only"]

# Count each significant region once, including both positive and negative links.
regions = links.loc[links["fdr"] <= 0.05, "region"].drop_duplicates()
if regions.empty:
    raise ValueError("No significant linked regions")
coordinates = regions.str.extract(
    r"^(?P<Chromosome>[^:]+):(?P<Start>\d+)-(?P<End>\d+)$"
).astype({"Start": int, "End": int})
coordinates["region"] = regions.to_numpy()
annotations = pd.Series("no cCRE", index=regions.to_numpy(), name="ccre_class")
overlaps = pr.PyRanges(coordinates).join(ccre).df

# Assign the largest-overlap cCRE, with a fixed class order for ties.
if not overlaps.empty:
    overlaps["overlap"] = np.minimum(overlaps.End, overlaps.End_b) - np.maximum(overlaps.Start, overlaps.Start_b)
    overlaps["rank"] = overlaps["group"].map({name: i for i, name in enumerate(classes)}).fillna(len(classes))
    best = overlaps.sort_values(["region", "overlap", "rank"], ascending=[True, False, True])
    best = best.drop_duplicates("region").set_index("region")["group"]
    annotations.loc[best.index] = best.where(best.isin(classes), "Low-DNase only")
proportions = annotations.value_counts().reindex(classes + ["Low-DNase only", "no cCRE"], fill_value=0)
proportions = proportions / len(annotations)
annotations.to_csv(output_dir / "region_ccre_classes.tsv", sep="\t")
proportions.to_csv(output_dir / "ccre_proportions.tsv", sep="\t", header=["proportion"])
