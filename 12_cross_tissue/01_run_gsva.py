# Read raw pseudobulk counts and their broad cell-class labels.
from pathlib import Path

import numpy as np
import pandas as pd
from gseapy.gse import gsva_rs

# Counts are TE loci x sample-by-broad-class units; keep units containing at least 10 nuclei.
counts = pd.read_table("inputs/te_pseudobulk_counts.tsv", index_col=0)
metadata = pd.read_table("inputs/pseudobulk_metadata.tsv", index_col=0)
metadata = metadata.loc[counts.columns]
term2loci = pd.read_table("inputs/reference/te_subfamily_loci.tsv", header=None)
subfamilies = term2loci.groupby(0)[1].apply(list).to_dict()
output_dir = Path("outputs/12_cross_tissue/gsva")
output_dir.mkdir(parents=True, exist_ok=True)

# Normalize each pseudobulk to 10,000 counts and log-transform before GSVA.
totals = counts.sum(axis=0)
assert (totals > 0).all()
expression = np.log1p(counts.div(totals, axis=1) * 1e4)
# gsva_rs arguments select a Gaussian kernel, mx_diff=True and abs_rnk=False.
result = gsva_rs(
    list(expression.index), expression.to_numpy(), subfamilies,
    True, False, True, False, 1.0, 1, len(expression), 14,
)
scores = pd.DataFrame(np.nan, index=expression.columns, columns=sorted(subfamilies))
for entry in result.summaries:
    scores.loc[expression.columns[entry.index], entry.term] = entry.es

# Average within broad classes and standardize each subfamily across classes.
means = scores.groupby(metadata["broad_class"], observed=True).mean()
sd = means.std(axis=0, ddof=0).replace(0, np.nan)
z_scores = (means - means.mean(axis=0)) / sd
scores.to_csv(output_dir / "pseudobulk_gsva.tsv", sep="\t")
means.to_csv(output_dir / "class_means.tsv", sep="\t")
z_scores.to_csv(output_dir / "class_zscores.tsv", sep="\t")
