#!/usr/bin/env bash
# Run HOMER after preparing the tissue-specific query and background BED files.
set -euo pipefail
shopt -s nullglob

TISSUE=${1:-adrenal}
BASE=outputs/10_motif_enrichment/$TISSUE
GENOME=inputs/reference/t2t.fa
for bed in "$BASE/query/"*.bed; do
    celltype=$(basename "$bed" .bed)
    background="$BASE/background/$celltype.bed"
    output="$BASE/homer/$celltype"
    mkdir -p "$output"
    findMotifsGenome.pl "$bed" "$GENOME" "$output" \
        -size given -len 8,10,12,14 -p 20 -bg "$background"
done
