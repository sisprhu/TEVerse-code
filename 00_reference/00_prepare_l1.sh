#!/usr/bin/env bash
# Compare insertion sequences with L1 consensuses and lift insertion coordinates.
set -euo pipefail

INPUT=inputs/reference
OUTPUT=outputs/00_reference
mkdir -p "$OUTPUT"

# Run for each source collection before combining and reconciling its retained insertions.
blastn -query "$INPUT/published_l1_insertions.fa" \
    -subject "$INPUT/l1_subfamily_consensus.fa" -outfmt 6 \
    -out "$OUTPUT/l1_consensus_alignments.tsv"
awk '!seen[$1]++' "$OUTPUT/l1_consensus_alignments.tsv" > "$OUTPUT/l1_first_hits.tsv"

# The chain converts hg38 coordinates to T2T-CHM13v2.0.
liftOver "$INPUT/insertions_hg38.bed" "$INPUT/grch38-chm13v2.chain" \
    "$OUTPUT/insertions_chm13v2.bed" "$OUTPUT/unmapped_insertions.bed"

# Retained sequences and mapped positions form curated_l1_insertions.tsv for 01_build_l1_contigs.py.
