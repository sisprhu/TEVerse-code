#!/usr/bin/env bash
# Build separate gene/ATAC and TE-alignment references.
set -euo pipefail

REFERENCE=inputs/reference
OUTPUT=outputs/00_reference
mkdir -p "$OUTPUT/star_index"

# ARC uses the original T2T FASTA and gene GTF listed in the supplied config.
cellranger-arc mkref --config="$REFERENCE/t2t.config" --memgb=128 --nthreads=16

# STAR uses the original reference plus the additional insertion-and-flank contigs.
cat "$REFERENCE/t2t.fa" "$OUTPUT/nonreference_l1_contigs.fa" > "$OUTPUT/t2t_plus_l1.fa"
STAR --runMode genomeGenerate --runThreadN 12 \
    --genomeDir "$OUTPUT/star_index" \
    --genomeFastaFiles "$OUTPUT/t2t_plus_l1.fa" \
    --sjdbGTFfile "$REFERENCE/genes.gtf"
