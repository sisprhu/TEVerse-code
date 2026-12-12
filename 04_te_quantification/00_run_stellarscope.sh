#!/usr/bin/env bash
# Quantify one sample after supplying its accepted barcodes and cell-type labels.
set -euo pipefail

SAMPLE=${1:?Supply a sample identifier}
INPUT=inputs/$SAMPLE
OUTPUT=outputs/04_te_quantification/$SAMPLE
BAM=outputs/01_preprocessing/$SAMPLE/Aligned.sortedByCoord.out.bam
TE_GTF=inputs/reference/TEVerse_chm13v2_TE_annotation.gtf
mkdir -p "$OUTPUT"

# Sort reads after restricting the BAM to accepted cell barcodes.
stellarscope cellsort --nproc 8 --tempdir /tmp \
    --outfile "$OUTPUT/cellsorted.bam" "$BAM" "$INPUT/barcodes.tsv"

# Load alignments, deduplicate UMIs and save a checkpoint.
stellarscope assign --exp_tag "$SAMPLE" --outdir "$OUTPUT" \
    --skip_em --feature_type exon --stranded_mode F \
    --whitelist "$INPUT/barcodes.tsv" --updated_sam \
    "$OUTPUT/cellsorted.bam" "$TE_GTF"

# Fit with cell-type pooling, retaining assignments above the confidence cutoff.
stellarscope resume --exp_tag "${SAMPLE}_celltype" --outdir "$OUTPUT" \
    --nproc 12 --pooling_mode celltype --celltype_tsv "$INPUT/barcode_celltype.tsv" \
    --reassign_mode best_conf --conf_prob 0.95 --max_iter 500 --updated_sam \
    "$OUTPUT/${SAMPLE}-checkpoint.dedup_umi.pickle"

# Prioritize gene counts when resolving gene-TE UMI conflicts.
stellarscope resolve --checkpoint "$OUTPUT/${SAMPLE}_celltype-checkpoint.final.pickle" \
    --updated_bam "$OUTPUT/${SAMPLE}-tmp_tele.bam" \
    --counts_mtx "$OUTPUT/${SAMPLE}_celltype-TE_counts.mtx" \
    --features_tsv "$OUTPUT/${SAMPLE}_celltype-features.tsv" \
    --barcodes_tsv "$OUTPUT/${SAMPLE}_celltype-barcodes.tsv" \
    --reassign_mode best_conf --out_prefix "$OUTPUT/counts"
cp "$OUTPUT/${SAMPLE}_celltype-features.tsv" "$OUTPUT/features.tsv"
cp "$OUTPUT/${SAMPLE}_celltype-barcodes.tsv" "$OUTPUT/barcodes.tsv"
cp "$OUTPUT/counts.exclusive.mtx" "$OUTPUT/exclusive.mtx"
