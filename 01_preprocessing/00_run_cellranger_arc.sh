#!/usr/bin/env bash
# Run for one sample: bash 01_preprocessing/00_run_cellranger_arc.sh sample_01
set -euo pipefail

SAMPLE=${1:?Supply a sample identifier}
PROJECT_DIR=$PWD
INPUT=$PROJECT_DIR/inputs/$SAMPLE
OUTPUT=$PROJECT_DIR/outputs/01_preprocessing/$SAMPLE
REFERENCE=$PROJECT_DIR/inputs/reference
mkdir -p "$OUTPUT"

# libraries.csv identifies the RNA and ATAC libraries using absolute FASTQ paths.
(
    cd "$OUTPUT"
    cellranger-arc count --id="$SAMPLE" --reference="$REFERENCE/cellranger_arc_reference" \
        --libraries="$INPUT/libraries.csv" --localcores=12 --localmem=128
)

# Read 2 contains the transcript; read 1 contains the barcode and UMI.
STAR --runThreadN 12 --readFilesCommand zcat \
    --readFilesIn "$INPUT/R2.fastq.gz" "$INPUT/R1.fastq.gz" \
    --genomeDir "$PROJECT_DIR/outputs/00_reference/star_index" --outFileNamePrefix "$OUTPUT/" \
    --soloType CB_UMI_Simple --soloCBstart 1 --soloCBlen 16 \
    --soloUMIstart 17 --soloUMIlen 12 --soloBarcodeReadLength 0 \
    --soloCBwhitelist "$REFERENCE/gex_737K-arc-v1.txt" \
    --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \
    --soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR \
    --soloFeatures GeneFull_Ex50pAS SJ --soloCellFilter EmptyDrops_CR \
    --outFilterScoreMin 30 --limitOutSJcollapsed 5000000 \
    --outFilterMultimapNmax 500 --outFilterMultimapScoreRange 5 \
    --clipAdapterType CellRanger4 --outSAMunmapped Within \
    --outSAMattributes NH HI AS nM NM MD CR UR CB UB GX GN sS sQ sM CY UY \
    --outSAMtype BAM SortedByCoordinate
samtools index "$OUTPUT/Aligned.sortedByCoord.out.bam"

# CellBender-corrected gene matrices are the input to RNA QC in the next stage.
