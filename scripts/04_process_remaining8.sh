#!/bin/bash

set -Eeuo pipefail

# Project locations
PROJECT="$HOME/RP_WES_Project"
BWA="$HOME/miniconda3/envs/ngs_env/bin/bwa"
SAMTOOLS="$HOME/miniconda3/envs/ngs_env/bin/samtools"
CONDA="$HOME/miniconda3/bin/conda"
GATK_ENV="$HOME/miniconda3/envs/gatk_env"

REFERENCE="$PROJECT/reference/GCF_000001405.40_GRCh38.p14_genomic.fna.gz"

# Eight samples to process
SAMPLES=(
    SRR13386223
    SRR13386232
    SRR13386247
    SRR13386293
    SRR13386294
    SRR13386324
    SRR13386347
    SRR13386355
)

cd "$PROJECT"

mkdir -p alignment results logs

echo "Starting RP WES batch processing"

# Check required tools and reference
[[ -x "$BWA" ]] || { echo "ERROR: BWA not found"; exit 1; }
[[ -x "$SAMTOOLS" ]] || { echo "ERROR: SAMtools not found"; exit 1; }
[[ -x "$CONDA" ]] || { echo "ERROR: Conda not found"; exit 1; }
[[ -s "$REFERENCE" ]] || { echo "ERROR: Reference not found"; exit 1; }
[[ -x "$GATK_ENV/bin/gatk" ]] || { echo "ERROR: GATK not found"; exit 1; }

# Check BWA index files
for ext in amb ann bwt pac sa; do
    [[ -s "${REFERENCE}.${ext}" ]] || {
        echo "ERROR: Missing BWA index: ${REFERENCE}.${ext}"
        exit 1
    }
done

# Check all inputs and prevent overwriting existing outputs
for SAMPLE in "${SAMPLES[@]}"; do

    R1="fastq/${SAMPLE}_1.fastq"
    R2="fastq/${SAMPLE}_2.fastq"

    [[ -s "$R1" && -s "$R2" ]] || {
        echo "ERROR: FASTQ files missing for $SAMPLE"
        exit 1
    }

    for output in \
        "alignment/${SAMPLE}_sorted.bam" \
        "alignment/${SAMPLE}_sorted.bam.bai" \
        "alignment/${SAMPLE}_markdup.bam" \
        "alignment/${SAMPLE}_markdup.bam.bai" \
        "results/${SAMPLE}_duplicate_metrics.txt" \
        "results/${SAMPLE}_flagstat.txt" \
        "logs/${SAMPLE}_bwa.log" \
        "logs/${SAMPLE}_sort.log" \
        "logs/${SAMPLE}_markdup.log"
    do
        [[ ! -e "$output" ]] || {
            echo "ERROR: Output already exists: $output"
            exit 1
        }
    done
done

# Process samples one by one
for SAMPLE in "${SAMPLES[@]}"; do

    echo "===================================="
    echo "Processing $SAMPLE"
    echo "===================================="

    R1="fastq/${SAMPLE}_1.fastq"
    R2="fastq/${SAMPLE}_2.fastq"

    SORTED="alignment/${SAMPLE}_sorted.bam"
    MARKDUP="alignment/${SAMPLE}_markdup.bam"
    METRICS="results/${SAMPLE}_duplicate_metrics.txt"

    # 1. BWA-MEM alignment and SAMtools sorting
    "$BWA" mem -t 4 \
        -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA\tLB:${SAMPLE}\tPU:${SAMPLE}" \
        "$REFERENCE" "$R1" "$R2" \
        2> "logs/${SAMPLE}_bwa.log" |
        "$SAMTOOLS" sort -@ 2 -o "$SORTED" - \
        2> "logs/${SAMPLE}_sort.log"

    # 2. Index sorted BAM
    "$SAMTOOLS" index -@ 2 "$SORTED"

    # 3. Mark duplicates using GATK
    "$CONDA" run -p "$GATK_ENV" --no-capture-output gatk MarkDuplicates \
        -I "$SORTED" \
        -O "$MARKDUP" \
        -M "$METRICS" \
        > "logs/${SAMPLE}_markdup.log" 2>&1

    # 4. Index duplicate-marked BAM
    "$SAMTOOLS" index -@ 2 "$MARKDUP"

    # 5. Validate final BAM
    "$SAMTOOLS" quickcheck -v "$MARKDUP"

    # 6. Save mapping and duplicate statistics
    "$SAMTOOLS" flagstat "$MARKDUP" \
        > "results/${SAMPLE}_flagstat.txt"

    echo "SUCCESS: $SAMPLE completed"

done

echo "===================================="
echo "ALL EIGHT SAMPLES COMPLETED"
echo "===================================="
