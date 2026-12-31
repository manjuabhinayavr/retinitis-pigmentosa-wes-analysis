#!/bin/bash

cd ~/RP_WES_Project || exit 1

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

for SAMPLE in "${SAMPLES[@]}"; do

    echo "======================================"
    echo "Processing: $SAMPLE"
    echo "======================================"

    OUT="variants/gvcf/${SAMPLE}.g.vcf.gz"
    LOG="variants/logs/${SAMPLE}_HaplotypeCaller.log"

    if [ -s "$OUT" ] && [ -s "${OUT}.tbi" ]; then
        echo "Complete GVCF and index already exist. Skipping."
        continue
    elif [ -e "$OUT" ] || [ -e "${OUT}.tbi" ]; then
        echo "ERROR: Incomplete existing output for $SAMPLE. Stopping."
        exit 1
    fi

    if [ ! -s "alignment/${SAMPLE}_markdup.bam" ]; then
        echo "ERROR: BAM missing for $SAMPLE"
        exit 1
    fi

    conda run -p ~/miniconda3/envs/gatk_env --no-capture-output gatk \
    --java-options "-Xmx4g" HaplotypeCaller \
    -R reference/GCF_000001405.40_GRCh38.p14_genomic.fna \
    -I "alignment/${SAMPLE}_markdup.bam" \
    -O "$OUT" \
    -ERC GVCF \
    --native-pair-hmm-threads 2 \
    > "$LOG" 2>&1

    if [ $? -eq 0 ] && [ -s "$OUT" ] && [ -s "${OUT}.tbi" ]; then
        echo "SUCCESS: $SAMPLE completed"
    else
        echo "FAILED or incomplete: $SAMPLE"
        echo "Check log: $LOG"
        exit 1
    fi

done

echo "ALL REMAINING SAMPLES PROCESSED"
