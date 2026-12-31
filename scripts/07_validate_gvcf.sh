for f in variants/gvcf/*.g.vcf.gz; do
    sample=$(basename "$f" .g.vcf.gz)
    echo "Validating $sample"
    conda run -p ~/miniconda3/envs/gatk_env gatk ValidateVariants \
        -R reference/GCF_000001405.40_GRCh38.p14_genomic.fna \
        -V "$f" \
        --validation-type-to-exclude ALLELES \
        -gvcf \
        > "variants/logs/${sample}_ValidateVariants.log" 2>&1
    if [ $? -eq 0 ]; then
        echo "PASS: $sample"
    else
        echo "FAILED: $sample"
        break
    fi
done
