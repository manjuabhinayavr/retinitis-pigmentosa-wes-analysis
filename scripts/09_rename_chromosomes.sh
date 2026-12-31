cd ~/RP_WES_Project/variants/joint
bcftools index -f -t RP_cohort.tags.vcf.gz
regions=$(cut -d' ' -f1 chr_map.txt | paste -sd,)
bcftools view -r "$regions" RP_cohort.tags.vcf.gz -Ou | \
  bcftools annotate --rename-chrs chr_map.txt -Oz -o RP_cohort.renamed.vcf.gz
bcftools view RP_cohort.renamed.vcf.gz | awk '/^#/ || n++ < 1000' | \
  bcftools view -Oz -o test_1000.vcf.gz
