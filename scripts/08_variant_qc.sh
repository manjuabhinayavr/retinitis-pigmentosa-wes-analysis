bcftools +fill-tags variants/joint/RP_cohort.vcf.gz -Oz -o variants/joint/RP_cohort.tags.vcf.gz -- -t F_MISSING,AC,AN
bcftools view -v snps -m2 -M2 -Oz -o variants/filtered/RP_cohort.biallelic_snps.vcf.gz variants/joint/RP_cohort.tags.vcf.gz
bcftools filter -m + -s LowQD -e 'QD<2.0' -Oz -o variants/filtered/RP_cohort.snps.LowQD.vcf.gz variants/filtered/RP_cohort.biallelic_snps.vcf.gz
bcftools filter -m + -s HighFS -e 'FS>60' -Oz -o variants/filtered/RP_cohort.snps.LowQD_FS.vcf.gz variants/filtered/RP_cohort.snps.LowQD.vcf.gz
bcftools filter -m + -s HighSOR -e 'SOR>3' -Oz -o variants/filtered/RP_cohort.snps.LowQD_FS_SOR.vcf.gz variants/filtered/RP_cohort.snps.LowQD_FS.vcf.gz
bcftools filter -m + -s LowMQ -e 'MQ<40' -Oz -o variants/filtered/RP_cohort.snps.LowQD_FS_SOR_MQ.vcf.gz variants/filtered/RP_cohort.snps.LowQD_FS_SOR.vcf.gz
bcftools filter -m + -s LowMQRankSum -e 'MQRankSum < -12.5' -Oz -o variants/filtered/RP_cohort.snps.LowQD_FS_SOR_MQ_MQRankSum.vcf.gz variants/filtered/RP_cohort.snps.LowQD_FS_SOR_MQ.vcf.gz
bcftools filter -m + -s LowReadPosRankSum -e 'ReadPosRankSum < -8' -Oz -o variants/filtered/RP_cohort.snps.final.vcf.gz variants/filtered/RP_cohort.snps.LowQD_FS_SOR_MQ_MQRankSum.vcf.gz
bcftools view -v indels -m2 -M2 -Oz -o variants/filtered/RP_cohort.biallelic_indels.vcf.gz variants/joint/RP_cohort.tags.vcf.gz
bcftools filter -m + -s LowQD -e 'QD<2.0' -Oz -o variants/filtered/RP_cohort.indels.LowQD.vcf.gz variants/filtered/RP_cohort.biallelic_indels.vcf.gz
bcftools filter -m + -s HighFS -e 'FS>200' -Oz -o variants/filtered/RP_cohort.indels.LowQD_FS.vcf.gz variants/filtered/RP_cohort.indels.LowQD.vcf.gz
bcftools filter -m + -s LowReadPosRankSum -e 'ReadPosRankSum < -20' -Oz -o variants/filtered/RP_cohort.indels.final.vcf.gz variants/filtered/RP_cohort.indels.LowQD_FS.vcf.gz
bcftools +setGT variants/joint/RP_cohort.tags.vcf.gz -Oz -o variants/filtered/RP_cohort.genotype_masked_samplewise.vcf.gz -- -t q -n . -i 'FMT/DP<10 | FMT/GQ<20'
