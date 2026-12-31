set -o pipefail && bwa mem -t 4 reference/GCF_000001405.40_GRCh38.p14_genomic.fna.gz fastq/SRR13386205_1.fastq fastq/SRR13386205_2.fastq 2> logs/SRR13386205_bwa.log | samtools sort -@ 2 -o alignment/SRR13386205_sorted.bam -
samtools index -@ 2 alignment/SRR13386205_sorted.bam
gatk AddOrReplaceReadGroups -I alignment/SRR13386205_sorted.bam -O alignment/SRR13386205_RG.bam -ID SRR13386205 -LB SRR13386205 -PL ILLUMINA -PU SRR13386205 -SM SRR13386205
samtools index -@ 2 alignment/SRR13386205_RG.bam
gatk MarkDuplicates -I alignment/SRR13386205_RG.bam -O alignment/SRR13386205_markdup.bam -M results/SRR13386205_duplicate_metrics.txt
