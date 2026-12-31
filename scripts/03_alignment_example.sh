set -o pipefail && bwa mem -t 4 \
  -R '@RG\tID:SRR13386222\tSM:SRR13386222\tPL:ILLUMINA\tLB:SRR13386222\tPU:SRR13386222' \
  reference/GCF_000001405.40_GRCh38.p14_genomic.fna.gz \
  fastq/SRR13386222_1.fastq fastq/SRR13386222_2.fastq \
  2> logs/SRR13386222_bwa.log | \
  samtools sort -@ 2 -o alignment/SRR13386222_sorted.bam -
samtools index -@ 2 alignment/SRR13386222_sorted.bam
samtools quickcheck -v alignment/SRR13386222_sorted.bam
samtools flagstat alignment/SRR13386222_sorted.bam
