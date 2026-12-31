# SRR13386205 (ENA)
wget -c "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR133/005/SRR13386205/SRR13386205_1.fastq.gz"
wget -c --tries=10 --waitretry=15 --timeout=120 -O SRR13386205_2.fastq.gz "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR133/005/SRR13386205/SRR13386205_2.fastq.gz"

# Example from SRA
prefetch SRR13386294 --output-directory raw_data
fasterq-dump raw_data/SRR13386294/SRR13386294.sra --split-files --threads 4 --outdir fastq
