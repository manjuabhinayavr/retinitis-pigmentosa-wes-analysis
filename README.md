# Whole-Exome Sequencing Analysis of Retinitis Pigmentosa

Reanalysis of 10 public whole-exome sequencing samples (BioProject [PRJNA690657](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA690657)) to find candidate variants for retinitis pigmentosa (RP), compared with the original study ([Ma et al., 2021](https://doi.org/10.1186/s12920-021-00874-6)).

**Author:** ManjuAbhinaya VR (individual project)

> Research and learning project. The findings are **not a clinical diagnosis**.

## Workflow

1. Download reads from SRA
2. Quality check (FastQC, MultiQC)
3. Align to GRCh38.p14 (BWA-MEM)
4. Sort and mark duplicates (SAMtools, GATK)
5. Call and jointly genotype variants (GATK)
6. Variant QC (BCFtools)
7. Annotate (Ensembl VEP website)
8. Keep retinal disorder genes (PanelApp panel 307) and make a shortlist
9. Check reads and ClinVar
10. Preliminary ACMG/AMP classification

## Tools

| Tool | Version |
|---|---|
| FastQC / MultiQC | 0.12.1 / 1.35 |
| BWA | 0.7.19 |
| SAMtools / BCFtools | 1.24 / 1.24 |
| GATK | 4.6.2.0 |
| Ensembl VEP | web version |

## Key numbers

| Measure | Value |
|---|---|
| Joint-called records | 409,051 |
| Annotated variants | 401,730 |
| Variants in retinal disorder genes | 7,688 |
| Shortlist | 189 rows (183 unique) |

## Outcome by sample

| Sample | Main candidate | Outcome |
|---|---|---|
| SRR13386205 | None | Unresolved |
| SRR13386222 | USH2A, two variants | Probable |
| SRR13386223 | PRPH2 | Likely explained |
| SRR13386232 | No adequate pair | Unresolved |
| SRR13386247 | TULP1, two variants | Probable (weak reads) |
| SRR13386293 | ABCA4, two variants | Probable |
| SRR13386294 | EYS, two variants | Likely explained |
| SRR13386324 | EYS, two variants | Likely explained |
| SRR13386347 | PDE6B, two variants | Likely explained |
| SRR13386355 | RP1, one variant | Probable |

The variants listed in Table S1 of the original study (7 of these samples) were recovered.

## Scripts

| File | Step |
|---|---|
| [01_fastq_download.sh](scripts/01_fastq_download.sh) | FASTQ download commands |
| [02_pilot_alignment.sh](scripts/02_pilot_alignment.sh) | Pilot alignment, SRR13386205 |
| [03_alignment_example.sh](scripts/03_alignment_example.sh) | Alignment command, SRR13386222 (example) |
| [04_process_remaining8.sh](scripts/04_process_remaining8.sh) | Batch script: alignment and duplicate marking (process_remaining8.sh) |
| [05_run_haplotypecaller_batch.sh](scripts/05_run_haplotypecaller_batch.sh) | Batch script: HaplotypeCaller (run_haplotypecaller_batch.sh) |
| [06_joint_genotyping.sh](scripts/06_joint_genotyping.sh) | HaplotypeCaller, CombineGVCFs and GenotypeGVCFs commands |
| [07_validate_gvcf.sh](scripts/07_validate_gvcf.sh) | GVCF validation loop |
| [08_variant_qc.sh](scripts/08_variant_qc.sh) | Variant QC and genotype masking commands |
| [09_rename_chromosomes.sh](scripts/09_rename_chromosomes.sh) | Chromosome renaming commands |
| [10_pick_genes.py](scripts/10_pick_genes.py) | pick_genes.py |
| [11_shortlist.py](scripts/11_shortlist.py) | shortlist.py |
| [12_read_check.sh](scripts/12_read_check.sh) | Read-level check of all shortlist rows |
| [13_check_eys.py](scripts/13_check_eys.py) | check_eys.py |
| [14_rp1_check.sh](scripts/14_rp1_check.sh) | RP1 two-call check |
| [15_clinvar_match.sh](scripts/15_clinvar_match.sh) | ClinVar matching script |
| [16_coverage.py](scripts/16_coverage.py) | Gene coverage (coverage.py) |

## How to use

- Scripts are shared as they were used. They expect the project folder `~/RP_WES_Project` and conda environments `ngs_env` and `gatk_env`.
- Input files are not included (reads, reference genome, BAM, VCF, gene list, PanelApp table, chromosome map).
- Some early commands were not saved, so this is not a one-command pipeline.

## Limitations

- Only 10 selected samples.
- Phase of variant pairs not confirmed (no family data).
- Low coverage in some samples may hide variants.
- Copy number and structural variants not analysed.
- No Sanger sequencing or functional validation.
- ACMG/AMP classification is preliminary.
- ClinVar was checked using the 28 December 2026 release.

## Acknowledgement

AI tools (ChatGPT and Claude) were used for help with commands, checks and report writing.
