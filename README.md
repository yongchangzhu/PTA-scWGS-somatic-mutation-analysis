# PTA scWGS Somatic Mutation Analysis

This repository contains preprocessing for paired-end PTA single-cell whole-genome sequencing. It prepares one indexed BAM per cell for downstream somatic variant calling with SCAN2.

## Prerequisites

- Linux, Bash, util-linux flock, and standard command-line tools. Slurm is needed only for batch submission.
- BWA-MEM, SAMtools, Picard, and the GATK 3 launcher named `gatk3` on PATH. The original workflow ran with BWA 0.7.15-r1140, Picard 2.9.2-SNAPSHOT, and GATK 3.5-0-g36282e4. Use GATK 3 for the realignment and PrintReads commands.
- BWA-indexed GRCh37 + hs37d5 decoy FASTA, with a matching FASTA index and sequence dictionary. Use a GRCh37 dbSNP known-sites VCF (the original was `common_all_20180423.vcf`) with its GATK 3 Tribble index. Reference chromosome names use `1` through `22`, `X`, `Y`, and `MT` without a prefix.

## Run preprocessing

Copy `config.example.sh` to `config.sh` and set the absolute FASTQ, output, scratch, reference, and known-sites paths. Use paths visible from Slurm compute nodes. Put each cell's files in its own directory under `FASTQ_BASE_DIR`, as shown for the example cell `CELL001`.

```text
CELL001/
  CELL001_1.fastq.gz
  CELL001_2.fastq.gz
```

Preview Slurm jobs, submit them, or run one cell inside a suitable allocation.

```bash
bash scripts/submit_fastq2bam_batch.sh config.sh --dry-run
bash scripts/submit_fastq2bam_batch.sh config.sh
bash scripts/fastq2bam.sh config.sh CELL001
```

The workflow aligns reads with BWA-MEM `-M`, coordinate-sorts them, sets one read group per cell, and marks duplicates while retaining their records. GATK 3 realigns indels on chromosomes 1–22, X, Y, and MT. The resulting chromosome BAMs are merged before dbSNP-based base-quality recalibration. PrintReads applies the recalibration table.

Every successful cell has `<cell>_final.bam`, `<cell>_final.bai`, `<cell>_dup.metrics`, and `<cell>_qc_summary.tsv` under `OUT_BASE_DIR/<cell>/`. The scripts retain intermediates in `SCRATCH_BASE_DIR/<cell>_tmp/`. If alignment and BQSR table creation have already finished and PrintReads needs to be repeated, use the following command inside an allocation with comparable resources. It uses the saved `<cell>_realign.bam` and `<cell>.bqsr.table`. Move any incomplete final BAM from an earlier workflow out of the way before retrying. Completed indexed BAMs are skipped.

```bash
bash scripts/fastq2bam_resume4_printreads.sh config.sh CELL001
```

## QC

Per-cell QC checks BAM integrity, a mapping rate of at least 90%, and exact read-count agreement between the merged realigned BAM and the recalibrated BAM. The realignment intervals omit decoy and other off-target contigs. Duplicate fractions outside 1–99% are reported as warnings during per-cell processing.

Recompute cohort-level mapping and duplication summaries from the final BAMs and Picard metrics within a suitable allocation.

```bash
bash scripts/collect_qc.sh config.sh
```

The resulting `OUT_BASE_DIR/all_qc_summary.tsv` flags a mapping rate below 90% or a reported Picard duplication rate outside 1–99%, and labels missing duplication metrics `NA`. Legacy output folders with final BAMs and optional Picard metrics are valid inputs. The per-cell QC records the read-count check, which requires the realigned intermediate. For downstream SCAN2 calling, supply the PTA cell BAMs alongside matched bulk BAMs using the intended autosomal intervals.
