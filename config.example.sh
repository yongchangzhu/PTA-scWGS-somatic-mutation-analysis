# Copy to config.sh and replace every placeholder with an absolute path.
FASTQ_BASE_DIR=/path/to/paired-fastqs
OUT_BASE_DIR=/path/to/bam-output
SCRATCH_BASE_DIR=/path/to/scratch
REF=/path/to/human_g1k_v37_decoy.fasta
DBSNP=/path/to/common_all_20180423.vcf

# Optional. Leave both unset if bwa, samtools, picard, and gatk3 are on PATH.
# CONDA_SH=/path/to/miniconda3/etc/profile.d/conda.sh
# CONDA_ENV=/path/to/fastq2bam-env

# Slurm settings. Unset SLURM_PARTITION uses the cluster default.
THREADS=8
SLURM_MEM=32G
SLURM_TIME=9-23:00:00
# SLURM_PARTITION=tier1q
# SLURM_LOG_DIR=/path/to/slurm-logs

# Maximum concurrent flagstat processes in collect_qc.sh.
QC_JOBS=8
