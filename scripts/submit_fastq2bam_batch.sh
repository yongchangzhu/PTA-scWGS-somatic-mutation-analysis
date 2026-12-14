#!/usr/bin/env bash
set -eo pipefail

script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$script_dir/common.sh"
[[ $# -eq 1 || ( $# -eq 2 && $2 == --dry-run ) ]] ||
    fail "Usage: bash scripts/submit_fastq2bam_batch.sh CONFIG [--dry-run]"
config=$(absolute_config "$1")
load_config "$config"
: "${FASTQ_BASE_DIR:?Set FASTQ_BASE_DIR in the configuration}"
[[ -d $FASTQ_BASE_DIR ]] || fail "FASTQ directory not found: $FASTQ_BASE_DIR"
activate_tools

log_dir=${SLURM_LOG_DIR:-$OUT_BASE_DIR/logs}
if [[ ${2:-} != --dry-run ]]; then
    require_tools sbatch
    mkdir -p -- "$log_dir"
fi

resources=(--nodes=1 --ntasks=1 "--cpus-per-task=$THREADS"
    "--mem=${SLURM_MEM:-32G}" "--time=${SLURM_TIME:-9-23:00:00}")
if [[ -n ${SLURM_PARTITION:-} ]]; then
    resources+=("--partition=$SLURM_PARTITION")
fi

shopt -s nullglob
submitted=0
skipped=0
planned=0
for cell_dir in "$FASTQ_BASE_DIR"/*/; do
    sample=$(basename -- "$cell_dir")
    if ! valid_sample "$sample" ||
        [[ ! -s "$cell_dir${sample}_1.fastq.gz" || ! -s "$cell_dir${sample}_2.fastq.gz" ]]; then
        printf 'SKIP: %s has an invalid sample name or missing paired FASTQs.\n' "$sample"
        skipped=$((skipped + 1))
        continue
    fi

    set_sample_paths "$sample"
    if [[ -e $FINAL_BAM ]]; then
        require_tools samtools
        if has_indexed_bam; then
            printf 'SKIP: %s already has an indexed final BAM.\n' "$sample"
        else
            printf 'SKIP: %s has an incomplete final BAM to review at %s.\n' "$sample" "$FINAL_BAM" >&2
        fi
        skipped=$((skipped + 1))
        continue
    fi

    printf -v worker 'bash %q %q %q' "$script_dir/fastq2bam.sh" "$config" "$sample"
    job=("${resources[@]}" "--job-name=fastq2bam_$sample" \
        "--output=$log_dir/${sample}_%j.out" "--error=$log_dir/${sample}_%j.err" \
        "--wrap=$worker")
    if [[ ${2:-} == --dry-run ]]; then
        printf 'WOULD SUBMIT:'
        printf ' %q' sbatch --parsable "${job[@]}"
        printf '\n'
        planned=$((planned + 1))
    else
        job_id=$(sbatch --parsable "${job[@]}")
        printf 'SUBMITTED: %s → %s\n' "$sample" "$job_id"
        submitted=$((submitted + 1))
    fi
done

printf 'Submitted: %s | Planned: %s | Skipped: %s\n' "$submitted" "$planned" "$skipped"
