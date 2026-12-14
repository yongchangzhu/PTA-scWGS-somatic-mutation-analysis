#!/usr/bin/env bash
set -eo pipefail

script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$script_dir/common.sh"
[[ $# -eq 1 ]] || fail "Usage: bash scripts/collect_qc.sh CONFIG"
load_config "$(absolute_config "$1")"
activate_tools
require_tools samtools
: "${QC_JOBS:=8}"
[[ $QC_JOBS =~ ^[1-9][0-9]*$ ]] || fail "QC_JOBS must be a positive integer."

shopt -s nullglob
bams=("$OUT_BASE_DIR"/*/*_final.bam)
(( ${#bams[@]} )) || fail "No final BAMs found under $OUT_BASE_DIR."
temporary=$(mktemp -d "$OUT_BASE_DIR/.collect-qc.XXXXXX")
trap 'rm -f -- "$temporary"/*.tsv; rmdir -- "$temporary"' EXIT

collect_one() {
    local bam=$1 number=$2 sample counts total mapped dup_rate
    sample=$(basename -- "$bam" _final.bam)
    counts=$(bam_counts "$bam") || return 1
    read -r total mapped <<< "$counts"
    dup_rate=$(duplication_fraction "$(dirname -- "$bam")/${sample}_dup.metrics") || return 1
    awk -v sample="$sample" -v total="$total" -v mapped="$mapped" -v duplication="$dup_rate" '
        BEGIN {
            map = 100 * mapped / total
            dup = duplication == "NA" ? "NA" : sprintf("%.2f%%", 100 * duplication)
            pass = map >= 90 && (duplication == "NA" || (duplication >= 0.01 && duplication <= 0.99))
            printf "%s\t%s\t%s\t%.2f%%\t%s\t%d\n", sample, total, mapped, map, dup, pass
        }
    ' > "$temporary/row-$number.tsv"
}

pids=()
for i in "${!bams[@]}"; do
    collect_one "${bams[i]}" "$i" &
    pids+=("$!")
    if (( ${#pids[@]} == QC_JOBS )); then
        wait_jobs "${pids[@]}" || fail "Could not collect QC for at least one BAM."
        pids=()
    fi
done
wait_jobs "${pids[@]}" || fail "Could not collect QC for at least one BAM."

summary=$OUT_BASE_DIR/all_qc_summary.tsv
{
    printf 'SAMPLE\tTOTAL_READS\tMAPPED_READS\tMAP_PCT\tDUP_RATE_PCT\tQC_PASS\n'
    LC_ALL=C sort "$temporary"/row-*.tsv
} > "$temporary/summary.tsv"
mv -- "$temporary/summary.tsv" "$summary"
printf 'Saved %s.\n' "$summary"
