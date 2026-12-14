#!/usr/bin/env bash
# Shared configuration and QC for the PTA FASTQ-to-BAM workflow.

fail() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

absolute_config() {
    local config=$1
    [[ -r $config ]] || fail "Cannot read config: $config"
    (
        cd -- "$(dirname -- "$config")"
        printf '%s/%s\n' "$PWD" "$(basename -- "$config")"
    )
}

load_config() {
    source "$1"
    : "${OUT_BASE_DIR:?Set OUT_BASE_DIR in the configuration}"
    THREADS=${THREADS:-8}
    [[ $THREADS =~ ^[1-9][0-9]*$ ]] || fail "THREADS must be a positive integer."
}

activate_tools() {
    if [[ -n ${CONDA_ENV:-} ]]; then
        : "${CONDA_SH:?Set CONDA_SH when CONDA_ENV is configured}"
        source "$CONDA_SH"
        conda activate "$CONDA_ENV"
    fi
}

require_tools() {
    local tool
    for tool in "$@"; do
        command -v "$tool" >/dev/null || fail "Command not found: $tool"
    done
}

valid_sample() {
    [[ $1 =~ ^[[:alnum:]][[:alnum:]._-]*$ ]]
}

set_sample_paths() {
    SAMPLE=$1
    valid_sample "$SAMPLE" || fail "Invalid sample name: $SAMPLE"
    OUT_DIR=$OUT_BASE_DIR/$SAMPLE
    FINAL_BAM=$OUT_DIR/${SAMPLE}_final.bam
    FINAL_BAI=$OUT_DIR/${SAMPLE}_final.bai
    DUP_METRICS=$OUT_DIR/${SAMPLE}_dup.metrics
    QC_REPORT=$OUT_DIR/${SAMPLE}_qc_summary.tsv
}

set_work_paths() {
    : "${SCRATCH_BASE_DIR:?Set SCRATCH_BASE_DIR in the configuration}"
    : "${REF:?Set REF in the configuration}"
    [[ -s $REF ]] || fail "Reference FASTA is missing or empty: $REF"
    WORK_DIR=$SCRATCH_BASE_DIR/${SAMPLE}_tmp
    REALIGN_BAM=$WORK_DIR/${SAMPLE}_realign.bam
    BQSR_TABLE=$WORK_DIR/$SAMPLE.bqsr.table
}

has_indexed_bam() {
    [[ -s $FINAL_BAM ]] &&
        [[ -s $FINAL_BAI || -s $FINAL_BAM.bai ]] &&
        samtools quickcheck "$FINAL_BAM"
}

lock_sample() {
    mkdir -p -- "$OUT_DIR" "$WORK_DIR"
    exec 9>"$OUT_DIR/.preprocess.lock"
    flock -n 9 || fail "Another job is already processing $SAMPLE."

    if has_indexed_bam; then
        printf 'SKIP: %s already has an indexed final BAM.\n' "$SAMPLE"
        exit 0
    fi
    [[ ! -e $FINAL_BAM ]] ||
        fail "An incomplete final BAM already exists. Move it aside before retrying: $FINAL_BAM"
}

wait_jobs() {
    local status=0 pid
    for pid in "$@"; do
        wait "$pid" || status=1
    done
    return "$status"
}

bam_counts() {
    samtools flagstat "$1" | awk '
        NR == 1 { total = $1 + $3 }
        $4 == "mapped" { mapped = $1 + $3; found = 1 }
        END {
            if (!found || total <= 0 || mapped > total) exit 1
            printf "%.0f\t%.0f\n", total, mapped
        }
    '
}

duplication_fraction() {
    [[ -r $1 ]] || { printf 'NA\n'; return; }
    awk -F '\t' '
        $1 == "LIBRARY" {
            for (i = 1; i <= NF; i++)
                if ($i == "PERCENT_DUPLICATION") column = i
            next
        }
        column && NF >= column {
            if ($column ~ /^[0-9]+([.][0-9]+)?$/) {
                print $column
                found = 1
            }
            exit
        }
        END { if (!found) print "NA" }
    ' "$1"
}

print_reads_and_check() (
    local stage stage_bam stage_bai realigned counts total mapped map_pct dup_rate passed=1
    [[ -s $REALIGN_BAM && -s $BQSR_TABLE ]] ||
        fail "Resume requires a merged realigned BAM and its BQSR table."
    samtools quickcheck "$REALIGN_BAM"
    realigned=$(samtools view -c "$REALIGN_BAM")

    # Stage the BAM on the output filesystem so a failed run has no final BAM.
    stage=$(mktemp -d "$OUT_DIR/.printreads.XXXXXX")
    stage_bam=$stage/${SAMPLE}_final.bam
    stage_bai=$stage/${SAMPLE}_final.bai
    trap 'rm -f -- "$stage_bam" "$stage_bai" "$stage_bam.bai" "$stage/qc.tsv"; rmdir -- "$stage"' EXIT
    printf 'Applying BQSR with PrintReads (realigned reads: %s).\n' "$realigned"
    gatk3 -Xmx16g -T PrintReads -R "$REF" -I "$REALIGN_BAM" \
        -BQSR "$BQSR_TABLE" -o "$stage_bam" -nct "$THREADS"
    samtools quickcheck "$stage_bam"
    samtools index -b "$stage_bam" "$stage_bai"

    counts=$(bam_counts "$stage_bam")
    read -r total mapped <<< "$counts"
    map_pct=$(awk -v mapped="$mapped" -v total="$total" \
        'BEGIN { printf "%.2f", 100 * mapped / total }')
    dup_rate=$(duplication_fraction "$DUP_METRICS")

    # Realignment excludes reads outside its selected chromosomes. Compare
    # the merged realigned BAM with the recalibrated BAM.
    if [[ $realigned != "$total" ]]; then
        printf 'ERROR: Read count changed: realign=%s, final=%s\n' "$realigned" "$total" >&2
        passed=0
    fi
    if awk -v pct="$map_pct" 'BEGIN { exit !(pct < 90) }'; then
        printf 'ERROR: Mapping rate %s%% is below 90%%.\n' "$map_pct" >&2
        passed=0
    fi
    if [[ $dup_rate == NA ]]; then
        printf 'WARNING: PERCENT_DUPLICATION unavailable for %s.\n' "$SAMPLE" >&2
    elif awk -v rate="$dup_rate" 'BEGIN { exit !(rate < 0.01 || rate > 0.99) }'; then
        printf 'WARNING: Unusual Picard duplication fraction: %s.\n' "$dup_rate" >&2
    fi

    printf 'SAMPLE\tTOTAL_READS\tMAP_PCT\tDUP_RATE\tQC_PASS\n%s\t%s\t%s\t%s\t%s\n' \
        "$SAMPLE" "$total" "$map_pct" "$dup_rate" "$passed" > "$stage/qc.tsv"
    mv -- "$stage/qc.tsv" "$QC_REPORT"
    (( passed )) || fail "QC failed for $SAMPLE. See $QC_REPORT"

    # Publish the BAM last so an interrupted run cannot appear complete.
    mv -- "$stage_bai" "$FINAL_BAI"
    mv -- "$stage_bam" "$FINAL_BAM"
    printf 'Saved %s and %s. Scratch retained at %s.\n' "$FINAL_BAM" "$FINAL_BAI" "$WORK_DIR"
)
