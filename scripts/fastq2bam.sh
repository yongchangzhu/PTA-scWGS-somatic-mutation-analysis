#!/usr/bin/env bash
set -eo pipefail

script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$script_dir/common.sh"
[[ $# -eq 2 ]] || fail "Usage: bash scripts/fastq2bam.sh CONFIG SAMPLE"
load_config "$(absolute_config "$1")"
activate_tools
require_tools bwa samtools picard gatk3 flock
set_sample_paths "$2"
set_work_paths
: "${FASTQ_BASE_DIR:?Set FASTQ_BASE_DIR in the configuration}"
: "${DBSNP:?Set DBSNP in the configuration}"
[[ -s $DBSNP ]] || fail "dbSNP VCF is missing or empty: $DBSNP"
lock_sample

r1=$FASTQ_BASE_DIR/$SAMPLE/${SAMPLE}_1.fastq.gz
r2=$FASTQ_BASE_DIR/$SAMPLE/${SAMPLE}_2.fastq.gz
[[ -s $r1 && -s $r2 ]] || fail "Paired FASTQs are missing or empty for $SAMPLE."

aligned=$WORK_DIR/${SAMPLE}_bwa.bam
sorted=$WORK_DIR/${SAMPLE}_sorted.bam
read_grouped=$WORK_DIR/${SAMPLE}_rg.bam
marked=$WORK_DIR/${SAMPLE}_markdup.bam
chromosomes=(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y MT)

printf 'Aligning %s with BWA-MEM.\n' "$SAMPLE"
bwa mem -M -t "$THREADS" "$REF" "$r1" "$r2" |
    samtools view -b -o "$aligned" -

printf 'Sorting, setting read groups, and marking duplicates.\n'
picard -Xmx8g SortSam SORT_ORDER=coordinate \
    "INPUT=$aligned" "OUTPUT=$sorted" \
    VALIDATION_STRINGENCY=LENIENT CREATE_INDEX=true "TMP_DIR=$WORK_DIR"
picard -Xmx8g AddOrReplaceReadGroups \
    "I=$sorted" "O=$read_grouped" "RGID=$SAMPLE" "RGLB=$SAMPLE" RGPL=illumina \
    "RGPU=$SAMPLE" "RGSM=$SAMPLE" VALIDATION_STRINGENCY=LENIENT
samtools index "$read_grouped"
picard -Xmx8g MarkDuplicates \
    "I=$read_grouped" "O=$marked" "M=$DUP_METRICS" \
    REMOVE_DUPLICATES=false ASSUME_SORTED=true VALIDATION_STRINGENCY=LENIENT \
    "TMP_DIR=$WORK_DIR"
samtools index "$marked"

create_realign_targets() {
    local chr=$1
    gatk3 -Xmx2g -T RealignerTargetCreator -R "$REF" -I "$marked" -L "$chr" \
        -o "$WORK_DIR/${SAMPLE}_$chr.intervals"
}

realign_indels() {
    local chr=$1
    gatk3 -Xmx2g -T IndelRealigner -R "$REF" -I "$marked" -L "$chr" \
        -targetIntervals "$WORK_DIR/${SAMPLE}_$chr.intervals" \
        -o "$WORK_DIR/${SAMPLE}_${chr}_realign.bam"
}

run_by_chromosome() {
    local step=$1 chr
    local pids=()
    for chr in "${chromosomes[@]}"; do
        "$step" "$chr" > "$WORK_DIR/${step}_$chr.log" 2>&1 &
        pids+=("$!")
        if (( ${#pids[@]} == THREADS )); then
            wait_jobs "${pids[@]}" || fail "$step failed. See $WORK_DIR."
            pids=()
        fi
    done
    wait_jobs "${pids[@]}" || fail "$step failed. See $WORK_DIR."
}

printf 'Running GATK 3 indel realignment by chromosome.\n'
run_by_chromosome create_realign_targets
run_by_chromosome realign_indels

inputs=()
for chr in "${chromosomes[@]}"; do
    inputs+=("I=$WORK_DIR/${SAMPLE}_${chr}_realign.bam")
done
picard -Xmx8g MergeSamFiles "${inputs[@]}" "O=$REALIGN_BAM" \
    SORT_ORDER=coordinate CREATE_INDEX=true VALIDATION_STRINGENCY=LENIENT \
    "TMP_DIR=$WORK_DIR"

printf 'Building the base-quality recalibration table.\n'
gatk3 -Xmx16g -T BaseRecalibrator -R "$REF" -I "$REALIGN_BAM" \
    -knownSites "$DBSNP" -o "$BQSR_TABLE" -nct "$THREADS"
print_reads_and_check
