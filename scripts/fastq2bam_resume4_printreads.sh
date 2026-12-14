#!/usr/bin/env bash
set -eo pipefail

script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$script_dir/common.sh"
[[ $# -eq 2 ]] || fail "Usage: bash scripts/fastq2bam_resume4_printreads.sh CONFIG SAMPLE"
load_config "$(absolute_config "$1")"
activate_tools
require_tools samtools gatk3 flock
set_sample_paths "$2"
set_work_paths
lock_sample
print_reads_and_check
