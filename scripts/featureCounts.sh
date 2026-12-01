#!/usr/bin/env bash

set -euo pipefail

usage() {
  cat >&2 <<'USAGE'
Usage:
  featureCounts.sh BAM_DIR COUNT_DIR ANNOTATION GENOME_TAG FEATURE META_FEATURE paired|single

The script is normally submitted as a 1-based Slurm array job. BAM files are
selected in deterministic lexical order using SLURM_ARRAY_TASK_ID.
USAGE
}

if (( $# != 7 )); then
  usage
  exit 64
fi

bam_dir=$1
count_dir=$2
annotation=$3
genome_tag=$4
feature_type=$5
meta_feature=$6
layout=$7
array_task_id=${SLURM_ARRAY_TASK_ID:-}

if [[ -z "$array_task_id" || ! "$array_task_id" =~ ^[1-9][0-9]*$ ]]; then
  printf 'SLURM_ARRAY_TASK_ID must be a positive integer; received %q.\n' "$array_task_id" >&2
  exit 65
fi
if [[ "$layout" != paired && "$layout" != single ]]; then
  printf "Layout must be 'paired' or 'single'; received %q.\n" "$layout" >&2
  exit 65
fi
if [[ ! -d "$bam_dir" ]]; then
  printf 'BAM directory does not exist: %s\n' "$bam_dir" >&2
  exit 66
fi
if [[ ! -f "$annotation" ]]; then
  printf 'Annotation file does not exist: %s\n' "$annotation" >&2
  exit 66
fi
if [[ -z "$feature_type" || -z "$meta_feature" ]]; then
  printf 'FEATURE and META_FEATURE must be non-empty.\n' >&2
  exit 65
fi

# Preserve the existing HPC module and version.
module load subread/2.0.2
cleanup() {
  module unload subread/2.0.2 >/dev/null 2>&1 || true
}
trap cleanup EXIT

command -v featureCounts >/dev/null 2>&1 || {
  printf 'featureCounts is unavailable after loading subread/2.0.2.\n' >&2
  exit 69
}

mapfile -d '' -t bam_files < <(
  find "$bam_dir" -maxdepth 1 -type f -name '*.bam' -print0 | sort -z
)
if (( ${#bam_files[@]} == 0 )); then
  printf 'No BAM files were found in %s.\n' "$bam_dir" >&2
  exit 66
fi

bam_index=$((array_task_id - 1))
if (( bam_index >= ${#bam_files[@]} )); then
  printf 'Array task %d is outside %d available BAM files.\n' \
    "$array_task_id" "${#bam_files[@]}" >&2
  exit 65
fi

alignment=${bam_files[$bam_index]}
sample_name=$(basename -- "$alignment" .bam)
if [[ -z "$sample_name" ]]; then
  printf 'Could not derive a sample name from BAM: %s\n' "$alignment" >&2
  exit 65
fi

mkdir -p -- "$count_dir"
count_file="${count_dir}/${sample_name}_count"
summary_file="${count_file}.summary"
temporary_count="${count_file}.partial.${SLURM_JOB_ID:-$$}.${array_task_id}"
temporary_summary="${temporary_count}.summary"
log_file="${count_file}.featureCounts.log"

threads=${SLURM_CPUS_PER_TASK:-2}
if [[ ! "$threads" =~ ^[1-9][0-9]*$ ]]; then threads=2; fi

printf 'Host: %s\n' "$(hostname)"
printf 'Alignment: %s\nOutput: %s\nAnnotation: %s\n' \
  "$alignment" "$count_file" "$annotation"
printf 'Genome tag: %s\nFeature: %s\nMeta-feature: %s\nLayout: %s\nThreads: %s\n' \
  "$genome_tag" "$feature_type" "$meta_feature" "$layout" "$threads"

# A complete featureCounts result consists of both the count table and summary.
if [[ -s "$count_file" && -s "$summary_file" ]]; then
  printf 'Existing non-empty count table and summary found; counting skipped: %s\n' "$count_file"
  exit 0
fi

rm -f -- "$temporary_count" "$temporary_summary"
remove_temporary_output() {
  rm -f -- "$temporary_count" "$temporary_summary"
}
trap 'remove_temporary_output; cleanup' EXIT INT TERM HUP

featurecounts_command=(
  featureCounts
  -T "$threads"
  -a "$annotation"
  -o "$temporary_count"
)

if [[ "$layout" == paired ]]; then
  featurecounts_command+=(-p)
fi

if [[ "$genome_tag" != ERCC ]]; then
  # Preserve the existing standard RNA-seq counting model: unstranded,
  # multi-mapping reads included and fractionally assigned, exon counts grouped
  # by the configured meta-feature (normally gene_id).
  featurecounts_command+=(
    -s 0
    -M
    --fraction
    -t "$feature_type"
    -g "$meta_feature"
  )
fi

featurecounts_command+=("$alignment")

printf 'Running featureCounts; diagnostic output: %s\n' "$log_file"
printf 'Command:'
printf ' %q' "${featurecounts_command[@]}"
printf '\n'

"${featurecounts_command[@]}" >"$log_file" 2>&1

if [[ ! -s "$temporary_count" ]]; then
  printf 'featureCounts did not create a non-empty count table: %s\n' "$temporary_count" >&2
  exit 74
fi
if [[ ! -s "$temporary_summary" ]]; then
  printf 'featureCounts did not create a non-empty summary: %s\n' "$temporary_summary" >&2
  exit 74
fi

# Basic structural validation. The first non-comment line must start with Geneid,
# matching the format expected by run_edgeR.Rmd.
first_header=$(awk '!/^#/ {print $1; exit}' "$temporary_count")
if [[ "$first_header" != Geneid ]]; then
  printf "Unexpected featureCounts header '%s' in %s.\n" \
    "$first_header" "$temporary_count" >&2
  exit 74
fi

mv -f -- "$temporary_count" "$count_file"
mv -f -- "$temporary_summary" "$summary_file"
trap cleanup EXIT

printf 'Counting completed successfully: %s\n' "$count_file"
