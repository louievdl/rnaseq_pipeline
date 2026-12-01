#!/usr/bin/env bash

set -euo pipefail

usage() {
  cat >&2 <<'USAGE'
Usage:
  align_hisat2.sh READ_DIR paired|single REFERENCE_PREFIX READ1_SUFFIX \
    BAM_DIR "HISAT2_FLAGS" [rmdup|keepdups] [indexbam|noindexbam]

The script is normally submitted as a Slurm array job. SLURM_ARRAY_TASK_ID is
1-based. For paired data, adjacent lexically sorted FASTQ files are treated as
read 1/read 2 pairs.
USAGE
}

if (( $# != 8 )); then
  usage
  exit 64
fi

read_dir=$1
layout=$2
reference_prefix=$3
read1_suffix=$4
bam_dir=$5
hisat_flags_text=$6
remove_duplicates=$7
index_bam=$8
array_task_id=${SLURM_ARRAY_TASK_ID:-}

if [[ -z "$array_task_id" || ! "$array_task_id" =~ ^[1-9][0-9]*$ ]]; then
  printf 'SLURM_ARRAY_TASK_ID must be a positive integer; received %q.\n' "$array_task_id" >&2
  exit 65
fi
if [[ "$layout" != paired && "$layout" != single ]]; then
  printf "Layout must be 'paired' or 'single'; received %q.\n" "$layout" >&2
  exit 65
fi
if [[ -n "$remove_duplicates" && "$remove_duplicates" != rmdup && "$remove_duplicates" != keepdups ]]; then
  printf "Duplicate option must be 'rmdup' or 'keepdups'; received %q.\n" "$remove_duplicates" >&2
  exit 65
fi
if [[ -n "$index_bam" && "$index_bam" != indexbam && "$index_bam" != noindexbam ]]; then
  printf "Index option must be 'indexbam' or 'noindexbam'; received %q.\n" "$index_bam" >&2
  exit 65
fi
if [[ ! -d "$read_dir" ]]; then
  printf 'Read directory does not exist: %s\n' "$read_dir" >&2
  exit 66
fi

# Preserve the existing modules and versions.
module load hisat2/2.2.0 samtools/1.14
cleanup() {
  module unload samtools/1.14 hisat2/2.2.0 >/dev/null 2>&1 || true
}
trap cleanup EXIT

for executable in hisat2 samtools; do
  command -v "$executable" >/dev/null 2>&1 || {
    printf '%s is unavailable after loading the HPC modules.\n' "$executable" >&2
    exit 69
  }
done

# Match the original *q.gz convention, but make ordering deterministic and
# preserve filenames containing spaces.
mapfile -d '' -t fastqs < <(
  find "$read_dir" -maxdepth 1 -type f -name '*q.gz' -print0 | sort -z
)
if (( ${#fastqs[@]} == 0 )); then
  printf 'No FASTQ files matching *q.gz were found in %s.\n' "$read_dir" >&2
  exit 66
fi

if [[ "$layout" == paired ]]; then
  if (( ${#fastqs[@]} % 2 != 0 )); then
    printf 'Paired mode requires an even number of FASTQ files; found %d.\n' "${#fastqs[@]}" >&2
    exit 65
  fi
  read1_index=$((2 * (array_task_id - 1)))
  read2_index=$((read1_index + 1))
  if (( read2_index >= ${#fastqs[@]} )); then
    printf 'Array task %d is outside %d paired samples.\n' "$array_task_id" "$(( ${#fastqs[@]} / 2 ))" >&2
    exit 65
  fi
  read1=${fastqs[$read1_index]}
  read2=${fastqs[$read2_index]}
else
  read1_index=$((array_task_id - 1))
  if (( read1_index >= ${#fastqs[@]} )); then
    printf 'Array task %d is outside %d single-end samples.\n' "$array_task_id" "${#fastqs[@]}" >&2
    exit 65
  fi
  read1=${fastqs[$read1_index]}
  read2=''
fi

read1_basename=$(basename -- "$read1")
if [[ -n "$read1_suffix" && "$read1_basename" == *"$read1_suffix" ]]; then
  sample_name=${read1_basename%"$read1_suffix"}
else
  sample_name=$read1_basename
  if [[ -n "$read1_suffix" ]]; then
    printf "Read file %q does not end with configured suffix %q; using full basename.\n" \
      "$read1_basename" "$read1_suffix" >&2
  fi
fi
if [[ -z "$sample_name" ]]; then
  printf 'Could not derive a non-empty sample name from %s.\n' "$read1_basename" >&2
  exit 65
fi

mkdir -p -- "$bam_dir"
final_bam="${bam_dir}/${sample_name}.bam"
temporary_bam="${final_bam}.partial.${SLURM_JOB_ID:-$$}.${array_task_id}"

# Parse the configurable HISAT2 flags into an argv array while retaining the
# established quoted-string interface. This supports ordinary shell quoting in
# HISAT2_FLAGS without passing the value through eval.
hisat_flags=()
if [[ -n "$hisat_flags_text" ]]; then
  read -r -a hisat_flags <<< "$hisat_flags_text"
fi

threads=${SLURM_CPUS_PER_TASK:-2}
if [[ ! "$threads" =~ ^[1-9][0-9]*$ ]]; then threads=2; fi
sort_threads=$threads
sort_memory=${SAMTOOLS_SORT_MEMORY:-10G}

printf 'Host: %s\n' "$(hostname)"
printf 'Layout: %s\nReference: %s\nRead 1: %s\n' "$layout" "$reference_prefix" "$read1"
[[ "$layout" == paired ]] && printf 'Read 2: %s\n' "$read2"
printf 'Output: %s\nHISAT2 flags: %s\nrm_dups=%s, index_bam=%s, threads=%s\n' \
  "$final_bam" "$hisat_flags_text" "$remove_duplicates" "$index_bam" "$threads"

if [[ -s "$final_bam" ]]; then
  printf 'Existing non-empty BAM found; alignment skipped: %s\n' "$final_bam"
else
  rm -f -- "$temporary_bam"
  trap 'rm -f -- "$temporary_bam"; cleanup' EXIT INT TERM HUP

  hisat_command=(hisat2 -p "$threads" -x "$reference_prefix")
  if [[ "$layout" == paired ]]; then
    hisat_command+=(-1 "$read1" -2 "$read2")
  else
    hisat_command+=(-U "$read1")
  fi
  hisat_command+=("${hisat_flags[@]}")

  if [[ "$remove_duplicates" == rmdup ]]; then
    "${hisat_command[@]}" 2> "${final_bam}.hisat2.log" \
      | samtools view -@ "$threads" -h -F 4 - \
      | samtools sort -@ "$sort_threads" -m "$sort_memory" -O bam - \
      | samtools markdup -@ "$threads" -r - "$temporary_bam"
  else
    "${hisat_command[@]}" 2> "${final_bam}.hisat2.log" \
      | samtools view -@ "$threads" -h -F 4 - \
      | samtools sort -@ "$sort_threads" -m "$sort_memory" -O bam -o "$temporary_bam" -
  fi

  if [[ ! -s "$temporary_bam" ]]; then
    printf 'Alignment did not create a non-empty temporary BAM: %s\n' "$temporary_bam" >&2
    exit 74
  fi
  samtools quickcheck -v "$temporary_bam"
  mv -f -- "$temporary_bam" "$final_bam"
  trap cleanup EXIT
fi

if [[ "$index_bam" == indexbam ]]; then
  if [[ ! -s "${final_bam}.bai" || "$final_bam" -nt "${final_bam}.bai" ]]; then
    samtools index -@ "$threads" "$final_bam"
  else
    printf 'Current BAM index found; indexing skipped: %s.bai\n' "$final_bam"
  fi
fi

printf 'Alignment task completed successfully: %s\n' "$final_bam"
