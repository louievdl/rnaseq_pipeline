#!/usr/bin/env bash

set -euo pipefail

usage() {
  cat >&2 <<'USAGE'
Usage:
  run_ercc.sh COUNT_DIRS METADATA DILUTION SPIKE_VOL_UL RNA_MASS_UG \
    FDR_THRESHOLD OUT_PDF PPLN_SCRIPT_DIR PROJ_SCRIPT_DIR [IMAGE_PATH]

COUNT_DIRS is a comma-delimited list of directories containing featureCounts
files ending in _count. IMAGE_PATH is optional; when omitted, the preserved
pipeline image is used:
  PPLN_SCRIPT_DIR/louievdl_rstudio_450l.sif
USAGE
}

if (( $# < 9 || $# > 10 )); then
  usage
  exit 64
fi

COUNT_DIRS=$1
METADATA=$2
DILUTION=$3
SPIKE_VOL=$4
RNA_MASS=$5
FDR_THRESHOLD=$6
OUT_PDF=$7
PPLN_SCRIPT_DIR=$8
PROJ_SCRIPT_DIR=$9
DEFAULT_IMAGE_PATH="${PPLN_SCRIPT_DIR}/louievdl_rstudio_450l.sif"
IMAGE_PATH=${10:-$DEFAULT_IMAGE_PATH}

HOST_NAME=$(hostname)
PROJECT_DIR=$(dirname -- "$PROJ_SCRIPT_DIR")
OUTPUT_DIR=$(dirname -- "$OUT_PDF")
RMD_FILE="${PPLN_SCRIPT_DIR}/run_ercc.Rmd"
USER_SCRATCH="/uoa/scratch/users/${USER}"

validate_finite_number() {
  local value=$1
  local name=$2
  if ! awk -v x="$value" 'BEGIN { exit !(x ~ /^[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$/) }'; then
    printf '%s must be numeric; received %q.\n' "$name" "$value" >&2
    exit 65
  fi
}

validate_positive_number() {
  local value=$1
  local name=$2
  validate_finite_number "$value" "$name"
  if ! awk -v x="$value" 'BEGIN { exit !(x > 0) }'; then
    printf '%s must be greater than zero; received %q.\n' "$name" "$value" >&2
    exit 65
  fi
}

validate_positive_number "$DILUTION" "DILUTION"
validate_positive_number "$SPIKE_VOL" "SPIKE_VOL_UL"
validate_positive_number "$RNA_MASS" "RNA_MASS_UG"
validate_positive_number "$FDR_THRESHOLD" "FDR_THRESHOLD"
if ! awk -v x="$FDR_THRESHOLD" 'BEGIN { exit !(x <= 1) }'; then
  printf 'FDR_THRESHOLD must be no greater than 1; received %q.\n' "$FDR_THRESHOLD" >&2
  exit 65
fi

for required_path in "$PPLN_SCRIPT_DIR" "$PROJ_SCRIPT_DIR" "$METADATA" "$IMAGE_PATH" "$RMD_FILE"; do
  if [[ ! -e "$required_path" ]]; then
    printf 'Required path does not exist: %s\n' "$required_path" >&2
    exit 66
  fi
done
if [[ ! -d "$USER_SCRATCH" ]]; then
  printf 'Required user scratch directory does not exist: %s\n' "$USER_SCRATCH" >&2
  exit 66
fi

IFS=',' read -r -a COUNT_DIR_ARRAY <<< "$COUNT_DIRS"
if (( ${#COUNT_DIR_ARRAY[@]} == 0 )); then
  printf 'COUNT_DIRS must contain at least one directory.\n' >&2
  exit 65
fi
for count_dir in "${COUNT_DIR_ARRAY[@]}"; do
  count_dir=${count_dir#"${count_dir%%[![:space:]]*}"}
  count_dir=${count_dir%"${count_dir##*[![:space:]]}"}
  if [[ ! -d "$count_dir" ]]; then
    printf 'ERCC count directory does not exist: %s\n' "$count_dir" >&2
    exit 66
  fi
done

mkdir -p -- "$OUTPUT_DIR"

printf 'Host: %s\n' "$HOST_NAME"
printf 'PPLN_SCRIPT_DIR=%s\n' "$PPLN_SCRIPT_DIR"
printf 'PROJ_SCRIPT_DIR=%s\n' "$PROJ_SCRIPT_DIR"
printf 'IMAGE_PATH=%s\n' "$IMAGE_PATH"
printf 'OUT_PDF=%s\n' "$OUT_PDF"
printf 'Rendering %s\n' "$RMD_FILE"

# Preserve the existing HPC module and image location.
module load singularity/3.8.5
cleanup() {
  module unload singularity/3.8.5 >/dev/null 2>&1 || true
}
trap cleanup EXIT

if command -v singularity >/dev/null 2>&1; then
  CONTAINER_RUNTIME=singularity
elif command -v apptainer >/dev/null 2>&1; then
  CONTAINER_RUNTIME=apptainer
else
  printf 'Neither singularity nor apptainer is available after loading singularity/3.8.5.\n' >&2
  exit 69
fi

"$CONTAINER_RUNTIME" exec \
  --no-home \
  --bind "${PROJECT_DIR}:${PROJECT_DIR}:rw" \
  --bind "${USER_SCRATCH}:${USER_SCRATCH}:rw" \
  --bind "${PPLN_SCRIPT_DIR}:${PPLN_SCRIPT_DIR}:ro" \
  "$IMAGE_PATH" \
  Rscript --no-restore --no-save - \
    "$COUNT_DIRS" "$METADATA" "$DILUTION" "$SPIKE_VOL" "$RNA_MASS" \
    "$FDR_THRESHOLD" "$OUT_PDF" "$PPLN_SCRIPT_DIR" "$PROJ_SCRIPT_DIR" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 9L) {
  stop("Internal error: expected 9 arguments, received ", length(args), call. = FALSE)
}

split_csv <- function(x) {
  values <- trimws(strsplit(x, ",", fixed = TRUE)[[1]])
  values[nzchar(values)]
}

parse_number <- function(x, name) {
  value <- suppressWarnings(as.numeric(x))
  if (length(value) != 1L || !is.finite(value)) {
    stop(name, " must be one finite numeric value; received '", x, "'.", call. = FALSE)
  }
  value
}

count_dirs <- split_csv(args[[1]])
metadata_file <- args[[2]]
dilution <- parse_number(args[[3]], "dilution")
spike_vol <- parse_number(args[[4]], "spike_vol")
rna_mass <- parse_number(args[[5]], "rna_mass")
fdr_thresh <- parse_number(args[[6]], "fdr_thresh")
out_pdf <- args[[7]]
rmd_dir <- args[[8]]
proj_scripts_dir <- args[[9]]

if (!length(count_dirs)) stop("No ERCC count directories were supplied.", call. = FALSE)
if (any(!dir.exists(count_dirs))) {
  stop(
    "ERCC count directories not found: ",
    paste(count_dirs[!dir.exists(count_dirs)], collapse = ", "),
    call. = FALSE
  )
}
if (!file.exists(metadata_file)) stop("Metadata file not found: ", metadata_file, call. = FALSE)
if (dilution <= 0 || spike_vol <= 0 || rna_mass <= 0) {
  stop("dilution, spike_vol and rna_mass must be greater than zero.", call. = FALSE)
}
if (fdr_thresh <= 0 || fdr_thresh > 1) {
  stop("fdr_thresh must lie in (0, 1].", call. = FALSE)
}

render_params <- list(
  count_dir = count_dirs,
  metadata = metadata_file,
  dilution = dilution,
  spike_vol = spike_vol,
  rna_mass = rna_mass,
  fdr_thresh = fdr_thresh,
  out_pdf = out_pdf,
  proj_scripts_dir = proj_scripts_dir
)

cat("ERCC render parameters:\n")
print(render_params)
cat("R library paths:\n")
print(.libPaths())

rmarkdown::render(
  input = file.path(rmd_dir, "run_ercc.Rmd"),
  run_pandoc = TRUE,
  clean = TRUE,
  output_file = file.path(dirname(out_pdf), "run_ercc.html"),
  intermediates_dir = proj_scripts_dir,
  params = render_params,
  envir = new.env(parent = globalenv())
)

print(sessionInfo())
RSCRIPT

printf 'ERCC report completed successfully: %s\n' "${OUTPUT_DIR}/run_ercc.html"
