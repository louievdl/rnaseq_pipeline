#!/usr/bin/env bash

set -euo pipefail

usage() {
  cat >&2 <<'USAGE'
Usage:
  run_edgeR.sh COUNT_DIRS METADATA COUNTS_XLSX SAMPLE_COUNTS_CUTOFF \
    GENE_COUNTS_FILTER VARNAME CONTRASTS ORG_DB KEY_TYPE DO_ENRICHMENT \
    NCBI_KEY KEGG_ORG MSIG_ORG MSIG_CATS LFC_THRESHOLD FDR_THRESHOLD \
    OUT_PDF PPLN_SCRIPT_DIR PROJ_SCRIPT_DIR R_LIBPATHS [IMAGE_PATH] \
    [USER_GENE_LISTS_FILE]

COUNT_DIRS is a comma-delimited list. COUNTS_XLSX may be empty or use:
  f:<xlsx-path>|g:<gene-sheet>|s:<sample-sheet>|c:<counts-sheet>

IMAGE_PATH is optional. If omitted, the preserved pipeline image is used:
  PPLN_SCRIPT_DIR/../../images/louievdl_rstudio_450l.sif
USAGE
}

if (( $# < 20 || $# > 22 )); then
  usage
  exit 64
fi

COUNT_DIRS=$1
METADATA=$2
COUNTS_XLSX=$3
SAMPLE_COUNTS_CUTOFF=$4
GENE_COUNTS_FILTER=$5
VARNAME=$6
CONTRASTS_TXT=$7
ORG_DB=$8
KEY_TYPE=$9
DO_ENRICHMENT=${10}
NCBI_KEY=${11}
KEGG_ORG=${12}
MSIG_ORG=${13}
MSIG_CATS=${14}
LFC_THRESHOLD=${15}
FDR_THRESHOLD=${16}
OUT_PDF=${17}
PPLN_SCRIPT_DIR=${18}
PROJ_SCRIPT_DIR=${19}
R_LIBPATHS=${20}
DEFAULT_IMAGE_PATH="${PPLN_SCRIPT_DIR}/../../images/louievdl_rstudio_450l.sif"
IMAGE_PATH=${21:-$DEFAULT_IMAGE_PATH}
USER_GENE_LISTS_FILE=${22:-}

HOST_NAME=$(hostname)
OUTPUT_DIR=$(dirname -- "$OUT_PDF")
PROJECT_DIR=$(dirname -- "$PROJ_SCRIPT_DIR")
RMD_FILE="${PPLN_SCRIPT_DIR}/run_edgeR.Rmd"
OUTPUT_HTML="${OUTPUT_DIR}/run_edgeR.html"
SITE_LIBS_DIR="${OUTPUT_DIR}/site_libs"
USER_SCRATCH="/uoa/scratch/users/${USER}"

for required_path in "$PPLN_SCRIPT_DIR" "$PROJ_SCRIPT_DIR" "$IMAGE_PATH" "$RMD_FILE"; do
  if [[ ! -e "$required_path" ]]; then
    printf 'Required path does not exist: %s\n' "$required_path" >&2
    exit 66
  fi
done

mkdir -p -- \
  "$OUTPUT_DIR" \
  "${OUTPUT_DIR}/txt_tables" \
  "${OUTPUT_DIR}/enrichment"

if [[ ! -d "$USER_SCRATCH" ]]; then
  printf 'Required user scratch directory does not exist: %s\n' "$USER_SCRATCH" >&2
  exit 66
fi

printf 'Host: %s\n' "$HOST_NAME"
printf 'PPLN_SCRIPT_DIR=%s\n' "$PPLN_SCRIPT_DIR"
printf 'PROJ_SCRIPT_DIR=%s\n' "$PROJ_SCRIPT_DIR"
printf 'R_LIBPATHS=%s\n' "$R_LIBPATHS"
printf 'IMAGE_PATH=%s\n' "$IMAGE_PATH"
printf 'Rendering %s to %s\n' "$RMD_FILE" "$OUTPUT_HTML"

# Preserve the existing HPC module and image. If the cluster later renames the
# command to apptainer while retaining the singularity module, either executable
# is accepted without changing the container image or its location.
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


# --no-restore --no-save allows .Rprofile to be read
"$CONTAINER_RUNTIME" exec \
  --home "$HOME" \
  --bind /uoa/scratch:/uoa/scratch:ro \
  --bind "${PROJECT_DIR}:${PROJECT_DIR}:rw" \
  --bind "${HOME}:${HOME}:rw" \
  --bind "${USER_SCRATCH}:${USER_SCRATCH}:rw" \
  "$IMAGE_PATH" \
  Rscript --no-restore --no-save - \
    "$COUNT_DIRS" "$METADATA" "$COUNTS_XLSX" "$SAMPLE_COUNTS_CUTOFF" \
    "$GENE_COUNTS_FILTER" "$VARNAME" "$CONTRASTS_TXT" "$ORG_DB" \
    "$KEY_TYPE" "$DO_ENRICHMENT" "$NCBI_KEY" "$KEGG_ORG" \
    "$MSIG_ORG" "$MSIG_CATS" "$LFC_THRESHOLD" "$FDR_THRESHOLD" \
    "$OUT_PDF" "$PPLN_SCRIPT_DIR" "$PROJ_SCRIPT_DIR" "$R_LIBPATHS" \
    "$USER_GENE_LISTS_FILE" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 21L) {
  stop("Internal error: expected 21 arguments, received ", length(args), call. = FALSE)
}

split_csv <- function(x) {
  if (!nzchar(x)) character() else trimws(strsplit(x, ",", fixed = TRUE)[[1]])
}

parse_number <- function(x, name) {
  value <- suppressWarnings(as.numeric(x))
  if (length(value) != 1L || !is.finite(value)) {
    stop(name, " must be one finite numeric value; received '", x, "'.", call. = FALSE)
  }
  value
}

out_pdf <- args[[17]]
rmd_dir <- args[[18]]
proj_scripts_dir <- args[[19]]
library_path <- args[[20]]
user_gene_lists_file <- args[[21]]

if (nzchar(library_path)) {
  library_paths <- strsplit(library_path, .Platform$path.sep, fixed = TRUE)[[1]]
  library_paths <- library_paths[nzchar(library_paths)]
  if (length(library_paths)) .libPaths(c(library_paths, .libPaths()))
}

cat("R library paths:\n")
print(.libPaths())
cat("R_USER_CACHE_DIR:", Sys.getenv("R_USER_CACHE_DIR"), "\n")
if (requireNamespace("rappdirs", quietly = TRUE)) {
  cat("User cache directory:", rappdirs::user_cache_dir(), "\n")
}
if (requireNamespace("AnnotationHub", quietly = TRUE)) {
  cat("AnnotationHub cache:", AnnotationHub::getAnnotationHubOption("CACHE"), "\n")
}

author_details <- tryCatch(
  system("getent passwd $(whoami) | cut -d : -f 5", intern = TRUE),
  warning = function(e) character(),
  error = function(e) character()
)
if (!length(author_details) || !nzchar(author_details[[1]])) {
  author_details <- Sys.getenv("USER", unset = "Unknown user")
} else {
  author_details <- author_details[[1]]
}

render_params <- list(
  author_details = author_details,
  count_dir = split_csv(args[[1]]),
  metadata = args[[2]],
  counts_xlsx = args[[3]],
  sample_counts_cutoff = parse_number(args[[4]], "sample_counts_cutoff"),
  gene_counts_filter = args[[5]],
  varname = args[[6]],
  contrasts_txt = args[[7]],
  org_db = args[[8]],
  key_type = args[[9]],
  do_enrichment = args[[10]],
  ncbi_key = args[[11]],
  kegg_org = args[[12]],
  msig_org = args[[13]],
  msig_cats = args[[14]],
  lfc_thresh = parse_number(args[[15]], "lfc_thresh"),
  fdr_thresh = parse_number(args[[16]], "fdr_thresh"),
  out_pdf = out_pdf,
  proj_scripts_dir = proj_scripts_dir,
  rmd_dir = rmd_dir,
  user_gene_lists_file = user_gene_lists_file
)

rmarkdown::render(
  input = file.path(rmd_dir, "run_edgeR.Rmd"),
  run_pandoc = TRUE,
  clean = TRUE,
  output_file = file.path(dirname(out_pdf), "run_edgeR.html"),
  output_options = list(
    lib_dir = file.path(dirname(out_pdf), "site_libs")
  ),
  intermediates_dir = proj_scripts_dir,
  params = render_params,
  envir = new.env(parent = globalenv())
)

print(sessionInfo())
RSCRIPT
