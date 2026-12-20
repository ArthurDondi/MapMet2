#!/bin/bash
#SBATCH --output logs/MapMet2_exprcorr_%j.log
#SBATCH --error  logs/MapMet2_exprcorr_%j.err
#SBATCH --job-name=MapMet2_exprcorr
#SBATCH --partition=shortq
#SBATCH --qos=shortq           # qos must match the partition
#SBATCH --time=0-12:00:00      # --time=days-hours:minutes:seconds
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4      # single-threaded R; a few cores for BLAS
#SBATCH --mem=64000            # the whole spe_04 object is loaded once
#SBATCH --mail-type=end
#SBATCH --mail-user=arthur.dondi@cemm.at
#
# Render ONLY the report analysis/expression_correlations_collaborators.Rmd
# (GD2, Ki67, CD34 and CXCR4 in primary tumors and bone marrow) inside the
# Apptainer image, as a stand-alone HTML file:
#   docs/GD2_Ki67_CD34_CXCR4_report.html
# It is not part of run_analysis.R and needs <output>/rds/spe_04_phenotyping.rds
# (or <output>/spe_04_phenotyping.rds from runs before the rds/ folder), i.e.
# the pipeline must have run up to and including 04_phenotyping. The primary
# tumors are read from MapMetSC's annotated object (PT_SPE below). The example
# images of GD2 (technical checks) are read from the processed images (img/ and
# masks/ of INPUT below); without them, the report is made without examples.
#
# Submit from the MapMet2/ repo root:
#   mkdir -p logs                       # once: SLURM needs the log dir to exist
#   sbatch run_expression_correlations_slurm.sh
#
# Paths default to the same locations as run_mapmet2_slurm.sh and can be
# overridden at submit time, e.g.:
#   MAPMET2_OUTPUT=/path/to/output sbatch run_expression_correlations_slurm.sh
#
# Report parameters (see the YAML header of the .Rmd) can be overridden with an
# R list in MAPMET2_EC_PARAMS, e.g. a higher minimum of cells per sample:
#   MAPMET2_EC_PARAMS='list(min_cells = 50)' sbatch run_expression_correlations_slurm.sh
# or other example images (a seed for the random choice, or image ids):
#   MAPMET2_EC_PARAMS='list(image_seed = 2)' sbatch run_expression_correlations_slurm.sh
#   MAPMET2_EC_PARAMS='list(example_images = c(PT = "<image id>", BM_tumor = "<image id>", BM_no_tumor = "<image id>"))' \
#     sbatch run_expression_correlations_slurm.sh
# (the ids of the images shown are written to tables/expression_correlations/example_images.csv)

set -euo pipefail

# Some clusters expose apptainer/singularity through modules; uncomment if so:
module load apptainer/1.1.9

# ----------------------------- CONFIG (edit me) -----------------------------
SIF="${MAPMET2_SIF:-$SLURM_SUBMIT_DIR/mapmet2.sif}"
DATA="${MAPMET2_DATA:-/nobackup/lab_taschner-mandl/arthurdondi/projects/mapmet}"
# MapMet2's output folder: holds rds/spe_04_phenotyping.rds; plots/ and tables/
# expression_correlations/ are written here
OUTPUT="${MAPMET2_OUTPUT:-$DATA/MapMet2/output}"
# Primary tumors: MapMetSC's annotated object (the same file as
# MAPMET2_REFERENCE in run_mapmet2_slurm.sh); only its PT cells are used.
# Set MAPMET2_PT_SPE="" to leave the primary tumors out.
PT_SPE="${MAPMET2_PT_SPE-${MAPMET2_REFERENCE:-$DATA/Publication/output/spe_04_phenotyping.rds}}"
# Processed images (img/ and masks/, as in run_mapmet2_slurm.sh): example images of GD2
INPUT="${MAPMET2_INPUT:-$DATA/Publication/20240811_Zenodo-Upload/MapMetIP_ProcessedDataset}"
# Optional report parameter overrides (an R expression returning a list)
EC_PARAMS="${MAPMET2_EC_PARAMS:-}"
RMD="analysis/expression_correlations_collaborators.Rmd"
REPORT="GD2_Ki67_CD34_CXCR4_report.html"   # written to docs/
# ----------------------------------------------------------------------------

echo "======================"
echo "submit dir : $SLURM_SUBMIT_DIR"
echo "job id     : $SLURM_JOB_ID"
echo "cpus       : ${SLURM_CPUS_PER_TASK:-1}   mem(MB): ${SLURM_MEM_PER_NODE:-?}"
echo "sif        : $SIF"
echo "output     : $OUTPUT"
echo "PT object  : ${PT_SPE:-<none>}"
echo "images     : $INPUT"
echo "params     : ${EC_PARAMS:-<Rmd defaults>}"
echo "started    : $(date)"
echo "======================"

# Sanity checks (fail early with a clear message rather than deep in R).
[[ -f "$SIF" ]]                                || { echo "ERROR: image not found: $SIF (build it with apptainer/build.sh)"; exit 1; }
[[ -f "$SLURM_SUBMIT_DIR/$RMD" ]]              || { echo "ERROR: $RMD not found: submit from the MapMet2 repo root"; exit 1; }
# spe_04 is in <output>/rds/ (current layout) or <output>/ (older runs)
[[ -f "$OUTPUT/rds/spe_04_phenotyping.rds" || -f "$OUTPUT/spe_04_phenotyping.rds" ]] \
    || { echo "ERROR: spe_04_phenotyping.rds not found in $OUTPUT/rds/ or $OUTPUT/: run the pipeline up to 04 first"; exit 1; }
if [[ -n "$PT_SPE" && ! -f "$PT_SPE" ]]; then
    echo "WARNING: PT object not found: $PT_SPE (the report is made without primary tumors)"; PT_SPE=""
fi
[[ -d "$INPUT/img" && -d "$INPUT/masks" ]] \
    || echo "WARNING: no img/ and masks/ in $INPUT (the report is made without example images)"

# Keep BLAS/OpenMP threads inside the SLURM allocation. APPTAINERENV_* forwards
# env vars into the container (and, unlike --env, allows commas in the value).
export APPTAINERENV_OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export APPTAINERENV_OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export APPTAINERENV_MAPMET2_OUTPUT="$OUTPUT"
export APPTAINERENV_MAPMET2_EC_PARAMS="$EC_PARAMS"
export APPTAINERENV_MAPMET2_PT_SPE="$PT_SPE"
export APPTAINERENV_MAPMET2_INPUT="$INPUT"
export APPTAINERENV_MAPMET2_EC_RMD="$RMD"
export APPTAINERENV_MAPMET2_EC_REPORT="$REPORT"

BINDS=(--bind "$DATA" --bind "$OUTPUT" --bind "$SLURM_SUBMIT_DIR")
[[ -n "$PT_SPE" ]] && BINDS+=(--bind "$(dirname "$PT_SPE")")
[[ -d "$INPUT" ]] && BINDS+=(--bind "$INPUT")

# --cleanenv: do NOT inherit the host shell env (see run_mapmet2_slurm.sh);
# APPTAINERENV_* still pass through.
apptainer exec \
    --cleanenv \
    "${BINDS[@]}" \
    --pwd "$SLURM_SUBMIT_DIR" \
    "$SIF" \
    Rscript -e '
      p <- Sys.getenv("MAPMET2_EC_PARAMS")
      p <- if (nzchar(p)) eval(parse(text = p)) else NULL
      # Knit a copy outside analysis/ (with the color code it sources): the
      # workflowr site settings of analysis/_site.yml (output format, navbar)
      # must not apply to this stand-alone report.
      tmp <- tempfile("report_"); dir.create(tmp)
      rmd <- Sys.getenv("MAPMET2_EC_RMD")
      file.copy(c(rmd, file.path(dirname(rmd), "00_MapMet_color_code.R")), tmp)
      rmarkdown::render(file.path(tmp, basename(rmd)), output_format = "html_document",
                        output_file = Sys.getenv("MAPMET2_EC_REPORT"), output_dir = "docs",
                        params = p)
      unlink(tmp, recursive = TRUE)
    '

echo "======================"
echo "finished   : $(date)"
echo "report     : $SLURM_SUBMIT_DIR/docs/$REPORT"
echo "figures    : $OUTPUT/plots/expression_correlations"
echo "tables     : $OUTPUT/tables/expression_correlations"
echo "======================"
