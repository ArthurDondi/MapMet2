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
# Render ONLY the exploratory notebook
# analysis/expression_correlations_collaborators.Rmd (GD2 / Ki67 / CD34 / CXCR4
# co-expression and tumor infiltration) inside the Apptainer image. It is not
# part of run_analysis.R and needs <output>/rds/spe_04_phenotyping.rds (or
# <output>/spe_04_phenotyping.rds from runs before the rds/ folder), i.e. the
# pipeline must have run up to and including 04_phenotyping. The primary-tumor
# section (1c) also reads MapMetSC's annotated object (PT_SPE below).
#
# Submit from the MapMet2/ repo root:
#   mkdir -p logs                       # once: SLURM needs the log dir to exist
#   sbatch run_expression_correlations_slurm.sh
#
# Paths default to the same locations as run_mapmet2_slurm.sh and can be
# overridden at submit time, e.g.:
#   MAPMET2_OUTPUT=/path/to/output sbatch run_expression_correlations_slurm.sh
#
# Notebook parameters (see the YAML header of the .Rmd) can be overridden with
# an R list in MAPMET2_EC_PARAMS, e.g. manual positivity thresholds:
#   MAPMET2_EC_PARAMS='list(thresholds = c(GD2_IMC = 0.1, CD34 = 0.08))' \
#       sbatch run_expression_correlations_slurm.sh

set -euo pipefail

# Some clusters expose apptainer/singularity through modules; uncomment if so:
module load apptainer/1.1.9

# ----------------------------- CONFIG (edit me) -----------------------------
SIF="${MAPMET2_SIF:-$SLURM_SUBMIT_DIR/mapmet2.sif}"
DATA="${MAPMET2_DATA:-/nobackup/lab_taschner-mandl/arthurdondi/projects/mapmet}"
# Input: only used to find Supplementary_Tables/ (clinical infiltration column)
INPUT="${MAPMET2_INPUT:-$DATA/Publication/20240811_Zenodo-Upload/MapMetIP_ProcessedDataset}"
# MapMet2's output folder: holds rds/spe_04_phenotyping.rds; plots/ and tables/
# expression_correlations/ are written here
OUTPUT="${MAPMET2_OUTPUT:-$DATA/MapMet2/output}"
# Primary tumors (section 1c): MapMetSC's annotated object (the same file as
# MAPMET2_REFERENCE in run_mapmet2_slurm.sh); only its PT cells are used.
# Set MAPMET2_PT_SPE="" to skip the PT section.
PT_SPE="${MAPMET2_PT_SPE-${MAPMET2_REFERENCE:-$DATA/Publication/output/spe_04_phenotyping.rds}}"
# Optional notebook parameter overrides (an R expression returning a list)
EC_PARAMS="${MAPMET2_EC_PARAMS:-}"
RMD="analysis/expression_correlations_collaborators.Rmd"
# ----------------------------------------------------------------------------

echo "======================"
echo "submit dir : $SLURM_SUBMIT_DIR"
echo "job id     : $SLURM_JOB_ID"
echo "cpus       : ${SLURM_CPUS_PER_TASK:-1}   mem(MB): ${SLURM_MEM_PER_NODE:-?}"
echo "sif        : $SIF"
echo "input      : $INPUT"
echo "output     : $OUTPUT"
echo "PT object  : ${PT_SPE:-<none>}"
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
    echo "WARNING: PT object not found: $PT_SPE (the primary-tumor section 1c is skipped)"; PT_SPE=""
fi
[[ -d "$INPUT" ]]                              || echo "WARNING: input dir not found: $INPUT (the clinical infiltration can then only come from colData)"

# Keep BLAS/OpenMP threads inside the SLURM allocation. APPTAINERENV_* forwards
# env vars into the container (and, unlike --env, allows commas in the value).
export APPTAINERENV_OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export APPTAINERENV_OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export APPTAINERENV_MAPMET2_INPUT="$INPUT"
export APPTAINERENV_MAPMET2_OUTPUT="$OUTPUT"
export APPTAINERENV_MAPMET2_EC_PARAMS="$EC_PARAMS"
export APPTAINERENV_MAPMET2_PT_SPE="$PT_SPE"

BINDS=(--bind "$DATA" --bind "$OUTPUT" --bind "$SLURM_SUBMIT_DIR")
[[ -n "$PT_SPE" ]] && BINDS+=(--bind "$(dirname "$PT_SPE")")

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
      rmarkdown::render("analysis/expression_correlations_collaborators.Rmd",
                        output_dir = "docs", params = p)
    '

echo "======================"
echo "finished   : $(date)"
echo "report     : $SLURM_SUBMIT_DIR/docs/expression_correlations_collaborators.html"
echo "figures    : $OUTPUT/plots/expression_correlations"
echo "tables     : $OUTPUT/tables/expression_correlations"
echo "======================"
