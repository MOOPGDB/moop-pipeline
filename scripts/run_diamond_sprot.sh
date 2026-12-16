#!/usr/bin/bash
## Interactive launcher for run_diamond_sprot.sbatch. Prompts you to pick (or
## create) the ANNOTATIONS run directory to write into, builds a stop-codon-
## clean query fasta (see make_clean_query_fasta.sh), then submits the job.
##
## Usage: bash run_diamond_sprot.sh <organism> <assembly> <geneset>

set -euo pipefail

ORG=${1:-}; ASSEMBLY=${2:-}; GENESET=${3:-}
[ -n "$GENESET" ] || { echo "Usage: $0 <organism> <assembly> <geneset>"; exit 1; }

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/paths.sh"      # -c/--conf, else ./pipeline.conf; exports PIPELINE_CONF for the job

ANNOTATIONS_DIR=$(bash "$SCRIPT_DIR/pick_annotations_run.sh")
QUERY_FASTA=$(bash "$SCRIPT_DIR/make_clean_query_fasta.sh" "$ORG" "$ASSEMBLY" "$GENESET")

mkdir -p "${SLURM_LOG_DIR:-slurm_logs}/diamond"
sbatch --output="${SLURM_LOG_DIR:-slurm_logs}/diamond/%x_%j.out" --error="${SLURM_LOG_DIR:-slurm_logs}/diamond/%x_%j.err" \
  --export=ALL,ANNOTATIONS_DIR="$ANNOTATIONS_DIR",QUERY_FASTA="$QUERY_FASTA",SCRIPTS_DIR="$SCRIPT_DIR" \
  "$SCRIPT_DIR/run_diamond_sprot.sbatch" "$ORG" "$ASSEMBLY" "$GENESET"
