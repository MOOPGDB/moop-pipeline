#!/usr/bin/bash
#SBATCH --job-name=iprscan_geneset
#SBATCH --cpus-per-task=8
#SBATCH --mem=24gb
#SBATCH --time=12:00:00
#SBATCH --partition=compute
#SBATCH --output=slurm_logs/interproscan/%x_%A_%a.out
#SBATCH --error=slurm_logs/interproscan/%x_%A_%a.err
#
# One chunk of an InterProScan run for an arbitrary protein FASTA. Meant to
# be submitted as an array job by run_interproscan_geneset.sh, which also
# combines the per-chunk results afterward. Not meant to be sbatch'd directly.
#
# Usage: sbatch --array=1-100 run_interproscan_geneset.sbatch <query_fasta> <tmp_dir>

## Settings: pipeline.conf, named by $PIPELINE_CONF (run_interproscan_geneset.sh exports it; SLURM runs a
## copy of this file, so paths.sh cannot be found from here). INTERPROSCAN_DIR = the install the annotation
## pipeline used (5.78-109.0, PANTHER 19.0): INTERPROSCAN_RUN_DIR, else INTERPROSCAN_DIR; FASTA2CHUNKS and
## INTERPROSCAN_JAVA_HOME too.
# shellcheck disable=SC1090
source "${PIPELINE_CONF:?run via run_interproscan_geneset.sh}"
IPRSCAN=${INTERPROSCAN_RUN_DIR:-${INTERPROSCAN_DIR:?set INTERPROSCAN_DIR in pipeline.conf}}/interproscan.sh
FASTA2CHUNKS=${FASTA2CHUNKS:?set FASTA2CHUNKS in pipeline.conf}

QUERY_FASTA=$1
TMP_DIR=$2
[ -s "$QUERY_FASTA" ] || { echo "ERROR: missing $QUERY_FASTA"; exit 1; }
[ -x "$FASTA2CHUNKS" ] || { echo "ERROR: fasta2chunks not found at $FASTA2CHUNKS"; exit 1; }
[ -x "$IPRSCAN" ] || { echo "ERROR: InterProScan not found at $IPRSCAN"; exit 1; }

mkdir -p "$TMP_DIR/in_fasta_chunks"
mkdir -p "$TMP_DIR/out_${SLURM_ARRAY_TASK_ID}_of_${SLURM_ARRAY_TASK_MAX}"

ml simr python perl
export PATH
## INTERPROSCAN_PATH_EXCLUDE (pipeline.conf, optional): a pattern; PATH entries matching it are dropped
## (another install's tools that would shadow InterProScan's own)
if [ -n "${INTERPROSCAN_PATH_EXCLUDE:-}" ]; then
  PATH=$(echo "$PATH" | awk -F':' '{ for (i = 1; i <= NF; i++) { print $i } }' | grep -v -- "$INTERPROSCAN_PATH_EXCLUDE" | awk '{printf "%s:", $0}')
fi
export JAVA_HOME=${INTERPROSCAN_JAVA_HOME:?set INTERPROSCAN_JAVA_HOME in pipeline.conf}
export PATH=$PATH:$JAVA_HOME/bin

FASTA_CHUNK_FILE=$TMP_DIR/in_fasta_chunks/${SLURM_ARRAY_TASK_ID}_of_${SLURM_ARRAY_TASK_MAX}.faa
"$FASTA2CHUNKS" \
  -c "$SLURM_ARRAY_TASK_ID" \
  -n "$SLURM_ARRAY_TASK_MAX" \
  -f "$QUERY_FASTA" > "$FASTA_CHUNK_FILE" \
  || { echo "ERROR: fasta2chunks failed"; exit 1; }
## InterProScan exits 0 on an empty FASTA ("no sequences to analyse"): a broken chunking step
## must fail the task, not pass as done (2026-09-30: every task of a run "completed" in 20 s)
[ -s "$FASTA_CHUNK_FILE" ] || { echo "ERROR: empty chunk $FASTA_CHUNK_FILE"; exit 1; }

"$IPRSCAN" --cpu "$SLURM_CPUS_PER_TASK" \
  -i "$FASTA_CHUNK_FILE" \
  --output-dir "$TMP_DIR/out_${SLURM_ARRAY_TASK_ID}_of_${SLURM_ARRAY_TASK_MAX}" \
  --disable-precalc \
  --goterms \
  --enable-tsv-residue-annot \
  --pathways --output-tsv-version \
  -f TSV,JSON   # naming v2 needs both: TSV for families and domains, JSON for TreeGrafter graft points
