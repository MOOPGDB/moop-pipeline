#!/usr/bin/bash
#SBATCH --job-name=MOOP_COPY_ALL
#SBATCH --cpus-per-task=1
#SBATCH --mem=4gb
#SBATCH --time=04:00:00
#SBATCH --output=slurm_logs/%x_%j.out

## Submit from the working folder (pipeline.conf, data/, the links to the code): sbatch scripts/copy_all_to_moop.sbatch
REPO=${SLURM_SUBMIT_DIR:?submit with sbatch from the working folder}
SCRIPTS="$REPO/scripts"

## Copy every *active* organism/assembly/geneset: the list comes from list_active_genesets.sh, the one
## definition of "active" (run_all_v2.sh and check_status.sh use it too).
## From $SCRIPTS, not $(dirname "${BASH_SOURCE[0]}"): SLURM runs a COPY of this file from
## its spool directory, so that dirname is the spool, paths.sh is not there, and every
## sbatch of this script failed at this line.
source "$SCRIPTS/paths.sh" || { echo "ERROR: cannot read $SCRIPTS/paths.sh" >&2; exit 1; }
## A private list for this job (not $REPO/active_genesets.tsv: a shared fixed path can be rewritten
## under a running job by another run; that file is no longer kept).
GENESETS_FILE=$(mktemp "${TMPDIR:-/tmp}/copy_all_genesets.XXXXXX") || exit 1
trap 'rm -f "$GENESETS_FILE"' EXIT
bash "$SCRIPTS/list_active_genesets.sh" > "$GENESETS_FILE" || exit 1

while IFS=$'\t' read -r THIS_ORG ASSEMBLY GENE_SET <&3; do
  echo "--- $THIS_ORG [$ASSEMBLY/$GENE_SET]"
  ## REPO passed explicitly, as moop_process_genome_data_v2.sbatch does: left to derive it
  ## from its own location, copy2moop_v2.sh follows the scripts/ symlink into the git
  ## checkout, which has no data/ -- the build writes one tree and the copy reads another.
  REPO="$REPO" bash "$SCRIPTS/copy2moop_v2.sh" "$THIS_ORG" "$ASSEMBLY" "$GENE_SET"
done 3< "$GENESETS_FILE"
