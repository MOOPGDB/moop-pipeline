#!/bin/bash
# The one place the data trees are named (values in pipeline.conf). Source this; do not re-declare them.
#
#   source "$(dirname "${BASH_SOURCE[0]}")/paths.sh"
#
# WHY THIS FILE EXISTS. These two paths were literals repeated across seven files,
# and both have now moved:
#
#   genomes_v2                -> genomes/v2          (2026-07-28)
#   annotations/SBGENOMES_... -> a new dated tree each time the analysis is rerun
#
# Every copy has to be found and edited together, and a missed one does not fail
# loudly -- it reports the inputs as absent. That is exactly how a reload came to
# drop an organism.sqlite and then skip the gene set with "no genes.gff or
# transcript2gene.txt, nothing to process": the tree had moved, list_active_genesets.sh
# honoured a GENOMES override, and process_one_geneset.sh did not.
#
# ':' with ':=' assigns ONLY when unset, so an environment override still wins:
#
#   GENOMES=/some/other/tree bash run_all_v2.sh --reload
#
# ANNOTATIONS carries a DATE. When the analysis is regenerated under a new name,
# change it in pipeline.conf, once.
#
# REF_DB is the reference-database tree ($REF_DB/ENS_<species>/current/*.pep.all.fa.gz,
# $REF_DB/UNIPROT_sprot/..., etc).
#
# REFERENCE_DATA holds what gene naming v2 downloads itself (hgnc/, ensembl_compara/,
# uniprot/, ncbi_taxonomy/), kept current by scripts/update_reference_data.sh.
# OMA_BASE is where the OMA runs live, one <organism>/<assembly>/<geneset> dir each.
# OMA_REFERENCE_RUN is the default template's reference run (its reference genomes only):
# gene sets that ARE a reference genome take their orthologs from it (process_one_geneset.sh).
# INTERPROSCAN_DIR is the InterProScan install the annotation pipeline runs; gene naming reads
# PANTHER's HMM lengths from its data/panther/ (update_reference_data.sh), which must be the
# PANTHER release the gene sets' InterProScan results came from.

## The paths themselves are in pipeline.conf (template: pipeline.conf.example), kept in the working
## folder, never in the repository. Found like every MOOP tool's settings (lib/conf.sh):
##   -c FILE / --conf FILE on the command line of the script that sources this file (taken off its
##   arguments here), else the file of the pipeline script that started this one ($PIPELINE_CONF,
##   exported below), else ./pipeline.conf in the folder you run (or submit) from.
## Its ':=' lines assign only when unset, so an environment override still wins. Without the file,
## stop here: unset paths make inputs look absent.
_paths_here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# shellcheck disable=SC1091
source "$_paths_here/../lib/conf.sh"
_paths_c=false
for _paths_a in "$@"; do case $_paths_a in -c|--conf|--conf=*) _paths_c=true ;; esac; done
if ! $_paths_c && [ -n "${PIPELINE_CONF:-}" ]; then
  find_conf pipeline.conf -c "$PIPELINE_CONF" "$@"
else
  find_conf pipeline.conf "$@"
fi
set -- ${ARGS[@]+"${ARGS[@]}"}
PIPELINE_CONF=$CONF
export PIPELINE_CONF
unset _paths_a _paths_c _paths_here
# shellcheck disable=SC1090
source "$PIPELINE_CONF"
for _paths_var in GENOMES ANNOTATIONS REF_DB REFERENCE_DATA OMA_BASE OMA_REFERENCE_RUN INTERPROSCAN_DIR; do
  if [ -z "${!_paths_var:-}" ]; then
    echo "ERROR: $PIPELINE_CONF does not set $_paths_var" >&2
    if [[ $- == *i* ]]; then return 1; else exit 1; fi
  fi
done
unset _paths_var

## The two site files read by the build live with the settings (not in the repository), unless
## pipeline.conf names them: per-gene-set naming inputs and the allowed ID differences.
: "${GENESET_CONFIG:=$(dirname "$PIPELINE_CONF")/geneset_config.yaml}"
: "${ID_ALIGNMENT_EXCEPTIONS:=$(dirname "$PIPELINE_CONF")/id_alignment_exceptions.tsv}"
export GENESET_CONFIG ID_ALIGNMENT_EXCEPTIONS

export GENOMES ANNOTATIONS REF_DB REFERENCE_DATA OMA_BASE OMA_REFERENCE_RUN INTERPROSCAN_DIR

## data_assembly ORGANISM ASSEMBLY -- the name of the assembly's directory in data/ and on moop.
##
## $GENOMES names assembly directories however they were delivered (GRCz11, schMedA2h1), but the
## database records the genome-accession from metadata.yaml (GCA_000002035.4), and the site finds
## an assembly's files by that accession. So the built tree is named by the accession, read from
## the assembly's gene sets' metadata.yaml; an assembly with none (empty or NA) keeps its own name.
## Gene sets of one assembly that disagree on the accession are an error: there is no right answer.
data_assembly() {
  local org=$1 asm=$2 metas=() meta acc
  for meta in "$GENOMES/$org/$asm"/*/metadata.yaml; do
    [ -f "$meta" ] && metas+=("$meta")
  done
  [ ${#metas[@]} -gt 0 ] || { echo "$asm"; return 0; }
  acc=$(awk '
    FNR == 1 { seen = 0 }
    !seen && /^genome-accession:/ {
      seen = 1
      sub(/^genome-accession:[ \t]*/, "")
      if ($1 == "" || $1 == "NA") next
      if (name == "") { name = $1; first = FILENAME }
      else if ($1 != name) conflict = conflict "\n  " $1 "  " FILENAME
    }
    END {
      if (conflict != "") {
        print "ERROR: gene sets of one assembly disagree on genome-accession:\n  " name "  " first conflict > "/dev/stderr"
        exit 1
      }
      print name
    }' "${metas[@]}") || return 1
  echo "${acc:-$asm}"
}
