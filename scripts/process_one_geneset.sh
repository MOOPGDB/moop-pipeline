#!/usr/bin/bash
# process_one_geneset.sh — build and load ONE gene set.
#
# Usage: process_one_geneset.sh <organism> <assembly> <gene_set>
#
# Called in a loop by scripts/moop_process_genome_data_v2.sbatch, which owns the
# ORGANISM. Everything here is scoped to a single gene set and must stay that way:
# organism.sqlite is shared by all of an organism's gene sets, so anything that
# rewrites the whole database (the FTS index, VACUUM, the annotation-source cache,
# the rsync to moop) belongs to the caller and runs ONCE after every gene set has
# loaded — not once per gene set, which is what it used to do. For a 3-gene-set
# organism that meant three full FTS rebuilds and three VACUUMs of a file growing
# toward 1.8 GB.
#
# This file was moop_process_genome_data_v2.sbatch until 2026-07-27, when the unit of
# work became the organism rather than the gene set. The body is unchanged; what left
# is the SLURM array plumbing at the top and the copy step at the bottom.
#
# Exits non-zero on any failure. The caller stops the organism rather than carrying on
# and copying a half-loaded database to the live site.

THIS_ORG=$1
ASSEMBLY=$2
GENE_SET=$3

[ -n "$THIS_ORG" ] && [ -n "$ASSEMBLY" ] && [ -n "$GENE_SET" ] \
  || { echo "Usage: $0 <organism> <assembly> <gene_set>"; exit 1; }

# Derived from this script's own location so it works however it is invoked. It used
# to be $SLURM_SUBMIT_DIR, which only holds when SLURM starts the process directly.
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)

SCRIPTS=$REPO/scripts
## the organism job may build in a scratch copy of data/ (MOOP_DATA, moop_process_genome_data_v2.sbatch)
DATA=${MOOP_DATA:-$REPO/data}

## Overridable so a moved tree needs no code edit. It moved once already:
## genomes_v2 -> genomes/v2, and this value was hardcoded in seven files.
source "$(dirname "${BASH_SOURCE[0]}")/paths.sh"


GENESET_DIR=$GENOMES/$THIS_ORG/$ASSEMBLY/$GENE_SET
GENOME_DIR=$GENOMES/$THIS_ORG/$ASSEMBLY
ANALYSIS_DIR=$ANNOTATIONS/$THIS_ORG/$ASSEMBLY/$GENE_SET
## DIAMOND results, searched against Ensembl proteomes cut to one protein per gene (all isoforms crowd a
## gene's hits with one partner gene's isoforms, 2026-10-29). First choice that exists:
##   1. the annotation run's own: diamond/ENS_<species>_1PerGene (the annotation pipeline, from 2026-11-12;
##      same hits and E-values as 2., checked on 1,021 files 2026-11-13). Used through a folder of links named
##      as MOOP expects (ENS_<species>, UNIPROT_sprot), so the homolog sources and the naming step see the
##      usual names. A plain ENS_<species> with no _1PerGene twin (E. coli, yeast: one protein per gene) is
##      used as it is.
##   2. our own rerun (DIAMOND_ANNOTATIONS, run_diamond_all.sh with make_canonical_peptide_dbs.sh), for gene
##      sets the pipeline has not searched that way yet
##   3. the annotation run's diamond/ as it is
## DIAMOND_SOURCE=ours skips 1.; DIAMOND_ANNOTATIONS= (empty) skips 2.
: "${DIAMOND_ANNOTATIONS?set DIAMOND_ANNOTATIONS in pipeline.conf (empty = no canonical DIAMOND searches)}"
: "${DIAMOND_SOURCE:=pipeline}"
pipeline_diamond_links() {
  local src=$ANALYSIS_DIR/diamond out=$REPO/diamond_links/$THIS_ORG/$ASSEMBLY/$GENE_SET/diamond d name
  compgen -G "$src/ENS_*_1PerGene/.done" > /dev/null || return 1
  rm -rf "$out" && mkdir -p "$out" || return 1
  for d in "$src"/ENS_*/ "$src"/UNIPROT_sprot/; do
    d=${d%/}; name=$(basename "$d")
    [ -d "$d" ] || continue
    if [ ! -e "$d/.done" ]; then
      echo "WARNING: $d has no .done: not used" >&2
      continue
    fi
    case $name in
      *_1PerGene) ln -s "$d" "$out/${name%_1PerGene}" ;;
      *) [ -d "$src/${name}_1PerGene" ] || ln -s "$d" "$out/$name" ;;
    esac
  done
  echo "$out"
}
DIAMOND_DIR=$ANALYSIS_DIR/diamond
if [ "$DIAMOND_SOURCE" != ours ] && links=$(pipeline_diamond_links); then
  DIAMOND_DIR=$links
elif [ -n "$DIAMOND_ANNOTATIONS" ] && [ -d "$DIAMOND_ANNOTATIONS/$THIS_ORG/$ASSEMBLY/$GENE_SET/diamond" ]; then
  DIAMOND_DIR=$DIAMOND_ANNOTATIONS/$THIS_ORG/$ASSEMBLY/$GENE_SET/diamond
fi
## the GFF everything below is built from: the source, or MOOP's versioned copy of an
## Ensembl GFF (genes.versioned.gff, add_id_versions.pl; set after the GFF format is known)
SRC_GFF=$GENESET_DIR/genes.gff

## data/ names the assembly by its genome-accession, as the database does (data_assembly, paths.sh);
## the inputs above keep the delivered name (GRCz11 in $GENOMES, GCA_000002035.4 in data/)
DATA_ASSEMBLY=$(data_assembly "$THIS_ORG" "$ASSEMBLY") || exit 1
ASSEMBLY_DATA=$DATA/$THIS_ORG/$DATA_ASSEMBLY
GENESET_DATA=$ASSEMBLY_DATA/$GENE_SET

## Detect which kind of geneset this is
HAS_GFF=false
HAS_T2G=false
[ -s "$GENESET_DIR/genes.gff" ]           && HAS_GFF=true
[ -s "$GENESET_DIR/transcript2gene.txt" ] && HAS_T2G=true

if ! $HAS_GFF && ! $HAS_T2G; then
  ## A reload has ALREADY DROPPED the database by the time we get here, so "nothing to
  ## process" is not a skip -- it is a request to rebuild that produced nothing. Returning
  ## success let the caller carry on and fail three steps later with
  ##     ERROR: organism.sqlite does not exist after processing 1 gene set(s)
  ## which names the symptom and not the cause. That is exactly what happened when
  ## genomes_v2 moved to genomes/v2: the real problem was a directory that no longer
  ## existed, and nothing in the output said so.
  ##
  ## Without --reload this stays a skip: an inactive or not-yet-delivered gene set is a
  ## normal thing to walk past, and the whole run should not stop for it.
  if [ "${MOOP_RELOAD:-0}" = "1" ]; then
    echo "ERROR: $THIS_ORG/$ASSEMBLY/$GENE_SET — reload requested, but there is nothing to build." >&2
    echo "       Looked for, and found neither:" >&2
    echo "         $GENESET_DIR/genes.gff" >&2
    echo "         $GENESET_DIR/transcript2gene.txt" >&2
    if [ ! -d "$GENESET_DIR" ]; then
      echo "       The gene-set directory does not exist at all." >&2
      echo "       GENOMES is currently: $GENOMES" >&2
      echo "       If the data tree moved, set it in scripts/paths.sh (or override GENOMES)." >&2
    fi
    exit 1
  fi
  echo "SKIP: $THIS_ORG/$ASSEMBLY/$GENE_SET — no genes.gff or transcript2gene.txt, nothing to process."
  exit 0
fi

echo "Organism : $THIS_ORG"
echo "Assembly : $ASSEMBLY$( [ "$DATA_ASSEMBLY" != "$ASSEMBLY" ] && echo "  (data/: $DATA_ASSEMBLY)")"
echo "Gene set : $GENE_SET"
echo "Geneset  : $GENESET_DIR"
echo "Analysis : $ANALYSIS_DIR"
echo "DIAMOND  : $DIAMOND_DIR"
echo "Mode     : $($HAS_GFF && echo genome || echo transcriptome)"

## returns true if file exists, is non-empty, and has more than a header line
has_data() { [ -s "$1" ] && [ "$(wc -l < "$1")" -gt 1 ]; }

## result_file PATH -- prints PATH, or PATH.gz when only the gzipped copy is there (wrap_run_all_v2
## gzips every result); fails when there is neither. The parsers open either.
result_file() {
  if [ -s "$1" ]; then echo "$1"
  elif [ -s "$1.gz" ]; then echo "$1.gz"
  else return 1
  fi
}

## Is a derived file still built from the SAME sources? (2026-10-20)
##
## Every "is X still current?" check here used to be "rebuild when a source is newer than X". A
## source replaced with rsync -a / cp -p keeps its ORIGINAL, older mtime, so X was never rebuilt --
## silently, and shipped to the site. genome.fa is a symlink into $GENOMES and genes.gff /
## protein.aa.fa are read from $GENOMES, so that is exactly how they get replaced.
##
## Instead, a successful build records its sources' signature in a stamp beside the output
## (.OUTPUT.built_from -- a dot-file, so copy2moop's genome.fa.n* / protein.aa.fa.p* globs never
## ship it), and the output is current only while the signature is unchanged. Any replacement
## changes a source's size or mtime, older or newer.
##
## An output from before stamps existed (no stamp) is ADOPTED when it is newer than every source --
## the old rule, no worse than before -- and stamped, so the first run does not rebuild everything.
## Take the signature BEFORE building and stamp with that, so a source replaced mid-build is caught
## on the next run. Stamp only after the build succeeded.

## source_signature SOURCE... -- one token for the sources' paths, sizes and mtimes. A directory
## (the OMA reference DB/) counts as the files directly inside it.
source_signature() {
  local src
  for src in "$@"; do
    if [ -d "$src" ]; then
      find -L "$src" -maxdepth 1 -type f -printf '%p %s %T@\n' | sort
    else
      stat -L -c '%n %s %Y' "$src" 2>/dev/null || echo "$src missing"
    fi
  done | md5sum | cut -d' ' -f1
}

## up_to_date OUTPUT SIGNATURE SOURCE... -- true when OUTPUT exists and was built from exactly these
## sources (or is a pre-stamp output newer than all of them, which is then stamped).
up_to_date() {
  local output="$1" signature="$2"; shift 2
  local stamp src
  stamp="$(dirname "$output")/.$(basename "$output").built_from"
  [ -s "$output" ] || return 1
  if [ -f "$stamp" ]; then
    [ "$(cat "$stamp")" = "$signature" ]
    return
  fi
  for src in "$@"; do
    [ "$src" -nt "$output" ] && return 1
  done
  echo "$signature" > "$stamp"
}

## stamp_built OUTPUT SIGNATURE -- record that OUTPUT was just built from sources with SIGNATURE
stamp_built() {
  echo "$2" > "$(dirname "$1")/.$(basename "$1").built_from"
}

## snapshot_outputs FILE... / restore_unchanged FILE... -- keep a rewritten output's OLD file
## (and so its mtime) when the new one is byte-identical (2026-10-20). protein.aa.fa, cds.nt.fa and
## genes.gff are re-derived on every run (cleaned, renamed, closest genes added) even when nothing
## changed; with a new mtime each time, their BLAST databases and .fai were rebuilt and everything
## re-copied to the site. The snapshot is a HARD LINK (free): every writer in between replaces the
## file by rename (.tmp + mv), so the old inode survives. A writer that edited in place would only
## lose the saving -- both names would show the new content -- never the data.
snapshot_outputs() {
  local f
  for f in "$@"; do
    rm -f ".$f.prev"
    [ -f "$f" ] && [ ! -L "$f" ] && ln "$f" ".$f.prev"
  done
  return 0
}
restore_unchanged() {
  local f
  for f in "$@"; do
    [ -f ".$f.prev" ] || continue
    if [ "$f" -ef ".$f.prev" ]; then
      rm -f ".$f.prev"                      # not rewritten at all: still the same file
    elif [ -f "$f" ] && [ ! -L "$f" ] && cmp -s "$f" ".$f.prev"; then
      mv ".$f.prev" "$f"
    else
      rm -f ".$f.prev"
    fi
  done
}

## build_index SOURCE INDEX COMMAND... -- run COMMAND to (re)build INDEX unless it is up to date
build_index() {
  local src="$1" index="$2"; shift 2
  local signature
  signature=$(source_signature "$src")
  up_to_date "$index" "$signature" "$src" && return 0
  [ -s "$index" ] && echo "$(basename "$src") changed since $(basename "$index") was built: rebuilding"
  "$@" || return 1
  stamp_built "$index" "$signature"
}

## Has THIS gene set actually been LOADED into the organism database?
##
## "Built" and "loaded" are different questions and only the second one matters.
## features.tsv existing proves the parser ran; it says nothing about whether the load
## that follows it succeeded. When a load failed, features.tsv was still sitting there,
## so "has_data features.tsv" was satisfied and every future run skipped the gene set
## -- permanently, and silently. It never retried and nothing reported it.
##
## This is the most likely explanation for Schmidtea_mediterranea shipping 1 of its 5
## active gene sets while all five assembly directories copied to the web server
## normally. Checking the RESULT rather than the inputs is the same move check_status.sh
## made in 04f89b7.
geneset_loaded() {
  local db="$DATA/$THIS_ORG/organism.sqlite"
  [ -s "$db" ] || return 1
  local n
  n=$(sqlite3 -readonly "$db" \
        "SELECT COUNT(*) FROM feature f
           JOIN gene_set gs ON gs.gene_set_id = f.gene_set_id
          WHERE gs.gene_set_name = '${GENE_SET//\'/\'\'}';" 2>/dev/null)
  [ "${n:-0}" -gt 0 ]
}

## Refuse to load a gene set on top of itself. Both loaders add and update rows but never
## remove them (see delete_gene_set.sh), so a rebuilt gene set loaded over its old rows keeps
## every row the new files no longer contain -- old names, old closest genes -- next to the
## new ones, and nothing reports it. Organism databases are rebuilt, not patched: the build
## stops and says how. A reload (MOOP_RELOAD=1) drops the database, or for a narrowed run
## deletes this gene set, before anything is loaded, so it never reaches this.
refuse_load_on_top() {
  if [ "${MOOP_RELOAD:-0}" != "1" ] && geneset_loaded; then
    echo "ERROR: $THIS_ORG/$ASSEMBLY/$GENE_SET changed and must be loaded again, but it is already" >&2
    echo "       in organism.sqlite, and loading on top would leave its old rows in place." >&2
    echo "       Rebuild the organism's database instead:" >&2
    echo "         MOOP_RELOAD=1 sbatch scripts/moop_process_genome_data_v2.sbatch $THIS_ORG" >&2
    exit 1
  fi
}

infer_source() {
  case "$1" in
    GCF_*) echo "RefSeq"  ;;
    GCA_*) echo "GenBank" ;;
    *)     echo "other"   ;;
  esac
}

## write_genome_json [KIND] -- with no KIND, only creates a missing genome.json. With KIND
## (genome_kind, below) it rewrites it to carry "genome_kind", keeping its date_added.
write_genome_json() {
  local kind=$1 file="$ASSEMBLY_DATA/genome.json" added kind_line=""
  [ -z "$kind" ] && [ -f "$file" ] && return
  added=$(sed -n 's/^ *"date_added": *"\([^"]*\)".*/\1/p' "$file" 2>/dev/null)
  [ -n "$kind" ] && kind_line=$(printf '\n  "genome_kind": "%s",' "$kind")
  printf '{\n  "accession": "%s",\n  "name": "",\n  "source": "%s",%s\n  "date_added": "%s"\n}\n' \
    "$DATA_ASSEMBLY" "$(infer_source "$DATA_ASSEMBLY")" "$kind_line" \
    "${added:-$(date +%Y-%m-%d)}" > "$file"
}

## genome_kind -- "genome" for a real assembly, "transcripts" for a reference built from
## transcripts (make_fake_genome_from_t2g.pl and its predecessors), so the site can say which.
##
## Read from the data, not trusted to a name (PflaM.kc1.ref is a real genome; dd_v6 and
## Romankenkius_au23-003 are built from transcripts). A transcript-built reference holds one
## record per sequence spanning it end to end; a real assembly almost never does. Counted over
## the sequences that carry features, using top-level features only (no Parent=; region-type
## lines, which RefSeq writes over every sequence, skipped). Measured 2026-10-27 over all 99
## assemblies in $GENOMES: all 21 transcript-built at 1.000, all 77 real at <= 0.04.
##
## metadata.yaml "genome-kind: genome|transcripts" settles a case the data cannot (an empty GFF);
## where both answer and disagree, the build stops. Neither answers: a warning, and no genome_kind.
genome_kind() {
  local gff=$1 fai=$2 meta detected
  meta=$(sed -n 's/^genome-kind:[[:space:]]*\([^[:space:]]*\).*/\1/p' "$GENESET_DIR/metadata.yaml" | head -n1)
  case "$meta" in
    ""|NA|genome|transcripts) ;;
    *) echo "ERROR: $GENESET_DIR/metadata.yaml: genome-kind '$meta' -- must be genome or transcripts" >&2
       return 1 ;;
  esac
  [ "$meta" = NA ] && meta=""
  detected=$(awk -F'\t' '
    FNR == NR { len[$1] = $2; next }
    NF < 9 || /^#/ || $9 ~ /(^|;)Parent=/ || $3 ~ /^(region|chromosome|scaffold|contig|supercontig|databank_entry|source)$/ { next }
    { top[$1]++; if ($4 == 1 && $5 == len[$1]) whole[$1] = 1 }
    END {
      for (s in top) { n++; if (top[s] == 1 && whole[s]) one++ }
      if (n == 0) exit
      if (one / n >= 0.9) print "transcripts"
      else if (one / n <= 0.1) print "genome"
    }' "$fai" "$gff")
  if [ -n "$meta" ] && [ -n "$detected" ] && [ "$meta" != "$detected" ]; then
    echo "ERROR: $THIS_ORG/$ASSEMBLY: metadata.yaml says genome-kind: $meta, but $(basename "$gff") against" >&2
    echo "       genome.fa looks like $detected. Correct one of them." >&2
    return 1
  fi
  [ -n "$meta$detected" ] \
    || echo "WARNING: $THIS_ORG/$ASSEMBLY: cannot tell whether genome.fa is a genome or built from transcripts;" \
            "genome.json gets no genome_kind. Set genome-kind: genome|transcripts in metadata.yaml." >&2
  echo "${meta:-$detected}"
}

## check_gff_seqids GFF GENOME_FA -- every sequence name the GFF uses must be in the genome. A gene on a
## name the genome does not have still loads, and search and BLAST work, but its genomic sequence, exon
## export and genome-browser track find nothing (2026-10-30, the site's Data Quality check: Amphimedon's
## genome had GenBank names and its GFF RefSeq ones, 13,132 of 13,133; Petromyzon chr1.. against
## another naming). Returns 1 and says what is missing; MOOP_ALLOW_SEQID_MISMATCH=1 makes it a warning,
## for a known and accepted case (schMedA2h1: one gene on a scaffold NCBI left out of the genome).
check_gff_seqids() {
  local gff=$1 genome=$2 report missing total examples
  [ -s "$genome" ] || { echo "WARNING: no $genome: GFF sequence names not checked" >&2; return 0; }
  ## the index when it is current, else the FASTA's own headers (first word)
  if [ -s "$genome.fai" ] && [ "$genome.fai" -nt "$genome" ]; then
    report=$(cut -f1 "$genome.fai" | check_gff_seqids_awk "$gff")
  else
    report=$(awk '/^>/ { sub(/^>/, ""); print $1 }' "$genome" | check_gff_seqids_awk "$gff")
  fi
  IFS=$'\t' read -r missing total examples <<< "$report"
  [ "${missing:-0}" -eq 0 ] && return 0
  echo "ERROR: $THIS_ORG/$ASSEMBLY/$GENE_SET -- $missing of $total sequence names in genes.gff are not in" >&2
  echo "       $genome, e.g. $examples" >&2
  echo "       Genes on them would load without genomic sequence, exon export or a genome-browser track." >&2
  echo "       Fix the data: a genome and annotation that use the same names (the same source's genome," >&2
  echo "       e.g. RefSeq GCF_ for a RefSeq GFF, Ensembl/GenBank GCA_ for an Ensembl GFF), or rename one" >&2
  echo "       of them with a name-translation table (NCBI's *_assembly_report.txt maps GenBank <-> RefSeq)." >&2
  if [ "${MOOP_ALLOW_SEQID_MISMATCH:-0}" = 1 ]; then
    echo "WARNING: MOOP_ALLOW_SEQID_MISMATCH=1: continuing anyway" >&2
    return 0
  fi
  echo "       To continue anyway (a known, accepted case): MOOP_ALLOW_SEQID_MISMATCH=1" >&2
  return 1
}
## genome names on STDIN, the GFF as $1 -> "missing<TAB>total<TAB>first five missing (with line counts)"
check_gff_seqids_awk() {
  awk -F'\t' '
    FNR == NR { in_genome[$1] = 1; next }
    /^#/ || NF < 9 { next }
    { used[$1] = 1 }
    !($1 in in_genome) { if (!($1 in lines)) order[++n] = $1; lines[$1]++ }
    END {
      printf "%d\t%d\t", n, length(used)
      for (i = 1; i <= n && i <= 5; i++) printf "%s%s (%d GFF lines)", (i > 1 ? ", " : ""), order[i], lines[order[i]]
      print ""
    }' - "$1"
}

write_geneset_json() {
  local source="$1"
  local file="$GENESET_DATA/geneset.json"
  [ -f "$file" ] && return
  printf '{\n  "accession": "%s",\n  "name": "",\n  "source": "%s",\n  "date_added": "%s"\n}\n' \
    "$GENE_SET" "$source" "$(date +%Y-%m-%d)" > "$file"
}

ensure_organism_json() {
  local parents="$1" children="$2"
  local file="$DATA/$THIS_ORG/organism.json"
  [ -f "$file" ] && return
  perl "$REPO/analysis_parsers/make_organisms_config.pl" \
    "$GENESET_DIR/metadata.yaml" "$parents" "$children" \
    && mv organism.json "$file"
}

## log missing input files before doing any work. One log per day in logs/, like logs/copy2moop_<date>.log, and
## each line carries its run time and gene set, so a stale entry is never read as current.
mkdir -p "$REPO/logs"
MISSING_LOG="$REPO/logs/missing_files_$(date +%Y%m%d).log"
log_missing() {
  printf '%s\t%s\t%s\t%s\t%s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$THIS_ORG" "$ASSEMBLY" "$GENE_SET" "$1" >> "$MISSING_LOG"
}

## the annotation results (either kind of gene set); result_file takes name or name.gz
check_missing_annotations() {
  local name base
  for name in diamond/UNIPROT_sprot/diamond_results.tsv eggnog_mapper/eggnog_mapper_results.tsv \
              interproscan/interproscan_results.tsv signalp6/signalp6_results.tsv \
              deeptmhmm/deeptmhmm_results.gff3 deeploc2/deeploc2_results.tsv; do
    case $name in diamond/*) base=$(dirname "$DIAMOND_DIR") ;; *) base=$ANALYSIS_DIR ;; esac
    result_file "$base/$name" > /dev/null || log_missing "$name(.gz)"
  done
}

check_missing_files_gff() {
  [ -s "$GENESET_DIR/genes.gff" ]                                      || log_missing "genes.gff"
  [ -s "$GENESET_DIR/protein.aa.fa" ]                                  || log_missing "protein.aa.fa"
  [ -s "$GENESET_DIR/cds.nt.fa" ]                                      || log_missing "cds.nt.fa"
  [ -s "$GENESET_DIR/transcript.nt.fa" ]                               || log_missing "transcript.nt.fa"
  [ -s "$GENESET_DIR/metadata.yaml" ]                                  || log_missing "metadata.yaml"
  check_missing_annotations
}

check_missing_files_t2g() {
  [ -s "$GENESET_DIR/protein2gene.txt" ]                               || log_missing "protein2gene.txt"
  [ -s "$GENESET_DIR/transcript2gene.txt" ]                            || log_missing "transcript2gene.txt"
  [ -s "$GENESET_DIR/protein.aa.fa" ]                                  || log_missing "protein.aa.fa"
  [ -s "$GENESET_DIR/transcript.nt.fa" ]                               || log_missing "transcript.nt.fa"
  [ -s "$GENESET_DIR/metadata.yaml" ]                                  || log_missing "metadata.yaml"
  check_missing_annotations
}

mkdir -p "$GENESET_DATA"
write_genome_json
cd "$GENESET_DATA"
[ -e tophit.tsv ] && rm tophit.tsv

## A reload must invalidate the PARSED ANNOTATION FILES too, not just the database.
##
## Every make_*_moop() below is gated on its own output already existing
## (`has_data PANTHER.iprscan.moop.tsv || make_interproscan_moop`), and those gates
## run BEFORE MOOP_RELOAD sets REBUILD further down. So --reload dropped
## organism.sqlite and then rebuilt it from whatever .moop.tsv files happened to be
## sitting here -- however old.
##
## That is not hypothetical. On Bipalium_kewense the source iprscan.tsv is a SYMLINK
## into the analysis tree, so it silently followed a re-run of InterProScan, while
## the parsed files stayed as generated on 2026-07-06:
##
##   iprscan.tsv               -> symlink, follows the live analysis
##   Pfam.iprscan.moop.tsv        2026-07-06 15:33   ids WITHOUT .p1
##   (source iprscan.tsv today)                      ids WITH    .p1
##
## Nothing strips .p1 anywhere in this pipeline -- the parsed files simply predated
## the ids they were being matched against. 49% of annotation lines failed to attach
## for three weeks, and every reload faithfully reproduced it.
##
## Regenerating is cheap (a parse of files already on disk) and re-running the
## ANALYSIS is not needed. Deleting only the derived .moop.tsv files and the source
## copies/symlinks that feed them; the FASTAs and features.tsv are handled by
## REBUILD further down.
if [ "${MOOP_RELOAD:-0}" = "1" ]; then
  echo "Reload: discarding parsed annotation files so they are rebuilt from the current analysis"
  rm -f ./*.moop.tsv iprscan.tsv tophit.tsv
fi

# ── Diamond / BLAST homologs ──────────────────────────────────────────────────
make_diamond_moop() {
  local DBLAST_DIR="$DIAMOND_DIR"
  local SPROT_DIR="$DBLAST_DIR/UNIPROT_sprot"
  local VERSION
  ## db_version.txt is "<version>" or, as the annotation pipeline now writes it, "<db><TAB><version>":
  ## the last field either way (the whole line put the database name and a tab into the source version)
  VERSION=$(awk '{print $NF; exit}' "$SPROT_DIR/db_version.txt" 2>/dev/null)
  if [ -z "$VERSION" ] && [ -d "$SPROT_DIR" ]; then
    VERSION=unknown
    echo "WARNING: no version in $SPROT_DIR/db_version.txt -- using '$VERSION'" >&2
  fi

  [ -e tophit.tsv ] && rm tophit.tsv
  if [ -e "$SPROT_DIR/diamond_results.tsv.gz" ]; then
    zcat "$SPROT_DIR/diamond_results.tsv.gz" > tophit.tsv
  else
    ln -s "$SPROT_DIR/diamond_results.tsv" tophit.tsv
  fi
  ls -l tophit.tsv
  perl "$REPO/analysis_parsers/parse_DIAMOND_to_MOOP_TSV.pl" tophit.tsv \
    'UniProtKB/Swiss-Prot' "$VERSION" https://www.uniprot.org https://www.uniprot.org/uniprotkb/

  shopt -s nullglob
  for RESULTS in "$DBLAST_DIR"/ENS_*/; do
    shopt -u nullglob
    TARGET_ORG=$(basename "$RESULTS")
    ORGSTRING="${TARGET_ORG#ENS_}"
    ORG=$(echo "$ORGSTRING" | perl -pe 's/^(\w)/\u$1/; s/_(\w)/ \L$1/g')
    VERSION=$(awk '{print $NF; exit}' "$RESULTS/db_version.txt" 2>/dev/null)
    ## no db_version.txt: the reference DB's release (its 'current' link), as make_rbbh_moop does -- never a
    ## blank version (2026-10-06 audit: Notamacropus, S. polychroa and Phagocata show blank DIAMOND versions)
    if [ -z "$VERSION" ]; then
      VERSION=$(basename "$(readlink -f "$REF_DB/$TARGET_ORG/current" 2>/dev/null)" 2>/dev/null)
      [[ "$VERSION" == release-* ]] || VERSION=unknown
      echo "WARNING: no version in $RESULTS/db_version.txt -- using '$VERSION'" >&2
    fi
    [ -e tophit.tsv ] && rm tophit.tsv
    if [ -e "$RESULTS/diamond_results.tsv.gz" ]; then
      zcat "$RESULTS/diamond_results.tsv.gz" > tophit.tsv
    elif [ -e "$RESULTS/diamond_results.tsv" ]; then
      ln -s "$RESULTS/diamond_results.tsv" tophit.tsv
    else
      echo "$RESULTS/tophit.tsv does not exist"; continue
    fi
    ls -l tophit.tsv
    perl "$REPO/analysis_parsers/parse_DIAMOND_to_MOOP_TSV.pl" tophit.tsv \
      "Ensembl $ORG" "$VERSION" https://www.ensembl.org/ "https://www.ensembl.org/id/"
  done
  shopt -u nullglob
}
has_data UniProtKB_Swiss-Prot.homologs.moop.tsv \
  || { echo "Building Diamond moop files"; make_diamond_moop; }

# ── EggNOG ────────────────────────────────────────────────────────────────────
make_eggnog_moop() {
  local EDIR="$ANALYSIS_DIR/eggnog_mapper"
  local MAPPERVERSION DBVERSION VERSION VERSION_FILE RESULTS
  ## the annotation pipeline writes eggnog_mapper_version.txt; older runs have db_version.txt
  VERSION_FILE="$EDIR/eggnog_mapper_version.txt"
  [ -s "$VERSION_FILE" ] || VERSION_FILE="$EDIR/db_version.txt"
  MAPPERVERSION=$(grep -m1 emapper "$VERSION_FILE" 2>/dev/null \
                  | perl -pe 's/.*?(emapper-\S+).*/$1/')
  DBVERSION=$(grep -m1 'eggNOG DB version:' "$VERSION_FILE" 2>/dev/null \
              | perl -pe 's/.*?eggNOG DB version: (\S+).*/$1/')
  VERSION="$MAPPERVERSION DB_$DBVERSION"
  RESULTS=$(result_file "$EDIR/eggnog_mapper_results.tsv") \
    || { echo "No EggNOG results at $EDIR — skipping"; return 0; }
  echo "perl $REPO/analysis_parsers/parse_EggNOG_to_MOOP_TSV.pl $RESULTS $VERSION"
  perl "$REPO/analysis_parsers/parse_EggNOG_to_MOOP_TSV.pl" "$RESULTS" "$VERSION"
  ## the GO reduction needs goatools, from a conda environment (CONDA_SH, GOATOOLS_ENV in pipeline.conf);
  ## stop here rather than load an unreduced or missing EggNOG GO file
  [ -r "${CONDA_SH:-}" ] || { echo "ERROR: CONDA_SH='${CONDA_SH:-}' is not readable: set it in pipeline.conf (conda's etc/profile.d/conda.sh)" >&2; exit 1; }
  # shellcheck disable=SC1090
  source "$CONDA_SH"
  conda activate "${GOATOOLS_ENV:-goatools}" \
    || { echo "ERROR: cannot activate conda environment '${GOATOOLS_ENV:-goatools}' (GOATOOLS_ENV in pipeline.conf)" >&2; exit 1; }
  python3 "$REPO/analysis_parsers/reduce_eggnog_go.moop.py" EggNOG2GO.eggnog.moop.tsv
}
## gated on the REDUCED file, the one that is loaded: a scratch build (moop_process_genome_data_v2.sbatch)
## does not bring the full 3 GB EggNOG2GO.eggnog.moop.tsv back to the shared file system
has_data EggNOG2GO.eggnog.reduced.moop.tsv \
  || { echo "Building EggNOG moop files"; make_eggnog_moop; }

# ── KEGG (from eggNOG's KOs) ──────────────────────────────────────────────────
## KEGG Orthology, Pathway and Module annotations from eggNOG-mapper's KEGG_ko column, with pathways and modules
## worked out again from a dated KEGG snapshot (fetch_kegg_reference.sh -> $REFERENCE_DATA/kegg/current), so every
## gene set uses the same KEGG version. See analysis_parsers/parse_KEGG_to_MOOP_TSV.py and
## KEGG_PATHWAY_PLAN_2026-11-13.md (moop docs/plans/). KEGG_DIR= (empty) skips it.
: "${KEGG_DIR=$REFERENCE_DATA/kegg/current}"
make_kegg_moop() {
  local EDIR="$ANALYSIS_DIR/eggnog_mapper" VERSION_FILE RESULTS EVERSION
  [ -n "$KEGG_DIR" ] || { echo "KEGG_DIR is empty: KEGG skipped"; return 0; }
  [ -s "$KEGG_DIR/ko.tsv" ] || { echo "No KEGG snapshot at $KEGG_DIR (run scripts/fetch_kegg_reference.sh) -- KEGG skipped"; return 0; }
  RESULTS=$(result_file "$EDIR/eggnog_mapper_results.tsv") \
    || { echo "No EggNOG results at $EDIR -- KEGG skipped"; return 0; }
  VERSION_FILE="$EDIR/eggnog_mapper_version.txt"
  [ -s "$VERSION_FILE" ] || VERSION_FILE="$EDIR/db_version.txt"
  EVERSION="$(grep -m1 emapper "$VERSION_FILE" 2>/dev/null | perl -pe 's/.*?(emapper-\S+).*/$1/') DB_$(grep -m1 'eggNOG DB version:' "$VERSION_FILE" 2>/dev/null | perl -pe 's/.*?eggNOG DB version: (\S+).*/$1/')"
  python3 -I "$REPO/analysis_parsers/parse_KEGG_to_MOOP_TSV.py" "$RESULTS" --kegg "$KEGG_DIR" \
    --eggnog-version "$EVERSION" --outdir .
}
has_data KEGG_Orthology.kegg.moop.tsv \
  || { echo "Building KEGG moop files"; make_kegg_moop; }

# ── InterProScan ──────────────────────────────────────────────────────────────
make_interproscan_moop() {
  local IDIR="$ANALYSIS_DIR/interproscan"
  local VERSION
  VERSION=$(cat "$IDIR/interproscan_version.txt" 2>/dev/null)
  rm -f iprscan.tsv
  if [ -e "$IDIR/interproscan_results.tsv.gz" ]; then
    zcat "$IDIR/interproscan_results.tsv.gz" > iprscan.tsv
  else
    ln -s "$IDIR/interproscan_results.tsv" iprscan.tsv
  fi
  perl "$REPO/analysis_parsers/parse_InterProScan_to_MOOP_TSV.pl" iprscan.tsv "$VERSION"
}
has_data PANTHER.iprscan.moop.tsv \
  || { echo "Building InterProScan moop files"; make_interproscan_moop; }

# ── ProtNLM ───────────────────────────────────────────────────────────────────
## Not currently run for any organism (checked 2026-09-21: zero protnlm/ directories
## anywhere under $ANNOTATIONS) -- decided to leave it off for now rather than run
## it. Same skip pattern as SignalP/DeepTMHMM below, so a future organism that DOES
## ship protnlm_pred_results.tsv is picked up automatically, with no code change
## needed to turn it back on.
make_protnlm_moop() {
  local PDIR="$ANALYSIS_DIR/protnlm"
  if [ ! -s "$PDIR/protnlm_pred_results.tsv" ]; then
    echo "No ProtNLM results at $PDIR — skipping"
    return 0
  fi
  perl "$REPO/analysis_parsers/parse_ProtNLM_to_MOOP_TSV.pl" "$PDIR/protnlm_pred_results.tsv"
}
has_data protnlm.moop.tsv \
  || { echo "Building ProtNLM moop files"; make_protnlm_moop; }

# ── SignalP 6 ─────────────────────────────────────────────────────────────────
make_signalp_moop() {
  local SDIR="$ANALYSIS_DIR/signalp6"
  local RESULTS
  if ! RESULTS=$(result_file "$SDIR/signalp6_results.tsv"); then
    echo "No SignalP results at $SDIR — skipping"
    return 0
  fi
  perl "$REPO/analysis_parsers/parse_SIGNALP_to_MOOP_TSV.pl" "$RESULTS"
}
has_data SignalP.domains.moop.tsv \
  || { echo "Building SignalP moop files"; make_signalp_moop; }

# ── DeepTMHMM ─────────────────────────────────────────────────────────────────
make_deeptmhmm_moop() {
  local TDIR="$ANALYSIS_DIR/deeptmhmm"
  local VERSION RESULTS
  if ! RESULTS=$(result_file "$TDIR/deeptmhmm_results.gff3"); then
    echo "No DeepTMHMM results at $TDIR — skipping"
    return 0
  fi
  ## deeptmhmm_version.txt holds a banner like
  ##   "### DeepTMHMM 1.0 - Academic Version ###"
  ## Strip it to the bare version number -- annotation_source_version is part
  ## of a uniqueness key and is shown as-is in the source picker/MOOPmart, so
  ## the full banner text must not land there.
  VERSION=$(sed -n 's/^#*[[:space:]]*DeepTMHMM[[:space:]]*\([0-9.]*\).*/\1/p' \
              "$TDIR/deeptmhmm_version.txt" 2>/dev/null | head -1)
  VERSION=${VERSION:-1.0}
  perl "$REPO/analysis_parsers/parse_DEEPTMHMM_to_MOOP_TSV.pl" \
    "$RESULTS" "$VERSION"
}
has_data DeepTMHMM.domains.moop.tsv \
  || { echo "Building DeepTMHMM moop files"; make_deeptmhmm_moop; }

# ── DeepLoc 2 ─────────────────────────────────────────────────────────────────
## Subcellular location, every protein (a protein without a sorting signal says so). Its
## deeploc2_version.txt holds DeepLoc's usage message (it has no --version), so the version is
## 2.0 and the model the job ran with (-m Accurate|Fast in deeploc2_job_cmd.txt).
make_deeploc_moop() {
  local LDIR="$ANALYSIS_DIR/deeploc2"
  local VERSION MODEL RESULTS
  if ! RESULTS=$(result_file "$LDIR/deeploc2_results.tsv"); then
    echo "No DeepLoc results at $LDIR — skipping"
    return 0
  fi
  MODEL=$(grep -o -m1 -- '-m [A-Za-z]*' "$LDIR/deeploc2_job_cmd.txt" 2>/dev/null | awk '{print $2}')
  VERSION="2.0${MODEL:+ ($MODEL model)}"
  perl "$REPO/analysis_parsers/parse_DEEPLOC_to_MOOP_TSV.pl" "$RESULTS" "$VERSION"
}
has_data DeepLoc.domains.moop.tsv \
  || { echo "Building DeepLoc moop files"; make_deeploc_moop; }

# ── BUSCO ─────────────────────────────────────────────────────────────────────
## Completeness of the gene set, for the gene set page: busco.json (BUSCO_GENE_SET_SPEC.md (moop docs/)).
## Not loaded into the database -- copy2moop_v2.sh ships the file. DERIVED, so it is remade on
## every run (a parse of a few small files), unlike geneset.json: a reload must never leave the
## BUSCO of old gene models on the page. A failed parse removes busco.json and warns rather than
## stopping the gene set -- no file means no BUSCO card, never a wrong one.
make_busco_json() {
  local BDIR="$ANALYSIS_DIR/busco"
  if [ ! -d "$BDIR" ]; then
    echo "No BUSCO results at $BDIR — skipping"
    rm -f busco.json
    return 0
  fi
  perl "$REPO/analysis_parsers/parse_BUSCO_to_MOOP_JSON.pl" "$BDIR" "$GENESET_DIR/protein.aa.fa" busco.json \
    || { echo "WARNING: BUSCO results in $BDIR could not be parsed; no busco.json for this gene set" >&2
         rm -f busco.json busco.json.tmp; }
}
make_busco_json

# ── RBBH — reciprocal best BLAST hits ────────────────────────────────────────
make_rbbh_moop() {
  local RBBH_BASE="$ANALYSIS_DIR/rbh_eross"
  local RESULTS TARGET_ORG ORG OUT VERSION REF_DIR DESC cand
  local -a RESULT_TSV FASTA

  shopt -s nullglob
  for RESULTS in "$RBBH_BASE"/*/; do
    shopt -u nullglob
    RESULTS="${RESULTS%/}"
    shopt -s nullglob
    RESULT_TSV=("$RESULTS"/*results.tsv "$RESULTS"/*results.tsv.gz)
    shopt -u nullglob
    [ "${#RESULT_TSV[@]}" -gt 0 ] || continue

    TARGET_ORG=$(basename "$RESULTS")                             # ENS_homo_sapiens
    ORG="${TARGET_ORG#ENS_}"; ORG="${ORG//_/ }"; ORG="${ORG^}"    # Homo sapiens
    OUT="Ensembl_${ORG// /_}.RBBH.moop.tsv"
    has_data "$OUT" && continue

    ## Version follows the reference DB's 'current' symlink (release-113 is the fallback).
    REF_DIR="$REF_DB/$TARGET_ORG/current"
    VERSION=$(basename "$(readlink -f "$REF_DIR" 2>/dev/null)" 2>/dev/null)
    [[ "$VERSION" == release-* ]] || VERSION=release-113

    ## desc.txt (hit_id<TAB>description<TAB>symbol) fills the Accession_Description
    ## column. Look, in order: shipped with the results (old RBBH_v2 tree) -> a shared
    ## copy next to the reference FASTA -> a copy an earlier run left here -> else
    ## generate one here from $REF_DIR/*.pep.all.fa.gz and reuse it next time. The
    ## rbh_eross runs ship no desc.txt, so without this every homolog loads blank.
    DESC=""
    for cand in "$RESULTS/desc.txt" "$REF_DIR/desc.txt" "$TARGET_ORG.desc.txt"; do
      [ -s "$cand" ] && { DESC="$cand"; break; }
    done
    if [ -z "$DESC" ]; then
      shopt -s nullglob
      FASTA=("$REF_DIR"/*.pep.all.fa.gz "$REF_DIR"/*.pep.all.fa)
      shopt -u nullglob
      if [ "${#FASTA[@]}" -gt 0 ]; then
        echo "Building RBBH desc.txt for $TARGET_ORG from ${FASTA[0]}"
        { [[ "${FASTA[0]}" == *.gz ]] && zcat "${FASTA[0]}" || cat "${FASTA[0]}"; } \
          | perl "$SCRIPTS/getDesc_ENS_FA.pl" /dev/stdin > "$TARGET_ORG.desc.txt" \
          && DESC="$TARGET_ORG.desc.txt"
      else
        echo "WARNING: no peptide FASTA under $REF_DIR — $TARGET_ORG RBBH descriptions will be blank" >&2
      fi
    fi

    echo "Building RBBH moop files for $TARGET_ORG"
    ## rbh_eross is reciprocal_alignment.py over DIAMOND: "(DIAMOND RBH)" keeps its source apart from the
    ## DIAMOND homologs file's "Ensembl $ORG" (same name and version would merge the two in the database)
    perl "$REPO/analysis_parsers/parse_RBBH_to_MOOP_TSV.pl" "$RESULTS" "Ensembl $ORG" "$VERSION" \
      https://www.ensembl.org/ "https://www.ensembl.org/id/" "$DESC" "DIAMOND RBH"
  done
  shopt -u nullglob
}
## One .RBBH.moop.tsv per target organism, so the has_data gate is per-target
## inside the loop rather than the single driver line the blocks above use.
## eross RBBH: phased out (user, 2026-10-06) -- MMseqs2 RBH below is used for naming and loaded instead.
## LOAD_EROSS_RBBH=1 makes (and setup_new_moopdb_and_load_data.sh loads) them again.
[ "${LOAD_EROSS_RBBH:-0}" = 1 ] && make_rbbh_moop

# ── MMseqs2 RBH (rbh_mmseq) ───────────────────────────────────────────────────
## Same reference species as rbh_eross, from a second tool; separate files and a
## separate source ("... (MMseqs2 RBH)") so both show on the gene page. Named
## <Source>.MMseqs.RBBH.moop.tsv so the loader's *.RBBH.moop.tsv pattern takes them.
make_mmseqs_rbh_moop() {
  local RESULTS RESULTS_TSV TARGET_ORG ORG OUT VERSION REF_FASTA
  local -a FASTA
  shopt -s nullglob
  for RESULTS in "$ANALYSIS_DIR/rbh_mmseq"/ENS_*/; do
    RESULTS="${RESULTS%/}"
    RESULTS_TSV=$(result_file "$RESULTS/rbh_mmseq_results.tsv") || continue
    TARGET_ORG=$(basename "$RESULTS")                             # ENS_homo_sapiens
    ORG="${TARGET_ORG#ENS_}"; ORG="${ORG//_/ }"; ORG="${ORG^}"    # Homo sapiens
    OUT="Ensembl_${ORG// /_}.MMseqs.RBBH.moop.tsv"
    has_data "$OUT" && continue
    ## the FASTA the search database was built from, else the release's full proteome
    FASTA=()
    for REF_FASTA in "$REF_DB/$TARGET_ORG/current"/peptide.fa.gz "$REF_DB/$TARGET_ORG/current"/*.pep.all.fa.gz; do
      [ -s "$REF_FASTA" ] && FASTA+=("$REF_FASTA")
    done
    if [ "${#FASTA[@]}" -eq 0 ]; then
      echo "WARNING: no peptide FASTA under $REF_DB/$TARGET_ORG/current — skipping MMseqs2 RBH for $TARGET_ORG" >&2
      continue
    fi
    VERSION=$(awk '{print $NF; exit}' "$RESULTS/db_version.txt" 2>/dev/null)
    echo "Building MMseqs2 RBH moop file for $TARGET_ORG"
    perl "$REPO/analysis_parsers/parse_MMSEQS_RBH_to_MOOP_TSV.pl" "$RESULTS_TSV" "${FASTA[0]}" \
      "Ensembl $ORG" "${VERSION:-unknown}" https://www.ensembl.org/ "https://www.ensembl.org/id/"
  done
  shopt -u nullglob
}
make_mmseqs_rbh_moop


# ── OMA (standalone, optional) ────────────────────────────────────────────────
## Not part of the big per-org ANALYSIS_DIR pipeline — OMA is run by hand under
## $OMA_BASE/<organism>/<assembly>/<geneset> (paths.sh). One moop table per partner
## species and id database for the OMA groups, pairwise orthologs and HOG orthologs, so
## users can pick the species they care about; the relationship is in each description.
##
## A gene set that IS one of the template's reference genomes (e.g. Nematostella RefSeq =
## NEMVE, Drosophila FlyBase = DROME) must not have an OMA run of its own. Its orthologs come
## from the template's reference run ($OMA_REFERENCE_RUN) under the reference's code, with
## every OMA id mapped back to this gene set's own protein ids by identical sequence
## (oma_reference_id_map.tsv), so nothing downstream ever shows the reference's OMA ids.
## This is checked for every gene set (cached in oma_reference_check.tsv), so nobody has to
## know it is a reference -- and a reference genome's own OMA run (e.g. one made before this
## check existed) is ignored, since it has the genome in OMA twice.
OMA_DIR="$OMA_BASE/$THIS_ORG/$ASSEMBLY/$GENE_SET"
OMA_SRC="$OMA_DIR"      # the run whose Output/ is read
OMA_CODE=""
OMA_ID_MAP=""
HGNC_TABLE="$REFERENCE_DATA/hgnc/hgnc_complete_set.txt"

IS_REFERENCE_GENOME=false
if [ -d "$OMA_REFERENCE_RUN/DB" ] && [ -s "$GENESET_DIR/protein.aa.fa" ]; then
  ## cached: redone only when protein.aa.fa or the reference run's genomes change
  OMA_REF_SIGNATURE=$(source_signature "$GENESET_DIR/protein.aa.fa" "$OMA_REFERENCE_RUN/DB")
  if ! up_to_date oma_reference_check.tsv "$OMA_REF_SIGNATURE" "$GENESET_DIR/protein.aa.fa" "$OMA_REFERENCE_RUN/DB"; then
    echo "Checking whether this gene set is one of the OMA reference genomes"
    perl "$REPO/analysis_parsers/find_reference_genome.pl" "$OMA_REFERENCE_RUN/DB" \
      "$GENESET_DIR/protein.aa.fa" oma_reference_id_map.tsv > oma_reference_check.tsv.tmp
    REF_STATUS=$?
    mv oma_reference_check.tsv.tmp oma_reference_check.tsv
    stamp_built oma_reference_check.tsv "$OMA_REF_SIGNATURE"
    [ $REF_STATUS -eq 0 ] || rm -f oma_reference_id_map.tsv
  fi
  if [ -s oma_reference_id_map.tsv ]; then
    REF_CODE=$(head -1 oma_reference_check.tsv | cut -f1)
    REF_PERCENT=$(head -1 oma_reference_check.tsv | cut -f2)
    echo "This gene set is the OMA reference genome $REF_CODE ($REF_PERCENT% identical proteins)"
    IS_REFERENCE_GENOME=true
    [ -d "$OMA_DIR/Output" ] && [ ! -e "$OMA_DIR/REFERENCE_GENOME.txt" ] \
      && echo "WARNING: ignoring the gene set's own OMA run in $OMA_DIR (it has $REF_CODE in OMA twice); using the reference run. Move that run aside and run make_oma_db_files.pl there to record this." >&2
    if [ -s "$OMA_REFERENCE_RUN/Output/HierarchicalGroups.orthoxml" ]; then
      OMA_SRC="$OMA_REFERENCE_RUN"
      OMA_CODE="$REF_CODE"
      OMA_ID_MAP="$PWD/oma_reference_id_map.tsv"
    else
      echo "WARNING: the reference run ($OMA_REFERENCE_RUN) has not finished; no OMA orthologs for this gene set yet" >&2
    fi
  elif [ -e "$OMA_DIR/REFERENCE_GENOME.txt" ]; then
    echo "WARNING: $OMA_DIR/REFERENCE_GENOME.txt says this is a reference genome, but under 50% of its proteins are identical to one (see oma_reference_check.tsv)" >&2
  fi
fi

if [ -z "$OMA_CODE" ] && ! $IS_REFERENCE_GENOME && [ -d "$OMA_DIR/Output" ] && [ ! -e "$OMA_DIR/REFERENCE_GENOME.txt" ]; then
  FIRST_PROT_ID=$(grep -m1 ">" "$GENESET_DIR/protein.aa.fa" 2>/dev/null | sed 's/^>//' | awk '{print $1}')
  OMA_CODE=$(grep -F -m1 "$FIRST_PROT_ID" "$OMA_DIR/Output/Map-SeqNum-ID.txt" 2>/dev/null | cut -f1)
  [ -z "$OMA_CODE" ] && echo "WARNING: OMA dir found ($OMA_DIR) but couldn't determine this organism's OMA species code from Map-SeqNum-ID.txt"
fi

if [ -n "$OMA_CODE" ]; then
  ## the template a run was made from (README.exportedAllAll), else the run dir name
  OMA_TEMPLATE=$(sed -n 's/^OMA template:[[:space:]]*//p' "$OMA_SRC/README.exportedAllAll" 2>/dev/null | head -1)
  OMA_VERSION="OMA 2.7.0 ${OMA_TEMPLATE:-$(basename "$(dirname "$(realpath "$OMA_SRC/Output")")")}"
  [ -n "$OMA_ID_MAP" ] && OMA_VERSION="$OMA_VERSION reference run"
  echo "OMA species code: $OMA_CODE (version: $OMA_VERSION)"

  ## one file per partner and id database ("$PARTNER.$NAMESPACE.oma_orthologs.moop.tsv"),
  ## never one named after $OMA_CODE itself, so the skip-check looks for any such file
  shopt -s nullglob
  existing_orthologs=(*.oma_orthologs.moop.tsv)
  shopt -u nullglob
  if [ ${#existing_orthologs[@]} -eq 0 ]; then
    echo "Building OMA orthologs for $OMA_CODE"
    perl "$REPO/analysis_parsers/parse_OMA_orthologs_to_MOOP_TSV.pl" \
      "$OMA_SRC/Output/OrthologousGroups.txt" "$OMA_CODE" "$OMA_VERSION" "$HGNC_TABLE" $OMA_ID_MAP
  fi

  ## Pairwise files are named <A>-<B>.txt; only the ones with our code as a whole
  ## side are ours (a substring match would take NEMVE-HUMAN.txt for NEMVEC).
  shopt -s nullglob
  for PAIR_FILE in "$OMA_SRC/Output/PairwiseOrthologs/"*.txt; do
    PAIR_NAME=$(basename "$PAIR_FILE" .txt)
    if [[ "$PAIR_NAME" == "$OMA_CODE-"* ]]; then
      THISORG_FIRST=1
      OTHERORG="${PAIR_NAME#"$OMA_CODE-"}"
    elif [[ "$PAIR_NAME" == *"-$OMA_CODE" ]]; then
      THISORG_FIRST=0
      OTHERORG="${PAIR_NAME%"-$OMA_CODE"}"
    else
      continue
    fi
    has_data "${OTHERORG}."*".oma_pairs.moop.tsv" \
      || { echo "Building OMA pairs for $OMA_CODE vs $OTHERORG"
           perl "$REPO/analysis_parsers/parse_OMA_pairs_to_MOOP_TSV.pl" \
             "$PAIR_FILE" "$OMA_CODE" "$OTHERORG" "$THISORG_FIRST" "$OMA_VERSION" "$HGNC_TABLE" $OMA_ID_MAP; }
  done
  shopt -u nullglob

  shopt -s nullglob
  existing_hogs=(*.oma_hog.moop.tsv)
  shopt -u nullglob
  if [ ${#existing_hogs[@]} -eq 0 ] && [ -s "$OMA_SRC/Output/HierarchicalGroups.orthoxml" ]; then
    echo "Building OMA HOG orthologs for $OMA_CODE"
    perl "$REPO/analysis_parsers/parse_OMA_HOG_to_MOOP_TSV.pl" \
      "$OMA_SRC/Output/HierarchicalGroups.orthoxml" "$OMA_CODE" "$OMA_VERSION" "$HGNC_TABLE" $OMA_ID_MAP \
      || { echo "ERROR: failed to build OMA HOG orthologs"; exit 1; }
  fi

  ## OMA GO terms: the target's predictions, or for a reference genome (reference run) its
  ## exported GO annotation plus OMA's predictions, mapped to this gene set's ids.
  ## go.tsv comes from the run's mapGO/get_OMA_GO_terms.sh.
  if [ -s "$OMA_SRC/mapGO/go.tsv" ] && [ -s "$OMA_SRC/Output/Map-SeqNum-ID.txt" ] && [ -s "$OMA_SRC/Output/gene_function.gaf" ]; then
    has_data "${OMA_CODE}.OMA2GO.moop.tsv" \
      || { echo "Building OMA2GO for $OMA_CODE"
           perl "$REPO/analysis_parsers/parse_OMA2GO_to_MOOP_TSV.pl" "$OMA_CODE" "$OMA_VERSION" \
             "$OMA_SRC/mapGO/go.tsv" "$OMA_SRC/Output/Map-SeqNum-ID.txt" "$OMA_SRC/Output/gene_function.gaf" $OMA_ID_MAP \
             > "${OMA_CODE}.OMA2GO.moop.tsv.tmp" \
             && mv "${OMA_CODE}.OMA2GO.moop.tsv.tmp" "${OMA_CODE}.OMA2GO.moop.tsv" \
             || { rm -f "${OMA_CODE}.OMA2GO.moop.tsv.tmp"; echo "ERROR: failed to build OMA2GO"; exit 1; }
         }
  fi
fi

## remove this gene set's earlier entries from today's missing-files log; the checks below re-add any still missing
sed -i "/\t${THIS_ORG}\t${ASSEMBLY}\t${GENE_SET}\t/d" "$MISSING_LOG" 2>/dev/null

# ── Gene naming v2 (docs/NAMING_V2_PLAN.md) ──────────────────────────────────
## assign_gene_names_v2.pl gives every gene a name (geneNames.tsv) and, separately, its
## closest human gene and closest gene in each closest_species of geneset_config.yaml
## (closest_<tag>.tsv for the GFF, closest_<tag>.moop.tsv for the database). It reads the analysis
## results directly (OMA, MMseqs2 RBH, DIAMOND, InterProScan) plus the reference data in
## $REFERENCE_DATA; run scripts/update_reference_data.sh before a full reprocess.
## Fills NAMING_ARGS; run_naming_v2 adds --isoforms and the outputs (the caller, --native).
build_naming_args() {
  ## Per-gene-set naming inputs (human-curated names, closest species, naming species) live
  ## in geneset_config.yaml (GENESET_CONFIG, next to pipeline.conf), not here. geneset_config.pl checks the whole file: a problem in THIS gene set's entry stops the build, one in any
  ## other entry is a warning; it prints this gene set's options NUL-separated.
  local CONFIG_ARGS=()
  local REQUIRED_FILES=()
  perl "$SCRIPTS/geneset_config.pl" "$GENESET_CONFIG" "$THIS_ORG" "$ASSEMBLY" "$GENE_SET" \
    > geneset_config.args \
    || { rm -f geneset_config.args; echo "ERROR: geneset_config.yaml is invalid (above)"; exit 1; }
  mapfile -d '' -t CONFIG_ARGS < geneset_config.args
  rm -f geneset_config.args

  NAMING_ARGS=(--protein-fasta "$GENESET_DIR/protein.aa.fa"
               --hgnc-dir "$REFERENCE_DATA/hgnc"
               --compara-dir "$REFERENCE_DATA/ensembl_compara"
               --uniprot-dir "$REFERENCE_DATA/uniprot"
               --taxonomy-dir "$REFERENCE_DATA/ncbi_taxonomy"
               --ref-db "$REF_DB"
               "${CONFIG_ARGS[@]}")
  [ -s "$GENESET_DIR/protein2gene.txt" ] && NAMING_ARGS+=(--protein2gene "$GENESET_DIR/protein2gene.txt")
  [ -n "$OMA_CODE" ]                     && NAMING_ARGS+=(--oma-dir "$OMA_SRC" --oma-code "$OMA_CODE")
  [ -n "$OMA_ID_MAP" ]                   && NAMING_ARGS+=(--oma-id-map "$OMA_ID_MAP")
  [ -d "$ANALYSIS_DIR/rbh_mmseq" ]       && NAMING_ARGS+=(--mmseqs-dir "$ANALYSIS_DIR/rbh_mmseq")
  [ -d "$DIAMOND_DIR" ]                 && NAMING_ARGS+=(--diamond-dir "$DIAMOND_DIR")
  ## the raw InterProScan results name genes twice: by PANTHER family, when the match covers
  ## most of the family's model (the model lengths, from update_reference_data.sh), and by
  ## InterPro domain ("X domain-containing protein"; the entry list tells a domain from a family)
  local IPRSCAN_RESULTS
  for IPRSCAN_RESULTS in "$ANALYSIS_DIR/interproscan/interproscan_results.tsv.gz" "$ANALYSIS_DIR/interproscan/interproscan_results.tsv"; do
    if [ -s "$IPRSCAN_RESULTS" ]; then
      NAMING_ARGS+=(--interproscan "$IPRSCAN_RESULTS" --interpro-entries "$REFERENCE_DATA/interpro/entry.list"
                    --panther-hmm-lengths "$REFERENCE_DATA/panther/hmm_lengths.tsv")
      REQUIRED_FILES+=("$REFERENCE_DATA/interpro/entry.list" "$REFERENCE_DATA/panther/hmm_lengths.tsv")
      break
    fi
  done

  ## Pfam names, for the human gene's domains a gene lacks (update_reference_data.sh pfam); the
  ## human domains themselves are read from $REFERENCE_DATA/uniprot/human_pfam.tsv.gz
  [ -s "$REFERENCE_DATA/pfam/pfam_names.tsv" ] && NAMING_ARGS+=(--pfam-names "$REFERENCE_DATA/pfam/pfam_names.tsv")

  ## protein features, reported (never used to name) for genes with no name and in naming_decisions.tsv
  local FEATURES
  FEATURES=$(result_file "$ANALYSIS_DIR/signalp6/signalp6_results.tsv")   && NAMING_ARGS+=(--signalp "$FEATURES")
  FEATURES=$(result_file "$ANALYSIS_DIR/deeptmhmm/deeptmhmm_results.gff3") && NAMING_ARGS+=(--deeptmhmm "$FEATURES")
  FEATURES=$(result_file "$ANALYSIS_DIR/deeploc2/deeploc2_results.tsv")   && NAMING_ARGS+=(--deeploc "$FEATURES")

  ## the gene set's species, taxon and accessions, for the header of naming_decisions.tsv
  [ -s "$GENESET_DIR/metadata.yaml" ] && NAMING_ARGS+=(--metadata "$GENESET_DIR/metadata.yaml")

  ## each gene's scaffold, for the Identical proteins statement (where the other genes with the same protein are)
  [ -s "$SRC_GFF" ] && NAMING_ARGS+=(--gff "$SRC_GFF")

  ## Model coverage from the InterProScan JSON (model coordinates; the TSV has only protein
  ## coordinates): the PANTHER family rules and the InterPro domain step measure on the model.
  ## Without the JSON, naming falls back to protein residues over the model length.
  local COVERAGE_JSON
  for COVERAGE_JSON in "$ANALYSIS_DIR/interproscan/interproscan_results.json.gz" "$ANALYSIS_DIR/interproscan/interproscan_results.json"; do
    [ -s "$COVERAGE_JSON" ] || continue
    if python3 "$SCRIPTS/interproscan_model_coverage.py" --json "$COVERAGE_JSON" \
         --panther-hmm-lengths "$REFERENCE_DATA/panther/hmm_lengths.tsv" --out model_coverage.tsv; then
      NAMING_ARGS+=(--model-coverage model_coverage.tsv)
    else
      echo "ERROR: interproscan_model_coverage.py failed"; exit 1
    fi
    break
  done

  ## PANTHER tree placements: where TreeGrafter puts each protein on its PANTHER family tree
  ## (graft points are only in InterProScan's JSON), traced to human genes with PANTHER's
  ## TreeGrafter data (update_reference_data.sh panther_trees) and the species' lineage (its
  ## ncbi-taxon-id). Without the JSON, the trees or the taxon id, naming runs without the tree.
  local IPRSCAN_JSON PANTHER_RELEASE TREES TAXID
  PANTHER_RELEASE=$(sed -n 's/^PANTHER release \([0-9.]*\):.*/\1/p' "$REFERENCE_DATA/panther/VERSION.txt" 2>/dev/null | head -1)
  TREES="$REFERENCE_DATA/panther/treegrafter/$PANTHER_RELEASE/PANTHER${PANTHER_RELEASE}_data"
  TAXID=$(sed -n 's/^ncbi-taxon-id:[[:space:]]*//p' "$GENESET_DIR/metadata.yaml" 2>/dev/null | head -1 | tr -d "\"' \r")
  for IPRSCAN_JSON in "$ANALYSIS_DIR/interproscan/interproscan_results.json.gz" "$ANALYSIS_DIR/interproscan/interproscan_results.json"; do
    [ -s "$IPRSCAN_JSON" ] || continue
    if [ -z "$PANTHER_RELEASE" ] || [ ! -d "$TREES/Tree_MSF" ]; then
      echo "WARNING: no PANTHER TreeGrafter data at $TREES (scripts/update_reference_data.sh panther_trees); naming without the tree"
    elif [ -z "$TAXID" ]; then
      echo "WARNING: no ncbi-taxon-id in $GENESET_DIR/metadata.yaml; naming without the PANTHER tree"
    elif python3 "$SCRIPTS/panther_placements.py" --json "$IPRSCAN_JSON" --trees "$TREES" \
           --hmm-lengths "$REFERENCE_DATA/panther/hmm_lengths.tsv" --taxonomy-dir "$REFERENCE_DATA/ncbi_taxonomy" \
           --taxid "$TAXID" --out panther_placements.tsv; then
      NAMING_ARGS+=(--panther-placements panther_placements.tsv)
    else
      echo "ERROR: panther_placements.py failed"; exit 1
    fi
    break
  done

  local file
  for file in "$REFERENCE_DATA/hgnc/hgnc_complete_set.txt" "${REQUIRED_FILES[@]}"; do
    if [ ! -s "$file" ]; then
      echo "ERROR: Required file $file is missing! Gene naming will fail."
      case "$file" in "$REFERENCE_DATA"/*) echo "       Reference data: run scripts/update_reference_data.sh" ;; esac
      exit 1
    fi
  done
}

## geneNames.tsv and closest_human.tsv/.moop.tsv present; otherwise naming reruns (gene sets
## named before closest_<tag>.tsv existed have none). A geneset_config.yaml change is NOT
## detected here -- that needs MOOP_RELOAD=1, which deletes the *.moop.tsv files.
naming_outputs_current() {
  has_data geneNames.tsv && has_data closest_human.tsv && has_data closest_human.moop.tsv
}

## run assign_gene_names_v2.pl into geneNames.tsv, closest_<tag>.tsv/.moop.tsv and
## gene_name_source.<kind>.moop.tsv and gene_statement.<type>.moop.tsv (args: extra options). Built in a
## scratch directory, then swapped in: every old closest_*, gene_name_source and gene_statement file goes,
## so nothing stale is loaded.
run_naming_v2() {
  build_naming_args
  rm -rf naming.tmp && mkdir naming.tmp
  perl "$REPO/analysis_parsers/assign_gene_names_v2.pl" "${NAMING_ARGS[@]}" --isoforms isoforms.tsv "$@" \
    --out-names naming.tmp/geneNames.tsv --out-dir naming.tmp \
    || { rm -rf naming.tmp; echo "ERROR: gene naming (assign_gene_names_v2.pl) failed"; exit 1; }
  rm -f closest_*.tsv gene_name_source.*.moop.tsv gene_statement.*.moop.tsv
  mv naming.tmp/* . && rmdir naming.tmp
  build_oma_paralogs
}

## The species' own paralogs from the OMA HOGs ($OMA_CODE.oma_hog_paralogs.moop.tsv). Each row
## shows the paralog's name, so the table is built after naming and again whenever names change.
oma_paralogs_current() {
  [ -z "$OMA_CODE" ] || [ ! -s "$OMA_SRC/Output/HierarchicalGroups.orthoxml" ] \
    || has_data "$OMA_CODE.oma_hog_paralogs.moop.tsv"
}
build_oma_paralogs() {
  [ -n "$OMA_CODE" ] && [ -s "$OMA_SRC/Output/HierarchicalGroups.orthoxml" ] || return 0
  echo "Building OMA HOG paralogs for $OMA_CODE"
  perl "$REPO/analysis_parsers/parse_OMA_HOG_paralogs_to_MOOP_TSV.pl" \
    "$OMA_SRC/Output/HierarchicalGroups.orthoxml" "$OMA_CODE" "$OMA_VERSION" geneNames.tsv $OMA_ID_MAP \
    || { echo "ERROR: failed to build OMA HOG paralogs"; exit 1; }
}

## the closest_<tag>.tsv files, human first, for addClosestToGFF.pl
closest_files() {
  printf '%s\n' closest_human.tsv
  ls closest_*.tsv 2>/dev/null | grep -v -e '^closest_human\.tsv$' -e '\.moop\.tsv$'
}

# ═════════════════════════════════════════════════════════════════════════════
# GFF PATH — genome-backed geneset
# ═════════════════════════════════════════════════════════════════════════════
if $HAS_GFF; then

  echo "Detecting GFF format and setting up symlinks"

  ## Reads a top-level "key: value" line from this gene set's metadata.yaml.
  ## Defined here (rather than beside its other callers further down) because
  ## the lift-prefix-required gate right below needs it immediately after
  ## GFF_SOURCE is classified, before any other work on this gene set.
  read_meta_key() {
    local value
    value=$(sed -n "s/^$1:[[:space:]]*//p" "$GENESET_DIR/metadata.yaml" 2>/dev/null | head -1)
    value=${value%$'\r'}
    value=${value%\"}; value=${value#\"}
    value=${value%\'}; value=${value#\'}
    printf '%s' "$value"
  }

  GFF_SOURCE=$(perl -ne '
    next if /^#/;
    my @f = split /\t/;
    next unless @f >= 9 && $f[2] eq "gene";
    if    ($f[8] =~ /\bID=gene:/)                                 { print "ensembl"; exit }
    elsif ($f[8] =~ /\bDbxref=GeneID:/) { print "refseq";  exit }
    print "other"; exit
  ' "$GENESET_DIR/genes.gff")
  GFF_SOURCE=${GFF_SOURCE:-other}

  ## LiftOn/Liftoff output carries genuine RefSeq accessions (the liftover
  ## source's), which is exactly what the refseq match above keys on -- but the
  ## file SHAPE is the liftover tool's, not RefSeq's, and its CDS lines never
  ## carry the ID= that RefSeq always gives them (LiftOn omits it precisely
  ## when the liftover produced no usable protein). Neither
  ## rename_RefSeq_cds_fasta.pl nor emit_refseq can do anything with that, so a
  ## file matching either signal below is rerouted to "lift", handled
  ## identically to "other" from here on -- the generic emitter needs no CDS
  ## ID=/protein_id= at all (already proven for this exact shape: Nematostella
  ## NV2's CDS lines also carry no ID=, and it loads fine because it was never
  ## misclassified as refseq in the first place). See
  ## docs/LIFTOVER_GENESET_CRITERIA.md. Kept in sync with the same override in
  ## parse_GFF3_to_MOOP_TSV.pl::detect_format.
  if [ "$GFF_SOURCE" = "refseq" ]; then
    LIFT_TOOL=$(awk -F'\t' '!/^#/ && NF>=9 {print $2; exit}' "$GENESET_DIR/genes.gff")
    CDS_HAS_ID=$(awk -F'\t' '$3=="CDS" && index($9,"ID=")>0 {print 1; exit}' "$GENESET_DIR/genes.gff")
    if echo "$LIFT_TOOL" | grep -qiE '^lift(on|off)$' || [ -z "$CDS_HAS_ID" ]; then
      GFF_SOURCE=lift
    fi
  fi
  echo "GFF format: $GFF_SOURCE"

  ## A liftover gene set MUST have moop-lift-prefix before anything else here
  ## runs. Without it, every downstream step (naming, features.tsv, the load
  ## itself) would still "succeed" using borrowed XM_/XP_ accessions as this
  ## organism's own feature ids -- exactly the kind of looks-fine-but-empty-or-
  ## wrong state docs/LIFTOVER_GENESET_CRITERIA.md was written about. Stopping
  ## here, before any work happens, is cheaper than stopping after and it can
  ## never let a bad organism.sqlite reach the copy-to-moop step.
  if [ "$GFF_SOURCE" = "lift" ] && [ -z "$(read_meta_key moop-lift-prefix)" ]; then
    echo "ERROR: $THIS_ORG/$ASSEMBLY/$GENE_SET -- this looks like liftover output" >&2
    echo "       (LiftOn/Liftoff), not a native RefSeq/Ensembl download:" >&2
    [ -n "$LIFT_TOOL" ]    && echo "         genes.gff column 2 (source) = '$LIFT_TOOL'" >&2
    [ -z "$CDS_HAS_ID" ]   && echo "         no CDS line in genes.gff carries an ID= attribute" >&2
    echo "       Its feature ids are borrowed accessions from whatever genome the" >&2
    echo "       annotation was lifted from, and must be given a prefix before" >&2
    echo "       loading so they are never mistaken for this organism's own --" >&2
    echo "       see docs/LIFTOVER_GENESET_CRITERIA.md." >&2
    echo "" >&2
    echo "       Add a line to:" >&2
    echo "         $GENESET_DIR/metadata.yaml" >&2
    echo "       e.g.:" >&2
    echo "         moop-lift-prefix: <ShortCode>" >&2
    echo "       (a trailing underscore is added automatically if you omit one)" >&2
    echo "       then re-run this gene set." >&2
    exit 1
  fi

  ## the GFF's sequence names must all be in the genome (check_gff_seqids above), before any work
  check_gff_seqids "$GENESET_DIR/genes.gff" "$GENOME_DIR/genome.fa" || exit 1

  case "$GFF_SOURCE" in
    refseq)  write_geneset_json "RefSeq"   ;;
    ensembl) write_geneset_json "Ensembl"  ;;
    lift)    write_geneset_json "Liftover (LiftOn/Liftoff)" ;;
    *)       write_geneset_json "$(infer_source "$GENE_SET")" ;;
  esac

  case "$GFF_SOURCE" in
    refseq)  ensure_organism_json "gene" "mRNA,transcript,protein" ;;
    *)       ensure_organism_json "gene" "mRNA,transcript" ;;
  esac

  snapshot_outputs genes.gff protein.aa.fa cds.nt.fa transcript.nt.fa
  for f in genes.gff protein.aa.fa cds.nt.fa transcript.nt.fa; do
    [ -L "$f" ] && rm -f "$f"
  done

  RENAME=true
  if [[ "$GFF_SOURCE" == "ensembl" || "$GFF_SOURCE" == "refseq" ]]; then
    RENAME=false
    ln -sf "$GENESET_DIR/genes.gff"         genes.gff
    ln -sf "$GENESET_DIR/protein.aa.fa"     protein.aa.fa
    ln -sf "$GENESET_DIR/transcript.nt.fa"  transcript.nt.fa
    if [[ "$GFF_SOURCE" == "refseq" || "$GFF_SOURCE" == "ensembl" ]]; then
      cp "$GENESET_DIR/cds.nt.fa" cds.nt.fa.tmp && mv cds.nt.fa.tmp cds.nt.fa   # by rename: snapshot_outputs
    else
      ln -sf "$GENESET_DIR/cds.nt.fa" cds.nt.fa
    fi
  fi

  ## Ensembl GFFs keep the version in a tag (ID=gene:ENSDARG00000009657;...;version=8) while
  ## the FASTAs, and every analysis run on them, use id.version. add_id_versions.pl writes
  ## a copy whose IDs carry the version, only when every FASTA protein id is a GFF
  ## protein_id.version (exit 3: not needed); everything below reads that copy.
  if [[ "$GFF_SOURCE" == "ensembl" ]]; then
    VERSIONED_SIGNATURE=$(source_signature "$GENESET_DIR/genes.gff" "$GENESET_DIR/protein.aa.fa")
    if ! up_to_date genes.versioned.gff "$VERSIONED_SIGNATURE" "$GENESET_DIR/genes.gff" "$GENESET_DIR/protein.aa.fa"; then
      rm -f genes.versioned.gff
      perl "$SCRIPTS/add_id_versions.pl" "$GENESET_DIR/genes.gff" "$GENESET_DIR/protein.aa.fa" genes.versioned.gff.tmp
      case $? in
        0) mv genes.versioned.gff.tmp genes.versioned.gff
           stamp_built genes.versioned.gff "$VERSIONED_SIGNATURE" ;;
        3) rm -f genes.versioned.gff.tmp ;;
        *) rm -f genes.versioned.gff.tmp
           echo "ERROR: the protein FASTA ids match genes.gff neither as they are nor with the version tags (add_id_versions.pl, above)"; exit 1 ;;
      esac
    fi
    if [ -s genes.versioned.gff ]; then
      SRC_GFF=$PWD/genes.versioned.gff
      ln -sf "$SRC_GFF" genes.gff
      echo "GFF IDs: versioned (genes.versioned.gff)"
    fi
  fi

  ## genome.fa lives at the assembly level
  mkdir -p "$ASSEMBLY_DATA"
  [ -e "$ASSEMBLY_DATA/genome.fa" ] || ln -sf "$GENOME_DIR/genome.fa" "$ASSEMBLY_DATA/genome.fa"

  check_missing_files_gff

  # A reload (MOOP_RELOAD=1, set by the caller) starts this true, so every
  # 'has_data X || REBUILD=true' gate below is bypassed and X is regenerated from
  # source. That is the whole point of a reload: picking up a fixed parser means
  # rebuilding features.tsv, not reusing the one the OLD parser wrote.
  REBUILD=false
  [ "${MOOP_RELOAD:-0}" = "1" ] && REBUILD=true

  has_data isoforms.tsv || REBUILD=true
  ## a gene set whose GFF changed since its isoforms were built is rebuilt from it, reload or not
  ## (2026-10-05: ten flatworm gene sets updated on 2026-08-17 still had isoforms.tsv from 2026-07-28,
  ## so 0.2-1% of their proteins had no gene and could not be named)
  ISOFORMS_SIGNATURE=$(source_signature "$SRC_GFF")
  has_data isoforms.tsv && ! up_to_date isoforms.tsv "$ISOFORMS_SIGNATURE" "$SRC_GFF" \
    && { echo "genes.gff changed since isoforms.tsv was built: rebuilding"; REBUILD=true; }
  if $REBUILD; then
    echo "Building isoforms.tsv"
    perl "$REPO/analysis_parsers/make_isoforms_from_gff.pl" "$SRC_GFF" > isoforms.tsv.tmp \
      && mv isoforms.tsv.tmp isoforms.tsv \
      || { rm -f isoforms.tsv.tmp; echo "ERROR: failed to build isoforms.tsv"; exit 1; }
    stamp_built isoforms.tsv "$ISOFORMS_SIGNATURE"
  fi

  naming_outputs_current || REBUILD=true
  $REBUILD || oma_paralogs_current || build_oma_paralogs
  if $REBUILD; then
    echo "Building geneNames.tsv"
    if $RENAME; then
      run_naming_v2

      echo "Updating GFF and FASTAs"
      perl "$REPO/analysis_parsers/updateGFF.pl"   "$SRC_GFF"         geneNames.tsv > genes.gff.tmp \
        && perl "$REPO/analysis_parsers/addClosestToGFF.pl" genes.gff.tmp $(closest_files) > genes.gff.closest.tmp \
        && mv genes.gff.closest.tmp genes.gff && rm -f genes.gff.tmp \
        || { rm -f genes.gff.tmp genes.gff.closest.tmp; echo "ERROR: failed to build genes.gff"; exit 1; }
      perl "$REPO/analysis_parsers/updateFASTA.pl" "$GENESET_DIR/protein.aa.fa"     geneNames.tsv > protein.aa.fa.tmp \
        && mv protein.aa.fa.tmp protein.aa.fa \
        || { rm -f protein.aa.fa.tmp;    echo "ERROR: failed to build protein.aa.fa";   exit 1; }
      perl "$REPO/analysis_parsers/updateFASTA.pl" "$GENESET_DIR/cds.nt.fa"         geneNames.tsv > cds.nt.fa.tmp \
        && mv cds.nt.fa.tmp cds.nt.fa \
        || { rm -f cds.nt.fa.tmp;        echo "ERROR: failed to build cds.nt.fa";       exit 1; }
      perl "$REPO/analysis_parsers/updateFASTA.pl" "$GENESET_DIR/transcript.nt.fa"  geneNames.tsv > transcript.nt.fa.tmp \
        && mv transcript.nt.fa.tmp transcript.nt.fa \
        || { rm -f transcript.nt.fa.tmp; echo "ERROR: failed to build transcript.nt.fa"; exit 1; }
    else
      # RefSeq/Ensembl ship their own gene name + description, and we keep them
      # exactly as provided -- unless the native name is uninformative ("uncharacterized
      # protein", a bare LOC/CG/Gm symbol, ...; GeneNamingV2.pm decides), in which case
      # the naming v2 name replaces it for that gene. Every gene still gets its closest
      # genes (closest_<tag>.tsv/.moop.tsv, and the GFF below).
      #
      # geneNames.native.tsv (the source's own names, from get_names_from_gff.pl) is left
      # on disk so a replaced name can be compared with what the source called it.
      # geneNames.tsv covers every id in it: updateFASTA.pl/updateGFF.pl treat an id
      # ABSENT from a names file as "no name any more".
      perl "$REPO/analysis_parsers/get_names_from_gff.pl" "$SRC_GFF" > geneNames.native.tsv.tmp \
        && mv geneNames.native.tsv.tmp geneNames.native.tsv \
        || { rm -f geneNames.native.tsv.tmp; echo "ERROR: failed to build geneNames.native.tsv"; exit 1; }
      run_naming_v2 --native geneNames.native.tsv
    fi
  fi

  ## Native RefSeq/Ensembl GFFs keep their names, but get the closest genes on every
  ## gene and mRNA. genes.gff is a symlink to the source at this point (re-made on every
  ## run above), so write a real copy -- never edit through the link into the datastore.
  if ! $RENAME && [ -s closest_human.tsv ]; then
    rm -f genes.gff
    perl "$REPO/analysis_parsers/addClosestToGFF.pl" "$SRC_GFF" $(closest_files) > genes.gff.tmp \
      && mv genes.gff.tmp genes.gff \
      || { rm -f genes.gff.tmp; ln -sf "$SRC_GFF" genes.gff; echo "ERROR: failed to add closest genes to genes.gff"; exit 1; }
  fi

  ## MOOP's own ID normalization, opt-in per gene set via metadata.yaml:
  ##
  ##     moop-strip-id-prefix: Bradypodion_ventrale_
  ##     moop-add-id-prefix:   BraVen_
  ##
  ## The add key is optional -- omit it to drop the prefix entirely. Both are
  ## literals; the 3-of-genus + 3-of-species convention is for the curator filling
  ## in the file, not something computed here (see strip_id_prefix.pl for why).
  ##
  ## Runs BEFORE every other rename and before anything is derived from these
  ## files, so genes.gtf, features.tsv, feature_coords.tsv, geneNames.tsv and
  ## isoforms.tsv all inherit the shortened IDs without knowing this happened.
  ##
  ## Absent key = no invocation = IDs untouched. That is what makes a run over
  ## everything safe for the ~90 gene sets that do not opt in.
  ## (read_meta_key is defined earlier in this block, above the GFF_SOURCE
  ## classification -- the lift-prefix-required gate needs it before this point.)
  STRIP_PREFIX=$(read_meta_key moop-strip-id-prefix)
  ADD_PREFIX=$(read_meta_key moop-add-id-prefix)
  if [ -n "$STRIP_PREFIX" ]; then
    perl "$SCRIPTS/strip_id_prefix.pl" --strip "$STRIP_PREFIX" --add "$ADD_PREFIX" \
      genes.gff protein.aa.fa cds.nt.fa transcript.nt.fa \
      || { echo "ERROR: strip_id_prefix.pl failed for $THIS_ORG [$ASSEMBLY/$GENE_SET]"; exit 1; }
  fi

  ## moop-lift-prefix: a liftover gene set's (GFF_SOURCE=lift) feature IDs are
  ## borrowed accessions from whatever genome the annotation was lifted from --
  ## see docs/LIFTOVER_GENESET_CRITERIA.md. Prepending a short organism code
  ## means a borrowed XM_/XP_ accession is never mistaken for this organism's
  ## own. Same script as above, empty --strip means "prepend, don't replace"
  ## (see strip_id_prefix.pl's own header) -- same four id attributes, same
  ## distinct-id-count and 50-char guards, same position (before every other
  ## rename) for the same reason STRIP_PREFIX runs here: everything derived
  ## further down inherits the prefixed ids without knowing this happened.
  LIFT_PREFIX=$(read_meta_key moop-lift-prefix)
  if [ -n "$LIFT_PREFIX" ]; then
    ## Curator writes the short code alone (e.g. "Ppar1"); a separator is added
    ## automatically unless they already included one, so "parpar1_rna-XM_..."
    ## reads cleanly either way without requiring the curator to remember it.
    case "$LIFT_PREFIX" in
      *_) ;;
      *)  LIFT_PREFIX="${LIFT_PREFIX}_" ;;
    esac
    perl "$SCRIPTS/strip_id_prefix.pl" --add "$LIFT_PREFIX" \
      genes.gff protein.aa.fa cds.nt.fa transcript.nt.fa \
      || { echo "ERROR: strip_id_prefix.pl (moop-lift-prefix) failed for $THIS_ORG [$ASSEMBLY/$GENE_SET]"; exit 1; }
  fi

  ## Exit status checked (2026-11-30): this file has no set -e, and both renames exit
  ## non-zero when a CDS record cannot be matched -- which used to be ignored, so the
  ## gene set loaded with unreachable CDS sequences.
  if [[ "$GFF_SOURCE" == "refseq" ]]; then
    perl "$SCRIPTS/rename_RefSeq_cds_fasta.pl" genes.gff cds.nt.fa \
      || { echo "ERROR: rename_RefSeq_cds_fasta.pl failed for $THIS_ORG [$ASSEMBLY/$GENE_SET]"; exit 1; }
  elif [[ "$GFF_SOURCE" == "ensembl" ]]; then
    perl "$SCRIPTS/rename_Ensembl_cds_fasta.pl" protein.aa.fa cds.nt.fa \
      || { echo "ERROR: rename_Ensembl_cds_fasta.pl failed for $THIS_ORG [$ASSEMBLY/$GENE_SET]"; exit 1; }
  fi

  if [ -L protein.aa.fa ]; then
    cp --dereference protein.aa.fa protein.aa.fa.tmp && mv protein.aa.fa.tmp protein.aa.fa
  fi
  perl "$REPO/analysis_parsers/clean_protein_fasta.pl" protein.aa.fa > protein.aa.fa.tmp \
    && mv protein.aa.fa.tmp protein.aa.fa \
    || { rm -f protein.aa.fa.tmp; echo "ERROR: failed to clean protein.aa.fa"; exit 1; }

  if [[ "$GFF_SOURCE" == "other" || "$GFF_SOURCE" == "lift" ]]; then
    if [ -s cds.nt.fa ]; then
      perl "$SCRIPTS/rename_generic_fasta.pl" cds.nt.fa :cds genes.gff \
        || { echo "ERROR: rename_generic_fasta.pl failed on cds.nt.fa for $THIS_ORG [$ASSEMBLY/$GENE_SET]"; exit 1; }
    fi
    if [ -s protein.aa.fa ]; then
      perl "$SCRIPTS/rename_generic_fasta.pl" protein.aa.fa :pep genes.gff cds.nt.fa \
        || { echo "ERROR: rename_generic_fasta.pl failed on protein.aa.fa for $THIS_ORG [$ASSEMBLY/$GENE_SET]"; exit 1; }
    fi
  fi

  if [ -s "genes.gff" ]; then
    echo "GFF available. Proceeding to feature table."
  else
    echo "ERROR: genes.gff is empty or missing!"
    exit 1
  fi

  has_data features.tsv || REBUILD=true
  if $REBUILD; then
    echo "Building features.tsv"
    # geneNames.tsv as a 5th arg only matters on the refseq/ensembl branch --
    # that's the only case parse_GFF3_to_MOOP_TSV.pl's emit_ensembl/emit_refseq
    # consult it (see its own comments). The "other"-format emitter reads
    # Name=/Note= off genes.gff itself (already rewritten by updateGFF.pl
    # above) and ignores this argument, so passing it here unconditionally is
    # a no-op for that path rather than a second, conflicting naming source.
    perl "$REPO/analysis_parsers/parse_GFF3_to_MOOP_TSV.pl" genes.gff \
      "$GENESET_DIR/metadata.yaml" cds.nt.fa protein.aa.fa geneNames.tsv > features.tsv.tmp \
      && mv features.tsv.tmp features.tsv \
      || { rm -f features.tsv.tmp; echo "ERROR: failed to build features.tsv"; exit 1; }
  fi

  ## RefSeq/Ensembl: genes.gff and the FASTAs carry the database's IDs and names
  ## (GFF_FASTA_ID_ALIGNMENT_PLAN.md (moop docs/plans/)). The delivered genes.gff says gene-LOC5505848 /
  ## rna-XM_... (Ensembl gene:/transcript:) where the database and FASTAs say 5505848 / XM_...,
  ## and the FASTA headers keep the source's name where naming v2 replaced it.
  ##   - format_gff_ids.pl: gene/mRNA ID= and every Parent= naming them -> database IDs, the
  ##     original IDs and source symbols kept in Alias=. AFTER features.tsv, whose emit_refseq/
  ##     emit_ensembl and feature_coords.tsv read the source IDs; genes.gff is re-derived from
  ##     the source on every run above, so it is never formatted twice.
  ##   - updateGFF.pl: Name= from geneNames.tsv, now that gene IDs are its GroupIds;
  ##     --keep-source-names: no symbol there (or not in it: non-coding) keeps the source's Name=
  ##     (LOC116613694), never the bare ID (24,238 Nematostella genes, found 2026-10-21).
  ##   - updateFASTA.pl --by-gene: every record takes its gene's name, as the database does;
  ##     --keep-unlisted: a record the database does not load (non-coding XR_/lincRNA/tRNA)
  ##     keeps the source's header. transcript.nt.fa is a symlink into the datastore here; the
  ##     .tmp + mv replaces the link with a real file, never writes through it.
  ## Other/lift gene sets are already aligned (updateGFF.pl/updateFASTA.pl above).
  if ! $RENAME; then
    echo "Aligning genes.gff and FASTA IDs and names with the database"
    perl "$REPO/analysis_parsers/build_id_map.pl" --gff "$SRC_GFF" --source "$GFF_SOURCE" --out id_map.tsv.tmp \
      --protein "$GENESET_DIR/protein.aa.fa" --cds "$GENESET_DIR/cds.nt.fa" --transcript "$GENESET_DIR/transcript.nt.fa" \
      && mv id_map.tsv.tmp id_map.tsv \
      || { rm -f id_map.tsv.tmp; echo "ERROR: failed to build id_map.tsv"; exit 1; }
    perl "$SCRIPTS/format_gff_ids.pl" genes.gff id_map.tsv > genes.gff.ids.tmp \
      && perl "$REPO/analysis_parsers/updateGFF.pl" --keep-source-names genes.gff.ids.tmp geneNames.tsv > genes.gff.tmp \
      && mv genes.gff.tmp genes.gff && rm -f genes.gff.ids.tmp \
      || { rm -f genes.gff.ids.tmp genes.gff.tmp; echo "ERROR: failed to align genes.gff IDs and names"; exit 1; }
    for FA in protein.aa.fa cds.nt.fa transcript.nt.fa; do
      [ -s "$FA" ] || continue
      perl "$REPO/analysis_parsers/updateFASTA.pl" --keep-unlisted --by-gene "$FA" geneNames.tsv > "$FA.tmp" \
        && mv "$FA.tmp" "$FA" \
        || { rm -f "$FA.tmp"; echo "ERROR: failed to name $FA"; exit 1; }
    done
  fi

  restore_unchanged genes.gff protein.aa.fa cds.nt.fa transcript.nt.fa

  # ── GTF (built from the finalized, renamed genes.gff) ────────────────────
  module load gffread
  GTF_SIGNATURE=$(source_signature genes.gff)
  if ! up_to_date genes.gtf "$GTF_SIGNATURE" genes.gff; then
    echo "Building genes.gtf"
    gffread -T -F genes.gff -o genes.gtf.tmp \
      && mv genes.gtf.tmp genes.gtf \
      || { rm -f genes.gtf.tmp; echo "ERROR: failed to build genes.gtf"; exit 1; }
    stamp_built genes.gtf "$GTF_SIGNATURE"
  fi

  ## Load if anything was rebuilt above, OR if this gene set simply is not in the
  ## database -- see geneset_loaded(). Without the second test a failed load is never
  ## retried, because its features.tsv survives to satisfy the gate above.
  if ! geneset_loaded; then
    $REBUILD || echo "NOTE: features.tsv exists but '$GENE_SET' has no rows in organism.sqlite — loading it"
    REBUILD=true
  fi

  if $REBUILD; then
    refuse_load_on_top
    sh "$SCRIPTS/setup_new_moopdb_and_load_data.sh" "$THIS_ORG" "$GENE_SET" "$DATA/$THIS_ORG" "$GENESET_DATA" || {
      echo "ERROR: loading $THIS_ORG/$ASSEMBLY/$GENE_SET failed — not continuing." >&2
      exit 1
    }

    CHILDREN="mRNA,transcript"
    if [[ "$GFF_SOURCE" == "refseq" ]]; then
      if grep -qP '\tmRNA\t' genes.gff; then
        CHILDREN="mRNA,transcript,protein"
      else
        CHILDREN="protein"
      fi
    fi
    perl "$REPO/analysis_parsers/make_organisms_config.pl" \
      "$GENESET_DIR/metadata.yaml" gene "$CHILDREN"
    mv organism.json "$DATA/$THIS_ORG/organism.json"
  fi

  ## The gate (GFF_FASTA_ID_ALIGNMENT_PLAN.md (moop docs/plans/)): genes.gff and the FASTAs as shipped
  ## against this gene set's rows in organism.sqlite. Read-only; warns, does not stop the
  ## build (a database loaded before today's parser fails on names until it is reloaded).
  ## Details in id_alignment.details.tsv, which copy2moop_v2.sh does not ship.
  if [ -s "$DATA/$THIS_ORG/organism.sqlite" ]; then
    echo "ID alignment gate"
    perl "$SCRIPTS/check_id_alignment.pl" "$THIS_ORG" "$DATA/$THIS_ORG/organism.sqlite" "$DATA_ASSEMBLY" "$GENE_SET" \
      "$GFF_SOURCE" "$PWD" id_alignment.details.tsv "$ID_ALIGNMENT_EXCEPTIONS" \
      || echo "WARNING: genes.gff/FASTAs do not match organism.sqlite for $THIS_ORG [$ASSEMBLY/$GENE_SET] -- see $PWD/id_alignment.details.tsv" >&2
  fi

  module load samtools
  module load blast-plus
  echo "Building indices"

  if [ -e "$ASSEMBLY_DATA/genome.fa" ]; then
    build_index "$ASSEMBLY_DATA/genome.fa" "$ASSEMBLY_DATA/genome.fa.fai" \
      samtools faidx "$ASSEMBLY_DATA/genome.fa"
    if $HAS_GFF; then
      KIND=$(genome_kind "$SRC_GFF" "$ASSEMBLY_DATA/genome.fa.fai") || exit 1
      [ -n "$KIND" ] && echo "Genome kind: $KIND" && write_genome_json "$KIND"
    fi
    build_index "$ASSEMBLY_DATA/genome.fa" "$ASSEMBLY_DATA/genome.fa.ndb" \
      makeblastdb -in "$ASSEMBLY_DATA/genome.fa" -dbtype nucl -parse_seqids
    ## Assembly statistics for the organism page (ASSEMBLY_STATS_SPEC.md (moop docs/)). Per ASSEMBLY,
    ## though this runs per gene set: the script exits at once when assembly_stats.json records
    ## genome.fa's current size and mtime (and its format is current), so an assembly's first gene
    ## set computes it and the rest skip. After the .fai, which it is checked against. A failure removes the file and
    ## warns -- no file means the page falls back to the .fai, never shows wrong figures.
    perl "$REPO/analysis_parsers/assembly_stats_to_MOOP_JSON.pl" "$ASSEMBLY_DATA/genome.fa" \
      "$ASSEMBLY_DATA/assembly_stats.json" "$ASSEMBLY_DATA/genome.fa.fai" \
      || { echo "WARNING: assembly statistics failed for $ASSEMBLY_DATA/genome.fa; no assembly_stats.json" >&2
           rm -f "$ASSEMBLY_DATA/assembly_stats.json" "$ASSEMBLY_DATA/assembly_stats.json.tmp"; }
  else
    rm -f "$ASSEMBLY_DATA/assembly_stats.json"
  fi
  if [ -e protein.aa.fa ]; then
    build_index protein.aa.fa protein.aa.fa.pdb \
      makeblastdb -in protein.aa.fa -dbtype prot -parse_seqids
  fi
  for FA in transcript.nt.fa cds.nt.fa; do
    [ -e "$FA" ] || continue
    build_index "$FA" "${FA}.ndb" makeblastdb -in "$FA" -dbtype nucl -parse_seqids
  done

  # samtools .fai alongside the BLAST databases.
  #
  # MOOP's gene page extracts a handful of sequences per request. It did that with
  # blastdbcmd, which costs ~110ms per call and is almost entirely PROCESS STARTUP --
  # `blastdbcmd -version` alone is 100ms. Three calls per page (protein, transcript, cds)
  # made sequence extraction the ENTIRE server-side cost of a gene page: 0.47s -> 0.09s on
  # a 3-isoform gene and 0.77s -> 0.06s on a 17-isoform one when the calls were skipped.
  #
  # With a .fai the same lookup is pure PHP fseek/fread -- no process spawn at all,
  # measured 4ms against blastdbcmd's 110ms, and barely affected by where the id sits in
  # the file. api/get_sequence.php already uses exactly this technique for genome.fa.
  #
  # The BLAST databases stay: they are what BLAST itself searches. This is an ADDITIONAL
  # index for point lookups, ~1.3MB per FASTA and ~0.1s to build.
  for FA in protein.aa.fa transcript.nt.fa cds.nt.fa; do
    [ -e "$FA" ] || continue
    build_index "$FA" "${FA}.fai" samtools faidx "$FA"
  done

# ═════════════════════════════════════════════════════════════════════════════
# T2G PATH — transcriptome-only geneset (no genome, no GFF)
# ═════════════════════════════════════════════════════════════════════════════
else

  write_geneset_json "$(infer_source "$GENE_SET")"
  ensure_organism_json "gene" "mRNA,transcript"

  check_missing_files_t2g

  # A reload (MOOP_RELOAD=1, set by the caller) starts this true, so every
  # 'has_data X || REBUILD=true' gate below is bypassed and X is regenerated from
  # source. That is the whole point of a reload: picking up a fixed parser means
  # rebuilding features.tsv, not reusing the one the OLD parser wrote.
  REBUILD=false
  [ "${MOOP_RELOAD:-0}" = "1" ] && REBUILD=true

  has_data isoforms.tsv || REBUILD=true
  ISOFORMS_SIGNATURE=$(source_signature "$GENESET_DIR/protein2gene.txt")
  has_data isoforms.tsv && ! up_to_date isoforms.tsv "$ISOFORMS_SIGNATURE" "$GENESET_DIR/protein2gene.txt" \
    && { echo "protein2gene.txt changed since isoforms.tsv was built: rebuilding"; REBUILD=true; }
  if $REBUILD; then
    echo "Building isoforms.tsv from protein2gene.txt"
    perl "$REPO/analysis_parsers/make_isoforms_from_transcript2gene.pl" \
      "$GENESET_DIR/protein2gene.txt" > isoforms.tsv.tmp \
      && mv isoforms.tsv.tmp isoforms.tsv \
      || { rm -f isoforms.tsv.tmp; echo "ERROR: failed to build isoforms.tsv"; exit 1; }
    stamp_built isoforms.tsv "$ISOFORMS_SIGNATURE"
  fi

  snapshot_outputs protein.aa.fa cds.nt.fa transcript.nt.fa
  naming_outputs_current || REBUILD=true
  $REBUILD || oma_paralogs_current || build_oma_paralogs
  if $REBUILD; then
    echo "Building geneNames.tsv"
    run_naming_v2

    echo "Updating FASTAs with gene names"
    perl "$REPO/analysis_parsers/updateFASTA.pl" "$GENESET_DIR/protein.aa.fa" \
      geneNames.tsv > protein.aa.fa.tmp \
      && mv protein.aa.fa.tmp protein.aa.fa \
      || { rm -f protein.aa.fa.tmp; echo "ERROR: failed to build protein.aa.fa"; exit 1; }
    if [ -s "$GENESET_DIR/transcript.nt.fa" ]; then
      perl "$REPO/analysis_parsers/updateFASTA.pl" "$GENESET_DIR/transcript.nt.fa" \
        geneNames.tsv > transcript.nt.fa.tmp \
        && mv transcript.nt.fa.tmp transcript.nt.fa \
        || { rm -f transcript.nt.fa.tmp; echo "ERROR: failed to build transcript.nt.fa"; exit 1; }
    fi
    if [ -s "$GENESET_DIR/cds.nt.fa" ]; then
      perl "$REPO/analysis_parsers/updateFASTA.pl" "$GENESET_DIR/cds.nt.fa" \
        geneNames.tsv > cds.nt.fa.tmp \
        && mv cds.nt.fa.tmp cds.nt.fa \
        || { rm -f cds.nt.fa.tmp; echo "ERROR: failed to build cds.nt.fa"; exit 1; }
    fi
  fi

  perl "$REPO/analysis_parsers/clean_protein_fasta.pl" protein.aa.fa > protein.aa.fa.tmp \
    && mv protein.aa.fa.tmp protein.aa.fa \
    || { rm -f protein.aa.fa.tmp; echo "ERROR: failed to clean protein.aa.fa"; exit 1; }

  # ── Give the three T2G FASTAs distinct ids ──────────────────────────────────
  # On this path transcript.nt.fa, cds.nt.fa and protein.aa.fa all key on the SAME
  # identifier -- the type is decided by which file you read. MOOP needs
  # feature_uniquename to be both unique and the FASTA lookup key, which one
  # shared id cannot satisfy: the rows collapse into a single self-parented
  # feature, and the protein sequences become unreachable.
  #
  # Suffix CDS and protein to match what parse_transcript2gene_to_MOOP_TSV.pl
  # emits. transcript.nt.fa deliberately keeps its bare id, as the mRNA row does
  # on every other path. Idempotent, so re-running over renamed copies is a no-op.
  if [ -s cds.nt.fa ]; then
    perl "$SCRIPTS/rename_t2g_fasta.pl" cds.nt.fa :cds \
      || { echo "ERROR: failed to suffix cds.nt.fa"; exit 1; }
  fi
  if [ -s protein.aa.fa ]; then
    perl "$SCRIPTS/rename_t2g_fasta.pl" protein.aa.fa :pep \
      || { echo "ERROR: failed to suffix protein.aa.fa"; exit 1; }
  fi

  has_data features.tsv || REBUILD=true
  if $REBUILD; then
    echo "Building features.tsv from transcript2gene.txt"
    perl "$REPO/analysis_parsers/parse_transcript2gene_to_MOOP_TSV.pl" \
      "$GENESET_DIR/transcript2gene.txt" geneNames.tsv "$GENESET_DIR/metadata.yaml" \
      "$GENESET_DIR/protein2gene.txt" "$GENESET_DIR/cds2gene.txt" > features.tsv.tmp \
      && mv features.tsv.tmp features.tsv \
      || { rm -f features.tsv.tmp; echo "ERROR: failed to build features.tsv"; exit 1; }
  fi

  ## Load if anything was rebuilt above, OR if this gene set simply is not in the
  ## database -- see geneset_loaded(). Without the second test a failed load is never
  ## retried, because its features.tsv survives to satisfy the gate above.
  if ! geneset_loaded; then
    $REBUILD || echo "NOTE: features.tsv exists but '$GENE_SET' has no rows in organism.sqlite — loading it"
    REBUILD=true
  fi

  if $REBUILD; then
    refuse_load_on_top
    sh "$SCRIPTS/setup_new_moopdb_and_load_data.sh" "$THIS_ORG" "$GENE_SET" "$DATA/$THIS_ORG" "$GENESET_DATA" || {
      echo "ERROR: loading $THIS_ORG/$ASSEMBLY/$GENE_SET failed — not continuing." >&2
      exit 1
    }
    perl "$REPO/analysis_parsers/make_organisms_config.pl" \
      "$GENESET_DIR/metadata.yaml" gene "mRNA,transcript"
    mv organism.json "$DATA/$THIS_ORG/organism.json"
  fi

  restore_unchanged protein.aa.fa cds.nt.fa transcript.nt.fa

  module load blast-plus
  echo "Building FASTA indices"

  if [ -e protein.aa.fa ]; then
    build_index protein.aa.fa protein.aa.fa.pdb \
      makeblastdb -in protein.aa.fa -dbtype prot -parse_seqids
  fi
  for FA in transcript.nt.fa cds.nt.fa; do
    [ -e "$FA" ] || continue
    build_index "$FA" "${FA}.ndb" makeblastdb -in "$FA" -dbtype nucl -parse_seqids
  done

  # samtools .fai alongside the BLAST databases.
  #
  # MOOP's gene page extracts a handful of sequences per request. It did that with
  # blastdbcmd, which costs ~110ms per call and is almost entirely PROCESS STARTUP --
  # `blastdbcmd -version` alone is 100ms. Three calls per page (protein, transcript, cds)
  # made sequence extraction the ENTIRE server-side cost of a gene page: 0.47s -> 0.09s on
  # a 3-isoform gene and 0.77s -> 0.06s on a 17-isoform one when the calls were skipped.
  #
  # With a .fai the same lookup is pure PHP fseek/fread -- no process spawn at all,
  # measured 4ms against blastdbcmd's 110ms, and barely affected by where the id sits in
  # the file. api/get_sequence.php already uses exactly this technique for genome.fa.
  #
  # The BLAST databases stay: they are what BLAST itself searches. This is an ADDITIONAL
  # index for point lookups, ~1.3MB per FASTA and ~0.1s to build.
  for FA in protein.aa.fa transcript.nt.fa cds.nt.fa; do
    [ -e "$FA" ] || continue
    build_index "$FA" "${FA}.fai" samtools faidx "$FA"
  done

fi

## geneNames.readable.tsv: the names for people -- one row per database feature with its gene and
## type, symbol and description apart, and where the name came from in words
## (make_readable_gene_names.pl). geneNames.tsv stays as the pipeline's own file. Remade on every
## run (seconds); a failure warns and leaves no file, never stops the gene set. An OMA id in the
## evidence column is given as its external id (ENSP..., else XP_/NP_), read from the OMA run's DB/.
## A name inferred from a closest_species partner says so, and how the partner was named there:
## the closest_species entries of geneset_config.yaml, as the naming step gets them.
if [ -s features.tsv ] && [ -s geneNames.tsv ]; then
  READABLE_OMA_DB=()
  [ -d "$OMA_SRC/DB" ] && READABLE_OMA_DB=("$OMA_SRC/DB")
  READABLE_CLOSEST=()
  if perl "$SCRIPTS/geneset_config.pl" "$GENESET_CONFIG" "$THIS_ORG" "$ASSEMBLY" "$GENE_SET" > readable_config.args 2>/dev/null; then
    mapfile -d '' -t READABLE_CONFIG < readable_config.args
    for (( i = 0; i < ${#READABLE_CONFIG[@]}; i++ )); do
      [ "${READABLE_CONFIG[$i]}" = --closest-species ] && READABLE_CLOSEST+=(--closest-species "${READABLE_CONFIG[$((i + 1))]}")
    done
  fi
  rm -f readable_config.args
  perl "$REPO/analysis_parsers/make_readable_gene_names.pl" "${READABLE_CLOSEST[@]}" features.tsv geneNames.tsv "${READABLE_OMA_DB[@]}" > geneNames.readable.tsv.tmp \
    && mv geneNames.readable.tsv.tmp geneNames.readable.tsv \
    || { rm -f geneNames.readable.tsv.tmp; echo "WARNING: geneNames.readable.tsv was not made" >&2; }
fi
