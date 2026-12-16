# MOOP data

Built by moop-pipeline (https://github.com/MOOPGDB/moop-pipeline), one folder per gene set.
Methods: `docs/GENE_NAMING_METHODS.md` in that repo.

```
<Organism>/                       organism.sqlite, organism.json, crosswalk.sqlite
<Organism>/<assembly>/            genome.fa (+ indexes), genome.json, assembly_stats.json
<Organism>/<assembly>/<gene set>/ FASTAs, GFF, annotation tables (below), expression/
.clades/<clade>/                  homologs.sqlite
```

**Sent to MOOP** = copied to the website by copy2moop. Everything else is kept here for the
record and for the other pipelines; MOOP gets it through `organism.sqlite`.

## Organism, assembly and clade files

| File | Format | What it is | Used by |
|---|---|---|---|
| `organism.sqlite` | SQLite | every gene set of the organism: genes, transcripts, names, all annotations, search index | **sent to MOOP** (gene pages, search); read by moop-orthofinder, moop-rosettastone, moop-orgdb, moop-expression |
| `organism.json` | JSON | species, common name, NCBI taxon id, feature types | **sent to MOOP** |
| `annotation_sources_cache.json` | JSON | annotation sources and counts per type | **sent to MOOP** (annotation menus) |
| `crosswalk.sqlite` | SQLite (alias, map, unlinked, meta) | the same gene across this organism's gene sets and older IDs (moop-rosettastone) | **sent to MOOP** (ID lookup, "same gene" links) |
| `genome.fa` + `.fai`, `.n*` | FASTA, samtools index, BLAST nucleotide DB | the assembly | **sent to MOOP** (BLAST, sequence retrieval) |
| `genome.json`, `assembly_stats.json` | JSON | assembly accession and source; N50, length, gaps | **sent to MOOP** (assembly page) |
| `.clades/<clade>/homologs.sqlite` | SQLite (gene, member, pair, hog, node) | homologs across a clade's gene sets: OrthoFinder orthogroups + DIAMOND evidence per pair (moop-orthofinder) | **sent to MOOP** (clade homolog tables) |

## Gene set: sequences and models

| File | Format | What it is | Used by |
|---|---|---|---|
| `genes.gff` | GFF3 | gene models with MOOP IDs | **sent to MOOP** (genome browser, coordinates); moop-rosettastone, moop-expression |
| `genes.gtf` | GTF | the same models | moop-expression (read counting), moop-rosettastone |
| `protein.aa.fa`, `transcript.nt.fa`, `cds.nt.fa` (+ `.fai`, BLAST `.p*`/`.n*`) | FASTA + indexes | protein, transcript and coding sequences | **sent to MOOP** (BLAST, downloads); protein.aa.fa read by moop-orthofinder |
| `geneset.json` | JSON | gene set name, source, date added | **sent to MOOP** |
| `busco.json` | JSON | BUSCO completeness of the proteins | **sent to MOOP** (gene set page) |
| `features.tsv` | TSV: id, type, parent, parent type, symbol, description | every gene, mRNA and CDS with its name | loaded into organism.sqlite; moop-orgdb, moop-expression |
| `feature_coords.tsv` | TSV: id, gene, seq, start, end, strand | feature locations | loaded into organism.sqlite |
| `isoforms.tsv` | TSV: transcript, -, gene | transcript to gene | loaded into organism.sqlite |
| `id_map.tsv`, `id_alignment.details.tsv` | TSV | delivered IDs to MOOP IDs; GFF/FASTA ID checks | build checks |
| `.id_prefix_stripped` | text: strip, add | ID prefix change applied at build time (lifted-over sets) | moop-orgdb (matches annotation IDs) |

## Gene set: names

| File | Format | What it is | Used by |
|---|---|---|---|
| `geneNames.tsv` | TSV with header | the assigned name per transcript | loaded into organism.sqlite |
| `geneNames.readable.tsv` | TSV with header: gene, type, id, symbol, description, name_from, method, evidence | the same, one line per feature, for people | reading |
| `naming_decisions.tsv` | TSV, `#` header | why each gene got its name: step, best human hit, coverage, E-value | review; QC |
| `naming_versions.txt` | text | naming run date and reference versions (HGNC, OMA, Ensembl, UniProt) | record |
| `closest_*.tsv` | TSV with header | closest human / reference-species gene per transcript | naming |
| `panther_placements.tsv`, `model_coverage.tsv`, `gene_model_flags.tsv` | TSV, `#` header | PANTHER tree placement; domain model coverage; possible fragments and fusions | naming; QC |
| `oma_reference_check.tsv` | TSV: species, % mapped, mapped, total | how well the OMA reference run matches this gene set | build check |

## Gene set: annotation tables (`*.moop.tsv`)

All have the same layout: `##` header lines (source, version, URL, type, date), then
4 columns: **feature id, hit id, description, score** (E-value, probability or count).
Each is loaded into organism.sqlite as one annotation source; the files are not sent to MOOP.

| Files | Biological meaning | Also used by |
|---|---|---|
| `<db>.iprscan.moop.tsv` (Pfam, PANTHER, CDD, SMART, ...), `InterPro.iprscan` | protein domains and families (InterProScan) | |
| `SignalP`, `DeepTMHMM`, `DeepLoc` `.domains.moop.tsv` | signal peptides, transmembrane helices, predicted cell location | |
| `<CODE>.<source>.oma_pairs` / `oma_orthologs` / `oma_hog.moop.tsv` | orthologs in each OMA reference species: pairwise, OMA group, hierarchical group | |
| `<CODE>.oma_hog_paralogs.moop.tsv` | paralogs within this gene set (shared HOG) | |
| `Ensembl_<species>.homologs`, `.MMseqs.RBBH.moop.tsv` | best hits and reciprocal best hits in Ensembl species | |
| `UniProtKB_Swiss-Prot.homologs.moop.tsv` | best reviewed-protein hits | |
| `eggnog_orthologs.moop.tsv` | eggNOG ortholog | |
| `KEGG_Orthology` / `KEGG_Pathway` / `KEGG_Module.kegg.moop.tsv` | KEGG orthology, pathways and modules | |
| `InterPro2GO`, `PANTHER2GO .iprscan`, `<CODE>.OMA2GO`, `EggNOG2GO.eggnog.reduced .moop.tsv` | GO terms (description column holds the term name and definition) | moop-orgdb (GO for R / clusterProfiler) |
| `closest_*.moop.tsv`, `gene_name_source.*.moop.tsv` | closest human / reference gene and family; the source of each name | |
| `gene_statement.*.moop.tsv` | one-line plain-language statements (identity, support, domains, copies, cautions) | MOOP gene page overview |
| `go.tsv`, `go-basic.obo` | GO term names and definitions | loading GO annotations |

## Gene set: `expression/<study>/`

Made by moop-expression. **Sent to MOOP** (expression plots on gene pages).

| File | Format | What it is |
|---|---|---|
| `experiment.json` | JSON | study, technique, units, citation |
| `samples.tsv` | TSV with header | one row per sample: group, stage, tissue, condition, run accession, tracks |
| `tpm.tsv` | TSV: gene_id, then one column per sample | expression level (TPM, or CPM for tag-seq) |
| `counts.tsv` | same layout | read counts per gene |
| `provenance.json`, `qc.tsv`, `review.tsv` | JSON / TSV | how the bundle was made, mapping QC, samples to look at |
