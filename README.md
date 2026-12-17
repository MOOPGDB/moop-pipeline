# moop-pipeline

Builds and loads MOOP organism databases (`organism.sqlite` and the files beside it) from a genome
datastore and its annotation runs, names the genes, and ships each gene set to the MOOP site
(`copy2moop_v2.sh`).

This is part of MOOP. The code is here; the settings and site files live in a working folder.

## Where this fits in MOOP

<!-- The same table is in every MOOP tool repo; keep them in step. -->
moop-pipeline builds each gene set (`organism.sqlite` and its files) and ships it to the site with copy2moop.

| Repo | Needs moop-pipeline results | moop-pipeline uses its results | Run it |
|---|---|---|---|
| moop-oma | — | ✓ names (human orthologs) and GO terms | before the gene set is built |
| moop-rosettastone | ✓ gene sets, names, organism.sqlite (MOOP mode) | ✓ crosswalk.sqlite, shipped by copy2moop | after all of an organism's gene sets are built |
| moop-orthofinder | ✓ organism.sqlite and protein.aa.fa of the clade's gene sets | ✓ homologs.sqlite per clade, shipped by copy2moop | after the clade's gene sets are built |
| moop-expression | ✓ the built gene set | ✓ expression bundles, shipped by copy2moop | after the gene set is built |
| moop-orgdb | ✓ features.tsv and the GO files | — (not shipped) | after the gene set is built |

✓ = yes, — = no. moop-oma also calls moop-pipeline's `find_reference_genome.pl` (`MOOP_PIPELINE` in `oma.conf`).

## Working folder and settings

The scripts run from a **working folder** that holds the build output and the site's files, with links
to this repository's code:

```
my_build/                      the working folder
├── pipeline.conf              settings (template: pipeline.conf.example)
├── geneset_config.yaml        per-gene-set naming inputs (template: geneset_config.yaml.example)
├── id_alignment_exceptions.tsv  allowed ID differences (template: id_alignment_exceptions.tsv.example)
├── data/                      what the build writes: <organism>/<assembly>/<gene_set>/
├── logs/                      daily logs: copy2moop_<date>.log (what was shipped), missing_files_<date>.log
├── slurm_logs/  runs/         job logs, per-run task lists
├── diamond_links/            links to each gene set's DIAMOND results (made by the build)
├── run_all_v2.sh -> <repo>/run_all_v2.sh
├── scripts -> <repo>/scripts
├── analysis_parsers -> <repo>/analysis_parsers
├── data_loaders -> <repo>/data_loaders
└── lib -> <repo>/lib
```

```bash
R=/path/to/moop-pipeline
mkdir my_build && cd my_build
for l in run_all_v2.sh scripts analysis_parsers data_loaders lib; do
  ln -s $R/$l $l
done
cp $R/pipeline.conf.example pipeline.conf          # fill in the paths
cp $R/geneset_config.yaml.example geneset_config.yaml
cp $R/id_alignment_exceptions.tsv.example id_alignment_exceptions.tsv
```

Every script finds its settings the same way (as in every MOOP tool repo, `lib/conf.sh`, via
`scripts/paths.sh`): `-c FILE` or `--conf FILE` on its command line, else the file of the pipeline script
that started it, else `./pipeline.conf` in the folder you run (or submit) from. The path used is printed
as `config: <path>`. `geneset_config.yaml` and `id_alignment_exceptions.tsv` are read from the folder of
`pipeline.conf` unless it names them (`GENESET_CONFIG`, `ID_ALIGNMENT_EXCEPTIONS`).

## Methods (docs/)

| File | What it covers |
|---|---|
| `docs/GENE_NAMING_METHODS.md` | how every gene gets its name: sources, order, versions, parameters, checks |
| `docs/NAMING_QUICK_REFERENCE.md` | the naming rules on one page |
| `docs/NAMING_DECISION_TREE.md` (+ `.svg`) | the naming decisions as a diagram |
| `docs/NAMING_PATHWAYS.md` | how many genes took each naming path (made by `scripts/naming_pathways.pl`) |
| `docs/NAMING_V2_PLAN.md` | the design of naming v2 |
| `docs/LIFTOVER_GENESET_CRITERIA.md` | when a lifted-over gene set gets an ID prefix |

## Data hierarchy

```
organisms/{organism}/{assembly}/{gene_set}/
```

## What is reusable and what is not

**Read this before copying anything.** These three directories are not equally portable.

| Directory | Portable? | Notes |
|---|---|---|
| `data_loaders/` | **Yes — generic** | Schema, FTS builder, and the two loaders. Any MOOP deployment needs these to build a database. No site-specific paths. |
| `scripts/` | **Mostly NOT — examples** | SLURM orchestration, per-analysis prep, FASTA renamers. The `rename_*_fasta.pl` and `make_t2g_from_fasta.pl` scripts are generic; everything else assumes a Slurm cluster with environment modules (`#SBATCH`, `module load`); site paths and the MOOP host come from `pipeline.conf`. |
| `analysis_parsers/` | **Partly — examples** | Converters from analysis output to MOOP TSV. The parsing logic is reusable; some carry reference-database versions. |

Anything under `scripts/` or `analysis_parsers/` that hardcodes a path is here for
**version history and as a worked example**, not for reuse as-is. `data_loaders/` is the
part to depend on.

`create_schema_sqlite.sql` is the **contract** between this pipeline and the MOOP web
application — the PHP reads the tables it defines. Change them together.

## Naming convention

- `parse_<SOURCE>_to_MOOP_TSV.pl` — converts one input format into MOOP's TSV.
  The name states input and output; nothing fetches anything.
- `load_<what>_sqlite.pl` — inserts a MOOP TSV into `organism.sqlite`.
- `rename_<source>_*_fasta.pl` — rewrites FASTA headers so their sequence IDs match
  `feature_uniquename`. See "The ID invariant" below.
- `make_*` / `run_*` `.sh` — SIMR pipeline glue.

## The ID invariant

**`feature_uniquename` in the database IS the FASTA lookup key.** MOOP retrieves a
sequence by using the feature's uniquename directly as the key into the gene set's
`transcript.nt.fa` / `cds.nt.fa` / `protein.aa.fa`.

Every source needs the two sides made to agree, and each source disagrees differently:

- **RefSeq** — the GFF CDS `ID=` (`cds-XP_...`) does not match the FASTA header
  (`lcl|NC_...._cds_XP_..._1`). `rename_RefSeq_cds_fasta.pl` joins them on `protein_id`
  and rewrites the header.
- **Ensembl** — `rename_Ensembl_cds_fasta.pl` builds `CDS:<protein_id>` to match what
  `parse_GFF3_to_MOOP_TSV.pl` emits for Ensembl GFFs.
- **Generic GFF** — `rename_generic_fasta.pl` appends `:cds` / `:pep` only where the ID
  would otherwise collide with a transcript ID.
- **transcript2gene (T2G)** — all three FASTAs share one identifier, so the type is
  decided by which file is read. This is why T2G gene sets can end up with a single
  collapsed feature row; an open design question.

When this invariant breaks, **nothing errors** — sequence retrieval simply returns
nothing. Verify with `scripts/check_sequence_id_match.sh`, and note that the renamers
now exit non-zero when any record fails to match.

## Incremental runs vs. a reload — `--reload`

Every build step is gated on its own output already existing (`has_data features.tsv
|| REBUILD=true`, and so on). That makes a re-run cheap when you are adding one new
gene set to an otherwise current tree — which is the common case, and it leaves the
organism's existing gene sets completely untouched.

It also means **a plain re-run over a fully built tree rebuilds nothing and reloads
nothing.** It cannot pick up a fixed parser or a fixed loader, because it never re-runs
them. Use `--reload` for that.

```sh
bash run_all_v2.sh              # incremental: only what is missing
bash run_all_v2.sh --reload     # regenerate intermediates AND reload every database
bash run_all_v2.sh --reload --no-copy
```

### The invariant

**A reload invalidates exactly what the invocation names, and nothing else.**

| invocation | what is invalidated |
|---|---|
| `run_all_v2.sh` | nothing; builds only what is missing |
| `run_all_v2.sh --reload` | every `organism.sqlite` dropped, every intermediate rebuilt |
| `sbatch …sbatch Foo` | nothing; builds only Foo's missing gene sets |
| `MOOP_RELOAD=1 sbatch …sbatch Foo` | Foo's database dropped, all its gene sets rebuilt |
| `MOOP_RELOAD=1 sbatch …sbatch Foo ASM1 gsC` | **only gsC**: its rows deleted from Foo's database, its intermediates removed, then reloaded. gsA and gsB untouched |

That last row is why the unit of work is the organism (see the header of
`moop_process_genome_data_v2.sbatch`). `organism.sqlite` holds every gene set, so a job
that owned only one gene set could not drop it safely.

Dropping matters on its own: constraints (`UNIQUE`, `NOT NULL`, a corrected
`FOREIGN KEY`) cannot be added to an existing SQLite file, so loading into a surviving
database silently keeps the OLD schema while reporting success.

The narrowed case deletes rows via `scripts/delete_gene_set.sh` before reloading,
rather than just re-running the loaders. Both loaders **upsert** — matching on
`(uniquename, gene_set_id)` and `(feature_id, annotation_id)` — so a re-run corrects
what is still present and adds what is new, but leaves behind every row the new files
no longer contain. Commit `3566673` stopped emitting `:cds`/`:pep` rows for non-coding
transcripts; without the deletion, reloading with the fixed parser would add the
correct rows, keep all the bogus ones, and report success.

**Not touched by `--reload`, deliberately:** `genome.json`, `geneset.json` and the
`date_added` they carry. Those are site metadata, not derived data. `organism.json`
*is* regenerated, because the rebuild path has always done that.

`--force` is accepted as an alias for `--reload`.

## Components

- `run_all_v2.sh` — top-level driver; submits a SLURM array over ORGANISMS
- `scripts/moop_process_genome_data_v2.sbatch` — one job = one ORGANISM. Resolves that
  organism's active gene sets (narrowed by the optional assembly/gene-set arguments),
  loops over them, then runs the whole-database steps ONCE and copies to moop
- `scripts/process_one_geneset.sh` — builds and loads a single gene set. Was
  `moop_process_genome_data_v2.sbatch` until 2026-07-27
- `scripts/delete_gene_set.sh` — removes one gene set from an organism database,
  leaving its siblings intact. Used by a narrowed reload
- `scripts/list_active_genesets.sh` — **the** definition of "which genesets are
  active". `run_all_v2.sh` and `scripts/check_status.sh` both call it; it prints to
  stdout and writes no file, so it cannot disturb a run in flight
- `runs/genesets.<id>.tsv` — the frozen gene-set list of each `run_all_v2.sh` submission. The SLURM
  array finds its work by line number in it, so it never changes while the array runs. For the current
  list run `bash scripts/list_active_genesets.sh` (no file is kept; `active_genesets.tsv` is no longer written)
- `scripts/setup_new_moopdb_and_load_data.sh` — creates the SQLite DB and loads a gene
  set plus its annotations. Gates annotation loading on features actually existing.
  Never drops the database — invalidation belongs to the organism-level job
- `data_loaders/` — schema, FTS index builder, and the gene/annotation loaders
- `analysis_parsers/` — GFF/FASTA parsers and analysis-output converters
- `scripts/make_*_moop_files.sh` — per-analysis-type file preparation

## Requirements

Perl 5.10+ with `DBI`, `DBD::SQLite` and `URI::Escape`, plus `sqlite3`. Without a system
Perl that has them, a self-contained environment works and needs no root:

```sh
micromamba create -n moop-dbtools -c conda-forge -c bioconda \
    perl perl-dbi perl-dbd-sqlite perl-uri
micromamba run -n moop-dbtools perl data_loaders/load_genes_sqlite.pl ...
```

`perl-uri` supplies `URI::Escape`, which `analysis_parsers/parse_GFF3_to_MOOP_TSV.pl`
needs to decode percent-escapes in GFF attributes. It is easy to miss because the
loaders themselves do not use it — only the parsers do.

The eggNOG GO reduction (`analysis_parsers/reduce_eggnog_go.moop.py`) needs [goatools](https://github.com/tanghaibao/goatools)
in a conda environment; `process_one_geneset.sh` activates it from `CONDA_SH` and `GOATOOLS_ENV` in `pipeline.conf`:

```sh
conda create -n goatools -c bioconda goatools
```

## Load order

Order matters — annotations attach to features by uniquename, and the FTS index is built
from both.

**Per gene set** — `setup_new_moopdb_and_load_data.sh` does these three, in order:

1. `data_loaders/create_schema_sqlite.sql` (once per organism database)
2. `data_loaders/load_genes_sqlite.pl` — one gene set at a time
3. `data_loaders/load_annotations_sqlite.pl` — accepts many files in ONE invocation;
   it builds its caches once per run, so calling it per file scales badly

**Per organism, ONCE, after every gene set has loaded** — `moop_process_genome_data_v2.sbatch`:

4. `data_loaders/make_annotation_sources_cache.pl`
5. `data_loaders/build_fts_index.sql`, then `VACUUM`

`data_loaders/build_fts_index.sql` is an exact copy of the MOOP site's `scripts/sql/build_fts_index.sql`
(MOOPGDB/moop): the site owns the search index layout. Every organism job first runs
`scripts/check_fts_sql.sh`, which compares the two (`FTS_SQL_URL` in `pipeline.conf`) and stops the job when they
differ or the site's copy cannot be fetched; `FTS_CHECK=0` skips it on purpose. CI runs the same check on every push.

The schema (`data_loaders/create_schema_sqlite.sql`) is ours, but the site reads many of its columns. Web lists
them in the site's `scripts/sql/site_columns.tsv`, generated from the site code; that list is the contract.
Every organism job, and CI on every push, runs `scripts/check_site_columns.pl` (`SITE_COLUMNS_URL` in
`pipeline.conf`), which stops when the schema lacks a listed column; if the list cannot be fetched it only warns.
Columns not on the list are ours to change. A listed column is renamed or removed only after web has changed
the site and dropped it from the list; a new column goes into our schema first, then the site uses it.

Steps 4 and 5 rewrite the whole organism database, so running them per gene set did the
same work N times over an ever-growing file — three full FTS rebuilds and three
`VACUUM`s for a 1.8 GB, 3-gene-set organism. Keep them at the organism level.

Every loader runs integrity checks at the end. `load_genes_sqlite.pl` **exits non-zero**
on a structural problem — zero features, a text `'NULL'` parent, a self-parent, a
dangling parent, zero roots — so the pipeline stops instead of loading annotations onto
a hierarchy the website cannot walk. A source row that named itself as its own parent is
a warning, not fatal: the loader already handled it correctly as a root.
`load_annotations_sqlite.pl` exits non-zero when it attaches nothing at all.
