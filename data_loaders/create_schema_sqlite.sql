/**
 * MOOP SQLite Schema
 *
 * ---------------------------------------------------------------------------
 * FOREIGN KEYS ARE OFF BY DEFAULT IN SQLITE.
 *
 * Every FOREIGN KEY and every ON DELETE CASCADE below is inert unless the
 * connection runs:
 *
 *     PRAGMA foreign_keys = ON;
 *
 * It is a per-CONNECTION pragma -- it cannot be stored in the schema file, and
 * it must be set by every client that writes. The loaders do this; see
 * load_genes_sqlite.pl and load_annotations_sqlite.pl. Until 2026-07-24 nothing
 * set it anywhere, so deleting a gene silently left its mRNA/CDS/protein and
 * every annotation behind.
 * ---------------------------------------------------------------------------
 */

CREATE TABLE organism (
    organism_id INTEGER PRIMARY KEY AUTOINCREMENT,
    genus TEXT NOT NULL,
    species TEXT NOT NULL,
    subtype TEXT,
    common_name TEXT,
    taxon_id INTEGER
);


CREATE TABLE genome (
    genome_id INTEGER PRIMARY KEY AUTOINCREMENT,
    organism_id INTEGER NOT NULL,
    genome_description TEXT NOT NULL,
    genome_name TEXT NOT NULL,
    genome_accession TEXT NOT NULL,
    -- Was REFERENCES organisms(organism_id) -- a table that does not exist.
    -- Harmless only while foreign_keys was OFF; with it ON, every genome insert
    -- fails with "no such table: main.organisms".
    FOREIGN KEY (organism_id) REFERENCES organism(organism_id) ON DELETE CASCADE,
    CONSTRAINT unique_organism_version UNIQUE (organism_id, genome_accession)
);


CREATE TABLE gene_set (
    gene_set_id          INTEGER PRIMARY KEY AUTOINCREMENT,
    genome_id            INTEGER NOT NULL REFERENCES genome(genome_id) ON DELETE CASCADE,
    gene_set_name        TEXT NOT NULL,
    gene_set_description TEXT,
    UNIQUE (genome_id, gene_set_name)
);


CREATE TABLE feature (
    feature_id INTEGER PRIMARY KEY AUTOINCREMENT,
    feature_name TEXT,
    feature_description TEXT,
    organism_id INTEGER NOT NULL,
    feature_type TEXT NOT NULL,
    feature_uniquename TEXT NOT NULL,
    -- parent_feature_id: a real SQL NULL means "this feature is a root".
    -- NEVER the string 'NULL' and never the empty string -- SQLite stores text
    -- that will not coerce to a number as TEXT even in an INTEGER column, and
    -- then "WHERE parent_feature_id IS NULL" matches nothing at all. A feature
    -- must also never be its own parent (it makes recursive walks non-terminating).
    parent_feature_id INTEGER,
    gene_set_id INTEGER NOT NULL,
    -- Uniqueness is per GENE SET, not global. gene_set_id already determines the
    -- genome (assembly) and organism through gene_set.UNIQUE(genome_id,gene_set_name)
    -- and genome.UNIQUE(organism_id,genome_accession), so naming the assembly here
    -- as well would be redundant.
    --
    -- Global uniqueness was wrong: two gene sets for the same genome cannot share
    -- an ID scheme, and because the loader looks a feature up by uniquename alone,
    -- loading the second set would silently REASSIGN the first set's features
    -- instead of raising a conflict.
    UNIQUE (gene_set_id, feature_uniquename),
    FOREIGN KEY (parent_feature_id) REFERENCES feature(feature_id) ON DELETE CASCADE,
    FOREIGN KEY (organism_id) REFERENCES organism(organism_id) ON DELETE CASCADE,
    FOREIGN KEY (gene_set_id) REFERENCES gene_set(gene_set_id) ON DELETE CASCADE
);


-- Lookup by uniquename alone (searches, and the loader's parent resolution).
-- The UNIQUE(gene_set_id, feature_uniquename) index above leads with gene_set_id,
-- so it cannot serve this. NOT unique any more -- that is the point.
--
-- NOTE: this replaces the old feature_unqiuename_idx, which was an exact duplicate
-- of the implicit index created by the old inline "feature_uniquename ... UNIQUE".
-- Two identical B-trees on one column, both written on every insert.
CREATE INDEX feature_uniquename_idx
ON feature (feature_uniquename);

CREATE INDEX feature_gene_set_id_idx
ON feature (gene_set_id);

CREATE INDEX feature_parent_feature_id_idx
ON feature (parent_feature_id);

CREATE INDEX feature_type_idx
ON feature (feature_type);


CREATE TABLE annotation_source (
    annotation_source_id INTEGER PRIMARY KEY AUTOINCREMENT,
    annotation_source_name TEXT NOT NULL,
    annotation_source_version TEXT NOT NULL,
    annotation_accession_url TEXT,
    annotation_source_url TEXT,
    annotation_type TEXT NOT NULL,
    -- From the source file's "## Annotation Creation Date" header: one value per
    -- source, which is why it belongs here rather than on every feature_annotation
    -- row. Nullable, because a pre-existing source row may be seen again before any
    -- file supplies the header.
    annotation_date DATE,
    -- The loader already looks a source up by exactly this pair, but nothing
    -- enforced it. Untrimmed header values then produced "Ensembl Homo sapiens "
    -- alongside "Ensembl Homo sapiens": two sources a user cannot tell apart in
    -- the Annotation Search / MOOPmart pickers, each holding half the annotations.
    -- Enforcing it here makes that class of duplicate impossible, not merely fixed.
    UNIQUE (annotation_source_name, annotation_source_version)
);


CREATE TABLE annotation (
    annotation_id INTEGER PRIMARY KEY AUTOINCREMENT,
    annotation_source_id INTEGER NOT NULL,
    annotation_accession TEXT NOT NULL,
    annotation_description TEXT,
    FOREIGN KEY (annotation_source_id) REFERENCES annotation_source(annotation_source_id) ON DELETE CASCADE
);


CREATE INDEX annotation_accession_idx
ON annotation (annotation_accession);


CREATE TABLE feature_annotation (
    feature_annotation_id INTEGER PRIMARY KEY AUTOINCREMENT,
    feature_id INTEGER NOT NULL,
    annotation_id INTEGER NOT NULL,
    -- score is REAL and NULLABLE.
    --
    -- It used to be "TEXT NOT NULL" holding e-values like 2.9e-72 alongside the
    -- literal string "-" for annotation types that carry no score (43% of rows in
    -- the sampled organism). As TEXT it sorted lexicographically, so "100" ordered
    -- before "9" and every "-" row sorted first.
    --
    -- Do NOT load "-" as 0.0: zero is the strongest possible e-value, so those
    -- rows would masquerade as the most significant hits. Load them as NULL,
    -- which means "no score" and sorts apart from real values.
    score REAL,
    -- NOTE: the annotation date is NOT here. It comes from the source file's
    -- "## Annotation Creation Date" header, so it is one value per SOURCE, not per
    -- row -- and storing it per row cost 4.2 MB in a 194 MB organism (~2.2%), about
    -- 1.5 GB across the deployment, to repeat a handful of distinct strings millions
    -- of times. Verified functionally dependent before moving it: every one of
    -- Nematostella's 62 annotation sources has exactly ONE distinct date across all
    -- 1,397,415 rows. It now lives on annotation_source.annotation_date, which every
    -- query that displays a date already joins.
    -- One annotation can attach to one feature once. Deduplication previously
    -- existed only in the loader's in-memory hash, so it protected a single run
    -- and nothing else.
    UNIQUE (feature_id, annotation_id),
    FOREIGN KEY (annotation_id) REFERENCES annotation(annotation_id) ON DELETE CASCADE,
    FOREIGN KEY (feature_id) REFERENCES feature(feature_id) ON DELETE CASCADE
);

-- feature_id is served by the leading column of UNIQUE(feature_id, annotation_id),
-- so only the reverse direction needs its own index.
CREATE INDEX feature_annotation_annotation_id_idx
ON feature_annotation (annotation_id);


/**
 * Gene naming: what the naming run says about each gene, for the gene page's overview card.
 *
 * Self-contained: nothing here is shared with annotation / feature_annotation /
 * annotation_source. These are sentences about a gene, not hits: nothing that reads the
 * annotation tables (search, the source pickers, the gene page tables, the count badges,
 * MOOPmart) should ever meet them, and the simplest way to guarantee that is that they are not
 * there. Only the overview card reads these tables. (Reusing annotation_source for the link,
 * version and date was considered and declined: delete_gene_set.sh and the loader's reload
 * both delete sources no annotation points to, four site queries list sources with no
 * annotations, and every HGNC release would leave an old source row behind.)
 *
 * Written by load_annotations_sqlite.pl from the naming run's gene_statement.*.moop.tsv (files
 * with a "## Naming Kind:" header); a load replaces every row of the gene set. Rows are for
 * the GENE, never its transcripts. The long evidence sentence (gene_name_source.*.moop.tsv,
 * kind name_source) is kept in the files and NOT loaded.
 * The closest genes and the HOG paralogs are ordinary annotations and are not here.
 * See NAMING_STATEMENTS_ON_SITE_PLAN.md (moop docs/plans/) (FINAL DESIGN).
 */

-- Where an accession links to. One row per database, filled by the loader from the files'
-- "Annotation Source URL" / "Annotation Accession URL" headers, so the pipeline is the one
-- place the URLs are written. Link = accession_url || accession (as for annotations).
CREATE TABLE gene_naming_link (
    link_kind     TEXT PRIMARY KEY,           -- hgnc | hgnc_group | interpro | panther | pfam | ensembl | ncbi
    source_url    TEXT,
    accession_url TEXT NOT NULL
);

CREATE TABLE gene_naming (
    gene_naming_id INTEGER PRIMARY KEY AUTOINCREMENT,
    feature_id     INTEGER NOT NULL,          -- the gene
    -- identity | no_name | support | copies | identical | alignment | domains | tree |
    -- cautions | features | expression | pipeline_name (a gene showing its own RefSeq/Ensembl
    -- name: the name MOOP's own steps give it)
    kind           TEXT NOT NULL,
    -- the statement's place in the series (1-11; identity and no_name are both 1, a gene has
    -- one or the other)
    sort_order     INTEGER NOT NULL,
    naming_text    TEXT NOT NULL,             -- the sentence
    accession      TEXT,                      -- HGNC:43638, 865, IPR000436, PTHR19325 ...; NULL where there is none
    link_kind      TEXT,                      -- gene_naming_link.link_kind; NULL when the accession has no link
    UNIQUE (feature_id, kind),
    FOREIGN KEY (feature_id) REFERENCES feature(feature_id) ON DELETE CASCADE,
    FOREIGN KEY (link_kind)  REFERENCES gene_naming_link(link_kind)
);
-- the gene page's lookup is served by the leading column of UNIQUE(feature_id, kind)

-- One row per gene set: which data the names were made with, and when.
CREATE TABLE gene_naming_run (
    gene_set_id  INTEGER PRIMARY KEY,
    data_version TEXT NOT NULL,               -- the date of the data: the HGNC release (2026-09-24)
    run_date     DATE NOT NULL,               -- the day the naming ran: points to the code version
    details      TEXT,                        -- naming_versions.txt: every reference release and search
    FOREIGN KEY (gene_set_id) REFERENCES gene_set(gene_set_id) ON DELETE CASCADE
);
