#!/usr/bin/env perl
# Search index test: builds a tiny made-up organism.sqlite from the real schema
# (data_loaders/create_schema_sqlite.sql), runs the real data_loaders/build_fts_index.sql on it
# with the sqlite3 command (as moop_process_genome_data_v2.sbatch does), and checks the index the
# MOOP site's search reads:
#   - the stamp (PRAGMA user_version) is set;
#   - both FTS tables exist with the columns the site queries, and are contentless;
#   - every feature is in feature_search (also ones with no annotations), every
#     feature_annotation row in feature_annotation_search, with rowids that join back;
#   - each annotation type gets its own type code, and filtering on one type returns that type
#     only ("Homologs" must not pick up "RBBH_Homolog" rows, the 2026 bug the code fixes);
#   - words are stemmed ("bind" finds "binding");
#   - running the SQL twice gives the same index.
# The SQL is owned by the site (MOOPGDB/moop scripts/sql/); scripts/check_fts_sql.sh checks our
# copy is identical. This test checks the copy builds the index the site expects.
#
#   perl tests/fts_index_test.pl        prints ok / not ok per check; exit 1 if any fails

use strict;
use warnings;
use DBI;
use File::Temp qw(tempdir);
use FindBin qw($RealBin);

my $REPO     = "$RealBin/..";
my $SCHEMA   = "$REPO/data_loaders/create_schema_sqlite.sql";
my $FTS_SQL  = "$REPO/data_loaders/build_fts_index.sql";
my $VERSION  = 1;    # FTS_VERSION in build_fts_index.sql
my @FA_COLS  = qw(feature_name feature_description annotation_description annotation_accession
                  annotation_type_code);
my @F_COLS   = qw(feature_name feature_description);

# Made-up gene set: [uniquename, name, description, type, parent uniquename]
my @FEATURES = (
    [ 'g1',   'Abc1',    'serine protein kinase', 'gene', undef ],
    [ 'g1.t', 'Abc1',    'serine protein kinase', 'mRNA', 'g1' ],
    [ 'g2',   'Xyz2',    'DNA binding protein',   'gene', undef ],
    [ 'g3',   'Lonely3', 'uncharacterised',       'gene', undef ],    # no annotations
);
# Annotation sources: [name, type]. The types include the ones whose words overlap.
my @SOURCES = (
    [ 'OMA human',     'Homologs' ],
    [ 'RBBH human',    'RBBH_Homolog' ],
    [ 'GO',            'Gene Ontology' ],
    [ 'InterPro',      'Protein-Domains' ],
);
# Annotations: [source name, accession, description, feature uniquenames]
my @ANNOTATIONS = (
    [ 'OMA human',  'ENSP0001',   'mitogen kinase 1',          [ 'g1', 'g1.t' ] ],
    [ 'OMA human',  'ENSP0002',   'zinc finger',               [ 'g2' ] ],
    [ 'RBBH human', 'ENSP0001',   'mitogen kinase 1',          [ 'g1' ] ],
    [ 'GO',         'GO:0003677', 'DNA binding',               [ 'g2' ] ],
    [ 'InterPro',   'IPR000719',  'Protein kinase domain',     [ 'g1.t' ] ],
);

my $failures = 0;
my $dir      = tempdir( CLEANUP => 1 );
my $db       = "$dir/organism.sqlite";

main();
exit( $failures ? 1 : 0 );

sub main {
    sqlite3_file( $db, $SCHEMA );
    my $expected_fa = load_test_data($db);
    sqlite3_file( $db, $FTS_SQL );
    check_index( $db, $expected_fa, 'first build' );
    sqlite3_file( $db, $FTS_SQL );    # the SQL says it is safe to re-run
    check_index( $db, $expected_fa, 'rebuild' );
    print $failures ? "$failures check(s) FAILED\n" : "all ok\n";
}

# run a SQL file with the sqlite3 command, like the build does
sub sqlite3_file {
    my ( $file_db, $sql_file ) = @_;
    my $out = `sqlite3 '$file_db' < '$sql_file' 2>&1`;
    die "sqlite3 $sql_file failed:\n$out" if $? != 0;
}

# the type code build_fts_index.sql writes (the site's moop_fts_type_code() mirrors it)
sub type_code {
    my ($type) = @_;
    ( my $code = lc $type ) =~ s/[ _-]//g;
    return "atype${code}z";
}

# fill the tiny gene set; returns { type => [feature_annotation_id, ...] }
sub load_test_data {
    my ($file_db) = @_;
    my $dbh = DBI->connect( "dbi:SQLite:dbname=$file_db", '', '', { RaiseError => 1, AutoCommit => 1 } );
    $dbh->do('PRAGMA foreign_keys = ON');
    $dbh->do(q{INSERT INTO organism (genus, species) VALUES ('Testus', 'madeupus')});
    $dbh->do(q{INSERT INTO genome (organism_id, genome_description, genome_name, genome_accession)
               VALUES (1, 'test', 'test', 'GCA_0')});
    $dbh->do(q{INSERT INTO gene_set (genome_id, gene_set_name) VALUES (1, 'TEST1')});

    my %feature_id;
    for my $feature (@FEATURES) {
        my ( $uniquename, $name, $description, $type, $parent ) = @{$feature};
        $dbh->do( q{INSERT INTO feature (feature_name, feature_description, organism_id, feature_type,
                    feature_uniquename, parent_feature_id, gene_set_id) VALUES (?, ?, 1, ?, ?, ?, 1)},
            undef, $name, $description, $type, $uniquename,
            ( defined $parent ? $feature_id{$parent} : undef ) );
        $feature_id{$uniquename} = $dbh->last_insert_id( '', '', 'feature', 'feature_id' );
    }
    my ( %source_id, %source_type );
    for my $source (@SOURCES) {
        my ( $name, $type ) = @{$source};
        $dbh->do( q{INSERT INTO annotation_source (annotation_source_name, annotation_source_version,
                    annotation_type) VALUES (?, '1', ?)}, undef, $name, $type );
        $source_id{$name}   = $dbh->last_insert_id( '', '', 'annotation_source', 'annotation_source_id' );
        $source_type{$name} = $type;
    }
    my %fa_ids_by_type = map { ( $_->[1] => [] ) } @SOURCES;
    for my $annotation (@ANNOTATIONS) {
        my ( $source, $accession, $description, $features ) = @{$annotation};
        $dbh->do( q{INSERT INTO annotation (annotation_source_id, annotation_accession, annotation_description)
                    VALUES (?, ?, ?)}, undef, $source_id{$source}, $accession, $description );
        my $annotation_id = $dbh->last_insert_id( '', '', 'annotation', 'annotation_id' );
        for my $uniquename ( @{$features} ) {
            $dbh->do( q{INSERT INTO feature_annotation (feature_id, annotation_id, score) VALUES (?, ?, NULL)},
                undef, $feature_id{$uniquename}, $annotation_id );
            push @{ $fa_ids_by_type{ $source_type{$source} } },
                $dbh->last_insert_id( '', '', 'feature_annotation', 'feature_annotation_id' );
        }
    }
    $dbh->disconnect;
    return \%fa_ids_by_type;
}

sub check_index {
    my ( $file_db, $expected_fa, $label ) = @_;
    my $dbh = DBI->connect( "dbi:SQLite:dbname=$file_db", '', '', { RaiseError => 1, AutoCommit => 1 } );
    my $col = sub { $dbh->selectcol_arrayref( $_[0], undef, @_[ 1 .. $#_ ] ) };
    my $one = sub { ( $dbh->selectrow_array( $_[0], undef, @_[ 1 .. $#_ ] ) )[0] };

    check( "$label: user_version = $VERSION", $one->('PRAGMA user_version') == $VERSION );

    my @tables = @{ $col->(q{SELECT name FROM sqlite_master WHERE type = 'table'}) };
    my %has_table = map { ( $_ => 1 ) } @tables;
    check( "$label: feature_annotation_search columns",
        join( ',', @{ $col->(q{SELECT name FROM pragma_table_info('feature_annotation_search')}) } )
            eq join( ',', @FA_COLS ) );
    check( "$label: feature_search columns",
        join( ',', @{ $col->(q{SELECT name FROM pragma_table_info('feature_search')}) } )
            eq join( ',', @F_COLS ) );
    check( "$label: contentless (no _content tables)",
        !$has_table{feature_annotation_search_content} && !$has_table{feature_search_content} );

    my $features = $one->('SELECT count(*) FROM feature');
    my $fa_rows  = $one->('SELECT count(*) FROM feature_annotation');
    check( "$label: feature_search has every feature ($features)",
        $one->('SELECT count(*) FROM feature_search') == $features );
    check( "$label: feature_annotation_search has every feature_annotation row ($fa_rows)",
        $one->('SELECT count(*) FROM feature_annotation_search') == $fa_rows );
    check( "$label: a feature with no annotations is found by name",
        join( ',', @{ $col->(q{SELECT f.feature_uniquename FROM feature_search s
                               JOIN feature f ON f.feature_id = s.rowid
                               WHERE feature_search MATCH 'lonely3'}) } ) eq 'g3' );

    # rowid joins back to feature_annotation; the match is on the annotation text
    my $hits = $col->(q{SELECT a.annotation_accession FROM feature_annotation_search s
                        JOIN feature_annotation fa ON fa.feature_annotation_id = s.rowid
                        JOIN annotation a ON a.annotation_id = fa.annotation_id
                        WHERE feature_annotation_search MATCH 'annotation_description:zinc'});
    check( "$label: annotation match joins back by rowid", join( ',', @{$hits} ) eq 'ENSP0002' );
    check( "$label: stemming ('bind' finds 'binding')",
        $one->(q{SELECT count(*) FROM feature_search WHERE feature_search MATCH 'bind'}) == 1 );

    # one code per type, and a type filter returns exactly that type's rows
    for my $type ( sort keys %{$expected_fa} ) {
        my $code = type_code($type);
        my $got  = $col->( q{SELECT rowid FROM feature_annotation_search
                             WHERE feature_annotation_search MATCH ? ORDER BY rowid},
                           qq{annotation_type_code:"$code"} );
        my $want = [ sort { $a <=> $b } @{ $expected_fa->{$type} } ];
        check( "$label: type '$type' -> $code returns its " . scalar( @{$want} ) . ' row(s) only',
            join( ',', @{$got} ) eq join( ',', @{$want} ) );
    }
    $dbh->disconnect;
}

sub check {
    my ( $name, $ok ) = @_;
    printf "%-4s %s\n", ( $ok ? 'ok' : 'not ok' ), $name;
    $failures++ unless $ok;
}
