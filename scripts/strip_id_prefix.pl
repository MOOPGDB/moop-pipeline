#!/usr/bin/perl
use strict;
use warnings;
use File::Basename qw(dirname);

# Rewrite the feature-ID prefix in MOOP's WORKING COPY of a gene set -- genes.gff
# plus the FASTAs derived from it.
#
# Usage: strip_id_prefix.pl --strip <prefix> [--add <prefix>] <genes.gff> [fasta ...]
#
# ---------------------------------------------------------------------------
# WHY
#
# Bradypodion_ventrale's Helixer IDs look like
#
#     Bradypodion_ventrale_JAWDJE010000001.1_000001.1
#
# i.e. <organism>_<seqid>_<serial>. The seqid is ALREADY GFF column 1, so the
# organism name is pure repetition -- and it is what pushes the ID past a hard
# limit. makeblastdb -parse_seqids refuses local IDs longer than 50 characters
# (NCBI's kMaxLocalIdLength, not ours), and MOOP's ":pep"/":cds" adds 4 more:
#
#     Bradypodion_ventrale_JAWDJE010000001.1_003560.1        47   transcript, built
#     Bradypodion_ventrale_JAWDJE010000001.1_003560.1:pep    51   REFUSED
#
# The whole organism's build died there, before the whole-database steps, so it
# had no FTS index either. Sister species Bradypodion_pumilum lands on exactly 50
# -- working today with zero characters to spare.
#
#     --strip Bradypodion_ventrale_ --add BraVen_
#     BraVen_JAWDJE010000001.1_000001.1:pep                  37
#
# ---------------------------------------------------------------------------
# THE SHORT CODE IS A HUMAN CONVENTION, NOT A COMPUTATION
#
# Both prefixes are literals from metadata.yaml. The convention is 3 letters of
# genus + 3 of species, each capitalised ("BraVen_"), and across all 85 organisms in
# this corpus that yields 85 distinct codes with no collisions.
#
# It is NOT collision-proof in general, which is exactly why this script does not
# derive it: Pteropus and Pteronotus both reduce to "pte" and are separated only
# by the species letters, and Procerodes_sp / Romankenkius_sp / Spathula_sp have
# no real species name to take 3 letters from. A literal in metadata.yaml lets a
# curator resolve those by hand; a formula in code would have to guess.
#
# ---------------------------------------------------------------------------
# WHAT THIS DOES NOT TOUCH
#
# The $GENOMES tree. Depositor and assembler IDs stay exactly as delivered,
# forever; this rewrites only the copies MOOP made for itself, in the same place
# and for the same reason it appends ":pep"/":cds". If a target is a SYMLINK --
# which is how genes.gff and the FASTAs are wired on the refseq and ensembl paths
# -- writing through it would edit the source tree. So a symlink is dereferenced
# into a real local file FIRST, and the link replaced. Nothing under $GENOMES is
# ever opened for writing.
#
# Opt-in per gene set via `moop-strip-id-prefix:` / `moop-add-id-prefix:` in
# metadata.yaml. No key means this script is never invoked and IDs are untouched
# -- that is what keeps a run over everything byte-identical for the ~90 gene sets
# that do not opt in. Auto-detecting a shared prefix was rejected deliberately:
# EDU1_, TBR1_, MSE1_ and friends are shared prefixes too, so detection would
# silently re-ID 58 gene sets that are working.
#
# The `moop-` namespace is load-bearing, not decoration: everything else in
# metadata.yaml describes the DATA (genus, accession, download URL, curator),
# while these describe something MOOP does TO its own copy. Same distinction as
# ":pep"/":cds".
# ---------------------------------------------------------------------------
# PREPEND-ONLY MODE (--strip omitted or empty): moop-lift-prefix
#
# A liftover gene set (LiftOn/Liftoff) carries genuine accessions BORROWED from
# whatever genome it was lifted from -- there is nothing redundant to strip, the
# whole id needs a marker so a borrowed XM_/XP_ accession is never mistaken for
# this organism's own. `--add` alone (no `--strip`) means "prepend this to every
# id", not "replace nothing with this". It reuses every guard below unchanged:
# the same four attributes, the same distinct-id-count check, the same 50-char
# limit -- and it is idempotent by construction (a value already carrying the
# add-prefix is left alone), because unlike a strip+replace there is no target
# substring that naturally disappears after the first application to make a
# second one a no-op on its own.
#
# Opt-in via `moop-lift-prefix:` in metadata.yaml (process_one_geneset.sh maps
# that key to `--add` with no `--strip`). See docs/LIFTOVER_GENESET_CRITERIA.md.
# ---------------------------------------------------------------------------

# The GFF attributes that carry a feature ID. `namesrc` matters and is easy to
# miss: the ID sits mid-string inside a pipe-delimited provenance value,
# "Ensembl_Homo_sapiens|RBBH_Homolog|<id>|ENSP00000476446.1|6". `Name` matters
# because an unnamed gene falls back to its own ID. `Note` (the description) likewise
# holds a transcript ID for an unnamed gene, and is rewritten only when it is one.
# Column 1 is the seqid and is NOT prefixed -- it must never be rewritten.
my @ID_ATTRS = qw(ID Parent Name Note namesrc);

my $MAX_LOCAL_ID = 50;   # NCBI makeblastdb -parse_seqids

# Layout: constants and shared state at file level, the work in main(), called on the last
# line -- every file-level assignment has run before any work starts (tests/check_perl_file_scope.pl).
my ($strip, $add) = ('', '');   # the prefixes, read by the rewrite subs

sub main {
    my @files;
    while (@ARGV) {
        my $arg = shift @ARGV;
        if    ($arg eq '--strip') { $strip = shift @ARGV // '' }
        elsif ($arg eq '--add')   { $add   = shift @ARGV // '' }
        elsif ($arg =~ /^--/)     { die "Unknown option: $arg\n" }
        else                      { push @files, $arg }
    }
    die "Usage: $0 --strip <prefix> [--add <prefix>] <genes.gff> [fasta ...]\n"
        . "       (at least one of --strip/--add is required; --strip alone with no\n"
        . "       --add means \"delete this prefix\", --add alone means \"prepend this\")\n"
        unless (length $strip || length $add) && @files;

    my @report;
    foreach my $file (@files) {
        unless (-e $file) {
            print STDERR "  skip (absent): $file\n";
            next;
        }
        my $was_link = materialize($file);
        if ($file =~ /\.gff$/) {
            my ($lines, $changed) = rewrite_gff($file);
            push @report, sprintf("  %-22s %d/%d feature line(s) rewritten%s",
                $file, $changed, $lines, $was_link ? "  [dereferenced]" : "");
        }
        else {
            my ($records, $distinct, $longest) = rewrite_fasta($file);
            die "ERROR: $file -- longest ID is $longest characters after rewriting "
              . "'$strip' -> '$add'; makeblastdb -parse_seqids allows $MAX_LOCAL_ID.\n"
                if $longest > $MAX_LOCAL_ID;
            push @report, sprintf("  %-22s %d record(s), %d distinct, longest ID %d%s",
                $file, $records, $distinct, $longest, $was_link ? "  [dereferenced]" : "");
        }
    }

    if (length $strip) {
        print STDERR "ID prefix '$strip' -> '$add':\n";
    } else {
        print STDERR "ID prefix: prepending '$add' (no strip):\n";
    }
    print STDERR "$_\n" foreach @report;

    # Record what was ACTUALLY done, beside the files it was done to. The annotation
    # loader reads this rather than re-reading metadata.yaml, so the two cannot drift:
    # whatever transformation the IDs received, the join applies the same one. Two
    # independent sources of truth for "what was renamed" is how a rename quietly
    # stops matching -- see load_annotations_sqlite.pl and Bipalium_vagum.
    my $dir = dirname($files[0]);
    open my $mf, '>', "$dir/.id_prefix_stripped"
        or die "Cannot write $dir/.id_prefix_stripped: $!\n";
    print $mf "$strip\t$add\n";
    close $mf;

    exit 0;
}

## A symlink here points into $GENOMES. Replace it with a real file before any
## write, so the source tree cannot be modified even by accident.
sub materialize {
    my ($path) = @_;
    return 0 unless -l $path;
    my $tmp = "$path.deref.$$";
    open my $src, '<', $path or die "Cannot read $path: $!\n";
    open my $dst, '>', $tmp  or die "Cannot write $tmp: $!\n";
    while (my $line = <$src>) { print $dst $line }
    close $src;
    close $dst or die "Cannot finish $tmp: $!\n";
    unlink $path       or die "Cannot remove symlink $path: $!\n";
    rename $tmp, $path or die "Cannot rename $tmp -> $path: $!\n";
    return 1;
}

sub rewrite_gff {
    my ($path) = @_;
    my ($lines, $changed) = (0, 0);
    # every feature ID in the file: in prepend mode a Name= that is one of them is an ID, not a symbol
    my %feature_id;
    open my $scan, '<', $path or die "Cannot open $path: $!\n";
    while (my $line = <$scan>) {
        next if $line =~ /^#/;
        my ($id) = $line =~ /\t(?:[^\t]*;)?ID=([^;\t\n]*)/;
        $feature_id{$id} = 1 if defined $id and $id ne '';
    }
    close $scan;
    open my $in,  '<', $path       or die "Cannot open $path: $!\n";
    open my $out, '>', "$path.tmp" or die "Cannot write $path.tmp: $!\n";
    while (my $line = <$in>) {
        if ($line =~ /^#/) { print $out $line; next }
        chomp(my $row = $line);
        my @field = split /\t/, $row, 9;
        if (@field < 9) { print $out $line; next }
        $lines++;
        my @attrs = split /;/, $field[8];
        my ($own_id) = $field[8] =~ /(?:^|;)ID=([^;]*)/;
        my $touched = 0;
        foreach my $attr (@attrs) {
            my $eq = index($attr, '=');
            next if $eq < 1;
            my $key = substr($attr, 0, $eq);
            next unless grep { $_ eq $key } @ID_ATTRS;
            my $value = substr($attr, $eq + 1);
            # a description is rewritten only when it is a feature ID (updateGFF.pl's fallback for
            # an unnamed gene), in either mode; real text stays as delivered
            next if $key eq 'Note' && !$feature_id{$value};
            # Prepend mode: a Name= is an ID only when it is a feature ID of this file (updateGFF.pl's
            # fallback: an unnamed mRNA's own ID, a gene named without a symbol its representative
            # transcript's -- left unprefixed, 15,575 Parastichopus genes showed 'rna-XM_...' in the
            # database, found 2026-10-30); a real symbol must stay as it is. Prefixing every
            # Name= gave Parastichopus 'parpar1_MOAP1' in the database and genes.gff while its
            # FASTAs said 'MOAP1' (found 2026-10-21, GFF_FASTA_ID_ALIGNMENT_PLAN.md (moop docs/plans/)). namesrc
            # starts with the name source, not an ID ("Ensembl_Homo_sapiens|RBBH_Homolog|<id>|..."),
            # so prepending to it only ever produced "parpar1_Ensembl_Homo_sapiens|...".
            if (!length $strip) {
                next if $key eq 'namesrc';
                next if $key eq 'Name' && !$feature_id{$value};
            }
            my $n;
            if (length $strip) {
                # Anchored, not global: the redundant string this was built for
                # (an organism-name prefix) only ever sits once, at the start.
                $n = ($value =~ s/^\Q$strip\E/$add/);
            }
            elsif (length $add && $value !~ /^\Q$add\E/) {
                # Prepend-only mode. An UNANCHORED s///g here would be a bug:
                # with $strip empty, Perl's empty-pattern-with-/g matches at
                # EVERY position, not just the front, so this must stay a
                # single anchored insert -- and the guard above is what makes a
                # second run a no-op (see PREPEND-ONLY MODE note above).
                $value = "$add$value";
                $n = 1;
            }
            next unless $n;
            $attr = "$key=$value";
            $touched = 1;
        }
        $changed++ if $touched;
        $field[8] = join(';', @attrs);
        print $out join("\t", @field), "\n";
    }
    close $in;
    close $out or die "Cannot finish $path.tmp: $!\n";
    rename "$path.tmp", $path or die "Cannot rename into $path: $!\n";
    return ($lines, $changed);
}

sub rewrite_fasta {
    my ($path) = @_;
    my (%before, %after);
    my ($records, $longest) = (0, 0);
    open my $in,  '<', $path       or die "Cannot open $path: $!\n";
    open my $out, '>', "$path.tmp" or die "Cannot write $path.tmp: $!\n";
    while (my $line = <$in>) {
        if ($line !~ /^>/) { print $out $line; next }
        $records++;
        chomp(my $header = $line);
        my ($id) = $header =~ /^>(\S+)/;
        $before{$id} = 1 if defined $id;
        # Only the ID token. The description after the first space is free text and
        # is left exactly as delivered.
        my $rest = $header;
        $rest =~ s/^>\S+//;
        my $new = defined $id ? $id : '';
        if (length $strip) {
            $new =~ s/^\Q$strip\E/$add/;
        }
        elsif (length $add && $new !~ /^\Q$add\E/) {
            $new = "$add$new";
        }
        $after{$new} = 1;
        $longest = length($new) if length($new) > $longest;
        print $out ">$new$rest\n";
    }
    close $in;
    close $out or die "Cannot finish $path.tmp: $!\n";

    # A prefix change that collapses two IDs into one would corrupt the gene set
    # silently, and that is exactly the class this whole exercise is about.
    my $n_before = scalar keys %before;
    my $n_after  = scalar keys %after;
    if ($n_after != $n_before) {
        unlink "$path.tmp";
        die "ERROR: $path -- rewriting '$strip' -> '$add' collapsed IDs: "
          . "$n_before distinct before, $n_after after. Nothing written.\n";
    }

    rename "$path.tmp", $path or die "Cannot rename into $path: $!\n";
    return ($records, $n_after, $longest);
}

main();
