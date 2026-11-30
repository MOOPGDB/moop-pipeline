#!/usr/bin/perl
use strict;
use warnings;

my ($prot_file, $cds_file) = @ARGV;
die "Usage: $0 <protein.aa.fa> <cds.nt.fa>\n" unless $prot_file && $cds_file;

# Build transcript_id -> CDS:protein_id map from protein FASTA.
# Ensembl-format headers: >XP_019850188.1 pep ... transcript:XM_019994629.1 ...
# A CDS FASTA may name transcripts without the version the protein FASTA gives them
# (Danio rerio GRCz11/20260404: >ENSDART00000164359 vs transcript:ENSDART00000164359.1),
# so each transcript is also found by its id without the version.
my (%tx2cds, %bare_tx2cds);
open my $prot, '<', $prot_file or die "Cannot open $prot_file: $!\n";
while (<$prot>) {
    next unless /^>/;
    chomp;
    my ($prot_id) = /^>(\S+)/;
    my ($tx_id)   = /\btranscript:(\S+)/;
    next unless defined $prot_id && defined $tx_id;
    $tx2cds{$tx_id} = "CDS:$prot_id";
    (my $bare_tx_id = $tx_id) =~ s/\.\d+$//;
    $bare_tx2cds{$bare_tx_id} = "CDS:$prot_id" if $bare_tx_id ne $tx_id;
}
close $prot;

# Every CDS record must find its protein (2026-11-30). This used to warn and keep the
# original header, so an unmatched record loaded with an ID MOOP never looks up -- its
# CDS sequence silently unreachable. Now it fails like rename_RefSeq_cds_fasta.pl does,
# and leaves $cds_file unchanged.
my ($records, $renamed, $unmatched) = (0, 0, 0);
my @unmatched_examples;
open my $in,  '<', $cds_file       or die "Cannot open $cds_file: $!\n";
open my $out, '>', "$cds_file.tmp" or die "Cannot write $cds_file.tmp: $!\n";
while (my $line = <$in>) {
    if ($line =~ /^>(\S+)(.*)/) {
        my ($tx_id, $rest) = ($1, $2);
        $records++;
        my $cds_id = $tx2cds{$tx_id} // $bare_tx2cds{$tx_id};
        if (defined $cds_id) {
            $renamed++;
            print $out ">$cds_id $tx_id$rest\n";
        } else {
            $unmatched++;
            push @unmatched_examples, $tx_id if @unmatched_examples < 5;
            print $out $line;
        }
    } else {
        print $out $line;
    }
}
close $in;
close $out or die "Cannot write $cds_file.tmp: $!\n";

printf STDERR "%s: %d record(s): %d renamed, %d UNMATCHED\n", $cds_file, $records, $renamed, $unmatched;
if ($unmatched) {
    unlink "$cds_file.tmp";
    die "ERROR: $unmatched of $records CDS record(s) have no protein in $prot_file (matched on\n"
      . "       transcript:<id>, with or without version). Those sequences would be UNREACHABLE\n"
      . "       from MOOP. $cds_file was NOT changed.\n"
      . "       Examples: " . join(', ', @unmatched_examples) . "\n";
}
rename "$cds_file.tmp", $cds_file or die "Cannot rename: $!\n";
