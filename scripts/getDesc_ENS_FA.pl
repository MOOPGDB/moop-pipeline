#!/usr/bin/perl
use strict;
use warnings;

#for i in ~/dbs/ensembl/release-105/*pep* ;do grep '>' $i | perl -p -e 's/>(\S+).+description:(.+)/$1\t$2/' ; done
#>ENSGALP00000071091.1 pep scaffold:GRCg6a:KZ626833.1:112024:112371:-1 gene:ENSGALG00000050515.1 transcript:ENSGALT00000093220.1 gene_biotype:IG_V_gene transcript_biotype:IG_V_gene description:collagen alpha-2(IV) chain-like [Source:NCBI gene;Acc:107051274]
# >sp|Q6GZX3|002L_FRG3G Uncharacterized protein 002L OS=Frog virus 3 (isolate Goorha) OX=654924 GN=FV3-002L PE=4 SV=1

my $fa = shift;
open FA, $fa or die "cant open fasta : $fa $!\n";
while(my $line = <FA>){
  chomp $line;
  next unless $line =~ /^>(\S+)/;
  my $header = $1;
  my $id=$header;
  my $desc = 'none';
  ## 2026-11-30: UniProt now takes tr| as well as sp|, and a header that does not fit keeps
  ## its own id and 'none' (it used to print an empty id). Ensembl takes description: from
  ## ANY header -- it used to need an id starting with E, so every C. elegans (Y110A7A.10.1),
  ## Drosophila (FBpp...), Arabidopsis (AT5G...) and yeast (YPL071C) protein got 'none'.
  if ($header =~ /^(?:sp|tr)\|/) { # UniProt
    if ($line =~ /^>(?:sp|tr)\|(\w+)\|\S+\s+(.+)/) {
      ($id, $desc) = ($1, $2);
    }
  } elsif ($line =~ /\sdescription:(.+)/) { # Ensembl
    $desc = $1;
  }
  my $gene = '';
  if ($line =~ /gene:(\S+)/){
    $gene = $1;
  }
  # no gene_symbol: leave it empty -- falling back to the protein id made names like
  # "ENSP00000490264.2: novel ... protein"
  my $sym = '';
  if ($line =~ /gene_symbol:(\S+)/){
   $sym = $1;
  }
  print "$id\t$desc\t$sym\n";
}
