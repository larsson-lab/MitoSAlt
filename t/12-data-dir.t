# Relative database paths are read from $MITOSALT_DATA when it is set
use strict;
use warnings;
use Test::More;
use FindBin;
use lib "$FindBin::Bin/lib";
use MitoTest qw($DATA workdir write_config run_mitosalt);

my $fq = "$DATA/hg002_base_R1.fq.gz";
my $missing = qr/MT_fasta: file not found or empty/;

for my $script (qw(MitoSAlt.pl MitoSAlt_SE.pl)) {
  my @fastq = ($fq) x ($script eq 'MitoSAlt.pl' ? 2 : 1);
  my $run = sub {
    my ($data, %set) = @_;
    my $dir = workdir();
    my $config = write_config($dir, %set);
    local $ENV{MITOSALT_DATA} = $data;
    delete $ENV{MITOSALT_DATA} unless defined $data;
    my (undef, $out) = run_mitosalt($dir, $script, $config, @fastq, 's1');
    return $out;
  };

  like   $run->(undef, MT_fasta => 'rCRS.fa'), $missing, "$script: relative path, MITOSALT_DATA unset: read from the working directory";
  my $out = $run->($DATA, MT_fasta => 'rCRS.fa');
  unlike $out, $missing, "$script: relative path, MITOSALT_DATA set: read from MITOSALT_DATA";
  like   $out, qr/^MITOSALT_DATA: \Q$DATA\E$/m, "$script: MITOSALT_DATA is logged";
  unlike $run->('/nonexistent', MT_fasta => "$DATA/rCRS.fa"), $missing, "$script: absolute path is used as given";
}

done_testing;
