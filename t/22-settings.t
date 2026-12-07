# How hplimit and evalue_threshold work today, on the stored single alignments (one 20% deletion)
use strict;
use warnings;
use Test::More;
use File::Path qw(make_path);
use FindBin;
use lib "$FindBin::Bin/lib";
use MitoTest qw($DATA have have_r workdir write_config run_mitosalt read_gz write_gz read_tsv);

my @r = qw(Biostrings plotrix RColorBrewer);
plan skip_all => "needs bedtools and the R packages @r" unless have('bedtools') && have_r(@r);

my @lines = read_gz("$DATA/alignments/single.tab.gz");
my $fq = "$DATA/hg002_base_R1.fq.gz";

# Runs MitoSAlt.pl on the given tab lines; returns the exit code and the called events
sub run_single {
  my ($lines, %set) = @_;
  my $dir = workdir();
  make_path("$dir/tab");
  write_gz("$dir/tab/s1.tab.gz", @$lines);
  my $config = write_config($dir, nu_mt => 'no', o_mt => 'no', i_del => 'yes', %set);
  my ($rc) = run_mitosalt($dir, 'MitoSAlt.pl', $config, $fq, $fq, 's1');
  return ($rc, read_tsv("$dir/indel/s1.tsv"));
}

# hplimit is a percentage
for my $case ([10, 1], [30, 0]) {
  my ($hplimit, $n) = @$case;
  my ($rc, $rows) = run_single(\@lines, hplimit => $hplimit);
  is $rc, 0, "hplimit $hplimit: exit 0";
  is scalar @$rows, $n, "hplimit $hplimit: $n event(s)";
}

# evalue_threshold is compared with the LAST mismap value
my @mismap = map { s/mismap=\S+/mismap=0.001/r } @lines;
my ($rc, $rows) = run_single(\@mismap, evalue_threshold => 0.01);
is $rc, 0, 'mismap 0.001, evalue_threshold 0.01: exit 0';
is scalar @$rows, 1, 'mismap 0.001, evalue_threshold 0.01: event called';
($rc) = run_single(\@mismap, evalue_threshold => 0.0001);
is $rc, 3, 'mismap 0.001, evalue_threshold 0.0001: all alignments removed, exit 3';

done_testing;
