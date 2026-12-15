# How hplimit, mismap_threshold and flank act, and the retired and renamed keys, on the stored single alignments (one 20% deletion)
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

# mismap_threshold is compared with the LAST mismap value
my @mismap = map { s/mismap=\S+/mismap=0.001/r } @lines;
my ($rc, $rows) = run_single(\@mismap, mismap_threshold => 0.01);
is $rc, 0, 'mismap 0.001, mismap_threshold 0.01: exit 0';
is scalar @$rows, 1, 'mismap 0.001, mismap_threshold 0.01: event called';
($rc) = run_single(\@mismap, mismap_threshold => 0.0001);
is $rc, 3, 'mismap 0.001, mismap_threshold 0.0001: all alignments removed, exit 3';

# The old name evalue_threshold still works, with a warning
my $dir = workdir();
make_path("$dir/tab");
write_gz("$dir/tab/s1.tab.gz", @mismap);
my $config = write_config($dir, nu_mt => 'no', o_mt => 'no', i_del => 'yes', mismap_threshold => 0.0001);
{
  local @ARGV = ($config);
  local $^I = '';
  while (<>) { s/^mismap_threshold\b/evalue_threshold/; print }
}
my $log;
($rc, $log) = run_mitosalt($dir, 'MitoSAlt.pl', $config, $fq, $fq, 's1');
is $rc, 3, 'evalue_threshold 0.0001: used as mismap_threshold, exit 3';
like $log, qr/WARNING: Key 'evalue_threshold' is deprecated, use 'mismap_threshold'/, 'evalue_threshold: deprecation warning';

# The retired key sizelimit is still accepted, with a warning
$dir = workdir();
make_path("$dir/tab");
write_gz("$dir/tab/s1.tab.gz", @lines);
$config = write_config($dir, nu_mt => 'no', o_mt => 'no', i_del => 'yes');
{ open my $fh, '>>', $config or die $!; print {$fh} "sizelimit = 10000\n"; close $fh or die $! }
($rc, $log) = run_mitosalt($dir, 'MitoSAlt.pl', $config, $fq, $fq, 's1');
is $rc, 0, 'sizelimit: exit 0' or diag $log;
like $log, qr/WARNING: Key 'sizelimit' is not used and is ignored/, 'sizelimit: warning';

# flank sets the sequence shown around each breakpoint; the 13 bp repeat at the single deletion is found at any flank
for my $flank (15, 20) {
  my ($rc, $rows) = run_single(\@lines, flank => $flank);
  is $rc, 0, "flank $flank: exit 0";
  my ($row) = @$rows;
  like $row->{seq1} // '', qr/^[ACGT]{@{[$flank + 1]}}\*[ACGT]{$flank}$/, "flank $flank: $flank bases on each side of the breakpoint";
  is $row->{seq}, 'ACCTCCCTCACCA', "flank $flank: repeat at the breakpoints";
}

done_testing;
