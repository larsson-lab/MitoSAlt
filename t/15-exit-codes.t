# A failed step stops with exit code 2, input without usable MT alignments with exit code 3
use strict;
use warnings;
use Test::More;
use File::Copy qw(copy);
use File::Path qw(make_path);
use FindBin;
use lib "$FindBin::Bin/lib";
use MitoTest qw($DATA have workdir write_config run_mitosalt read_gz write_gz);

# The run stops before plotting, so the R packages are not needed
plan skip_all => 'needs bedtools and Rscript' unless have(qw(bedtools Rscript));

my $single = "$DATA/alignments/single.tab.gz";
my $fq = "$DATA/hg002_base_R1.fq.gz";

my @tab = read_gz($single);

my @cases = (
  # name, exit code, config keys, tab file lines, message
  ['a tool fails', 2, {clusterBed => 'false'}, undef, qr/Command failed/],
  ['first alignment row is cut short', 2, {}, [(grep { /^#/ } @tab), "300\tMT\t100\n", (grep { !/^#/ } @tab)], qr/first alignment row of .* has 3 columns/],
  ['no alignments', 3, {}, [grep { /^#/ } @tab], qr/No alignments in tab/],
  ['no alignment passes the thresholds', 3, {score_threshold => 100000}, undef, qr/passed the score and e-value thresholds/],
);

for my $script (qw(MitoSAlt.pl MitoSAlt_SE.pl)) {
  for my $case (@cases) {
    my ($name, $code, $set, $lines, $message) = @$case;
    my $dir = workdir();
    make_path("$dir/tab");
    if ($lines) { write_gz("$dir/tab/s1.tab.gz", @$lines) }
    else        { copy($single, "$dir/tab/s1.tab.gz") or die $! }
    my $config = write_config($dir, nu_mt => 'no', o_mt => 'no', i_del => 'yes', %$set);
    my @fastq = ($fq) x ($script eq 'MitoSAlt.pl' ? 2 : 1);

    my ($rc, $out) = run_mitosalt($dir, $script, $config, @fastq, 's1');
    is $rc, $code, "$script: $name: exit $code";
    like $out, $message, "$script: $name: message";

    open my $fh, '<', "$dir/log/s1.summary.tsv" or die $!;
    my $summary = do { local $/; <$fh> };
    like $summary, qr/^status\tfailed\nexit_code\t$code\n/, "$script: $name: summary";
  }
}

done_testing;
