# Deletion calling (i_del) from stored LAST alignments: each injected event is called
use strict;
use warnings;
use Test::More;
use File::Copy qw(copy);
use File::Path qw(make_path);
use FindBin;
use lib "$FindBin::Bin/lib";
use MitoTest qw($DATA have have_r workdir write_config run_mitosalt read_tsv read_scenarios);

my @r = qw(Biostrings plotrix RColorBrewer);
plan skip_all => "needs bedtools and the R packages @r" unless have('bedtools') && have_r(@r);

my $events = read_scenarios();
my $fq = "$DATA/hg002_base_R1.fq.gz";

# script, tab file, scenario
my @runs = map { ['MitoSAlt.pl', $_, $_] } sort keys %$events;
push @runs, ['MitoSAlt_SE.pl', 'single_se', 'single'];

for my $run (@runs) {
  my ($script, $tab, $scenario) = @$run;
  my $name = "$script $tab";
  my $dir = workdir();
  make_path("$dir/tab");
  copy("$DATA/alignments/$tab.tab.gz", "$dir/tab/$tab.tab.gz") or die $!;
  my $config = write_config($dir, nu_mt => 'no', o_mt => 'no', i_del => 'yes');
  my @fastq = ($fq) x ($script eq 'MitoSAlt.pl' ? 2 : 1);

  my ($rc, $out) = run_mitosalt($dir, $script, $config, @fastq, $tab);
  is $rc, 0, "$name: exit 0" or diag $out;

  my $rows = read_tsv("$dir/indel/$tab.tsv");
  is scalar @$rows, scalar @{$events->{$scenario}}, "$name: number of events";

  for my $e (@{$events->{$scenario}}) {
    my ($row) = grep {
      $_->{'final.event'} eq $e->{call}
        && abs($_->{'final.start'} - $e->{call_start}) <= 2
        && abs($_->{'final.end'} - $e->{call_end}) <= 2
    } @$rows;
    ok $row, "$name: $e->{call} $e->{call_start}-$e->{call_end} called" or next;

    local $TODO = $scenario eq 'close50' ? 'reference reads undercounted when both breakpoints lie within one read'
                : $scenario =~ /^origin_/ ? 'heteroplasmy off for events next to position 1'
                : undef;
    cmp_ok abs($row->{heteroplasmy} - $e->{pct}), '<=', 6,
      "$name: heteroplasmy $row->{heteroplasmy} within 6 of $e->{pct}";
  }
}

done_testing;
