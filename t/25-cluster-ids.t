# Cluster IDs join the start and end cluster numbers without a separator, so start/end
# clusters (46, 122) and (461, 22) both become "cluster46122" and their reads are merged.
use strict;
use warnings;
use Test::More;
use File::Path qw(make_path);
use FindBin;
use lib "$FindBin::Bin/lib";
use MitoTest qw($DATA have have_r workdir write_config run_mitosalt write_gz read_tsv);

my @r = qw(Biostrings plotrix RColorBrewer);
plan skip_all => "needs bedtools and the R packages @r" unless have('bedtools') && have_r(@r);

# 470 split reads, each with its own start and end cluster. Start ranks map to end ranks
# one to one, except that ranks 46 -> 122 and 461 -> 22 (and their partners) are swapped in.
# Breakpoints lie between the two origins, so every event is reported as a deletion.
my $n = 470;
my %end_rank = map { $_ => $_ } 1 .. $n;
@end_rank{46, 122, 461, 22} = (122, 46, 22, 461);
my $start = sub { 5800 + 10 * shift };
my $end   = sub { 10600 + 10 * shift };

# Two LAST tab rows per read: 50 bp ending at the start breakpoint, 50 bp from the end breakpoint
my @rows;
for my $rank (1 .. $n) {
  my $copies = ($rank == 46 || $rank == 461) ? 5 : 1;
  for my $copy (1 .. $copies) {
    my $name = sprintf 'r%03d_%d/1', $rank, $copy;
    my ($s, $e) = ($start->($rank), $end->($end_rank{$rank}));
    push @rows, join("\t", 300, 'MT', $s - 50, 50, '+', 16569, $name, 0,  50, '+', 100, 50, 'mismap=1e-10'),
                join("\t", 300, 'MT', $e,      50, '+', 16569, $name, 50, 50, '+', 100, 50, 'mismap=1e-10');
  }
}

my $dir = workdir();
make_path("$dir/tab");
write_gz("$dir/tab/clusters.tab.gz", map { "$_\n" } @rows);

my $config = write_config($dir, nu_mt => 'no', o_mt => 'no', i_del => 'yes');
my $fq = "$DATA/hg002_base_R1.fq.gz";
my ($rc, $out) = run_mitosalt($dir, 'MitoSAlt.pl', $config, $fq, $fq, 'clusters');
is $rc, 0, 'exit 0' or diag $out;

my @events = map { "$_->{'final.start'}-$_->{'final.end'} ($_->{'alt.reads'} reads)" }
             sort { $a->{'final.start'} <=> $b->{'final.start'} } @{read_tsv("$dir/indel/clusters.tsv")};
TODO: {
  local $TODO = 'cluster IDs collide';
  is_deeply \@events, ['6261-11820 (5 reads)', '10411-10820 (5 reads)'], 'two events, five reads each'
    or diag "called: @events";
}

done_testing;
