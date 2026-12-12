# Mates of a pair that align at the same place are both kept
use strict;
use warnings;
use Test::More;
use File::Path qw(make_path);
use FindBin;
use lib "$FindBin::Bin/lib";
use MitoTest qw($DATA have have_r workdir write_config run_mitosalt write_gz);

my @r = qw(Biostrings plotrix RColorBrewer);
plan skip_all => "needs bedtools and the R packages @r" unless have('bedtools') && have_r(@r);

# Five pairs whose fragment is shorter than a read, so both mates are split the same way at
# deletion 5050-8000. The first piece differs in length between pairs, so they are not duplicates.
my @rows;
for my $i (1 .. 5) {
  my $first = 40 + $i;
  for my $mate (1, 2) {
    my $name = "p$i/$mate";
    push @rows, join("\t", 300, 'MT', 5050 - $first, $first, '+', 16569, $name, 0,      $first, '+', $first + 50, $first, 'mismap=1e-10') . "\n",
                join("\t", 300, 'MT', 8000,          50,     '+', 16569, $name, $first, 50,     '+', $first + 50, 50,     'mismap=1e-10') . "\n";
  }
}

my $dir = workdir();
make_path("$dir/tab");
write_gz("$dir/tab/mates.tab.gz", @rows);
my $config = write_config($dir, nu_mt => 'no', o_mt => 'no', i_del => 'yes');
my $fq = "$DATA/hg002_base_R1.fq.gz";
my ($rc, $out) = run_mitosalt($dir, 'MitoSAlt.pl', $config, $fq, $fq, 'mates');
is $rc, 0, 'exit 0' or diag $out;

my %mates;
open my $fh, '<', "$dir/indel/mates.breakpoint" or die $!;
while (<$fh>) {
  my (undef, $name, undef, $start, $end) = split /\t/;
  my ($mate) = $name =~ /_(\d+)$/;
  $mates{$mate}++ if "$start-$end" eq '5050-8000';
}
is $mates{1}, 5, 'mate 1 split at 5050-8000 in all five pairs';
is $mates{2}, 5, 'mate 2 split at 5050-8000 in all five pairs';

done_testing;
