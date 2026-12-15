# Reads aligned in three pieces, two of them the halves of an alignment across position 1:
# the halves count as one piece and the breakpoints come from the other two
use strict;
use warnings;
use Test::More;
use File::Path qw(make_path);
use FindBin;
use lib "$FindBin::Bin/lib";
use MitoTest qw($DATA have have_r workdir write_config run_mitosalt write_gz);

my @r = qw(Biostrings plotrix RColorBrewer);
plan skip_all => "needs bedtools and the R packages @r" unless have('bedtools') && have_r(@r);

# LAST tab row: MT start and length, read name, start in the read
sub row {
  my ($start, $length, $name, $qstart) = @_;
  return join("\t", 300, 'MT', $start, $length, '+', 16569, $name, $qstart, $length, '+', 150, $length, 'mismap=1e-10') . "\n";
}

# Pieces in read order: MT start, length, start in the read
my %layouts = (
  # deletion 16350-16519, then across position 1
  real_first => [[16300, 50, 0], [16519, 50, 50], [0, 50, 100]],
  # across position 1, then deletion 50-300
  real_last  => [[16519, 50, 0], [0, 50, 50], [300, 50, 100]],
  # as real_first, with 8 unaligned bases between the first two pieces
  gap8       => [[16300, 50, 0], [16519, 50, 58], [0, 50, 108]],
  # first piece inside the second: deletion 16519-16562, mirroring the case of the second inside the first
  inside     => [[16522, 40, 0], [16519, 50, 40], [0, 50, 90]],
  # the halves are not next to each other in the read, so they are not one piece: read skipped
  apart      => [[0, 50, 0], [3000, 50, 50], [16519, 50, 100]],
);

my @rows;
for my $layout (sort keys %layouts) {
  for my $i (1 .. 5) {
    push @rows, map { row($_->[0], $_->[1], "${layout}_$i/1", $_->[2]) } @{$layouts{$layout}};
  }
}

# Breakpoints of each layout in indel/<tag>.breakpoint: "start-end (reads)"
sub breakpoints {
  my ($split_distance_threshold) = @_;
  my $dir = workdir();
  make_path("$dir/tab");
  write_gz("$dir/tab/f3.tab.gz", @rows);
  my $config = write_config($dir, nu_mt => 'no', o_mt => 'no', i_del => 'yes',
                            split_distance_threshold => $split_distance_threshold);
  my $fq = "$DATA/hg002_base_R1.fq.gz";
  my ($rc, $out) = run_mitosalt($dir, 'MitoSAlt.pl', $config, $fq, $fq, 'f3');
  is $rc, 0, "split_distance_threshold $split_distance_threshold: exit 0" or diag $out;
  unlike $out, qr/uninitialized/, "split_distance_threshold $split_distance_threshold: no uninitialized values";
  my %found;
  open my $fh, '<', "$dir/indel/f3.breakpoint" or die $!;
  while (<$fh>) {
    my (undef, $name, undef, $start, $end) = split /\t/;
    (my $layout = $name) =~ s/_\d+_\d+$//;
    $found{$layout}{"$start-$end"}++;
  }
  return ({map { my $l = $_; $l => join(', ', map { "$_ ($found{$l}{$_})" } sort keys %{$found{$l}}) } keys %found}, $out, $dir);
}

my ($found, $out, $dir) = breakpoints(5);
is $found->{real_first}, '16350-16519 (5)', 'real piece first: deletion 16350-16519';
is $found->{real_last},  '50-300 (5)',      'real piece last: deletion 50-300';
is $found->{gap8},       undef,             'split_distance_threshold 5: 8 unaligned bases, read dropped';
is $found->{inside},     '16519-16562 (5)', 'first piece inside the second: deletion 16519-16562';
is $found->{apart},      undef,             'halves apart in the read: read skipped';
like $out, qr/5 reads aligned in three pieces skipped/, 'halves apart in the read: skipped reads in the log';
open my $fh, '<', "$dir/log/f3.summary.tsv" or die $!;
like do { local $/; <$fh> }, qr/^three_piece_reads_skipped\t5$/m, 'halves apart in the read: skipped reads in the summary';

($found) = breakpoints(10);
is $found->{gap8}, '16350-16519 (5)', 'split_distance_threshold 10: 8 unaligned bases, read kept';

done_testing;
