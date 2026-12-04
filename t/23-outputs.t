# Output columns, on the stored single alignments plus one read split in three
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

# A read across position 1 with a deletion 50-6000: 40 bp before position 1, then 50 bp and
# 61 bp. The 40 bp fragment is dropped, so the two fragments kept are 50 and 61 bp long.
# Columns: MT start, length, read start
for my $frag ([16529, 40, 0], [0, 50, 40], [6000, 61, 90]) {
  my ($start, $len, $read_start) = @$frag;
  push @lines, join("\t", 300, 'MT', $start, $len, '+', 16569,
                    'r999999/1', $read_start, $len, '+', 151, $len, 'mismap=1e-10') . "\n";
}

my $dir = workdir();
make_path("$dir/tab");
write_gz("$dir/tab/single.tab.gz", @lines);

my $config = write_config($dir, nu_mt => 'no', o_mt => 'no', i_del => 'yes');
my $fq = "$DATA/hg002_base_R1.fq.gz";
my ($rc, $log) = run_mitosalt($dir, 'MitoSAlt.pl', $config, $fq, $fq, 'single');
is $rc, 0, 'exit 0' or diag $log;

my $rows = read_tsv("$dir/indel/single.tsv");
TODO: {
  local $TODO = 'sample column holds indel/<sample>';
  is $rows->[0]{sample}, 'single', 'sample column holds the sample name';
}

open my $fh, '<', "$dir/indel/single.breakpoint" or die $!;
my ($bp) = grep { $_->[1] eq 'r999999_1' } map { chomp; [split /\t/] } <$fh>;
ok $bp, 'three-fragment read in .breakpoint';
TODO: {
  local $TODO = '.breakpoint lengths are from the three fragments';
  is "@{$bp // []}[5, 6]", '50 61', 'fragment lengths are those of the two kept';
}

done_testing;
