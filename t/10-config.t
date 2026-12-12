# Invalid input and configuration stop with exit code 1 and say why
use strict;
use warnings;
use Test::More;
use FindBin;
use lib "$FindBin::Bin/lib";
use MitoTest qw($DATA workdir write_config run_mitosalt);

my $fq = "$DATA/hg002_base_R1.fq.gz";

my @cases = (
  ['missing configuration file', {}, {config => 'none.txt'}, qr/Configuration file not found/],
  ['missing FASTQ file',         {}, {fastq => 'none.fq.gz'}, qr/not found or empty: none\.fq\.gz/],
  ['invalid study name',         {}, {tag => 'a/b'},          qr/may only contain/],
  ['missing key',                {hplimit => ''},             {}, qr/Missing keys .*: hplimit/],
  ['step not yes or no',         {i_del => 'maybe'},          {}, qr/'i_del' .* must be 'yes' or 'no'/],
  ['value not a number',         {flank => 'abc'},            {}, qr/must be numbers: flank = 'abc'/],
  ['score not a whole number',   {score_threshold => 80.5},   {}, qr/'score_threshold' .* must be a whole number/],
  ['invalid step combination',   {nu_mt => 'yes', enriched => 'yes'}, {}, qr/Invalid STEPS combination .*: nu_mt = yes needs enriched = no \(/],
  ['o_mt without a mapping step', {nu_mt => 'no', enriched => 'no'},  {}, qr/o_mt = yes without nu_mt needs enriched = yes/],
  ['two broken step rules',      {nu_mt => 'no', cn_mt => 'yes'},     {}, qr/o_mt = yes without nu_mt .*; cn_mt = yes needs nu_mt = yes and o_mt = yes/],
  ['i_del without a tab file',   {nu_mt => 'no', o_mt => 'no'},       {}, qr{tab/s1\.tab\.gz not found}],
  ['old and new name of mismap_threshold', {}, {append => "evalue_threshold = 0.00001\n"}, qr/both mismap_threshold and its old name evalue_threshold/],
);

for my $script (qw(MitoSAlt.pl MitoSAlt_SE.pl)) {
  my ($rc, $out) = run_mitosalt(workdir(), $script);
  is $rc, 1, "$script: no arguments";

  for my $case (@cases) {
    my ($name, $set, $arg, $message) = @$case;
    my $dir = workdir();
    my $config = $arg->{config} // write_config($dir, %$set);
    if ($arg->{append}) { open my $fh, '>>', $config or die $!; print {$fh} $arg->{append}; close $fh or die $! }
    my @fastq = ($arg->{fastq} // $fq) x ($script eq 'MitoSAlt.pl' ? 2 : 1);
    ($rc, $out) = run_mitosalt($dir, $script, $config, @fastq, $arg->{tag} // 's1');
    is $rc, 1, "$script: $name: exit 1";
    like $out, $message, "$script: $name: message";
  }
}

# Paired-end unless --single-end (or --se) is given; the argument count must match the mode
my $dir = workdir();
my $config = write_config($dir);
for my $case (
  ['single-end with two FASTQ files', ['--single-end', $config, $fq, $fq, 's1'], qr/Expected 3 arguments, got 4/],
  ['paired-end with one FASTQ file',  [$config, $fq, 's1'],                       qr/Expected 4 arguments, got 3 \(for single-end reads add --single-end\)/],
  ['unknown option',                  ['--paired', $config, $fq, $fq, 's1'],      qr/Invalid option/],
  ['--se with a missing FASTQ file',  ['--se', $config, 'none.fq.gz', 's1'],      qr/FASTQ file not found or empty: none\.fq\.gz/],
) {
  my ($name, $args, $message) = @$case;
  my ($rc, $out) = run_mitosalt($dir, 'MitoSAlt.pl', @$args);
  is $rc, 1, "MitoSAlt.pl: $name: exit 1";
  like $out, $message, "MitoSAlt.pl: $name: message";
}

done_testing;
