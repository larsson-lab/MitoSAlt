# Optional key dbdir and option --dbdir: relative database paths are read from it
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
  # Runs with MT_fasta set as given and, if defined, a dbdir line appended
  my $run = sub {
    my ($dbdir, $mt_fasta, @option) = @_;
    my $dir = workdir();
    my $config = write_config($dir, MT_fasta => $mt_fasta);
    if (defined $dbdir) { open my $fh, '>>', $config or die $!; print {$fh} "dbdir = $dbdir\n"; close $fh or die $! }
    return run_mitosalt($dir, $script, @option, $config, @fastq, 's1');
  };

  my (undef, $out) = $run->(undef, 'rCRS.fa');
  like $out, $missing, "$script: no dbdir: relative path read from the working directory";

  (undef, $out) = $run->('', 'rCRS.fa');
  like $out, $missing, "$script: empty dbdir: relative path read from the working directory";

  (undef, $out) = $run->($DATA, 'rCRS.fa');
  unlike $out, $missing, "$script: dbdir set: relative path read from dbdir";
  like $out, qr/^Database directory: \Q$DATA\E$/m, "$script: dbdir is logged";

  (undef, $out) = $run->(workdir(), "$DATA/rCRS.fa");
  unlike $out, $missing, "$script: dbdir set: absolute path used as given";

  my $rc;
  ($rc, $out) = $run->('/nonexistent', 'rCRS.fa');
  is $rc, 1, "$script: dbdir not a directory: exit 1";
  like $out, qr/Key 'dbdir' .* is not a directory: '\/nonexistent'/, "$script: dbdir not a directory: message";

  (undef, $out) = $run->(undef, 'rCRS.fa', '--dbdir', $DATA);
  unlike $out, $missing, "$script: --dbdir: relative path read from it";

  (undef, $out) = $run->('/nonexistent', 'rCRS.fa', '--dbdir', $DATA);
  like $out, qr/^Database directory: \Q$DATA\E$/m, "$script: --dbdir overrides the key";

  for my $bad ('/nonexistent', '') {
    ($rc, $out) = $run->($DATA, 'rCRS.fa', '--dbdir', $bad);
    is $rc, 1, "$script: --dbdir '$bad': exit 1";
    like $out, qr/--dbdir is not a directory: '$bad'/, "$script: --dbdir '$bad': message";
  }
}

done_testing;
