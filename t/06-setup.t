# Options of setup.sh; nothing is downloaded or built
use strict;
use warnings;
use Test::More;
use FindBin;
use lib "$FindBin::Bin/lib";
use MitoTest qw($ROOT);

delete @ENV{qw(HUMAN HINDEX MOUSE MINDEX THREADS)};

sub setup {
  my ($args) = @_;
  my $out = `'$ROOT/setup.sh' $args 2>&1`;
  return ($? >> 8, $out);
}

sub config {
  my ($file) = @_;
  open my $fh, '<', "$ROOT/$file" or die "$file: $!";
  return { map { /^(\w+)\s*=\s*(\S+)/ ? ($1 => $2) : () } <$fh> };
}

my $script = do { open my $fh, '<', "$ROOT/setup.sh" or die $!; local $/ = undef; <$fh> };

sub plan_is {
  my ($args, $expected) = @_;
  my ($rc, $out) = setup("$args --dry-run");
  is $rc, 0, "'$args': exit 0";
  is join(' ', $out =~ /^  (?:HUMAN|HINDEX|MOUSE|MINDEX)=(\w+)$/mg), $expected, "'$args': steps";
  return $out;
}

for my $case (['hg19_g1k', 'MT', 'human_mt_rCRS', 'config_human.txt'], ['mm10', 'NC_005089.1', 'mouse_mt', 'config_mouse.txt']) {
  my ($preset, $mt, $mt_name, $file) = @$case;
  my $cfg = config($file);
  is $cfg->{refchr}, $mt, "$file: refchr";
  is_deeply [@{$cfg}{qw(hsindex faindex lastindex mtfaindex gsize MT_fasta)}],
    [map { "genome/$_" } $preset, "$preset.fasta.fai", $mt_name, "$mt_name.fasta.fai", "$preset.size", "$mt_name.fasta"], "$file: names of the $preset files";
  like $script, qr/^  name=$preset mt=\Q$mt\E mt_name=$mt_name$/m, "setup.sh installs the names in $file";
}

plan_is('', 'yes yes yes yes');
plan_is('--species human', 'yes yes no no');
plan_is('--preset hg19_g1k', 'yes yes no no');
plan_is('--species mouse', 'no no yes yes');
plan_is('--preset mm10', 'no no yes yes');
plan_is('--species both', 'yes yes yes yes');
plan_is('--species none', 'no no no no');
plan_is('--skip HINDEX --skip MINDEX', 'yes no yes no');
like plan_is('--threads 3', 'yes yes yes yes'), qr/threads=3\b/, '--threads';
{
  local @ENV{qw(HINDEX THREADS)} = ('no', 4);
  like plan_is('', 'yes no yes yes'), qr/threads=4\b/, 'THREADS and steps from the environment';
}
my ($rc, $out) = (0, scalar `printf 'no\\n\\n\\n\\n5\\n' | '$ROOT/setup.sh' --interactive --dry-run 2>&1`);
like $out, qr/threads=5\b.*HUMAN=no\n  HINDEX=yes\n/s, '--interactive: answers and defaults';

for my $case (
  ['--preset x', qr/Unknown preset: x/], ['--species x', qr/Unknown species: x/], ['--skip x', qr/Unknown step: x/],
  ['--skip NONE', qr/Unknown step: NONE/], ['--bad', qr/Unknown option/], ['--name', qr/needs a value/],
  ['--species human --fasta x --mt M --name x', qr/--species cannot be used with --fasta/], ['--fasta x.fa --name x', qr/needed together/],
  ['--fasta nope.fa --mt M --name x', qr/not found or empty: nope\.fa/], ["--fasta '$0' --mt M --name 'a/b'", qr/--name may only/],
  ['--threads 0', qr/positive integer/],
) {
  my ($args, $message) = @$case;
  ($rc, $out) = setup($args);
  is $rc, 1, "'$args': exit 1";
  like $out, $message, "'$args': message";
}

done_testing;
