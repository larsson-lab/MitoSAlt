package MitoTest;
use strict;
use warnings;
use Exporter 'import';
use File::Temp qw(tempdir);
use IO::Compress::Gzip qw($GzipError);
use IO::Uncompress::Gunzip qw($GunzipError);
use FindBin;

our @EXPORT_OK = qw($ROOT $DATA have have_r workdir write_config run_mitosalt read_gz write_gz read_tsv read_scenarios);

our $ROOT = "$FindBin::Bin/..";
our $DATA = "$FindBin::Bin/data";

# Tools as found in PATH; MitoSAlt accepts a command with arguments
my %TOOLS = (
  hisat2 => 'hisat2', lastal => 'lastal', lastsp => 'last-split', mfcv => 'maf-convert',
  samtools => 'samtools', gcov => 'bedtools genomecov', intersectBed => 'bedtools intersect',
  sortBed => 'bedtools sort', clusterBed => 'bedtools cluster', bg2bw => 'bedGraphToBigWig',
);

sub have {
  for my $cmd (@_) {
    return 0 unless grep { -x "$_/$cmd" } split /:/, $ENV{PATH};
  }
  return 1;
}

sub have_r {
  return 0 unless have('Rscript');
  my $pkgs = join ',', map { "'$_'" } @_;
  return system('Rscript', '-e', "quit(status = !all(sapply(c($pkgs), requireNamespace, quietly = TRUE)))") == 0;
}

# Removed after the test unless KEEP=1
sub workdir {
  my $dir = tempdir('mitosalt-test-XXXX', TMPDIR => 1, CLEANUP => !$ENV{KEEP});
  Test::More::diag("kept: $dir") if $ENV{KEEP};
  return $dir;
}

# config_human.txt with tools from PATH, the test reference, and the given keys replaced
sub write_config {
  my ($dir, %set) = @_;
  %set = (%TOOLS, MT_fasta => "$DATA/rCRS.fa", threads => 2, cn_mt => 'no', %set);
  open my $in, '<', "$ROOT/config_human.txt" or die $!;
  open my $out, '>', "$dir/config.txt" or die $!;
  while (my $line = <$in>) {
    $line = "$1 = $set{$1}\n" if $line =~ /^(\w+)\s*=/ && exists $set{$1};
    print {$out} $line;
  }
  close $out or die $!;
  return "$dir/config.txt";
}

# Runs a script in $dir; returns its exit code and output
sub run_mitosalt {
  my ($dir, $script, @args) = @_;
  my $cmd = join ' ', map { "'$_'" } $^X, "$ROOT/$script", @args;
  my $out = `cd '$dir' && $cmd 2>&1`;
  return ($? >> 8, $out);
}

sub read_gz {
  my ($file) = @_;
  my $gz = IO::Uncompress::Gunzip->new($file) or die "$GunzipError\n";
  return <$gz>;
}

sub write_gz {
  my ($file, @lines) = @_;
  my $gz = IO::Compress::Gzip->new($file) or die "$GzipError\n";
  print {$gz} @lines;
  $gz->close or die "$GzipError\n";
  return;
}

# Rows of a MitoSAlt TSV as hashes keyed by column name; none if the file is missing
sub read_tsv {
  my ($file) = @_;
  open my $fh, '<', $file or return [];
  chomp(my $header = <$fh> // '');
  my @cols = split /\t/, $header;
  my @rows;
  while (my $line = <$fh>) {
    chomp $line;
    my %row;
    @row{@cols} = split /\t/, $line;
    push @rows, \%row;
  }
  return \@rows;
}

# Injected events per scenario, from data/scenarios.tsv
sub read_scenarios {
  open my $fh, '<', "$DATA/scenarios.tsv" or die $!;
  my %events;
  while (my $line = <$fh>) {
    next if $line =~ /^(#|scenario\t)/;
    chomp $line;
    my %e;
    @e{qw(scenario type start end pct call call_start call_end)} = split /\t/, $line;
    $events{$e{scenario}} //= [];
    push @{$events{$e{scenario}}}, \%e unless $e{type} eq 'none';
  }
  return \%events;
}

1;
