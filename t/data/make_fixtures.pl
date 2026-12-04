#!/usr/bin/env perl
# Builds test reads: real MT read pairs, plus simulated pairs from deleted or
# duplicated molecules at the fractions in scenarios.tsv.
#
#   make_fixtures.pl subsample --r1 R1.fq.gz --r2 R2.fq.gz --pairs 11000 --out hg002_base
#   make_fixtures.pl inject --base hg002_base --mt hg002_mt.fa --scenarios scenarios.tsv --outdir reads [--only single]
use strict;
use warnings;
use Getopt::Long;
use List::Util qw(shuffle sum);
use IO::Compress::Gzip qw($GzipError);
use IO::Uncompress::Gunzip qw($GunzipError);

my $mode = shift // '';
my %opt = (seed => 42, pairs => 11000, insert_mean => 427, insert_sd => 100);
GetOptions(\%opt, 'r1=s', 'r2=s', 'pairs=i', 'out=s', 'base=s', 'mt=s', 'scenarios=s',
           'outdir=s', 'only=s', 'seed=i', 'insert_mean=i', 'insert_sd=i') or exit 1;

if    ($mode eq 'subsample') { subsample() }
elsif ($mode eq 'inject')    { inject() }
else  { die "usage: $0 subsample|inject [options]\n" }

sub subsample {
  srand($opt{seed});
  my @pairs = read_pairs($opt{r1}, $opt{r2});
  my @keep = sort { $a <=> $b } (shuffle 0 .. $#pairs)[0 .. $opt{pairs} - 1];
  write_pairs($opt{out}, [@pairs[@keep]]);
  return;
}

sub inject {
  my $mt = read_fasta($opt{mt});
  my @base = read_pairs("$opt{base}_R1.fq.gz", "$opt{base}_R2.fq.gz");
  my @quals = grep { length == 151 } map { ($_->[0][1], $_->[1][1]) } @base;
  my ($events, $names) = read_scenarios($opt{scenarios});
  mkdir $opt{outdir};

  for my $name (@$names) {
    next if $opt{only} && $name ne $opt{only};
    srand($opt{seed} + sum(map { ord } split //, $name));
    my @ev = @{$events->{$name}};
    my @mol = ($mt, map { molecule($mt, @$_{qw(type start end)}) } @ev);
    my @frac = (1 - sum(0, map { $_->{pct} } @ev) / 100, map { $_->{pct} / 100 } @ev);
    # Pairs per molecule scale with its fraction times its length
    my @w = map { $frac[$_] * length $mol[$_] } 0 .. $#mol;
    my @n = map { int(@base * $_ / sum(@w) + 0.5) } @w;

    my @pairs = (shuffle @base)[0 .. $n[0] - 1];
    for my $i (1 .. $#mol) {
      push @pairs, simulate_pair($mol[$i], \@quals) for 1 .. $n[$i];
    }
    write_pairs("$opt{outdir}/$name", [shuffle @pairs]);
  }
  return;
}

# 1-based inclusive. del: start..end removed, start > end wraps through position 1.
# dup: start..end repeated in tandem.
sub molecule {
  my ($mt, $type, $start, $end) = @_;
  return substr($mt, 0, $end) . substr($mt, $start - 1) if $type eq 'dup';
  return substr($mt, $end, $start - 1 - $end) if $start > $end;
  return substr($mt, 0, $start - 1) . substr($mt, $end);
}

sub simulate_pair {
  my ($mol, $quals) = @_;
  my ($q1, $q2) = map { $quals->[int rand @$quals] } 1 .. 2;
  my $len = length $q1;
  my $insert = int($opt{insert_mean} + $opt{insert_sd} * gauss() + 0.5);
  $insert = $len + 30 if $insert < $len + 30;
  $insert = 800 if $insert > 800;
  my $frag = substr($mol x 2, int rand length $mol, $insert);
  my @reads = (substr($frag, 0, $len), substr(revcomp($frag), 0, $len));
  @reads = reverse @reads if rand() < 0.5;
  return [[add_errors($reads[0], $q1), $q1], [add_errors($reads[1], $q2), $q2]];
}

# Substitutions at the rate the Phred quality gives
sub add_errors {
  my ($seq, $qual) = @_;
  my @bases = split //, $seq;
  for my $i (0 .. $#bases) {
    next if rand() >= 10 ** (-(ord(substr($qual, $i, 1)) - 33) / 10);
    my @alt = grep { $_ ne $bases[$i] } qw(A C G T);
    $bases[$i] = $alt[int rand 3];
  }
  return join '', @bases;
}

sub gauss { return sqrt(-2 * log(1 - rand())) * cos(2 * 3.141592653589793 * rand()) }

sub revcomp { (my $s = reverse shift) =~ tr/ACGT/TGCA/; return $s }

sub read_fasta {
  my ($file) = @_;
  open my $fh, '<', $file or die "$file: $!\n";
  my $seq = join '', map { chomp; $_ } grep { !/^>/ } <$fh>;
  close $fh;
  return uc $seq;
}

sub read_scenarios {
  my ($file) = @_;
  open my $fh, '<', $file or die "$file: $!\n";
  my (%events, @names);
  while (<$fh>) {
    next if /^#/ || /^scenario\t/;
    chomp;
    my ($name, $type, $start, $end, $pct) = split /\t/;
    push @names, $name unless $events{$name};
    $events{$name} //= [];
    push @{$events{$name}}, {type => $type, start => $start, end => $end, pct => $pct} unless $type eq 'none';
  }
  close $fh;
  return (\%events, \@names);
}

sub read_pairs {
  my ($r1, $r2) = @_;
  my @a = read_fastq($r1);
  my @b = read_fastq($r2);
  die "$r1 and $r2 differ in read count\n" unless @a == @b;
  return map { [$a[$_], $b[$_]] } 0 .. $#a;
}

sub read_fastq {
  my ($file) = @_;
  my $fh = IO::Uncompress::Gunzip->new($file, MultiStream => 1) or die "$file: $GunzipError\n";
  my @reads;
  while (<$fh>) {
    my ($seq, undef, $qual) = map { scalar <$fh> } 1 .. 3;
    die "$file: truncated record\n" unless defined $qual;
    chomp($seq, $qual);
    push @reads, [$seq, $qual];
  }
  return @reads;
}

# Neutral read names, and gzip without name or time so output is reproducible
sub write_pairs {
  my ($prefix, $pairs) = @_;
  my @fh = map { IO::Compress::Gzip->new("${prefix}_R$_.fq.gz", Minimal => 1, Level => 9) or die "$GzipError\n" } 1 .. 2;
  my $i = 0;
  for my $pair (@$pairs) {
    my $name = sprintf 'r%06d', ++$i;
    print {$fh[$_]} "\@$name/", $_ + 1, "\n$pair->[$_][0]\n+\n$pair->[$_][1]\n" for 0 .. 1;
  }
  $_->close or die "$GzipError\n" for @fh;
  return;
}
