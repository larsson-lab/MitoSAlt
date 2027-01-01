# setup.sh installs a small nuclear + MT genome
use strict;
use warnings;
use Test::More;
use FindBin;
use lib "$FindBin::Bin/lib";
use MitoTest qw($ROOT $DATA have workdir write_gz);

my @tools = qw(samtools faSize faSomeRecords lastdb hisat2-build);
plan skip_all => "needs @tools" unless have(@tools);
delete @ENV{qw(HUMAN HINDEX MOUSE MINDEX THREADS)};

sub slurp { my ($file) = @_; open my $fh, '<', $file or return ''; local $/ = undef; return scalar <$fh> }
sub bases { my ($fasta) = @_; $fasta =~ s/^>.*\n//mg; $fasta =~ s/\s//g; return uc $fasta }

my $dir = workdir();
my $mt = slurp("$DATA/rCRS.fa");
$mt =~ s/^>.*/>chrM test/;
srand 1;
my $nuclear = join '', map { (qw(A C G T))[rand 4] } 1 .. 3000;
my $genome = ">chr1\n$nuclear\n$mt>chrMT_like\n$nuclear\n";

# Trailing zeros after the gzip stream, as in the 1000 Genomes file
write_gz("$dir/in.fa.gz", $genome);
open my $fh, '>>', "$dir/in.fa.gz" or die $!;
print {$fh} "\0" x 20, "trailing";
close $fh or die $!;

# Called through a symlink, with relative paths
symlink "$ROOT/setup.sh", "$dir/mitosalt-setup" or die $!;
my $out = `cd '$dir' && ./mitosalt-setup --fasta in.fa.gz --mt chrM --name small --dbdir 'my db' --threads 2 2>&1`;
is $?, 0, 'exit 0' or diag $out;
my $g = "$dir/my db/genome";
is slurp("$g/small.fasta"), $genome, 'genome FASTA';
is bases(slurp("$g/small_mt.fasta")), bases($mt), 'MT FASTA has the MT contig only';
is slurp("$g/small.size"), "chr1\t3000\nchrMT_like\t3000\n", '.size: every contig but the MT one';
ok -s "$g/$_", $_ for qw(small.fasta.fai small_mt.fasta.fai small.1.ht2 small_mt.prj);
is_deeply [glob "'$g/.setup.*'"], [], 'no temporary files left';
my %cfg = $out =~ /^(\w+) = (.+)$/mg;
is $cfg{refchr}, 'chrM', 'printed refchr';
is $cfg{msize}, 16569, 'printed msize';
ok -s "$cfg{dbdir}/$cfg{$_}", "printed $_ exists in the printed dbdir" for qw(faindex mtfaindex gsize MT_fasta);
like slurp("$dir/my db/log/setup.log"), qr/^msize = 16569$/m, 'log is complete';

$out = `cd '$dir' && ./mitosalt-setup --fasta in.fa.gz --mt MT --name wrong --dbdir db2 2>&1`;
is $? >> 8, 1, 'wrong MT contig: exit 1';
like $out, qr/No contig 'MT' in the FASTA, first contigs: chr1 chrM chrMT_like/, 'wrong MT contig: message';
is_deeply [glob "$dir/db2/genome/*"], [], 'wrong MT contig: nothing installed';

$out = `cd '$dir' && ./mitosalt-setup --species human --skip HUMAN --dbdir db2 2>&1`;
is $? >> 8, 1, 'index without the genome: exit 1';
like $out, qr/hg19_g1k\.fasta not found, install the genome first/, 'index without the genome: message';

write_gz("$dir/cut.fa.gz", $genome);
truncate "$dir/cut.fa.gz", int(0.5 * -s "$dir/cut.fa.gz") or die $!;
$out = `cd '$dir' && ./mitosalt-setup --fasta cut.fa.gz --mt chrM --name cut --dbdir db3 2>&1`;
is $? >> 8, 1, 'truncated gzip: exit 1';
like $out, qr/Cannot decompress/, 'truncated gzip: message';

done_testing;
