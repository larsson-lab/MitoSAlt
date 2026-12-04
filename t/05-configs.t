# The shipped configs point to the same tools
use strict;
use warnings;
use Test::More;
use FindBin;
use lib "$FindBin::Bin/lib";
use MitoTest qw($ROOT);

sub tools {
  my ($file) = @_;
  open my $fh, '<', "$ROOT/$file" or die "$file: $!";
  my %tools;
  while (my $line = <$fh>) {
    last if $line =~ /^#DATABASES/;
    $tools{$1} = $2 if $line =~ /^(\w+)\s*=\s*(\S+)/;
  }
  return \%tools;
}

TODO: {
  local $TODO = 'config_mouse.txt has old LAST paths';
  is_deeply tools('config_mouse.txt'), tools('config_human.txt'), 'mouse and human configs name the same tools';
}

done_testing;
