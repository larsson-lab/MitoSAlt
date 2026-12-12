#!/usr/bin/env perl
#SINGLE-END ENTRY POINT KEPT FOR EXISTING COMMANDS: RUNS MitoSAlt.pl --single-end
use strict;
use warnings;
use FindBin qw($Bin);

exec($^X,"$Bin/MitoSAlt.pl",'--single-end',@ARGV) or die "Cannot run $Bin/MitoSAlt.pl: $!\n";
