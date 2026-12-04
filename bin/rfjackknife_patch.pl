#!/usr/bin/env perl
# Author: Victoria Begley (begley@ebi.ac.uk)
# License: MIT
# Writes a copy of rf-jackknife (RNA Framework 2.9.8) that weights every reference structure once and steps command-line ranges exactly (dincarnato/RNAFramework#101); exits 3 without output if an edit no longer matches.
# Usage: rfjackknife_patch.pl <rf-jackknife> <patched copy>
use strict;
use warnings;

my ($in, $out) = @ARGV;
die "usage: rfjackknife_patch.pl <rf-jackknife> <patched copy>\n" unless (defined $out);
open(my $fh, "<", $in) or die "$in: $!\n";
my $src = do { local $/; <$fh> };
close($fh);

my @edits = (
    # empty the shared FMI list after each reference, so earlier references are not added to the grid again for every later one
    [ "references weighted once",
      "        push(\@{\$table{\$_->[0]}->{\$_->[1]}}, \$_->[2]) for (\@results);\n",
      "        push(\@{\$table{\$_->[0]}->{\$_->[1]}}, \$_->[2]) for (\@results);\n        \@results = ();\n" ],
    # step exactly, as with the default steps: a step given on the command line is a string and was added in floating point, so 0,5 by 0.2 stopped at 4.8
    [ "exact steps",
      "\$sstep ||= 0.2;\n",
      "\$sstep ||= 0.2;\n\$istep = Math::BigFloat->new(\$istep);\n\$sstep = Math::BigFloat->new(\$sstep);\n" ],
);

for my $e (@edits) {
    my ($name, $from, $to) = @{$e};
    my $n = () = $src =~ /\Q$from\E/g;
    if ($n != 1) { print STDERR "rfjackknife_patch.pl: '$name' matched $n times, expected 1; not patching\n"; exit 3; }
    $src =~ s/\Q$from\E/$to/;
}

open(my $oh, ">", $out) or die "$out: $!\n";
print $oh $src;
close($oh);
