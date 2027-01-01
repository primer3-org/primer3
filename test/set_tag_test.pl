#!/usr/bin/perl

# ======================================================================
# Tests the input and output without a file: ../src/set_tag_test (the
# source is set_tag_test.c) sets tags with p3_set_tag(), gets the results
# with p3_output_tags() and prints what the functions return and store. The
# output must be that in set_tag_output.
#
# Usage (from the test directory):
#   perl set_tag_test.pl [ --windows ] [ --valgrind ]
#
# Exit status: 0 if the test passed, another value otherwise.
#
# Copyright (c) 2026-2027 Andreas Untergasser
# This file is part of primer3 and is distributed under the terms of
# the GNU General Public License, version 2 or (at your option) any
# later version.  See the file LICENSE in the source distribution.
# ======================================================================

use strict;
use warnings 'all';
use Getopt::Long;

my $exe = '../src/set_tag_test';
my $expected_file = 'set_tag_output';
my $output_file = 'set_tag_output.tmp';
my $valgrind_log = 'set_tag.valg';

sub read_lines($);
sub find_valgrind();
sub check_output();
sub check_valgrind_log();
sub main();

main();

# The lines of a file without their line ends
sub read_lines($) {
    my ($file) = @_;
    open(my $fh, '<', $file) or die "Cannot open $file: $!\n";
    my @lines = <$fh>;
    close($fh);
    s/[\r\n]+$// for @lines;
    return @lines;
}

sub find_valgrind() {
    for my $path ('/usr/bin/valgrind', '/usr/local/bin/valgrind') {
        return $path if -x $path;
    }
    my $path = `which valgrind`;
    chomp($path);
    die "Cannot find valgrind\n" unless $path && -x $path;
    return $path;
}

# Returns the number of failures: 1 at the first line that differs
sub check_output() {
    my @expected = read_lines($expected_file);
    my @got = read_lines($output_file);
    my $count = @expected > @got ? @expected : @got;
    for my $i (0 .. $count - 1) {
        my $e = $i < @expected ? $expected[$i] : '(no more lines)';
        my $g = $i < @got ? $got[$i] : '(no more lines)';
        if ($e ne $g) {
            print "Difference in line ", $i + 1, " of $output_file [FAILED]\n";
            print "expected: $e\ngot:      $g\n";
            return 1;
        }
    }
    return 0;
}

# Returns the number of kinds of problems that valgrind found
sub check_valgrind_log() {
    my $log = join("\n", read_lines($valgrind_log));
    my $failures = 0;
    if ($log !~ /ERROR SUMMARY: 0 errors/) {
        print "valgrind found errors, see $valgrind_log [FAILED]\n";
        $failures++;
    }
    if ($log =~ /(definitely|possibly) lost: (?!0 bytes)/) {
        print "valgrind found leaks, see $valgrind_log [FAILED]\n";
        $failures++;
    }
    return $failures;
}

sub main() {
    my %args;
    $| = 1;

    print "\nTESTING THE INPUT AND OUTPUT WITHOUT A FILE",
        " (p3_set_tag, p3_output_tags)\n\n";

    if (!GetOptions(\%args, 'valgrind', 'windows')) {
        print "Usage: $0 [ --valgrind ] [ --windows ]\n";
        exit -1;
    }
    if ($args{'windows'} && $args{'valgrind'}) {
        print "$0: Cannot specify both --valgrind and --windows\n";
        exit -1;
    }
    if ($args{'windows'}) {
        $exe = '..\\src\\set_tag_test.exe';
    }
    die "Cannot execute $exe\n" unless -x $exe;

    my $cmd = "$exe > $output_file";
    if ($args{'valgrind'}) {
        unlink $valgrind_log;
        $cmd = find_valgrind() . ' --leak-check=yes --show-reachable=yes'
            . " --log-file=$valgrind_log $cmd";
    }

    my $failures = 0;
    print 'set_tag_test...';
    my $r = system($cmd);
    if ($r != 0) {
        print "$cmd ended with ", $r & 127 ? 'signal ' . ($r & 127)
            : 'exit status ' . ($r >> 8), " [FAILED]\n";
        $failures++;
    }
    $failures += check_output();
    $failures += check_valgrind_log() if $args{'valgrind'};

    if ($failures) {
        exit -1;
    }
    print "[OK]\n\n";
    exit 0;
}
