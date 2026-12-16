#!/usr/bin/perl
# Usage: perl thal_test.pl [ --valgrind ]
# This is the driver for tests of thal (thal.{c,h}, using in the wrapper
# C program ntthal (coded in ntthal_main.c)

# ======================================================================
# (c) Copyright 1996,1997,1998,1999,2000,2001,2004,2006,2007, 2008, 2009
# Whitehead Institute for Biomedical Research, Steve Rozen, 
# Andreas Untergasser and Helen Skaletsky
# All rights reserved.
# 
#   This file is part of the primer3 suite and the thal library.
#
#   The primer3 suite is free software; you can
#   redistribute it and/or modify it under the terms of the GNU
#   General Public License as published by the Free Software Foundation;
#   either version 2 of the License, or (at your option) any later
#   version.
#
#   This software is distributed in the hope that it will be useful,
#   but WITHOUT ANY WARRANTY; without even the implied warranty of
#   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#   GNU General Public License for more details.
#
#   You should have received a copy of the GNU General Public License
#   along with this file (file gpl-2.0.txt in the source distribution); if
#   not, write to the Free Software Foundation, Inc., 51 Franklin St,
#   Fifth Floor, Boston, MA 02110-1301 USA
# 
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
# "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
# LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
# A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
# OWNERS OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
# SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
# LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
# DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
# THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
# (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
# OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
# ======================================================================

use strict;
use warnings 'all';
use Getopt::Long;
use Carp;
use POSIX; # For testing wait / system return value, e.g. WIFSIGNALED, WTERMSIG.....
use Config; # To get the number for SIGINT
use IO::Handle; # For autoflush

our $test_count = 0;
our $exit_status = 0;
our $do_valgrind;

our %signo;

our $valgrind_exe = "/usr/bin/valgrind";
our $valgrind_format;
our $winFlag;
our $exe = '../src/ntthal';

sub perldiff($$);
sub main();
# Call system() with warnings turned off; needed for ActiveState / MS Windows.
sub _nowarn_system($); 

main();

sub runtest($$$$$$) {
    my ($desc, $ntthal_args, $infile, $benchfile, $outfile, $interactive) = @_;
    print $desc, '...';
    open Q, $infile or confess "open $infile: $!";
    my $errfile = "$outfile.err";

    # Reopen STDOUT to get all ntthal output in one file
    open OLDOUT, ">&STDOUT" or confess "Cannot dup STDOUT: $!";
    open OLDERR, ">&" , \*STDERR or confess "Cannot dup STDERR: $!";
    open STDOUT, '>', $outfile or confess "open STDOUT '>' $outfile: $!";
    # Unbuffered, so that EXIT lines stay in order with the program output
    STDOUT->autoflush(1);
    open STDERR, '>', $errfile or confess "open STDERR '>' $errfile $!";
    while (my $in = <Q>) {
        # Lines starting with # describe the lines below them
        next if $in =~ /^\s*#/;
        $test_count++;
        my $valgrind_prefix
            = $do_valgrind ? sprintf($valgrind_format, $test_count) : '';
        my $cmd = "";
        if ($interactive) {
            # extract the input sequence(s)
            my $input1 = "";
            my $input2 = "";
            my $inputs = "";
            if ($in =~ m/-s1 ([ACTGNactgn]+)/) {
                $input1 .= $1;
                $inputs .= $1;
                $in =~ s/-s1 ([ACTGNactgn]+)//;
            }
            if ($in =~ m/-s2 ([ACTGNactgn]+)/) {
                $input2 .= $1;
                $inputs .= $1;
                $in =~ s/-s2 ([ACTGNactgn]+)//;
            }
            if (($input1 ne "") && ($input2 ne "")) {
                $inputs = $input1 . "," . $input2;
                if ($in =~ m/HAIRPIN/) {
                    $inputs = $input1;
                }
            }
            $in =~ s/ +/ /g;
            $in =~ s/\n//g;
            # write to a temp file
            my $tmpfile = "thal_interactive_input_commandline.tmp";
            open INFILE, ">", $tmpfile or confess "open INFILE '>' $tmpfile $!";
            print INFILE "$inputs\n";
            close INFILE;

            $cmd = "$valgrind_prefix $exe $ntthal_args $in -i < $tmpfile";
        }
        else {
            $cmd = "$valgrind_prefix $exe $ntthal_args $in";
        }
        my $r = _nowarn_system($cmd);
        # Record failing calls so that error cases are part of the comparison
        if ($winFlag) {
            $r = $r >> 8;
        }
        if ($r != 0) {
            print "EXIT=$r\n";
        }
    }
    close Q;
    open STDOUT, ">&OLDOUT" or confess "Cannot dup OLDOUT: $!";
    open STDERR, ">&OLDERR" or confess "Cannot dup OLDERR: $!";
    close OLDERR;
    close OLDOUT;
    my $r = perldiff $benchfile, $outfile;
    if ($r == 0) {
        print "[OK]\n";
    } else {
        print "[FAILED]\n";
        $exit_status = -1;
    }
}

sub run_batch_test($$$$$) {
    my ($desc, $ntthal_args, $infile, $benchfile, $outfile) = @_;
    print $desc, '...';
    my $errfile = "$outfile.err";

    # Reopen STDOUT to get all ntthal output in one file
    open OLDOUT, ">&STDOUT" or confess "Cannot dup STDOUT: $!";
    open OLDERR, ">&" , \*STDERR or confess "Cannot dup STDERR: $!";
    open STDOUT, '>', $outfile or confess "open STDOUT '>' $outfile: $!";
    # Unbuffered, so that EXIT lines stay in order with the program output
    STDOUT->autoflush(1);
    open STDERR, '>', $errfile or confess "open STDERR '>' $errfile $!";
    $test_count++;
    my $valgrind_prefix 
    = $do_valgrind ? sprintf($valgrind_format, $test_count) : '';
    my $cmd = "$valgrind_prefix $exe $ntthal_args -i < $infile";
    my $r = _nowarn_system($cmd);
    # Record a failing call so that it is part of the comparison
    if ($winFlag) {
        $r = $r >> 8;
    }
    if ($r != 0) {
        print "EXIT=$r\n";
    }
    open STDOUT, ">&OLDOUT" or confess "Cannot dup OLDOUT: $!";
    open STDERR, ">&OLDERR" or confess "Cannot dup OLDERR: $!";
    close OLDERR;
    close OLDOUT;
    $r = perldiff $benchfile, $outfile;
    if ($r == 0) {
        print "[OK]\n";
    } else {
        print "[FAILED]\n";
        $exit_status = -1;
    }
}

sub main() {
    # Signal numbers by name, for the Ctrl-C check in _nowarn_system()
    if (defined $Config{sig_name}) {
        my $i = 0;
        for my $name (split(' ', $Config{sig_name})) {
            $signo{$name} = $i;
            $i++;
        }
    }

    my %args;

    # select STDERR;
    $| = 1;

    if (!GetOptions(\%args,
                    'valgrind',
                    'windows',
                    )) {
        print "Usage: $0 [ --valgrind ] [ --windows ]\n";
        exit -1;
    }

    $winFlag = defined $args{'windows'};
    $do_valgrind = $args{'valgrind'};
    if ($winFlag && $do_valgrind) {
        print "$0: Cannot specify both --valgrind and --windows\n";
        exit -1;
    }

    if ($do_valgrind) { 
        if (!-x $valgrind_exe) {
            print "Cannot find $valgrind_exe; will try `/usr/local/bin/valgrind`\n";
            $valgrind_exe = "/usr/local/bin/valgrind";
        }
        if (!-x $valgrind_exe) {
            warn "Cannot find $valgrind_exe; will try `which valgrind`\n";
            $valgrind_exe= `which valgrind`;
            chomp($valgrind_exe);
            if (!$valgrind_exe || ! -x $valgrind_exe) {
                die "Cannot execute $valgrind_exe";
            }
        }
    }

    $valgrind_format
        = "$valgrind_exe --leak-check=yes "
        . " --show-reachable=yes --log-file=ntthal.%0.4d.valg ";
    # Logs of an earlier run would be checked, too
    unlink glob('ntthal.*.valg') if $do_valgrind;

    if ($winFlag) {
        $exe = '..\\src\\ntthal.exe';
    }

    # Look for the ntthal executable
    die "Cannot execute $exe" unless -x $exe;

    my $valgrind_prefix = $do_valgrind ? sprintf($valgrind_format, $test_count) : '';

    # ==================================================
    # First test
    # Test error handling on over-long input sequence:
    # For some reasons it does not work on github actions, no clue why - so I removed the test
    if (!($winFlag)) {
        print "Error handling of too-long sequence...\n";
        my $cmd = "$valgrind_prefix $exe -s1 ACGTGTTCGTCGTAGACGTGTTCGTCGTAGACGTGTTCGTCGTAGACGTGTTCGTCGTAGTG -s2 ACGTGTTCGTCGTATGACGTGTTCGTCGTAGACGTGTTCGTCGTAGACGTGTTCGTCGTAG -a ANY > thal.tmp 2>&1";
        my $r = _nowarn_system($cmd);
        open X, 'thal.tmp';         # Get the test output
        my @foo = <X>;              # Snarf it
        close X;
        # Check the exit code and the output.....
        if ($r == 4 && defined $foo[0]
            && $foo[0] eq "Error: Both sequences longer than 60 for thermodynamic alignment\n") {
            print "1................................... [OK]\n"
        } else {
            print "$foo[0]\n1.................................. [FAILED]\n";
            $exit_status = -1;
        }
        unlink("thal.tmp");
    }
    # ==================================================
    # Additional tests using runtest()
    runtest("Default implementations + alignment",
            "",  "thal_input", 'thal_output',
            'thal_output.tmp', 0);

    runtest("Default implementations + NO alignment 1",
            "-r",  'thal_input', 'thal_temp_output',
            'thal_temp_output.tmp', 0);

    runtest("Default implementations + NO alignment 2",
            "-r", "thal_long_input", 'thal_long_temp_output',
            "thal_long_temp_output.tmp", 0);

    # Run as interactive
    runtest("Default implementations + alignment (interactive)",
            "",  "thal_input", 'thal_output',
            'thal_output_i.tmp', 1);

    runtest("Default implementations + NO alignment 1 (interactive)",
            "-r",  'thal_input', 'thal_temp_output',
            'thal_temp_output_i.tmp', 1);

    runtest("Default implementations + NO alignment 2 (interactive)",
            "-r", "thal_long_input", 'thal_long_temp_output',
            "thal_long_temp_output_i.tmp", 1);
    # ==================================================
    # Additional tests using run_batch_test()
    # -dv 0 -n 0.8 are the salt defaults of ntthal before release 3.0.0
    run_batch_test("Default implementations + alignment (interactive batch inputs)",
        "-dv 0 -n 0.8", "thal_batch_input", "thal_batch_output",
        "thal_batch_output.tmp");
    run_batch_test("Default implementations + alignment + HAIRPIN (interactive batch inputs)",
        "-a HAIRPIN -dv 0 -n 0.8", "thal_batch_hairpin_input", "thal_batch_hairpin_output",
        "thal_batch_hairpin_output.tmp");


    # ================================================== 
    # If we were running under valgrind to look for memory-related
    # errors (reading uninitialized memory, writing off the end of
    # an array, etc) or leaks, then we look through the valgrind
    # logs to summarize errors and leaks.
    if ($do_valgrind) {
        # Assume this is Unix/Linux environment, so
        # we have grep.
        my $r = system "grep ERROR ntthal.*.*valg* | grep -v 'ERROR SUMMARY: 0 errors'";
        if (!$r) { # !$r because grep returns 0 if something is found,
            # and if something is found, we have a problem.
            print "\nValgrind errors found [FAILED]\n";
            $exit_status = -1;
        }
        $r = system "grep 'definitely lost' ntthal.*.*valg* | grep -v ' 0 bytes'";
        if (!$r) {
            print "\nValgrind leaks (definitely lost) found [FAILED]\n";
            $exit_status = -1;
        }
        $r = system "grep 'possibly lost' ntthal.*.*valg*  | grep -v ' 0 bytes'";
        if (!$r) {
            print "\nValgrind leaks (possibly lost) found [FAILED]\n";
            $exit_status = -1;
        }
    }

    exit $exit_status;
}

sub round_numbers($) 
{
    my ($line) = @_;
    my ($i, $t1, $t2);
    my $new = "";
    chomp($line);
    my @fields = split("\t", $line);
    for $i (0..$#fields) {
        if ($fields[$i] =~ /([a-zA-Z0-9]\s*=\s*-*)([0-9.]+)/) {
            $t1 = $1;
            $t2 = $2;
            $t2 = sprintf "%0.*f", 1, $t2;
            $fields[$i] = $t1.$t2;
        }
    }
    $new = join("\t", @fields);
    return $new;
}

# Usage: perldiff("filename1", "filename2")
# Return 0 if no differences are found,
# otherwise return 1;
sub perldiff($$) {
    my ($f1, $f2) = @_;
    open F1, $f1 or die "open $f1: $!"; 
    open F2, $f2 or die "open $f2: $!";
    my @f1 = <F1>;
    my @f2 = <F2>;
    # If different number of lines, return FAIL.
    if (@f1 != @f2) {
        print "Different number of lines\n";
        return 1;
    }
    # check for differences on the lines, themselves
    my $linenumber = 0;
    my $line_end_diff = 0;
    # iterate using lines in file1
    while (@f1) {
        $linenumber++;

        # get the lines from each respective file
        my $l1 = shift @f1;
        my $l2 = shift @f2;
        my $l1_orig = $l1;
        my $l2_orig = $l2;

        # Check for difference between two edited lines (line by line)
        # special case for lines with thermodynamical parameters values (round to 1 decimal)
        if ($l1 =~ /Calculated thermodynamical parameters for (dimer|hairpin)/) {
            my $new_l1 = round_numbers($l1);
            my $new_l2 = round_numbers($l2);
            if ($new_l1 ne $new_l2) {
                print "Difference found at line $linenumber:\n<  $l1_orig\n>  $l2_orig\n";
                return 1;
            }
        } elsif ($l1 ne $l2) {
            print "Difference found at line $linenumber:\n<  $l1_orig\n>  $l2_orig\n";
            return 1;
        }
    }
    return 0;
}

sub _nowarn_system($) {
    my $cmd = shift;
    no warnings 'all';
    my $r = system $cmd;
    my $r2 = $?;
    # Ctrl-C (SIGINT) ends the tested program. The shell that runs the
    # command then exits with 128 + the signal number, or is ended by
    # the signal itself.
    if (!$winFlag && defined $signo{'INT'}
        && ((WIFEXITED($r2) && WEXITSTATUS($r2) == 128 + $signo{'INT'})
            || (WIFSIGNALED($r2) && WTERMSIG($r2) == $signo{'INT'}))) {
        print "\nCommand: $cmd\n";
        print "Presumably interrupted by SIGINT\n";
        print "Tests halted\n\n";
        print "\nWARNING: not all tests executed ... [FAILED]\n";
        exit 1;  # an interrupted run is not a success
    }
    if (!$winFlag && WIFEXITED($r2)) {
        $r = WEXITSTATUS($r2);
    }
    if (!$winFlag && WIFSIGNALED($r2)) {
        my $sig = WTERMSIG($r2);
        print "Exited with signal $sig\n";
    }
    return $r;
}
