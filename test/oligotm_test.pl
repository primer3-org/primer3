#!/usr/bin/perl

# Copyright (c) 2007-2027
# Triinu Koressaar, Maido Remm and Andreas Untergasser
# All rights reserved.
# 
#   This file is part of primer3, the libprimer3 library, the oligotm 
#   library and the dpal library.
#
#   Primer3 and the libraries above are free software; you can
#   redistribute them and/or modify them under the terms of the GNU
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
#   along with this file (file LICENSE in the source distribution); if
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

use strict;
use warnings 'all';
use Getopt::Long;
use Carp;
use constant EPSILON => 1e-5;

our $winFlag;
our $exe = '../src/oligotm';

my $do_valgrind;
my %args;

print "\nTESTING Tm CALCULATIONS\n\n";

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

my $valgrind_exe = "/usr/bin/valgrind";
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

my $valgrind_format
    = "$valgrind_exe --leak-check=yes "
    . " --show-reachable=yes --log-file=oligotm.%0.3d.valg ";
# Logs of an earlier run would be checked, too
unlink glob('oligotm.*.valg') if $do_valgrind;

my $nr=1;
my $failure=0;

if ($winFlag) {
    $exe = '..\\src\\oligotm.exe';
}

die "Cannot execute $exe" unless -x $exe;

print "Tm tests nr $nr-";

open F, "oligotm.txt" or die "Cannot open oligotm.txt\n";
while(<F>){
    chomp;
    next if $. == 1;
    my @tmp=split(/\t/);
    my $valgrind_prefix = $do_valgrind ? sprintf($valgrind_format, $nr) : '';
    my $cmd = 
        "$valgrind_prefix "
        . " $exe -tp $tmp[1] -sc $tmp[2] -mv $tmp[3] "
        . " -dv $tmp[4] -n $tmp[5] $tmp[0] |";
    open(CMD, $cmd); # execute the command and take the output
    my $tm=<CMD>;
    my @rest=<CMD>;
    my $closed=close(CMD); # false if the exit status is not 0
    if (!defined $tm) {
        $tm = '';
    }
    chomp $tm;
    if (!$closed || @rest) {
        my $status = 'exit status ' . ($? >> 8);
        if ($? & 127) {
            $status = 'signal ' . ($? & 127);
        }
        $failure++;
        print "$cmd [FAILED] ($status, " . scalar(@rest) . " extra line(s))\n";
    } elsif ($tm) {
        # Written this way "nan" is a failure, too
        if (!(abs($tm-$tmp[6]) <= EPSILON)) {
            $failure++;
            print "$cmd [FAILED] (expected $tmp[6], got $tm)\n";
        }
    } else {
        $failure++;
        print "$cmd [FAILED] (no output)\n";
    }
    $nr++;
}
close F;

$nr--;

if ($do_valgrind) {
    my $r = system "grep ERROR oligotm.*.valg | grep -v 'ERROR SUMMARY: 0 errors'";
    if (!$r) { 
        # !$r because grep returns 0 if something is found,
        # and if something is found, we have a problem.
        print "valgrind found errors [FAILED]\n";
        $failure++;
    }
    $r = system "grep 'definitely lost' oligotm.*.valg | grep -v ' 0 bytes'";
    if (!$r) {
        print "valgrind found leaks [FAILED]\n";
        $failure++;
    }
    $r = system "grep 'possibly lost' oligotm.*.valg | grep -v ' 0 bytes'";
    if (!$r) {
        print "valgrind found leaks [FAILED]\n";
        $failure++;
    }
}

if(!$failure){
    print "$nr: [OK]\n\n\n";
    exit 0;
}
else{
    print "\n$nr Tm tests: $failure [FAILURES]\n\n\n";
    exit -1;
}
