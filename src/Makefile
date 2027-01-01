# ======================================================================
# (c) Copyright 1996-2027
# Whitehead Institute for Biomedical Research, Steve Rozen, 
# Andreas Untergasser and Helen Skaletsky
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
# ======================================================================

# ======================================================================
# CITING PRIMER3
# 
# Steve Rozen and Helen J. Skaletsky (2000) Primer3 on the WWW for
# general users and for biologist programmers. In: Krawetz S, Misener S
# (eds) Bioinformatics Methods and Protocols: Methods in Molecular
# Biology. Humana Press, Totowa, NJ, pp 365-386.  Source code available
# from https://github.com/primer3-org/primer3
# ======================================================================

# For VALGRIND -- see end of this makefile for testing primer3_core
# with valgrind, a leak and memory access checker.
TESTOPTS=
# A native Windows make (for example mingw32-make) selects --windows by
# itself. The make of MSYS2 and Cygwin runs a Unix shell and does not.
# TESTOPTS on the command line overrides this.
ifeq ($(OS),Windows_NT)
ifeq (,$(findstring msys,$(MAKE_HOST))$(findstring cygwin,$(MAKE_HOST)))
TESTOPTS=--windows
endif
endif
WINMAKE=mingw32-make

LDLIBS     = -lm
AR         = ar
CC         = gcc
CXX        = g++
O_OPTS     = -O2
CC_OPTS    = -g -Wall

# The compiler writes the header dependencies of X.o into X.d; they are
# read by the -include after the object rules below.
DEPFLAGS   = -MMD -MP

# Without this option the compilers for ARM64 join a multiplication and an
# addition into one operation, which changes the last bit. Oligos with
# equal penalties would then be sorted differently than on x86-64.
FP_OPTS    = -ffp-contract=off

# CPPFLAGS, CFLAGS, CXXFLAGS and LDFLAGS are not set in this file: they
# come from the environment or the command line and follow the options
# above, so that distributions can add their flags. Every object has its
# own rule below, because make's built-in rules use only CPPFLAGS and CFLAGS.
ALL_CFLAGS   = $(CC_OPTS) $(O_OPTS) $(FP_OPTS) $(DEPFLAGS) $(CPPFLAGS) $(CFLAGS)
ALL_CXXFLAGS = $(CC_OPTS) $(O_OPTS) $(FP_OPTS) $(DEPFLAGS) -std=c++11 $(CPPFLAGS) $(CXXFLAGS)
ALL_LDFLAGS  = -g $(LDFLAGS)
# Note, for profiling, use
# make O_OPTS='-pg -O0' LDFLAGS='-g -pg'

# Target installation directory
PREFIX     = /usr/local

# ======================================================================
# If you have trouble with library skew when moving primer3 executables
# between systems, you might want to set LIBOPTS to -static
LIBOPTS =

ifeq ($(TESTOPTS),--windows)
	PRIMER_EXE      = primer3_core.exe
	NTDPAL_EXE      = ntdpal.exe
	NTTHAL_EXE      = ntthal.exe
	OLIGOTM_EXE     = oligotm.exe
	AMPLICONTM_EXE  = amplicon3_core.exe
	MASKER_EXE      = primer3_masker.exe
	SET_TAG_EXE     = set_tag_test.exe
else
	PRIMER_EXE      = primer3_core
	NTDPAL_EXE      = ntdpal
	NTTHAL_EXE      = ntthal
	OLIGOTM_EXE     = oligotm
	AMPLICONTM_EXE  = amplicon3_core
	MASKER_EXE      = primer3_masker
	SET_TAG_EXE     = set_tag_test
endif
LIBOLIGOTM      = liboligotm.a
LIBAMPTM        = libamplicontm.a
LIBDPAL         = libdpal.a
LIBTHAL         = libthal.a
LIBPRIMER3      = libprimer3.a
LIBMASKER       = libmasker.a

ifeq ($(TESTOPTS),--windows)
    $(info windows)
else
    $(info no windows)
endif
LIBRARIES       = $(LIBPRIMER3) $(LIBDPAL) $(LIBTHAL) $(LIBOLIGOTM) $(LIBAMPTM) $(LIBMASKER)

RANLIB          = ranlib

PRIMER_OBJECTS1=primer3_boulder_main.o\
                format_output.o

PRIMER_OBJECTS=$(PRIMER_OBJECTS1) $(LIBRARIES)
# These are files generated by running ./primer3_core < ../example with
# P3_FILE_FLAG=1 added
example_files=example.for example.rev example.int

EXES=$(PRIMER_EXE) $(NTDPAL_EXE) $(NTTHAL_EXE) $(AMPLICONTM_EXE) $(OLIGOTM_EXE) $(MASKER_EXE)

# A program that only the tests need. It is built if ../test is there and
# is not installed.
ifneq (,$(wildcard ../test/set_tag_test.c))
TEST_EXES=$(SET_TAG_EXE)
endif

# ar replaces only members with the same name. An object that was renamed
# or removed since the last build would stay in the library, in front of
# the new one, so each library is deleted first. The libraries depend on
# this file because it lists their members.
ifeq ($(TESTOPTS),--windows)
REMOVE_LIB = -del /Q /F $@
else
REMOVE_LIB = rm -f $@
endif

all: $(EXES) $(LIBRARIES) $(TEST_EXES)

clean_src:
ifeq ($(TESTOPTS),--windows)
	-del /Q /F *.o *.d $(EXES) $(SET_TAG_EXE) *~ $(LIBRARIES) $(example_files) core ..\*~
else
	-rm -f *.o *.d $(EXES) $(SET_TAG_EXE) *~ $(LIBRARIES) $(example_files) core ../*~
endif

clean: clean_src
ifeq ($(TESTOPTS),--windows)
	$(MAKE) -C ../test clean TESTOPTS=$(TESTOPTS)
else
	cd ../test/; make clean
endif

$(LIBOLIGOTM): oligotm.o Makefile
	$(REMOVE_LIB)
	$(AR) rv $@ oligotm.o
	$(RANLIB) $@

$(LIBAMPTM): amplicontm.o Makefile
	$(REMOVE_LIB)
	$(AR) rv $@ amplicontm.o
	$(RANLIB) $@

$(LIBDPAL): dpal.o Makefile
	$(REMOVE_LIB)
	$(AR) rv $@ dpal.o
	$(RANLIB) $@

$(LIBTHAL): thal.o thal_trace.o thal_draw.o thal_params.o thal_util.o Makefile
	$(REMOVE_LIB)
	$(AR) rv $@ thal.o thal_trace.o thal_draw.o thal_params.o thal_util.o
	$(RANLIB) $@

$(LIBPRIMER3): libprimer3.o p3_seq_lib.o read_boulder.o print_boulder.o Makefile
	$(REMOVE_LIB)
	$(AR) rv $@ libprimer3.o p3_seq_lib.o read_boulder.o print_boulder.o
	$(RANLIB) $@

$(LIBMASKER): masker.o Makefile
	$(REMOVE_LIB)
	$(AR) rv $@ masker.o
	$(RANLIB) $@

$(PRIMER_EXE): $(PRIMER_OBJECTS)
	$(CXX) $(ALL_CXXFLAGS) -lstdc++ $(ALL_LDFLAGS) -o $@ $(PRIMER_OBJECTS) $(LIBOPTS) $(LDLIBS)

libprimer3.o: libprimer3.cc
	$(CXX) -c $(ALL_CXXFLAGS) -o $@ libprimer3.cc

$(NTDPAL_EXE): ntdpal_main.o dpal.o
	$(CC) $(ALL_LDFLAGS) -o $@ ntdpal_main.o dpal.o $(LIBOPTS) $(LDLIBS)

$(NTTHAL_EXE): thal_main.o thal.o thal_trace.o thal_draw.o thal_params.o thal_util.o
	$(CC) $(ALL_LDFLAGS) -o $@ thal_main.o thal.o thal_trace.o thal_draw.o thal_params.o thal_util.o $(LIBOPTS) $(LDLIBS)

$(OLIGOTM_EXE): oligotm_main.o $(LIBOLIGOTM)
	$(CC) $(ALL_LDFLAGS) -o $@ oligotm_main.o $(LIBOLIGOTM) $(LIBOPTS) $(LDLIBS)

$(AMPLICONTM_EXE): amplicontm_main.o $(LIBAMPTM)
	$(CC) $(ALL_LDFLAGS) -o $@ amplicontm_main.o $(LIBAMPTM) $(LIBOPTS) $(LDLIBS)

$(MASKER_EXE): masker_main.o $(LIBRARIES)
	$(CXX) $(ALL_CXXFLAGS) -lstdc++ $(ALL_LDFLAGS) -o $@ masker_main.o $(LIBRARIES) $(LIBOPTS) $(LDLIBS)

$(SET_TAG_EXE): set_tag_test.o $(LIBRARIES)
	$(CXX) $(ALL_CXXFLAGS) -lstdc++ $(ALL_LDFLAGS) -o $@ set_tag_test.o $(LIBRARIES) $(LIBOPTS) $(LDLIBS)

set_tag_test.o: ../test/set_tag_test.c
	$(CC) -c -I. $(ALL_CFLAGS) -o $@ ../test/set_tag_test.c

read_boulder.o: read_boulder.c
	$(CC) -c $(ALL_CFLAGS) -o $@ read_boulder.c

print_boulder.o: print_boulder.c
	$(CC) -c $(ALL_CFLAGS) -o $@ print_boulder.c

dpal.o: dpal.c
	$(CC) -c $(ALL_CFLAGS) -o $@ dpal.c

# We use '-ffloat-store' to prevent undesirable
# precision which may lead to differences in floating point results.
# Clang does not know the option and warns about it, so it is only
# passed if the compiler accepts it. A native Windows make may have no
# Unix shell for this check, and its MinGW gcc knows the option.
# FLOAT_STORE=... on the command line overrides this.
ifeq ($(TESTOPTS),--windows)
FLOAT_STORE = -ffloat-store
else
FLOAT_STORE := $(shell $(CC) -ffloat-store -Werror -x c -c /dev/null \
                 -o /dev/null 2>/dev/null && echo -ffloat-store)
endif
thal.o: thal.c
	$(CC) -c $(ALL_CFLAGS) $(FLOAT_STORE) -o $@ thal.c

thal_trace.o: thal_trace.c
	$(CC) -c $(ALL_CFLAGS) -o $@ thal_trace.c

thal_draw.o: thal_draw.c
	$(CC) -c $(ALL_CFLAGS) -o $@ thal_draw.c

thal_params.o: thal_params.c
	$(CC) -c $(ALL_CFLAGS) -o $@ thal_params.c

thal_util.o: thal_util.c
	$(CC) -c $(ALL_CFLAGS) -o $@ thal_util.c

p3_seq_lib.o: p3_seq_lib.c
	$(CC) -c $(ALL_CFLAGS) -o $@ p3_seq_lib.c

format_output.o: format_output.c
	$(CC) -c $(ALL_CFLAGS) -o $@ format_output.c

ntdpal_main.o: ntdpal_main.c
	$(CC) -c $(ALL_CFLAGS) -o $@ ntdpal_main.c

thal_main.o: thal_main.c
	$(CC) -c $(ALL_CFLAGS) -o $@ thal_main.c

amplicontm.o: amplicontm.c
	$(CC) -c $(ALL_CFLAGS) -o $@ amplicontm.c

oligotm.o: oligotm.c
	$(CC) -c $(ALL_CFLAGS) -o $@ oligotm.c

primer3_boulder_main.o: primer3_boulder_main.c
	$(CC) -c $(ALL_CFLAGS) primer3_boulder_main.c

masker.o: masker.c
	$(CC) -c $(ALL_CFLAGS) masker.c

oligotm_main.o: oligotm_main.c
	$(CC) -c $(ALL_CFLAGS) -o $@ oligotm_main.c

amplicontm_main.o: amplicontm_main.c
	$(CC) -c $(ALL_CFLAGS) -o $@ amplicontm_main.c

# masker_main.c is compiled as C++; -x c++ says so, otherwise clang++
# warns that treating a .c file as C++ is deprecated
masker_main.o: masker_main.c
	$(CXX) -c $(ALL_CXXFLAGS) -x c++ -o $@ masker_main.c

# Header dependencies written by the compiler (see DEPFLAGS)
-include $(wildcard *.d)

primer_test: test

test: $(PRIMER_EXE) $(NTDPAL_EXE) $(NTTHAL_EXE)
ifeq ($(TESTOPTS),--windows)
	$(MAKE) -C ../test TESTOPTS=$(TESTOPTS)
else
	cd ../test; make test
endif

# Primer3 and Amplicon3 as JavaScript modules for the browser. This needs
# Emscripten, see ../wasm/README.md.
wasm:
	$(MAKE) -C ../wasm

install: $(EXES) $(LIBRARIES)
	install -d "$(PREFIX)/bin"
	install -m 755 $(EXES) "$(PREFIX)/bin"

# ======================================================================
# 
# VALGRIND INSTRUCTIONS.
# 
# These instructions work for linux, and run the 'memcheck'
# functionality of valgrind.  Tests will be _much_ slower
# when running with valgrind checks.
# 
# If necessary, get and install valgrind (should come with most
# Linux's, but you need valgrind >= 3.2.3)
# 
# In the src directory for primer3:
#  
# $ make clean
# 
# Re-compile without optimization and run the normal tests, does
# _not_ valgrind them:
#
# $ make O_OPTS=-O0 test  # The value of O_OPTS is Minus Oh Zero 
# 
# Run valgrind on a small example:
#
# $ valgrind --leak-check=yes --show-reachable=yes --log-file=p3vg ./primer3_core < ../example
#
# Check output in file p3vg 
#
# Note: Valgrind is at /usr/local/bin/valgrind at WI
# 
# OK, now for the real tests:
#
# $ cd ../test
# 
# The test scripts look for valgrind in /usr/bin, /usr/local/bin and
# then in the PATH.
# 
# $ make TESTOPTS=--valgrind  # Remember, you have to be in test/
# 
# This runs all suites (cmdline_test.pl, set_tag_test.pl, oligotm_test.pl,
# dpal_test.pl, thal_test.pl, masker_test.pl, a3test.pl and p3test.pl)
# under valgrind through run_tests.pl.  Each script checks its own
# valgrind logs for errors and leaks and fails if it finds any; the
# summary at the end lists the failed suites.  The logs are *.vg
# (cmdline, a3test, p3test) and *.valg (set_tag, oligotm, dpal, thal,
# masker) files in test/; look there to find which call caused the
# problem.
#
# ======================================================================
