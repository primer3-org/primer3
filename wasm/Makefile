# Primer3 and Amplicon3 as WebAssembly modules for JavaScript, for the browser
# and Node. Needs Emscripten, see README.md.
#
#   make          builds the modules in dist/
#   make test     compares them with primer3_core and amplicon3_core in ../src,
#                 which must be built
#   make clean    deletes build/ and dist/
#
# Copyright (c) 2026-2027 Andreas Untergasser
# This file is part of primer3 and is distributed under the terms of the GNU
# General Public License, version 2 or (at your option) any later version.
# See the file LICENSE in the source distribution.

SRC  = ../src
EMCC = emcc
EMXX = em++

# The files of the library, as in $(SRC)/Makefile
PRIMER3_OBJECTS = $(addprefix build/, primer3_wasm.o libprimer3.o \
                  p3_seq_lib.o read_boulder.o print_boulder.o masker.o \
                  oligotm.o dpal.o thal.o thal_trace.o thal_draw.o \
                  thal_params.o thal_util.o)

# A module of its own, because amplicontm.c is GPL 3
AMPLICON3_OBJECTS = $(addprefix build/, amplicon3_wasm.o amplicontm.o)

# -fwasm-exceptions is needed for setjmp() and C++ exceptions, in all files.
# FP_OPTS is explained in $(SRC)/Makefile.
FP_OPTS = -ffp-contract=off
FLAGS   = -Wall -O2 $(FP_OPTS) -fwasm-exceptions -MMD -MP -I$(SRC)

# The stack has 64 KB by default, too little for drawing the structures.
# DYNAMIC_EXECUTION=0 keeps eval() out of the modules, which some pages
# forbid.
LINK_FLAGS = -O2 -fwasm-exceptions -lembind -sMODULARIZE=1 -sEXPORT_ES6=1 \
             -sENVIRONMENT=web,worker,node -sSTACK_SIZE=1MB \
             -sALLOW_MEMORY_GROWTH=1 -sDYNAMIC_EXECUTION=0

all: dist/primer3.mjs dist/amplicon3.mjs

dist/primer3.mjs: $(PRIMER3_OBJECTS) | dist
	$(EMXX) $(LINK_FLAGS) -sFORCE_FILESYSTEM=1 \
	  -sEXPORTED_RUNTIME_METHODS=FS -o $@ $(PRIMER3_OBJECTS)

dist/amplicon3.mjs: $(AMPLICON3_OBJECTS) | dist
	$(EMXX) $(LINK_FLAGS) -sFILESYSTEM=0 -o $@ $(AMPLICON3_OBJECTS)

# Emscripten needs C++17 for its header bind.h
build/%_wasm.o: %_wasm.cc Makefile | build
	$(EMXX) -c $(FLAGS) -std=c++17 -o $@ $<

build/%.o: $(SRC)/%.cc Makefile | build
	$(EMXX) -c $(FLAGS) -std=c++11 -o $@ $<

build/%.o: $(SRC)/%.c Makefile | build
	$(EMCC) -c $(FLAGS) -o $@ $<

build dist:
	mkdir -p $@

-include $(wildcard build/*.d)

test: all
	node wasm_test.mjs

clean:
	rm -rf build dist

.PHONY: all test clean
