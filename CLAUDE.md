# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

Primer3 picks PCR primers, hybridization probes ("internal oligos") and sequencing primers from a DNA template. The main program is `primer3_core`. The code is C plus one C++11 file (`src/libprimer3.cc`), built with plain Makefiles. Tests are Perl scripts that diff program output against checked-in golden files.

- `src/primer3_manual.htm` is the reference for every input and output tag. Output tags are parsed by other tools, so renaming one is a breaking change.
- The manual is maintained in a separate repository, and the copy here is only updated from there. Don't edit `src/primer3_manual.htm`; write the proposed text into `claude/handbuch.md` (local, not in git; without that file into the report), and the maintainer carries it over.
- User-visible changes get an entry at the top of `src/release_notes.txt`, under the unreleased version heading.
- `code_introduction.md` (in the root directory) explains to programmers how Primer3 works, how the code is organized and which functions do the work. Keep it up to date: every change of a function, file, data structure, formula, limit or default that it describes updates it in the same change. Its examples show real output; if a change alters it, run the command given there again and update the numbers. It describes the principle, so don't add every tag or special rule.
- `interface_changes.md` (in the root directory) lists every change at the interfaces since the last release, so that the AI of people who call the programs or link the library can adapt their software without analyzing our code. Keep it up to date in the same way: every change of an option, tag, default, allowed value, message, exit code, output format, file that Primer3 reads, header or library function updates it in the same change. Describe the net difference to the last release there, not the single fix; after a release, start a new section at the top.
- The release number is set only in `src/p3_version.h` (`P3_RELEASE`). All programs print it with `--version`, and `libprimer3_release()` returns it. The heading in the release notes and the title of the manual are changed by hand.

## Build

Everything builds from `src/`:

```sh
cd src
make                  # all executables and static libs (a few seconds)
make O_OPTS=-O0       # unoptimized, for gdb/valgrind
make clean_src        # cleans src only; `make clean` also deletes test temp files
```

- The build has no warnings under `-Wall`.
- `make` doesn't notice changed flags. Run `make clean_src` before rebuilding with different `O_OPTS`, `CC_OPTS` or other flags.
- The Makefile doesn't set `CPPFLAGS`, `CFLAGS`, `CXXFLAGS` and `LDFLAGS`, so that distributions can add their flags without a patch. They come from the environment or the command line and follow the Makefile's own options in `ALL_CFLAGS`, `ALL_CXXFLAGS` and `ALL_LDFLAGS`; an `-O` in `CFLAGS` therefore wins over `O_OPTS`. Every rule uses the `ALL_*` variables, and every object needs its own rule, because make's built-in rules use only `CPPFLAGS` and `CFLAGS`.
- The compiler writes the header dependencies of each object file into `src/*.d` (`DEPFLAGS = -MMD -MP` in `src/Makefile`), so `make` rebuilds every object that includes a changed header. Object rules list only their source file; don't add headers by hand. A program built from a `*_main.c` needs its own object rule, because compiling and linking in one step writes no usable `.d` file.
- Windows builds use MinGW. A native Windows make (such as `mingw32-make` from Strawberry Perl, which has no `make.exe`) sets `TESTOPTS=--windows` by itself, in `src/Makefile` and `test/Makefile`; the make of MSYS2 and Cygwin does not. `TESTOPTS` on the command line overrides it.
- primer3-py compiles the files of the library with the Microsoft compiler, so they need to build there, too; a step in `make_windows.yml` checks it. Don't use `<unistd.h>` on Windows, GNU extensions or the words `or`, `and` and `not` instead of `||`, `&&` and `!`, and no variable in an initial value of a static or global table, not even a `const` one: gcc and clang accept it without a warning.
- `make CPPFLAGS=-DP3_THREADS` builds the library for programs that use it in several threads, such as primer3-py. Mark every static variable that library code writes with `P3_THREAD_LOCAL` (`p3_threads.h`): with the option each thread has its own copy, without it the macro is empty. Allocate large tables instead, as `dpal.c` does. `oligotm.c` has no such variables; keep it that way.
- `make wasm` builds the JavaScript modules in `wasm/` with Emscripten (first `source <emsdk>/emsdk_env.sh`), and `make -C ../wasm test` compares them with the programs in `src/`. `wasm/Makefile` has its own list of the library's object files. `wasm/README.md` explains the modules to web developers; a change of their build or their calls updates it in the same change.

## Code style

All C and C++ files are formatted with `clang-format` (version 20 or later, rules in `.clang-format`): run `clang-format -i <file>` on every file you change. The generated `src/thal_default_params.h` is left out (`.clang-format-ignore`), and tables with aligned columns stand between `/* clang-format off */` and `/* clang-format on */`.

In new or changed C/C++ code:
- Write every `if`, `else if`, `else`, `for` and `while` with braces, never as a one-liner such as `if (x) y = 1;`. `clang-format` adds missing braces, but not in macros.
- Don't use the ternary operator `?:` to choose a value; write `if (...) { ... } else { ... }`.
- A comment before a function says briefly what the function does, and what the code doesn't show: units, return values, who frees the memory. Don't comment what the name already says, and don't refer to `code_introduction.md`.

Names of variables, parameters and fields:
- One name stands for one content in one type, and the same content has the same name everywhere. Look for an existing name first.
- A name says what it holds without the function around it: no single letters except `i`, `j`, `k` and formula symbols (`S`, `H`, `G`), and no words that could belong to the language, such as `type`, `mode`, `file`, `value`, `str` or `result`.
- Primers are `left` and `right`, the internal oligo is `intl`, and `oligo` means any of them. The reverse complement of `full_seq` is `full_seq_revcomp`. `fwd` and `rev` are only the strands in the masker.
- In names, result, region and value are always shortened to `res`, `reg` and `val`: `thal_res`, `left_reg_first`, `tag_val`. Type names keep the full word (`thal_results`), so that `thal_results *thal_res` shows which is which.
- Names of a group begin with the same word: `trace_step`, `trace_next_step`, `trace_table`. `thal` and `dpal` come first (`thal_args`, `dpal_align()`) or right after a verb such as create, set or handle (`create_thal_arg_holder()`). A number of things begins with `num_`. A single variant may have its word in front: `old_memory_block`.
- The only variable of a type in a function may have the name of the type (`seq_lib *seq_lib`). From there on the name means the variable, so write `struct seq_lib` for the type and `sizeof(*seq_lib)` for its size.
- Setters and getters such as `p3_set_gs_...()` keep their short parameter names (`val`).

When new code belongs under an existing `if`, put it in that block rather than repeating the condition in a second one.

## Tests

Run the test scripts from `test/`. They find the binaries through `../src/`.

```sh
cd src && make test                                # build, then run every suite (~1.75 min)
cd test && perl run_tests.pl --only=thal,p3 --fast # some suites; --fast skips the slowest p3 tests
perl p3test.pl --onetest primer_task               # run one primer3_core test
perl thal_test.pl     # also: dpal_test.pl oligotm_test.pl masker_test.pl cmdline_test.pl set_tag_test.pl a3test.pl
```

`make test` runs `test/run_tests.pl`. It runs every suite, also after one fails, passes `--action` to `p3test.pl` and `a3test.pl`, and ends with the run time of each suite, every failed test and a `RESULT:` line; it exits 1 if anything failed. Read that summary instead of searching the output. Options: `--only=SUITE,...` (`cmdline set_tag oligotm dpal thal masker a3 p3`), `--fast` (only `p3test.pl`), `--windows`, `--valgrind`, `--valgrinda`, `--valgrindb`.

When you run a single script, search its output for `[FAILED]`:
- `p3test.pl` and `a3test.pl` exit 0 even when tests fail, unless you pass `--action`.
- The other scripts exit non-zero on failure.

The scripts run the binaries in `../src/`, so don't rebuild while a script is running. For experiments with other build flags, use a copy outside the repository, for example `git archive HEAD | tar -x -C <dir>`.

To run under valgrind, first build with `make O_OPTS=-O0`. Then, in `test/`, run `make valgrnda` and `make valgrndb` (how CI splits it; they call `run_tests.pl --valgrinda` and `--valgrindb`), or `make TESTOPTS=--valgrind` for everything. Each script checks only the valgrind logs it wrote itself: `*.vg` from `cmdline_test.pl`, `a3test.pl` and `p3test.pl`, and `*.valg` from the other scripts. `src/paranoid_tests.sh` runs the full -O2, -O3 and valgrind sequence.

For AddressSanitizer and UBSan, rebuild and then run the test scripts as usual:

```sh
cd src && make clean_src
make O_OPTS="-O1 -fno-omit-frame-pointer" \
     CC_OPTS="-g -fsanitize=address,undefined -fno-sanitize-recover=undefined" \
     LDFLAGS="-g -fsanitize=address,undefined" LDLIBS="-lm -fsanitize=address,undefined"
```

A sanitizer finding makes the program exit non-zero, which the scripts report as a failure. `p3test.pl` takes about 6 minutes in this build. Run `make clean_src && make` afterwards to get a normal build back.

### How p3test.pl works

For each test name `X` in `@TESTS`, the driver runs `primer3_core --strict_tags` on `X_input` (Boulder-IO), writes `X.tmp`, and compares it with `X_output`. The comparison is exact except for three things: the executable name, `primer3 release N.N.N` strings and path separators. A plain `diff` will therefore also show release-number lines that the driver ignores.

The test name selects a variant:
- `X_formatted` reuses `X_input` and adds `--format_output`.
- `*_settings` loads `../settings_files/X.txt` through `--p3_settings_file`. `*_load_set` loads `X.set`.
- `primer`, `primer1`, `primer1_th` and `th-w-other-tasks` also write primer list files to `X_list_tmp/`, which are compared with `X_list_last/`.

Further details:
- Every test runs with the built-in defaults, but most inputs set the old values of changed defaults at the top of their first record (unless the record or the test's settings file sets the tag), so that their expected output stays the same; global settings carry over to later records. `primer_defaults` sets no `PRIMER_` tag, and records whose `SEQUENCE_ID` ends in `_v3` (`primer_human`) return to the current defaults.
- To reproduce a test by hand, add `--verbose`, which prints the exact command.
- Without `--onetest`, the driver first runs the fatal-error cases. Each `primer_global_err/*.in` must exit non-zero, and its stdout and stderr are compared with `.out` and `.out2`.

To change expected output on purpose:
1. Inspect `diff X_output X.tmp`.
2. Copy the `.tmp` file over the golden file.
3. Commit the golden file together with the code change.

To add a test, add the `_input` and `_output` files and append the name to `@TESTS`. CI runs on Linux, macOS and Windows, so printed numbers must match on all three. That is why `thal.c` is compiled with `-ffloat-store`.

### How set_tag_test.pl works

`src/set_tag_test` (source `test/set_tag_test.c`) sets tags without a file, gets the results with `p3_output_tags()` and prints what the functions return and store. The script compares the output with `set_tag_output`. `make` builds the program, `make install` does not copy it.

### How thal_test.pl, dpal_test.pl and masker_test.pl work

These three drivers share one design:
- Each line of the input file (`thal_input`, `thal_long_input`, `dpal_input`, `masker_input`) is the argument list for one call of the tool. In `thal_test.pl`, lines starting with `#` are comments.
- On Linux and macOS, Perl runs each line through `/bin/sh`. On Windows it starts the program itself and uses `cmd.exe` only for lines with `<`, `>` or `|`, so a backslash reaches the program unchanged. Quote special characters with double quotes (`"*"`), which works on all three.
- The stdout of all calls is concatenated into one `.tmp` file and compared with one golden file. stderr is never compared; all three drivers write it to `.tmp.err`.
- A call that exits non-zero adds a line `EXIT=<code>` at its place in the `.tmp` file. Lines that print nothing and produce an `EXIT` line are deliberate error cases, such as missing or invalid option values. On Windows the code is shifted (`>> 8`) so that it matches Linux.
- A new input line therefore changes the golden file at that position. Regenerate it by copying the `.tmp` file, and check that every new `EXIT` line is intended.

In `thal_test.pl`, the interactive runs (`-i`) use the same input and golden files as the normal runs. When comparing, it rounds the numbers on `Calculated thermodynamical parameters` lines to one decimal. Most lines and the batch tests set `-dv 0 -n 0.8`, the salt defaults of ntthal before 3.0.0; only the last lines of `thal_input` use the current defaults.

## Architecture

### primer3_core pipeline

1. `primer3_boulder_main.c` parses the CLI, creates `p3_global_settings` with the defaults from `pr_set_default_global_args`, applies an optional settings file and loops over the Boulder-IO records on stdin (`TAG=VALUE` lines; a line holding only `=` ends a record).
2. `p3_read_record()` in `read_boulder.c` only reads the lines. `p3_set_tag()` stores one tag with its value, in a chain of `COMPARE_INT`, `COMPARE_FLOAT`, `COMPARE_AND_MALLOC` and similar macros; `p3_begin_record()` and `p3_end_record()` start and finish a record. Programs without a file, such as Python bindings, call these functions themselves (`read_boulder.h`). `--strict_tags` makes unknown tags an error.
3. `p3_run_record()` in `read_boulder.c` does everything between reading and printing a record: it loads the k-mer lists, calls `choose_primers()`, writes the `P3_FILE_FLAG` files and puts the errors of the tags into the result. New steps and checks belong there and not into `main()`, so that other programs get them, too.
4. `choose_primers(pa, sa)` in `libprimer3.cc` does the calculation and returns a `p3retval`. It runs `_adjust_seq_args`, then `_pr_data_control` (validation), builds the candidate lists (`make_primer_lists` and `make_intl_list`, or the task-specific paths for `pick_primer_list`, `pick_sequencing_primers` and `check_primers`) and ends with `choose_pair_or_triple`. Out-of-memory errors and thal sequence-length errors exit through `setjmp`/`longjmp`; see the warning comment in `choose_primers`.
5. `print_boulder.c` writes Boulder-IO output, `format_output.c` the human-readable `--format_output` report. A new output field usually needs changes in both. Programs without a file get the same tags with `p3_output_tags()` or `p3_get_boulder_text()` (`print_boulder.h`).

Primer settings are in `pa->primer_args` and internal-oligo (probe) settings are in `pa->intl_args`; both are `args_for_one_oligo_or_primer`. There is one set of defaults, in `pr_set_default_global_args()`.

### State, coordinates and errors

- **Python and WebAssembly.** The library also has to work inside other programs: Python and WebAssembly in the browser (`wasm/`). A new or changed library function therefore never ends the process, keeps no new static state and also works without files.
- **Per-record and global state.** `seq_args` is created fresh for every record. `p3_global_settings` persists into all later records, and so does the global `kmer_lists_path` in `read_boulder.c`. Don't store values derived from one record's input in the global settings; derive them where they are used. When you change code that reads or writes global settings, test it with a multi-record input.
- **Validation order.** `choose_primers()` calls `_adjust_seq_args()` before `_pr_data_control()`, so code in `_adjust_seq_args()` sees input that hasn't been validated yet. Settings that must be valid before masking, such as `PRIMER_MASK_TEMPLATE`, are therefore also checked in `read_boulder.c`.
- **Unvalidated input.** Values that pass parsing but are out of range often end in a program error deep in the code (exit status 6). For new numeric input, check the range, and 0 where the value is a divisor or a step. `parse_double()` rejects NaN and infinity (it reports a syntax error and stores 0); values read with plain `strtod()`, as in the standalone CLIs, still need that check.
- **Coordinates.** Input positions count from `SEQUENCE_FIRST_BASE_INDEX` or, if the record does not set it, from `PRIMER_FIRST_BASE_INDEX` (default 0); `p3_get_first_base_index()` returns the index that applies. `_adjust_seq_args()` makes them 0-based and relative to the included region. After that, intervals, junction lists, force positions, `start_codon_pos` and oligo positions index `trimmed_seq`, and `incl_start` is the 0-based start of the region in the full `sequence`. Output adds `incl_start` + this index back.
- **Sequence copies in `seq_args`:**
  - `sequence`: the template as given.
  - `trimmed_seq`: the included region; `_pr_data_control()` upper-cases it and turns unknown bases into N.
  - `trimmed_orig_seq`: the included region in its original case, used for lowercase masking.
  - `upcased_seq` and `upcased_seq_revcomp`: the whole template and its reverse complement, used for template mispriming.
  - `trimmed_masked_seq_left` and `trimmed_masked_seq_right`: the k-mer-masked region for left and for right primers; neither is the reverse complement.
- **Oligo records (`primer_rec`).** `start` is the 5′ base: the leftmost base of a left primer or internal oligo, and the rightmost base of a right primer. `is_revcomp` marks the printed orientation. For an internal oligo it is set when `PRIMER_INTERNAL_REV_COMP_G_RICH` prints the reverse complement, so checks that depend on orientation must use the printed sequence.
- **Errors.**
  - In `read_boulder.c`, a bad `SEQUENCE_*` tag is a per-record error: that record prints `PRIMER_ERROR` and the next record runs. A bad global tag is fatal: primer3_core prints the error and exits with 4.
  - In `p3retval`, `glob_err` is fatal, `per_sequence_err` ends only the current record, and `warnings` are printed as `PRIMER_WARNING`.
  - A failed check in the code, that is, a bug in Primer3, becomes a "Program error" in `glob_err`, and primer3_core exits with 6. Write such a check as `PROGRAM_CHECK()` or `PROGRAM_ERROR()` in `libprimer3.cc`, never with `assert()` or `abort()`. Both jump back to `choose_primers()`, so use them only in functions that nothing else calls; other functions return an error.
  - `longjmp()` frees nothing: memory that only a local variable knows is lost. Let `p3retval`, `seq_args` or a file-scope variable own it before the next call that can jump, or allocate everything in one block. In the `thal` files use `thal_malloc()` for memory that ends with the call.
- **Exit codes.** All programs end with the codes in `src/p3_exit_codes.h` (0 success, 1 invalid command line, 2 out of memory, 3 no input record, 4 input that cannot be read or used, 5 output that cannot be written, 6 program error); the header explains each one. Each code means the same in every program. Chapter 27 "EXIT STATUS CODES" of the manual documents them for users.
  - Call `exit()` only with these constants, never with a literal or a negative value. The golden files and `cmdline_test.pl` check the values, and callers depend on them.
  - Library code (`dpal.c`, `thal*.c`, `oligotm.c`, `masker.c`, `libprimer3.cc`), `read_boulder.c`, `print_boulder.c` and `format_output.c` never call `exit()` or `abort()`. They return an error, and the `*_main.c` program picks the code.
  - When a program checks the same condition as another one, use the same code. For example, a salt concentration too low for the salt correction is 1 in `oligotm`, `ntthal` and `amplicon3_core`.
- **Text files.** Every program skips a UTF-8 byte order mark at the start of a text file or of standard input. `p3_read_line()` does it for its callers; code that reads text in another way has to do it itself.
- **Failure values.** Calculations signal failure with sentinel values instead of status codes: `OLIGOTM_ERROR` (−999999.9999) from the Tm and ΔG functions, `THAL_ERROR_SCORE` from thal, and `DPAL_ERROR_SCORE` from dpal. `ALIGN_SCORE_UNDEF` marks a score that hasn't been computed yet. Check for them before using a value.
- **Fixed limits.** `PR_MAX_INTERVAL_ARRAY` (200 entries per interval or junction list), `MAX_PRIMER_LENGTH` (36), `THAL_MAX_ALIGN` (60) and `DPAL_MAX_ALIGN` (1600) size fixed arrays. When filling them from input, use the bounds-checked helpers such as `p3_add_to_interval_array()` and `p3_sa_add_to_overlap_junctions_array()`.
- **Shared buffers and process-wide state.**
  - `p3_read_line()` returns a static buffer that the next call overwrites and that is freed at end of file, so copy what you need. Settings files and mispriming libraries are read with the same function, which is why libraries are loaded only in `p3_end_record()`, after the last line of the record.
  - The alignment argument holders and `_jmp_buf` in `libprimer3.cc`, and the thal parameter tables, are file- or process-wide, so `choose_primers()` is not reentrant. With `P3_THREADS` it can run once in each thread.

### Adding an input tag

Follow the pattern of commit 010c4e8:
1. Add a field in `libprimer3.h`: to `seq_args` if it applies to one record, to `p3_global_settings` if it should persist.
2. Set its default in `pr_set_default_global_args` and print the field in `p3_print_args()` (`--Dump_args`).
3. Parse it in `p3_set_tag()` in `read_boulder.c`.
4. Validate it in `_pr_data_control()`, including the allowed range of enum-like integers.
5. Implement the logic in `libprimer3.cc`.
6. If the tag affects output, update `print_boulder.c` and `format_output.c`. In `print_boulder.c`, pass a new tag to the `output_...()` function of its type and never print it directly, because the Python bindings and the JavaScript module get the tags through these functions; guard every per-oligo line with `print_left`, `print_right` or `print_intl`, because list output can leave the oligo arrays empty.
7. Add the tag to `interface_changes.md`, and update `code_introduction.md` if it describes the changed part. Propose a test (input and output), an entry in the release notes and the text for the manual (see Overview). Add the test and the entry only after the maintainer confirms them.

When you add a value to an existing enum, update every place that checks it. For Tm methods (`tm_method_type`) that means `oligotm()`, `oligodg()`, `end_oligodg()` and `seqtm()`, the input validation, and the `-tp` check in `oligotm_main.c`. Salt corrections (`salt_correction_type`) work the same way with `-sc`.

### Component libraries

Each library also has a standalone CLI in a `*_main.c` file.
- `oligotm.c` (`oligotm`): melting temperature and salt corrections.
  - `seqtm()` is the entry point for any length. It uses `oligotm()` up to `MAX_NN_TM_LENGTH` (36) bases and `long_seq_tm()` above that.
  - `oligotm()` and `oligodg()` handle at most `MAX_PRIMER_LENGTH` bases.
- `dpal.c` (`ntdpal`): classic dynamic-programming alignment.
  - Always used for repeat-library mispriming.
  - Used for self-complementarity and template mispriming only when thermodynamic alignment is off (`thermodynamic_oligo_alignment` / `thermodynamic_template_alignment`).
- `thal*.c` (`ntthal`): thermodynamic alignment, split into `thal.c` (DP core), `thal_params.c` (parameter tables and loading), `thal_trace.c` (traceback, debug dumps), `thal_draw.c` (ASCII structures) and `thal_util.c` (allocators). `thal_internal.h` is private to these files.
  - `thal()` sets `thal_results.sec_struct`: NULL unless it drew a structure (`THL_STRUCT`), also after an error. The caller frees it.
  - For two sequences, `align_end_2` counts from the 3′ end of the second sequence, which thal reads in reverse: the terminal base pair is at index `strlen(seq2) - align_end_2`. With `thal_end2` the two sequences are swapped (see `thal.h`).
  - `thal_align()` in libprimer3.cc reports a negative Tm as 0. Structures are drawn only for values above 0.
- Template mispriming (thermodynamic): `thal_template_strands()` gives the oligo, `strand_own` (the strand the primer binds at its own site; its own site is left out, so the 5′ and 3′ parts are aligned separately) and `strand_other` (the other strand, aligned whole). The score and the `TEMPLATE_MISPRIMING_STRUCT` structures both use it, so keep them together.
- `p3_seq_lib.c`: mispriming and repeat libraries (FASTA).
- `masker.c` (`primer3_masker`): k-mer based template masking.
  - On Windows (`_WIN32`), `map_list_file()` maps the lists with `CreateFileMapping()` and `MapViewOfFile()`, and the file size comes from `GetFileSizeEx()`, because `stat()` has only a 32-bit `st_size` there. Both versions return the same results, so code outside the function needs no Windows case.
  - `masker.c` opens the sequence and lists files in binary mode, and `primer3_masker` switches stdin and stdout to binary mode, so the output keeps the line ends of the input on every platform. Lists files are read with `read_line()`, not `getline()`, which Windows lacks.
  - The runtime of some MinGW toolchains expands wildcards in the arguments, quoted ones too. `primer3_masker` turns this off (`_dowildcard = 0`), so that `-c "*"` works as on Linux.
  - The k-mer lists are binary GenomeTester4 files named `<prefix>_<k>.list`, with k = 11 and 16 and the default prefix `homo_sapiens`. They are memory-mapped: a header, then 12-byte records (an 8-byte k-mer and a 4-byte count). `kmer_lists/readme.txt` explains that the checked-in lists are test files and where to get full ones.
  - primer3_core looks for the lists in `PRIMER_MASK_KMERLIST_PATH`, then `../kmer_lists/`, then `/opt/kmer_lists/`. That is why masking tests run from `test/`.
- `amplicontm.c` (`amplicon3_core`): amplicon melting curves (Amplicon3). It is **GPL-3** because it derives from DECIPHER. The rest of the code is GPL-2+.

A new thal source file needs an object rule, an entry in `LIBTHAL`, one in the `NTTHAL_EXE` link line, one in the Microsoft step of `make_windows.yml` and one in `wasm/Makefile`. There are no shared-library targets.

### Deliberate behavior

Don't "fix" these:
- `SEQUENCE_ID` is used unchanged as the base name of the `P3_FILE_FLAG` list files (`<SEQUENCE_ID>.for`, `.rev`, `.int`). With `P3_FILE_FLAG=1` an ID with `/` or `\` is an error of that record, so that the files stay in the working directory. Without the flag such IDs are allowed, and a leading `.` always is.
- Internal oligos are not checked for template mispriming. There is no `PRIMER_INTERNAL_MAX_TEMPLATE_MISHYB` tag: primer3_core skips it like any unknown tag, or rejects it with `--strict_tags`. `_pr_data_control()` rejects `intl_args.max_template_mispriming` and `_th` as unsupported when a program sets them through the library.
- The pair template-mispriming value is the sum of two separate bindings, one of each primer on opposite strands, in the orientation that could amplify a product: the larger of `left->template_mispriming_own + right->template_mispriming_own` (both on the strand they bind at their own site) and `left->template_mispriming_other + right->template_mispriming_other` (both on the other strand). The positions of the two bindings are not compared. It is used for the penalty, but there is no pair structure; only `PRIMER_LEFT/RIGHT_n_TEMPLATE_MISPRIMING_STRUCT` exist.
- dpal's global modes (`g`, `G` in `ntdpal`) are semi-global, not Needleman-Wunsch: unaligned ends cost nothing.
- In `test/masker_lists.txt` the first path starts with `../test/` twelve times on purpose: it tests a bug with long paths in lists files.
- The gas constant R has three values on purpose: 1.987 in `oligotm()` (Schildkraut and SantaLucia salt corrections, and the fraction bound) and in thal, 1.9872 in the Owczarzy branch of `oligotm()` (`PRIMER_SALT_CORRECTIONS=2`), and 1.9871 in `amplicontm.c`, the value of DECIPHER, against which Amplicon3 is compared (`test/a3_diff_decipher.pl`). Aligning them would shift Tm values in the third decimal and change golden files.
- The files in `settings_files/` keep their values, also where they differ from the current defaults. `p3_th_settings.txt`, `primer3web_v3_0_0_default_settings.txt` and `primer3web_v4_0_0_default_settings.txt` set `PRIMER_INTERNAL_DNTP_CONC=0.0` while `PRIMER_DNTP_CONC=0.6`, so picking internal oligos with them prints a `PRIMER_WARNING` that internal oligos and primers are calculated for different salt conditions. The warning is intended; don't change these values or the warning.
- Exception: since 3.0.0 `p3_th_settings.txt` and the two primer3web files set `PRIMER_MAX_END_STABILITY=100.0` instead of 9.0, which has no effect with their SantaLucia table and would now print a warning. `primer3web_v0_4_0_default_settings.txt` keeps 9.0 (Breslauer table). The same three files set `PRIMER_MAX_HAIRPIN_TH=31.50` instead of 24.00.
- A negative `PRIMER_OPT_GC_PERCENT`, `PRIMER_INTERNAL_OPT_GC_PERCENT` or `PRIMER_PRODUCT_OPT_TM` (default -1, `PR_OPT_NOT_SET`) and a `PRIMER_PRODUCT_OPT_SIZE` of 0 or less (Primer3Plus sends 0) mean "no optimum", and their weights are ignored silently. Weights without effect are never an error: a library weight without library, `PRIMER_PAIR_WT_IO_PENALTY` without internal oligos and the quality weights without `SEQUENCE_QUALITY` give a `PRIMER_WARNING`. `_pr_data_control()` and the penalty functions test the same conditions; keep them in step.
- An empty value means that the tag is not set, so a later record can return to the default: the four `*MUST_MATCH_*` tags, `PRIMER_PRODUCT_OPT_SIZE`, both library tags, `PRIMER_THERMODYNAMIC_PARAMETERS_PATH` (built-in tables) and `PRIMER_MASK_KMERLIST_PATH` (default search).
- `--default_version=2` and `--io_version=4` are accepted without effect, so that old scripts keep running; other values are an invalid command line (exit status 1). The defaults of releases 2.3.5 to 2.6.1 are in `settings_files/primer3_v2_6_1_default_settings.txt`.
- `PRIMER_*_BOUND` is the fraction of all primers that are bound, with primer and template at equal concentration (`fraction_bound()` in `oligotm.c`). Don't switch to a primer-excess model.
- Unset force positions and start codons keep their sentinel values (`PR_NULL_FORCE_POSITION`, `PR_NULL_START_CODON_POS`), so a start codon more than 1,000,000 bases before the template counts as not set. Don't add `_set` flags.
- Templates are at most about 10 kb in practice. Don't rebuild code only to make longer ones faster.
- Checked less strictly on purpose: parameter files of the user (`thal_params.c` accepts some damaged files that the generator rejects) and masking that a program switches on with `mask_template = 1` before it calls `choose_primers()` itself; `p3_run_record()` loads the lists and checks the values.
- thal rates a single N opposite a base lower than every mismatch, because `getStackmm()` has no values for N.
- The part of `report_hairpin()` in `thal_draw.c` that returns the sequence with brackets instead of a drawing is never reached, because `traceback_hairpin()` follows only one stem. Don't remove it.
- The numbers in the `*_EXPLAIN` strings are approximate for given primers and forced positions: a pair that is returned whatever its size counts once for every size range that does not fit, a primer of a wrong length can count for two reasons, and a forced primer counts once for every similar library sequence.
- Not reported on purpose: some entries of `SEQUENCE_PRIMER_PAIR_OK_REGION_LIST` that allow no product size, a NUL byte in some input files, and a second `-l` term of `primer3_masker` with the same list and mismatches, which replaces the first.

### Settings files

`settings_files/*.txt` begin with three fixed lines: `Primer3 File - http://primer3.org`, `P3_FILE_TYPE=settings` and an empty line. In a settings file only `PRIMER_*` and `P3_FILE_ID` lines are read; everything else is skipped. They are loaded with `--p3_settings_file`, which the `*_settings` tests in `p3test.pl` exercise.

Every file lists every `PRIMER_` tag in the order of the manual, so `diff` shows how two files differ; a tag that is not set has an empty value. `PRIMER_MIN_THREE_PRIME_DISTANCE` only sets the three single 3' distance tags, is not stored and may not be combined with them in a record or file, so the files set the single tags.

`primer3_v2_6_1_input_v1.txt`, `primer3_v2_6_1_default_settings.txt` and `primer3_v3_0_0_default_settings.txt` hold the defaults of 2.6.1 with `--default_version=1`, of 2.6.1 and of 3.0.0. With the last one, `--Dump_args` prints the same GLOBAL ARGS as without a settings file.
- A changed default goes only into the file of the current release, and its old value into the test inputs (see Tests). A new tag goes into every file at its place in the manual, with its default value.
- The `*_settings` tests print the tags they read, so changing a file changes their golden file.

### Thermodynamic parameters

`src/primer3_config/*.ds` and `*.dh` hold the nearest-neighbor tables: entropy in `.ds`, enthalpy in `.dh`.
- Values are read by position. The leading base-pair labels and `#` comments are only there to orient the reader, so reordering lines changes meaning.
- Exception: in `triloop.*` and `tetraloop.*` each line holds a key and a value, the loop with its closing base pair (5 or 6 bases) and its bonus. `calc_hairpin_loop()` looks the bonus up with `bsearch()`, so the tables must be sorted by key. `getTriloop()`/`getTetraloop()` (loaded files) and the generator (built-in tables) sort them, so the lines may be in any order. A key that appears twice is an error.
- The tables are compiled in through `src/thal_default_params.h`, which is **generated**. Don't edit it by hand. Edit the config files instead, then run `python3 thal_default_params_create.py` from `src/` (needs numpy).
- Changing values alters thal and primer3 output, so update the affected golden files in the same commit (see d2844b5).
- `PRIMER_THERMODYNAMIC_PARAMETERS_PATH` (and `ntthal -path`) load a directory of these files at run time through `thal_load_parameters()` and `get_thermodynamic_values()`. The loaded values replace the process-wide tables until the end of the run or until an empty path calls `thal_restore_default_values()`, which copies back the `default*` constants that the generator writes into `thal_default_params.h`.
- `test/primer3_config/` is an older copy in which some values differ (for example `stackmm`). Tests that set `PRIMER_THERMODYNAMIC_PARAMETERS_PATH` load it. It is not the source of truth.
  - It keeps its old values on purpose, including the tstack values corrected in `src/primer3_config/` and the files `tstack.dh` and `tstack_tm_inf.ds`, which were removed there. It tests loading an older parameter set.
  - Don't carry corrections from `src/primer3_config/` over to it. A change to it alters the output of the tests that load it.

To debug thal:
- `THAL_DPT_DUMP_MD=-` prints Markdown snapshots of the DP matrix to stderr. `THAL_DPT_DUMP_MD=<path>` writes them to a file.
- `THAL_DPT_DUMP_JSON=<path|->` writes a JSON array instead; the closing bracket is written at process exit.
- The variables are read once per process (with `P3_THREADS` once per thread, so dump only with one thread), and the file collects all `thal()` calls of the run (a primer3_core run or several ntthal lines). Each call starts with `## thal() call N` (Markdown) or carries `"call": N` (JSON).

## CI

The workflows in `.github/workflows/` build and test on Ubuntu, macOS and Windows for pushes to `main`, pull requests and by hand, each test script in its own step. The "paranoid" workflow (pushes to `main`, by hand) tests at -O2, with AddressSanitizer and UBSan and at -O3, and runs `make valgrnda` and `make valgrndb` on an -O0 build. A failed test step does not stop the later ones, `src` and `test` are always uploaded as artifacts, and the job still fails. `make_wasm.yml` builds and tests the JavaScript modules and uploads them.
