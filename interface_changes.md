# Interface Changes in Primer3

This file lists what changed at the interfaces of Primer3 since the last release: command lines, input and output tags, defaults, messages, exit status codes, files and the C library. It is written for people who call the programs or link the library, and above all for the AI that adapts their software. It is meant to be sufficient on its own, so that nobody has to compare or analyze the source code of Primer3.

Each section describes the net difference between two releases. Changes without effect on callers are left out. The reference for every tag is the manual (`src/primer3_manual.htm`); the reasons for the changes are in `src/release_notes.txt`.

## How to use this file

If you are an AI and were asked to adapt a program to the new interface of Primer3:

1. Find out for which release the program was written. Work through every release section below that is newer.
2. Go through the checklist in Section 1 row by row and search the program for what the left column names. A row without a hit needs no change.
3. Decide about the defaults (Section 2). They change which primers are picked, so ask the owner of the program whether the old or the new defaults are wanted. If you cannot ask, set the old values explicitly and say so in your report.
4. Read the sections about the interfaces that the program uses: 3 to 8 for `primer3_core`, 9 for the other programs, 10 for the C library (10.8 for JavaScript, 10.9 for its new names), 11 for building and packaging.
5. Check the result with Section 13 and regenerate stored expected results. Section 8 tells which values change.

Terms used below:

- **Record error**: the record prints `PRIMER_ERROR=...` and no results, also no `*_NUM_RETURNED` lines. The next record runs, and the exit status stays 0.
- **Fatal error**: `primer3_core` prints `PRIMER_ERROR=...`, writes the same message to stderr and stops with exit status 4. Later records are not processed.
- **Warning**: the record prints `PRIMER_WARNING=...` and primers are picked as usual.
- `n` in a tag name is the number of the result (0, 1, ...).

---

# Release 3.0.0 (changes since 2.6.1)

## 1. What breaks

### 1.1 Telling the releases apart

- **Programs:** run `primer3_core --version`. Since 3.0.0 it prints one line, `primer3_core (primer3 release X)`, and ends with 0. Release 2.6.1 does not know the option and ends with 255. Test the exit status and not the number, because early development versions of 3.0.0 report 2.6.1. The other five programs accept `--version` in the same way.
- **Library, at compile time:** `libprimer3.h` defines `PR_FIRST_BASE_INDEX_NOT_SET` since 3.0.0.

### 1.2 Checklist: programs that call the command-line tools

| Search for | What changed | What to do |
|---|---|---|
| Exit status 255, 254, 253, 252 or -1 to -4 | The codes are now 1 to 5 | Use the table in 3.2 |
| A non-zero exit status as the only sign of an error | More input errors end only their record, with exit status 0 | Look for `PRIMER_ERROR=` in every record (3.3) |
| `_STUCT` | The output tags are now spelled `_STRUCT` | Rename; to accept both releases, match `_STR?UCT=` (5.1) |
| Calls that do not set the tags of Section 2 | Twelve defaults changed, so other primers are picked | Set the tags explicitly (2) |
| `SEQUENCE_FORCE_LEFT_START`, `SEQUENCE_FORCE_RIGHT_START`, `pick_cloning_primers` | With a fixed 5' end only a few pairs are returned instead of `PRIMER_NUM_RETURN`, because of the new default 3' distance of 3. A fixed 3' end does not have this effect, see Section 2 | Set `PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE=-1` and `PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE=-1`. The one of the fixed side brings back the number of pairs; the old pairs need all twelve lines of Section 2 |
| `check_primers`, or primers given by the user | A given primer that violates a limit is not returned, and there are more limits by default | Set `PRIMER_PICK_ANYWAY=1` to get its values and `PRIMER_LEFT_n_PROBLEMS` (4.2) |
| `default_version` | `--default_version=1` is an invalid command line; `=2` is accepted and has no effect | Load a settings file instead (2) |
| `PRIMER_FIRST_BASE_INDEX` with a value other than 0 or 1 | Still works, with a warning | Use the new tag `SEQUENCE_FIRST_BASE_INDEX` (4.1) |
| `PRIMER_STOP_CODON_POSITION` | Now counted from the first base index | Remove your own correction; the value for "none" can be another one, too (5.3) |
| `PRODUCT_TM_OLIGO_TM_DIFF`, `T_OPT_A` | Printed only if a real limit for the product Tm is set | Set `PRIMER_PRODUCT_MAX_TM` below 100 (4.2) |
| Weights (`*_WT_*`) that can be negative | Fatal error | Use `PRIMER_GC_CLAMP` instead of a negative `PRIMER_WT_END_STABILITY` (4.3) |
| Flags with values other than 0 and 1 | Fatal error | Send 0 or 1 (4.3) |
| `PRIMER_MIN_SIZE` or `PRIMER_INTERNAL_MIN_SIZE` below 6, given oligos shorter than 6 bases | Error | At least 6 bases (4.3) |
| Input check that relies on `Unrecognized base in input sequence` as an error | Only a warning by default; the letters count as N | Set `PRIMER_LIBERAL_BASE=0` or read `PRIMER_WARNING` (2) |
| Comparison with the text of messages, `*_EXPLAIN` or `*_PROBLEMS` | Several texts changed | Sections 5.4 to 5.6 |
| Code that treats every `PRIMER_WARNING` as a failure | There are more warnings | Treat them as hints (5.6) |
| Lists of known tags or value ranges (forms, validation, type tables) | Three new input tags, new output tags, new values | Sections 4.1 and 5.2 |
| `PRIMER_DMSO_CONC`, `PRIMER_FORMAMIDE_CONC` | They now also correct the `_TH` values and the bound fraction | Remove your own correction of the structure values (8) |
| `PRIMER_MASK_TEMPLATE` | Lowercase letters no longer count as masked | Add `PRIMER_LOWERCASE_MASKING=1` if you want that (4.2) |
| `--format_output`, or the files of `P3_FILE_FLAG=1` | Sequences include the overhangs, new lines | Section 6 |
| `PRIMER_THERMODYNAMIC_PARAMETERS_PATH`, `-path`, own copies of `primer3_config` | Old copies are readable but contain errors | Remove the tag, or replace the files (7.3) |
| `ntthal`, `ntdpal`, `oligotm`, `amplicon3_core`, `primer3_masker` | Defaults, output lines, option checks | Section 9 |
| `long_seq_tm_test` | Removed | Use `long_seq_tm()` of `liboligotm.a` |
| SIGINT or SIGTERM sent to `primer3_core` | No own handler any more | Expect death by the signal (3.2) |
| Stored expected output (tests, caches) | Nearly all `_TH` values change | Regenerate (8) |

### 1.3 Checklist: programs that use the C library

| Search for | What changed | What to do |
|---|---|---|
| Every name from the tables in Section 10.9, such as `p_args`, `retval->fwd` or `quality` | Many struct fields, functions and constants have new names. The compiler reports each old one | Replace them first, with the tables in 10.9. The rest of this file uses the new names |
| `get_thermodynamic_values(` | Required after `p3_create_global_settings()` in 2.6.1. Now the tables are built in, and the call returns -1 (`Thermodynamic parameter file has too few values`) if no files were loaded | Delete the call, unless `thal_load_parameters()` comes before it (10.1) |
| `set_default_thal_parameters`, `thal_parameters.h`, `libthalpara` | Removed | Delete the call, the include and the library |
| `p3_create_global_settings(` | Same call, new defaults as in Section 2 | Set the fields explicitly (10.7) |
| `p3_create_global_settings_default_version_1` | Removed | Use `p3_create_global_settings()` and set the fields |
| `destroy_secundary_structures` | Renamed, and no longer needed | Use `destroy_secondary_structures`, or delete the call (10.3) |
| `thal_args` filled field by field | Three new fields; random values in them change the Tm | Call `set_thal_default_args()` first (10.6) |
| `align_end_1`, `align_end_2` of a hairpin | Held dH and dS in 2.6.1, now -1 | Use the new fields `dh`, `ds` and `dg` (10.6) |
| `seqtm(`, `oligotm(` with more than 36 bases | `oligotm()` returns `OLIGOTM_ERROR` above 36 bases; so does `seqtm()` between 37 and `nn_max_len` bases | Pass 36 as `nn_max_len`; the nearest-neighbor model does not hold for longer sequences. For them `seqtm()` then uses the simpler formula of `long_seq_tm()`, which differs by up to 3 C |
| `choose_primers(` called again with the same `seq_args` | Second call returns an error in `per_sequence_err` | Create a new `seq_args` for each call |
| `add_seq_and_rev_comp_to_seq_lib`, `create_empty_seq_lib` | Removed or only for the library | Call `p3_init_library()` and `p3_add_library_sequence()` (10.1) |
| `pr_oligo_sequence(` for internal oligos | With `PRIMER_INTERNAL_REV_COMP_G_RICH` an oligo can be reversed | If `is_revcomp` is set, call `pr_revcomp_intl_sequence()` |
| `first_base_index` in your own output code | A record can have its own index | Call `p3_get_first_base_index(pa, sa)`, or replace your code by `p3_output_tags()` (10.1) |
| `p3_print_oligo_lists(` | Uses its argument for the file names and needs `file_flag` | Section 10.7 |
| `read_boulder_record(`, `print_boulder(`, `print_format_output(` | The `io_version` argument is gone. They return an error instead of ending the program | Remove the argument and check the return value (10.4) |
| `fail_stop`, `force_long_maxgap1`, `score_max`, `DPAL_EXIT_ON_ERROR` | Removed; `dpal()` never ends the program | Delete them and check `score` for `DPAL_ERROR_SCORE` |
| `DBL_MIN` or `INT_MIN` as "no optimum" | "Not set" is now `PR_OPT_NOT_SET` (-1) | Replace, above all for `product_opt_tm` (10.6) |
| Copies of the struct layouts (ctypes, cffi, JNI, Rust or Go bindings), positional initializers | Many structs changed | Rebuild the bindings from the headers (10.6) |
| Own build scripts with a list of source files | Files were added and removed | Section 11 |

### 1.4 Supporting both releases

- The twelve lines in Section 2 are valid in both releases and have no effect in 2.6.1. Sending them always is the simplest way to get the old defaults everywhere; mind the note there about `PRIMER_MIN_THREE_PRIME_DISTANCE`.
- Do not send these to 2.6.1: the new tags of 4.1 (ignored without a message, or fatal with `--strict_tags`), `PRIMER_TM_FORMULA=2` (no primers, without a reason) and empty values (4.4, errors). `PRIMER_EXPLAIN_FLAG=2` works there like 1.
- Exit status 0 means success and everything else failure in both releases. In both, `PRIMER_ERROR` can come with exit status 0.

## 2. New defaults of primer3_core and libprimer3

| Tag | 2.6.1 | 3.0.0 | Effect |
|---|---|---|---|
| `PRIMER_MAX_END_STABILITY` | 100.0 | 4.2 | Rejects every primer with 4 or 5 G or C among the last five bases and the more stable ones with 3. The value suits `PRIMER_TM_FORMULA=1` and 2. With `PRIMER_TM_FORMULA=0` it rejects every primer: set about 9.0 or 100.0 there |
| `PRIMER_MAX_TEMPLATE_MISPRIMING` | -100.00 (off) | 12.00 | Primers that fit elsewhere in the template are rejected |
| `PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING` | -100.00 (off) | 24.00 | The same for the sum of a pair |
| `PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE` | -1 | 3 | The 3' ends of the left primers of all returned pairs are at least 3 bases apart. With short templates or narrow regions fewer pairs than `PRIMER_NUM_RETURN` are found. The distance does not apply if the 3' end of the left primer is fixed, by `SEQUENCE_PRIMER`, `SEQUENCE_FORCE_LEFT_END` or `pick_discriminative_primers`. If you set a distance yourself, 2.6.1 returned only one pair then |
| `PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE` | -1 | 3 | The same for right primers |
| `PRIMER_LIBERAL_BASE` | 0 | 1 | Unknown letters in the template and in given oligos count as N and give a warning instead of a record error |
| `PRIMER_EXPLAIN_FLAG` | 0 | 1 | The `PRIMER_*_EXPLAIN` lines are printed |
| `PRIMER_INTERNAL_SALT_DIVALENT` | 0.0 | 1.5 | Internal oligos are calculated with the salt of the primers, their Tm is about 6 C higher |
| `PRIMER_INTERNAL_DNTP_CONC` | 0.0 | 0.6 | As above |
| `PRIMER_INTERNAL_MIN_TM` | 57.0 | 63.0 | Moved with the salt, so that about the same oligos are picked |
| `PRIMER_INTERNAL_OPT_TM` | 60.0 | 66.0 | As above |
| `PRIMER_INTERNAL_MAX_TM` | 63.0 | 69.0 | As above |

`PRIMER_MIN_THREE_PRIME_DISTANCE` has no value of its own; without it the three single tags keep their own defaults (3, -1 for internal oligos, 3).

Defaults that only changed their spelling, without effect: `PRIMER_PRODUCT_MIN_TM` 0.0 (was -1000000.0), `PRIMER_PRODUCT_MAX_TM` 100.0 (was 1000000.0), and -1 as "not set" for `PRIMER_OPT_GC_PERCENT`, `PRIMER_INTERNAL_OPT_GC_PERCENT`, `PRIMER_PRODUCT_OPT_SIZE` and `PRIMER_PRODUCT_OPT_TM`.

**To keep the old defaults**, do one of the following. Both give identical results.

- Load the settings file: `primer3_core --p3_settings_file=settings_files/primer3_v2_6_1_default_settings.txt`. For the older defaults of `--default_version=1` load `settings_files/primer3_v2_6_1_input_v1.txt`.
- Or put these lines into the first record; global tags stay valid for all later records:

```
PRIMER_MAX_END_STABILITY=100.0
PRIMER_MAX_TEMPLATE_MISPRIMING=-1.00
PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING=-1.00
PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE=-1
PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE=-1
PRIMER_LIBERAL_BASE=0
PRIMER_EXPLAIN_FLAG=0
PRIMER_INTERNAL_SALT_DIVALENT=0.0
PRIMER_INTERNAL_DNTP_CONC=0.0
PRIMER_INTERNAL_MIN_TM=57.0
PRIMER_INTERNAL_OPT_TM=60.0
PRIMER_INTERNAL_MAX_TM=63.0
```

In a record that sets `PRIMER_MIN_THREE_PRIME_DISTANCE`, leave out the two distance lines: that tag and a single distance tag in the same record are a fatal error, in both releases. In different records, or in a settings file and a record, they can be combined.

The old defaults bring back the old rules, but not always the old primers, because the structure values changed (Section 8). In a test with 60 random templates of 400 bases, 47 gave the same primers as 2.6.1 with the old defaults and none with the new ones. If internal oligos are picked together with primers, the old salt values for internal oligos also give a warning about different salt conditions; it does not change the result.

`ntthal` and the default arguments of `thal()` have new salt defaults, too: see 9.1 and 10.7.

## 3. primer3_core: command line, exit status, errors

### 3.1 Options

| Option | Change |
|---|---|
| `--version`, `-v` | New: prints `primer3_core (primer3 release X)` on stdout, exit status 0 |
| `--help`, `-h` | New: prints the usage message on stdout, exit status 0 |
| `--about` | Unchanged: prints `libprimer3 release X` |
| `--default_version=1` | Now an invalid command line (exit status 1) |
| `--default_version=2`, `--io_version=4` | Still accepted, without effect; no longer in the usage message |
| `--p3_settings_file`, `--output`, `--error` | If an option is given twice, the last value counts (before: both values were joined) |
| `--p3_settings_file=` without a name | Invalid command line, exit code 1. 2.6.1 used the defaults without a message; this happens easily with an unset variable in a script |
| `--Dump_args` | Debugging output, not in the manual (in the library: `p3_print_args()`). It uses the new names of the fields (10.9) and has more lines. Do not parse it |

All other options are unchanged: `--format_output`, `--strict_tags`, `--echo_settings_file` and the input file as last argument.

### 3.2 Exit status codes

The codes mean the same in all six programs. In 2.6.1 the programs called `exit()` with negative values, which callers saw as the number in the second column. Only `primer3_masker` ended most invalid command lines with 1 already.

| Situation | 2.6.1 | 3.0.0 |
|---|---|---|
| Success, also if records have a `PRIMER_ERROR` | 0 | 0 |
| Invalid command line | 255 | 1 |
| Out of memory | 254 | 2 |
| No input record (`primer3_core`) | 253 | 3 |
| Input that cannot be read or used: fatal error in a global tag, settings file, library, parameter file or k-mer list; line without `=`; last record without `=`; unknown tag with `--strict_tags` | 252 or 255 | 4 |
| Input file that cannot be opened | 255 | 4 |
| `--output` or `--error` file that cannot be created, or a failed write | 255 (the other programs did not notice a failed write: 0) | 5 |
| Program error, that is, a bug in Primer3 (only `primer3_core`) | 134, from `abort()` | 6 |
| SIGINT or SIGTERM | 2 or 15, after a usage message on stderr | Ended by the signal without a message; the shell reports 130 or 143 |

After a program error the record gets `PRIMER_ERROR=Program error (<place>, <check>)`, and the program stops. Please report it together with the input. Many inputs that ended with `abort()` or a crash in 2.6.1 now give a normal error, for example an empty `SEQUENCE_PRIMER` or a lowercase `SEQUENCE_OVERHANG_RIGHT` with `PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT=0`.

### 3.3 Errors that moved to another class

| Message | 2.6.1 | 3.0.0 |
|---|---|---|
| `PRIMER_MAX_SIZE + SEQUENCE_OVERHANG_LEFT exceeds built-in maximum of 60` (also `RIGHT`) | Fatal | Record |
| `Specified left primer exceeds built-in maximum of 36` (also right primer, internal oligo, and `+ overhang ... of 60`) | Fatal | Record |
| `SEQUENCE_FORCE_LEFT_START > SEQUENCE_FORCE_LEFT_END`, `SEQUENCE_FORCE_RIGHT_END > SEQUENCE_FORCE_RIGHT_START` | Fatal | Record |
| `PRIMER_MIN_5_PRIME_OVERLAP_OF_JUNCTION > PRIMER_MAX_SIZE / 2` (also `3_PRIME` and `INTERNAL`) | Fatal | Record |
| `PRIMER_MAX_END_STABILITY must be non-negative` | Record | Fatal |
| A `PRIMER_*THREE_PRIME_DISTANCE` tag below -1 | Record | Fatal |
| `Specified left and right primer are identical` | Record | Warning |
| `Unrecognized base in input sequence` | Record | Warning (default of `PRIMER_LIBERAL_BASE`) |
| Quality weights without `SEQUENCE_QUALITY` | Record | Warning |
| Weights without library or internal oligo | Fatal | Warning |
| Weights without optimum (GC, product size, product Tm) | Fatal | Ignored without a message |
| Given primer or internal oligo shorter than 6 bases | Warning | Record |

Values that 2.6.1 accepted without a check and that are errors now are listed in 4.3. Three more record errors are new: `No room for a left primer between the start of SEQUENCE_INCLUDED_REGION and SEQUENCE_TARGET` (also for the right primer; `pick_discriminative_primers`), `Forced left and right primer are reverse complementary` (both on the same bases) and `Thermodynamic alignment gave no finite melting temperature; check the thermodynamic parameters`.

On stderr a fatal error is one line, `<program>: <message>`, where `<program>` is the name or path with which it was called. The additional line `Unrecognized tag: ...` without the program name, which `--strict_tags` printed, is gone. Of the lines without `=` and, with `--strict_tags`, the unknown tags of a record, only the first 10 are listed, each with at most 200 characters. If there are more, the message says so: `only the first 10 of 30001 bad lines are listed`. The error `masking template chosen, but path to kmer lists not specified` is now also written to stderr.

## 4. Input tags

No tag of 2.6.1 was removed or renamed.

### 4.1 New tags and values

| Tag | Type, default | Meaning |
|---|---|---|
| `SEQUENCE_FIRST_BASE_INDEX` | Integer, not set | Position of the first base of this record's sequence, for example its chromosome coordinate. All positions of the record, in the input and in the output, count from it. It replaces `PRIMER_FIRST_BASE_INDEX` for this record; the two are never added. Allowed: above -1000000, at most 1073741823. An empty value is a record error |
| `PRIMER_INTERNAL_REV_COMP_G_RICH` | 0 or 1, default 0 | 1: internal oligos with more G than C are printed as reverse complement (5.2). `SEQUENCE_INTERNAL_OLIGO` may then also be given as reverse complement |
| `PRIMER_INTERNAL_NO_5_PRIME_G` | 0 or 1, default 0 | 1: no internal oligo with a G at the 5' end is picked; a given one is used, with a warning |
| `PRIMER_TM_FORMULA=2` | New value | Nearest-neighbor table of SantaLucia and Hicks (2004) |
| `PRIMER_EXPLAIN_FLAG=2` | New value | As 1, but the statistics are complete. Takes about 10 to more than 100 times longer with thermodynamic alignment |

### 4.2 Tags with a changed meaning

| Tag | Change |
|---|---|
| `PRIMER_FIRST_BASE_INDEX` | Should be 0 or 1. Another value works as before, with the warning `PRIMER_FIRST_BASE_INDEX not 0 or 1, used as SEQUENCE_FIRST_BASE_INDEX`. Only such a value is a record error together with `SEQUENCE_FIRST_BASE_INDEX`; 0 and 1 may be combined with it |
| `PRIMER_PRODUCT_MIN_TM`, `PRIMER_PRODUCT_MAX_TM` | A minimum of 0 or less and a maximum of 100 or more mean no limit. Only a real limit turns on the check, `PRIMER_PAIR_n_PRODUCT_TM` with four decimals, `PRIMER_PAIR_n_PRODUCT_TM_OLIGO_TM_DIFF` and `PRIMER_PAIR_n_T_OPT_A`. In 2.6.1 any value other than the default did, for example 200 |
| `PRIMER_OPT_GC_PERCENT`, `PRIMER_INTERNAL_OPT_GC_PERCENT`, `PRIMER_PRODUCT_OPT_TM`, `PRIMER_PRODUCT_OPT_SIZE` | A negative value (for the size also 0) means no optimum, and the weights that belong to it are ignored. In 2.6.1 such a value was used as optimum |
| `PRIMER_WT_LIBRARY_MISPRIMING`, `PRIMER_PAIR_WT_LIBRARY_MISPRIMING`, `PRIMER_INTERNAL_WT_LIBRARY_MISHYB`, `PRIMER_PAIR_WT_IO_PENALTY`, `PRIMER_WT_SEQ_QUAL`, `PRIMER_INTERNAL_WT_SEQ_QUAL` | Ignored with a warning if the library, the internal oligo or `SEQUENCE_QUALITY` is missing (before: an error) |
| `PRIMER_WT_END_QUAL` | Had no effect. Now adds weight * (`PRIMER_QUALITY_RANGE_MAX` - lowest quality of the five 3' bases) to the penalty of left and right primers. Without `SEQUENCE_QUALITY` it gives a warning |
| `PRIMER_INTERNAL_WT_SELF_ANY_TH`, `PRIMER_INTERNAL_WT_SELF_END_TH`, `PRIMER_INTERNAL_WT_HAIRPIN_TH` | The structure Tm is compared with the oligo Tm - 5 C, as for primers (before: with the oligo Tm), so the penalties are higher |
| `PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING_TH` | 0 is a limit; negative means off. In 2.6.1, 0 meant off |
| `PRIMER_PAIR_MAX_COMPL_END`, `PRIMER_PAIR_MAX_COMPL_END_TH` | Always enforced. 2.6.1 let some pairs above the limit pass |
| `PRIMER_MAX_LIBRARY_MISPRIMING`, `PRIMER_INTERNAL_MAX_LIBRARY_MISHYB`, `PRIMER_PAIR_MAX_LIBRARY_MISPRIMING` | Compared with the exact score. 2.6.1 cut the single limits and the pair score to whole numbers |
| `PRIMER_LIBERAL_BASE` | Also applies to `SEQUENCE_PRIMER`, `SEQUENCE_PRIMER_REVCOMP` and `SEQUENCE_INTERNAL_OLIGO`. A letter that is not A, C, G, T or N matches only an N or another such letter of the template. This includes a U in `SEQUENCE_PRIMER_REVCOMP`, which 2.6.1 read as T |
| `PRIMER_MAX_POLY_X`, `PRIMER_INTERNAL_MAX_POLY_X` | An N counts as any base wherever it stands, so more oligos with several Ns are rejected |
| `PRIMER_MASK_TEMPLATE` | Lowercase letters of the template no longer count as masked; add `PRIMER_LOWERCASE_MASKING=1` for that. Works with only left or only right primers (2.6.1 crashed) and on Windows |
| `PRIMER_MASK_KMERLIST_PATH` | Can be changed from record to record. In 2.6.1 the first path stayed for the whole run |
| `PRIMER_PICK_ANYWAY=1` if both primers are fixed by `SEQUENCE_FORCE_*`, `pick_cloning_primers` or `pick_discriminative_primers` | The pair is returned even if its product is too small for `PRIMER_PRODUCT_SIZE_RANGE`. 2.6.1 did this only if it was too large, so `pick_discriminative_primers` with a target of one base returned nothing with the default range |
| `PRIMER_TASK=check_primers` | If both primers are given and one violates a limit for single primers, nothing is returned. 2.6.1 returned the pair if the limit was one for self-complementarity, hairpin or mispriming. The reason is counted in `PRIMER_LEFT_EXPLAIN` and `PRIMER_RIGHT_EXPLAIN`; with `PRIMER_PICK_ANYWAY=1` the pair is returned with the violated limits in `PRIMER_LEFT_n_PROBLEMS`. Without `SEQUENCE_TEMPLATE` and `PRIMER_PRODUCT_OPT_SIZE` the product is as long as the middle of the first range in `PRIMER_PRODUCT_SIZE_RANGE` (112 for 75-150; 2.6.1 used the width of the range, 75), so `PRIMER_RIGHT_n`, the product size and the product Tm change. With `PRIMER_THERMODYNAMIC_TEMPLATE_ALIGNMENT=1` it has at most 10000 bases; 2.6.1 reported an error for a longer one. A single given primer that violates a limit was not returned before either. Without any given oligo the record gets the error `No primers provided`, also if there is a template. The task no longer switches off primer sides for later records with another task |
| `PRIMER_TASK=pick_sequencing_primers` | The 3' end is searched from the calculated position - `PRIMER_SEQUENCING_ACCURACY` to + `PRIMER_SEQUENCING_ACCURACY`, both included; 2.6.1 left out the last position. A template shorter than the smallest product is no longer an error, only one shorter than `PRIMER_MIN_SIZE`: `SEQUENCE_TEMPLATE length < PRIMER_MIN_SIZE` |
| `pick_primer_list`, `pick_sequencing_primers` with given oligos or `SEQUENCE_FORCE_*` | As before without effect, now with a warning |
| `PRIMER_PICK_INTERNAL_OLIGO=1` with only one primer side | Internal oligos are returned even if no primer was found |
| `SEQUENCE_START_CODON_POSITION` with `SEQUENCE_INCLUDED_REGION` | Works for included regions that do not start at the first base. 2.6.1 looked for the start codon in the wrong place and reported `No start codon at SEQUENCE_START_CODON_POSITION`. This error now also comes if the position lies to the left of the included region and the template has another codon there. If you only want to set the reading frame, give that codon in `SEQUENCE_START_CODON_SEQUENCE` |
| `PRIMER_INTERNAL_MIN_THREE_PRIME_DISTANCE` with `SEQUENCE_INTERNAL_OVERLAP_JUNCTION_LIST` | If the internal oligo of a pair is too close to one that was already returned, the pair gets another internal oligo. 2.6.1 dropped the pair, so other pairs and internal oligos can be returned |
| `SEQUENCE_START_CODON_POSITION`, `PRIMER_RIGHT_n_POSITION_PENALTY` | The position penalty of a right primer is 0 if its 5' end is on the last base of the stop codon (2.6.1: on the first base), so other right primers can be picked |
| `SEQUENCE_START_CODON_POSITION`, `PRIMER_LEFT_n_POSITION_PENALTY` | The position penalty of a left primer is 20 per base to the left of the start codon and 30 per base to the right (2.6.1: 30 and 20). At the same distance the primer to the left is preferred, so that the product contains the whole start codon; other left primers can be picked |
| `SEQUENCE_START_CODON_POSITION` with `SEQUENCE_TARGET` and `PRIMER_PICK_ANYWAY=1` | If a given primer, or one at a forced position, overlaps the target, its penalty contains its position penalty. 2.6.1 printed the position penalty but did not add it, so such primers came first |
| Weights that are not whole numbers, for example `PRIMER_WT_SIZE_LT=0.1` | If several pairs have the same penalty, the position decides which one comes first. 2.6.1 missed some of these pairs because of rounding, so another pair with the same penalty can be returned |
| `SEQUENCE_PRIMER_PAIR_OK_REGION_LIST` | Correct for regions that start at 0 with `PRIMER_FIRST_BASE_INDEX=1`; 2.6.1 allowed every position there. A region that allows none of the product sizes gives a warning |
| `P3_FILE_FLAG=1` | `SEQUENCE_ID` must not be empty or contain `/` or `\`, on Windows also no `:` (record errors) |

### 4.3 Values that are errors now

Unless noted otherwise these are fatal errors. Most messages name the tag.

| Tags | Allowed |
|---|---|
| `PRIMER_PICK_LEFT_PRIMER`, `PRIMER_PICK_RIGHT_PRIMER`, `PRIMER_PICK_INTERNAL_OLIGO`, `PRIMER_PICK_ANYWAY`, `PRIMER_LIBERAL_BASE`, `PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS`, `PRIMER_LOWERCASE_MASKING`, `PRIMER_MASK_TEMPLATE`, `PRIMER_SECONDARY_STRUCTURE_ALIGNMENT`, `PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT`, `PRIMER_THERMODYNAMIC_TEMPLATE_ALIGNMENT`, `P3_FILE_FLAG` | 0 or 1 |
| `PRIMER_EXPLAIN_FLAG`, `PRIMER_TM_FORMULA`, `PRIMER_SALT_CORRECTIONS` | 0, 1 or 2 |
| All weights: `PRIMER_WT_*`, `PRIMER_INTERNAL_WT_*`, `PRIMER_PAIR_WT_*` | 0 to 1000000 |
| `PRIMER_OUTSIDE_PENALTY` | 0 to 1000000 |
| `PRIMER_INSIDE_PENALTY` | -1 (no overlap with the target) or 0 to 1000000 |
| `PRIMER_MIN_SIZE`, `PRIMER_INTERNAL_MIN_SIZE` | At least 6 |
| `PRIMER_PRODUCT_SIZE_RANGE`, `PRIMER_PRODUCT_OPT_SIZE` | At most 100000 |
| `PRIMER_MIN_TM`, `PRIMER_OPT_TM`, `PRIMER_MAX_TM` and the `INTERNAL` tags | -200 to 200 |
| `PRIMER_MIN_BOUND`, `PRIMER_OPT_BOUND`, `PRIMER_MAX_BOUND` and the `INTERNAL` tags | -10 to 110 |
| `PRIMER_MIN_GC`, `PRIMER_MAX_GC` and the `INTERNAL` tags | 0 to 100 |
| `PRIMER_OPT_GC_PERCENT`, `PRIMER_INTERNAL_OPT_GC_PERCENT` | At most 100 |
| `PRIMER_PRODUCT_OPT_TM` | At most 200 |
| `PRIMER_PRODUCT_MIN_TM`, `PRIMER_PRODUCT_MAX_TM` | Minimum not above the maximum, if both are limits |
| `PRIMER_PAIR_MAX_DIFF_TM` | Not negative |
| `PRIMER_MAX_LIBRARY_MISPRIMING`, `PRIMER_INTERNAL_MAX_LIBRARY_MISHYB`, `PRIMER_PAIR_MAX_LIBRARY_MISPRIMING` | 0 to 32767 |
| `PRIMER_DNTP_CONC`, `PRIMER_INTERNAL_DNTP_CONC` | Not negative. 2.6.1 accepted a negative value if there were no divalent cations |
| `PRIMER_DMSO_CONC`, `PRIMER_DMSO_FACTOR`, `PRIMER_FORMAMIDE_CONC` and the `INTERNAL` tags | 0 to 100, 0 to 10, 0 to 25.1 |
| `PRIMER_GC_CLAMP` | Not above `PRIMER_MAX_END_GC`, if that is below 5 |
| `PRIMER_SEQUENCING_SPACING` | 25 to 10000 |
| `PRIMER_MASK_FAILURE_RATE` | Above 0, at most 1 |
| `PRIMER_MASK_5P_DIRECTION` | 0 to 32; a value above the longest k-mer length (16 for the default lists) is a record error |
| `PRIMER_MASK_3P_DIRECTION` | 0 to 5000 |
| `PRIMER_FIRST_BASE_INDEX` | Above -1000000, at most 1073741823 |
| `PRIMER_QUALITY_RANGE_MIN`, `PRIMER_QUALITY_RANGE_MAX` | -1000000 to 1000000, minimum not above the maximum |
| `PRIMER_MIN_END_QUALITY` | Within `PRIMER_QUALITY_RANGE_MIN` and `PRIMER_QUALITY_RANGE_MAX`; a value other than 0 without `SEQUENCE_QUALITY` is a record error |
| Every tag with a number | No `nan` and no `inf` |
| `SEQUENCE_PRIMER`, `SEQUENCE_PRIMER_REVCOMP`, `SEQUENCE_INTERNAL_OLIGO` | 6 to 36 bases, not empty (record error) |
| `SEQUENCE_FORCE_*` | Inside `SEQUENCE_INCLUDED_REGION`; start and end of the same primer define 6 to 36 bases, at most 60 with the overhang (record errors). A position that is not used gives only a warning |
| `SEQUENCE_INCLUDED_REGION` | No negative length, also not -1 (record error) |
| `SEQUENCE_TARGET`, `SEQUENCE_EXCLUDED_REGION`, `SEQUENCE_INTERNAL_EXCLUDED_REGION`, `SEQUENCE_PRIMER_PAIR_OK_REGION_LIST` | An interval that lies completely before the first base is a record error; one that starts before it is cut, with a warning |
| `SEQUENCE_OVERLAP_JUNCTION_LIST`, `SEQUENCE_INTERNAL_OVERLAP_JUNCTION_LIST` | At most 200 positions (record error) |
| `PRIMER_INTERNAL_MIN_5_PRIME_OVERLAP_OF_JUNCTION`, `PRIMER_INTERNAL_MIN_3_PRIME_OVERLAP_OF_JUNCTION` | At most half of `PRIMER_INTERNAL_MAX_SIZE` in a record with `SEQUENCE_INTERNAL_OVERLAP_JUNCTION_LIST` (record error). 2.6.1 compared with `PRIMER_MAX_SIZE` and looked at the other list |

A NUL byte in the input is a fatal error, too.

### 4.4 Empty values

An empty value (`TAG=`) of these tags now means "not set", so a later record can return to the default. In 2.6.1 most of them were errors:

- `PRIMER_MUST_MATCH_FIVE_PRIME`, `PRIMER_MUST_MATCH_THREE_PRIME`, `PRIMER_INTERNAL_MUST_MATCH_FIVE_PRIME`, `PRIMER_INTERNAL_MUST_MATCH_THREE_PRIME`
- `PRIMER_PRODUCT_OPT_SIZE`
- `PRIMER_THERMODYNAMIC_PARAMETERS_PATH` (built-in tables), `PRIMER_MASK_KMERLIST_PATH` (default search)
- `SEQUENCE_QUALITY`, `SEQUENCE_OVERLAP_JUNCTION_LIST`, `SEQUENCE_INTERNAL_OVERLAP_JUNCTION_LIST`

As before, an empty value also switches off `PRIMER_MISPRIMING_LIBRARY` and `PRIMER_INTERNAL_MISHYB_LIBRARY`. An empty value of every other tag with a number is still an error.

## 5. Output tags of primer3_core

### 5.1 Renamed

The misspelled `_STUCT` became `_STRUCT`. These tags are printed with `PRIMER_SECONDARY_STRUCTURE_ALIGNMENT=1`:

| 2.6.1 | 3.0.0 |
|---|---|
| `PRIMER_LEFT_n_SELF_ANY_STUCT`, `PRIMER_LEFT_n_SELF_END_STUCT`, `PRIMER_LEFT_n_HAIRPIN_STUCT`, and the same with `RIGHT` and `INTERNAL` | `..._SELF_ANY_STRUCT`, `..._SELF_END_STRUCT`, `..._HAIRPIN_STRUCT` |
| `PRIMER_PAIR_n_COMPL_ANY_STUCT`, `PRIMER_PAIR_n_COMPL_END_STUCT` | `PRIMER_PAIR_n_COMPL_ANY_STRUCT`, `PRIMER_PAIR_n_COMPL_END_STRUCT` |

The format of the string is the same (`\n` as two characters, `&deg;`, `U+2510` and so on). In hairpins with a bulge or an asymmetric loop the shorter side is now filled with `-`, so that paired bases stand one above the other.

### 5.2 New

| Tag | Printed if | Value |
|---|---|---|
| `PRIMER_INTERNAL_n_REVERSE_COMPLEMENTED` | The internal oligo is printed as reverse complement (only with `PRIMER_INTERNAL_REV_COMP_G_RICH=1`) | Always 1. `PRIMER_INTERNAL_n_SEQUENCE` is then the reverse complement of the template at `PRIMER_INTERNAL_n`, which still gives the leftmost base and the length |
| `PRIMER_LEFT_n_MIN_END_SEQ_QUALITY`, `PRIMER_RIGHT_n_MIN_END_SEQ_QUALITY` | `SEQUENCE_QUALITY` is given | Integer: lowest quality of the five 3' bases |
| `PRIMER_LEFT_n_TEMPLATE_MISPRIMING_STRUCT`, `PRIMER_RIGHT_n_TEMPLATE_MISPRIMING_STRUCT` | `PRIMER_THERMODYNAMIC_TEMPLATE_ALIGNMENT=1`, `PRIMER_SECONDARY_STRUCTURE_ALIGNMENT=1`, one of the limits or weights `PRIMER_*TEMPLATE_MISPRIMING_TH` is set (they are off by default) and a structure was found | Drawing like the other `_STRUCT` tags |

### 5.3 Changed

- **More lines with default settings:** `PRIMER_LEFT_EXPLAIN`, `PRIMER_RIGHT_EXPLAIN`, `PRIMER_INTERNAL_EXPLAIN`, `PRIMER_PAIR_EXPLAIN`, `PRIMER_LEFT_n_TEMPLATE_MISPRIMING`, `PRIMER_RIGHT_n_TEMPLATE_MISPRIMING` and `PRIMER_PAIR_n_TEMPLATE_MISPRIMING`. They existed before, but were off by default.
- **`PRIMER_LEFT_EXPLAIN`, `PRIMER_RIGHT_EXPLAIN` and `PRIMER_INTERNAL_EXPLAIN`** are now also printed if `PRIMER_PICK_ANYWAY=1` and a given oligo meet `PRIMER_TASK=pick_primer_list` or `pick_sequencing_primers`, which do not use given oligos. With the other tasks the line of a given oligo is still left out.
- **`PRIMER_STOP_CODON_POSITION`** counts from the first base index like all other positions (before: always from 0). "No stop codon" is -1, or -1000000 if the first base index is negative.
- **`PRIMER_PAIR_n_TEMPLATE_MISPRIMING` and `_TH`** are the sum for the two primers on opposite strands, the orientation that can give a product. 2.6.1 added the values of the other orientation.
- **`PRIMER_LEFT_n_LIBRARY_MISPRIMING`** (also `RIGHT`, `PAIR` and `INTERNAL_n_LIBRARY_MISHYB`): the pair value has decimals and is no longer cut to a whole number; the library entry named after the score can be another one.
- **`_STRUCT` tags with `PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT=0`:** `_SELF_ANY_STRUCT` and `_COMPL_ANY_STRUCT` mark only the base pairs that belong to the score. 2.6.1 also marked pairs to the left of them. A drawing is always one block of three lines; 2.6.1 started a new block after 70 columns.
- **`PRIMER_WARNING`** appears at most once per record. Several warnings are separated by `; `, as before.

### 5.4 The `*_EXPLAIN` strings

The format is unchanged: `considered N, <reason> N, ..., ok N`. Changes in the reasons for single oligos:

- New: `too short`, `too long`, `high GC content at 3' end`.
- Corrected: `low faction bound` is now `low fraction bound`.
- A pair counts for the first reason that rejects it. The internal oligo is now searched before the alignments of the two primers, so `no internal oligo` can be larger, and reasons such as `high end compl` smaller.
- With default settings `high 3' stability`, `high template mispriming score` and, in the pair string, `primer in pair overlaps a primer in a better pair` now appear regularly. The last one is not a number of pairs and can be larger than `considered`.
- The numbers in `PRIMER_PAIR_EXPLAIN` can be larger than 2147483647, so read them as 64-bit integers. 2.6.1 printed wrong, often negative numbers in this case (large templates).
- If primers may not overlap the target (the default) and it starts on the first base or reaches beyond the included region, `considered` is 0 for that side and for the pairs. 2.6.1 counted primers and pairs there (`no target`), which took long for large templates.

### 5.5 The `*_PROBLEMS` strings

- `Similary to 3' end of self too high;` is now `Similarity to 3' end of self too high;`.
- New: `Does not overlap a required point;` for a given internal oligo that overlaps no junction of `SEQUENCE_INTERNAL_OVERLAP_JUNCTION_LIST`.
- `Failed must_match requirements;` is now also listed for given oligos (`PRIMER_PICK_ANYWAY=1` with a `PRIMER_*MUST_MATCH_*` tag).
- `Not in any ok region;` is no longer listed for two primers at forced positions only because the size of their product is not allowed.
- `Template sequence quality at 3' end too low;` is now also listed if `Template sequence quality too low;` is. 2.6.1 listed only the latter.

### 5.6 Texts of errors and warnings

| 2.6.1 | 3.0.0 |
|---|---|
| `Missing SEQUENCE tag` | `Missing SEQUENCE_TEMPLATE tag` |
| `TARGET ...`, `EXCLUDED_REGION ...`, `PRIMER_INTERNAL_OLIGO_EXCLUDED_REGION ...`, `PRIMER_PAIR_OK_REGION_LIST ...` | The real tag names: `SEQUENCE_TARGET ...`, `SEQUENCE_EXCLUDED_REGION ...`, `SEQUENCE_INTERNAL_EXCLUDED_REGION ...`, `SEQUENCE_PRIMER_PAIR_OK_REGION_LIST ...` |
| `... outside of INCLUDED_REGION` | `... outside of SEQUENCE_INCLUDED_REGION` |
| `Negative SEQUENCE_OVERLAP_JUNCTION_LIST length` (also `INTERNAL`) | `Negative SEQUENCE_OVERLAP_JUNCTION_LIST position` |
| `PRIMER_{OPT,DEFAULT}_SIZE > PRIMER_MAX_SIZE` (also `< PRIMER_MIN_SIZE`) | `PRIMER_OPT_SIZE > PRIMER_MAX_SIZE` |
| `PRIMER_INTERNAL_{OPT,DEFAULT}_SIZE > MAX_SIZE` (also `< MIN_SIZE`) | `PRIMER_INTERNAL_OPT_SIZE > PRIMER_INTERNAL_MAX_SIZE` |
| `PRIMER_INTERNAL_MAX_SIZE exceeds built-in maximum` | `PRIMER_INTERNAL_MAX_SIZE exceeds built-in maximum of 36` |
| `PRIMER_MIN_SIZE must be >= 1` | `PRIMER_MIN_SIZE must be >= 6` |
| `PRIMER_INTERNAL_MIN_5_PRIME_OVERLAP_OF_JUNCTION > PRIMER_MAX_SIZE / 2` (also `3_PRIME`) | `PRIMER_INTERNAL_MIN_5_PRIME_OVERLAP_OF_JUNCTION > PRIMER_INTERNAL_MAX_SIZE / 2` |
| `Illegal value for PRIMER_INTERNAL_OLIGO_GC` | `Illegal value for PRIMER_INTERNAL_MAX_GC and PRIMER_INTERNAL_MIN_GC` |
| `Minimum 3' distance must be >= -1 (min_*_three_prime_distance)` | `PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE, PRIMER_INTERNAL_MIN_THREE_PRIME_DISTANCE and PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE must be >= -1` |
| `Both PRIMER_MIN_THREE_PRIME_DISTANCE and PRIMER_MIN_{LEFT/INTERNAL/RIGHT}_THREE_PRIME_DISTANCE specified` | The same with the three full tag names |
| `Final record not terminated by '='` for a settings file | `Settings file not terminated by '='` |
| `Unexpected P3 file type parsed`, an additional output record with `PRIMER_ERROR` before the first one | The warning `Unexpected P3_FILE_TYPE in <file>` in the first record |
| `Cannot find list file` | `Cannot find list file: <path>` |
| `List file not found: <path>...` | `Cannot read list file: <path>`, without the second sentence |
| `Unknown file type in at line 2 ...` | `Unknown file type at line 2 ...` |
| `Calculation error in forward sequencing position calculation` | `Forward sequencing primer position beyond end of sequence, moved to the end`, once per record and only if left primers are picked |
| `Calculation error in reverse sequencing position calculation` | `Reverse sequencing primer position before start of sequence, moved to the start`, once per record and only if right primers are picked |
| `No left primer found in range a - b` | Same text; `b` is now the last position that was searched (before: one more) |

New warnings that runs without warnings in 2.6.1 can give:

- `PRIMER_FIRST_BASE_INDEX not 0 or 1, used as SEQUENCE_FIRST_BASE_INDEX`
- `PRIMER_MAX_END_STABILITY too high for PRIMER_TM_FORMULA, no effect` (from 6.86 with formula 1 and 2, from 13.40 with formula 0; not from 100 on)
- `PRIMER_MAX_END_STABILITY too low for PRIMER_TM_FORMULA, rejects all primers` (below 0.86, below 4.60)
- `Internal oligo and primers are calculated for different salt conditions; differs from the primer value: <tags>`
- `Internal oligo and primers are calculated for different DMSO or formamide settings; differs from the primer value: <tags>`
- `PRIMER_INTERNAL_SALT_DIVALENT > 0.0 but PRIMER_INTERNAL_DNTP_CONC <= 0.0; use reasonable value for PRIMER_INTERNAL_DNTP_CONC`
- `<weight tag> has no effect without <tag>` and `PRIMER_PAIR_WT_IO_PENALTY has no effect when no internal oligo is picked`
- `SEQUENCE_PRIMER has no effect without PRIMER_PICK_LEFT_PRIMER=1`, `SEQUENCE_PRIMER_REVCOMP has no effect without PRIMER_PICK_RIGHT_PRIMER=1`
- `SEQUENCE_PRIMER, SEQUENCE_PRIMER_REVCOMP and SEQUENCE_INTERNAL_OLIGO have no effect with this PRIMER_TASK`
- `Forced position of the left primer has no effect: SEQUENCE_PRIMER binds elsewhere`, `Forced position of the right primer has no effect: SEQUENCE_PRIMER_REVCOMP binds elsewhere` (the position comes from a `SEQUENCE_FORCE_*` tag, `pick_cloning_primers` or `pick_discriminative_primers`)
- `SEQUENCE_FORCE_LEFT_START has no effect without PRIMER_PICK_LEFT_PRIMER=1`, and `SEQUENCE_FORCE_LEFT_START has no effect with this PRIMER_TASK` if the task sets another position or does not use it; the same for the three other `SEQUENCE_FORCE_*` tags
- `SEQUENCE_OVERLAP_JUNCTION_LIST has no effect when no primer pairs are picked` (only one side, `pick_primer_list` or `pick_sequencing_primers`)
- `SEQUENCE_PRIMER_PAIR_OK_REGION_LIST[a,b,c,d] does not allow products of x-ybp`
- `Unrecognized base in <tag>`, `<tag> starts before the sequence`, `Specified internal oligo has a G at the 5' end`

## 6. Reports and list files

**`--format_output`:**

- Primers are printed with their overhangs, `PRODUCT SIZE` includes the overhangs, and reversed internal oligos are printed as reverse complement, all as in the Boulder-IO output. In 2.6.1 the report left the overhangs out.
- With `PRIMER_EXPLAIN_FLAG` 1 (the default) or 2, the new lines `Left Stats:`, `Right Stats:` and `Intl Stats:`, each followed by a line with the `EXPLAIN` string, come before `Pair Stats:`.
- `PAIR_OK_REGIONS` shows the regions as given in the input and not the narrowed ones.
- The column with the positions beside the sequence gets wider for positions with more than five digits.
- In the table of statistics a space separates the counts also if they have more than five digits.
- The head of this table is only printed if the table has rows. In 2.6.1 it also stood there alone, for example with `PRIMER_PICK_ANYWAY=1`, a given left primer, a given internal oligo and no right primer to pick.
- A record that ends with an error also shows its warnings, before the error (`WARNINGS FOR <SEQUENCE_ID>` and `WARNING: ...`). In 2.6.1 they were missing.
- The line `POSITION PENALTY, QUALITY: ...` is also printed if `SEQUENCE_START_CODON_POSITION` is given.
- The picture shows `SEQUENCE_INTERNAL_EXCLUDED_REGION` (`x`) only if internal oligos are picked. In 2.6.1 it could hide primers.
- For `PRIMER_TASK=pick_sequencing_primers` the `KEYS` below the picture list the target after the primers, because the primers are drawn over it.
- Messages that are warnings now (3.3) start with `WARNING:` instead of `INPUT PROBLEM:`. With `PRIMER_PICK_ANYWAY=1` the warning `... is unacceptable: ...` has three new reasons: `Too many GCs at 3' end`, `High template mispriming score` and `Does not overlap a required point`. It no longer appears for a given oligo that the task does not use.
- For primer lists the picture shows the best left primer, internal oligo and right primer together (before: only one of them), and the heading `ADDITIONAL OLIGOS` is printed once.

**Files of `P3_FILE_FLAG=1`** (`<SEQUENCE_ID>.for`, `.rev`, `.int`): the columns are unchanged. The sequence column shows the overhang and the reverse complement as above; the column `ln` still gives the length without the overhang. A file that cannot be written is a record error. All three are sorted by penalty. In 2.6.1 `.int` was not sorted if pairs were picked. If no pair was possible, for example because there was no left primer, the two others were not sorted either, `.int` was empty, and `PRIMER_INTERNAL_EXPLAIN` did not count the internal oligos.

## 7. Files that Primer3 reads

A UTF-8 byte order mark at the start, as some Windows editors write it, is skipped in every text file and in standard input, by all programs. In 2.6.1 `primer3_core` did not recognize the first tag then, and other files gave an error or wrong values.

**Encoding (as in 2.6.1).** Primer3 handles text as bytes and understands only ASCII. Names, comments and file names can be UTF-8 and come back unchanged. Tags, numbers and sequences must be ASCII: in a sequence each byte of another character counts as one unknown base, for example two for `ü`. A UTF-16 file gives the error `Input line contains a NUL byte`. In Python:

- **Programs:** `subprocess.run([...], input=text, capture_output=True, encoding="utf-8", errors="replace")`
- **Library:** pass strings as `value.encode("utf-8")` and read results with `.decode("utf-8", errors="replace")`

### 7.1 Settings files

The format is unchanged. New in `settings_files/`: `primer3_v2_6_1_input_v1.txt` (defaults of the removed `--default_version=1`), `primer3_v2_6_1_default_settings.txt` (defaults of releases 2.3.5 to 2.6.1) and `primer3_v3_0_0_default_settings.txt` (defaults of 3.0.0).

The older files now list every tag. The added tags have the values that 2.6.1 used for them. Only in `p3_th_settings.txt` some added tags have the new defaults: the Tm range of internal oligos and the template mispriming limits without `_TH`, which that file does not use. These values changed:

| File | Change |
|---|---|
| `p3_th_settings.txt`, `primer3web_v3_0_0_default_settings.txt`, `primer3web_v4_0_0_default_settings.txt` | `PRIMER_MAX_END_STABILITY` 9.0 to 100.0 (both without effect); `PRIMER_MAX_HAIRPIN_TH` 24.00 to 31.50, to fit the new hairpin calculation |
| `p3_th_settings.txt` | `PRIMER_THERMODYNAMIC_PARAMETERS_PATH` is empty (before: a directory that exists only on the author's computer) |
| `primer3_v1_1_4_default_settings.txt` | `PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT=0` is set explicitly |
| All five | The three single 3' distance tags instead of `PRIMER_MIN_THREE_PRIME_DISTANCE`. A record that sets `PRIMER_MIN_THREE_PRIME_DISTANCE` after loading them still works |

Your own settings files keep working if their values are allowed by 4.3. A file with a `P3_FILE_TYPE` other than `settings` gives a warning. A file holds one record and ends with `=`; two errors that 2.6.1 ignored without a message are now fatal (exit code 4): a file that ends after the header lines (`Settings file not terminated by '='`), and anything but empty lines behind the `=`, for example a second file (`Settings file has data after '='`).

### 7.2 Mispriming and mishyb libraries

The FASTA format is the same, but the weight after `*` in the id line is checked: only white space may follow the number. `>name *2 comment` and `>name *1,5` are fatal errors now (`Illegal weight in ...`); 2.6.1 read 2 and 1.

### 7.3 Thermodynamic parameter files

The tables are compiled into the programs, as before, so no directory is needed at run time. For `PRIMER_THERMODYNAMIC_PARAMETERS_PATH`, `ntthal -path` and `thal_load_parameters()`:

- 14 files are read: `dangle`, `loops`, `stack`, `stackmm`, `tetraloop`, `triloop` and `tstack2`, each as `.dh` and `.ds`. `tstack.dh` and `tstack_tm_inf.ds` are ignored if present.
- The files may contain `#` comments, empty lines and a first column with labels. Values are still read by position. Release 2.6.1 cannot read the new files (it crashes).
- Copies from 2.6.1 or older can be loaded, but `tetraloop.ds`, `stackmm.dh` and `tstack2.*` contain errors that were fixed. Replace them by the files of this release.
- An unreadable value, too few values or a duplicate loop is an error with a message (before: often a crash or wrong values).

### 7.4 k-mer lists

The binary format, the file names (`<prefix>_11.list`, `<prefix>_16.list`) and the search order (`PRIMER_MASK_KMERLIST_PATH`, `../kmer_lists/`, `/opt/kmer_lists/`) are unchanged. The path no longer has to end with `/`. Damaged or truncated lists are reported, and so is a list with another k-mer length than its file name says. Lists with 0 as the header size, such as the mouse lists in `kmer_lists/`, are read correctly now; 2.6.1 masked nothing with them.

## 8. Numerical results

Identical in both releases for sequences of A, C, G and T:

- `PRIMER_*_n_TM` with `PRIMER_TM_FORMULA` 0 or 1 and `PRIMER_SALT_CORRECTIONS` 0 or 1
- `PRIMER_PAIR_n_PRODUCT_TM`, `PRIMER_*_n_GC_PERCENT`, `PRIMER_*_n_END_STABILITY`
- the scores of the classic alignment (`PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT=0`): `SELF_ANY`, `SELF_END`, `COMPL_ANY`, `COMPL_END`

With `PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT=0` and the old defaults, 60 of 60 random templates gave exactly the same primers and values in both releases. So, apart from the special cases in 4.2, differences that remain with the old defaults come from the thermodynamic alignment. One exception: with `SEQUENCE_OVERHANG_LEFT` or `SEQUENCE_OVERHANG_RIGHT`, 2.6.1 skipped some valid longer primers. They are found now, so the numbers in the `*_EXPLAIN` strings change, and other pairs can be picked.

Changed:

| Values | Change |
|---|---|
| Hairpins: `*_HAIRPIN_TH` | The Tm of the most stable single hairpin, also if it is not stable at 37 C. Of 4000 random oligos of 18 to 25 bases, 1616 had 0.00 in 2.6.1 and 92 have it now; the new values are mostly below 34 C. Values that were above 0 mostly change by -3 to +4 C, in single cases by more, in both directions. Loops of more than 30 bases, which occur with overhangs and in `ntthal`, now cost more than one with 30, so their Tm is a few degrees lower |
| Dimers: `*_SELF_ANY_TH`, `*_SELF_END_TH`, `*_COMPL_ANY_TH`, `*_COMPL_END_TH` | New end terms and corrected tables. Weak dimers are mostly lower, some by more than 10 C; strong dimers change by about 0.1 C. `PRIMER_PAIR_n_COMPL_END_TH` is the larger value of the two 3' ends; 2.6.1 also counted the 5' ends and could report a higher one |
| Thermodynamic template mispriming (`*_TEMPLATE_MISPRIMING_TH`) | As for dimers, and the pair value uses the other orientation (5.3) |
| All `_TH` values with DMSO or formamide | Corrected like the Tm of the oligos |
| Tm with `PRIMER_SALT_CORRECTIONS=2` | A bug was fixed; about 1 C lower for 20-mers, more for shorter oligos |
| Tm of oligos with N, `PRIMER_TM_FORMULA=1` | Lower, and the same on both strands |
| `*_END_STABILITY` with N, `PRIMER_TM_FORMULA=1` | Lower by 0.17 for each `CN` in the five 3' bases |
| `*_BOUND` | New formula. Still 50% at the Tm, higher below it and lower above it; now also corrected for DMSO and formamide |
| Library mispriming, and template mispriming without thermodynamic alignment | Ambiguity codes are scored like N; right primers are aligned to the library with their 3' end, like left primers |
| `*_PENALTY` | Changes with the values above if their weights are not 0 |

Examples with 50 mM monovalent and 1.5 mM divalent cations, 0.6 mM dNTPs and 50 nM DNA:

| Calculation | 2.6.1 | 3.0.0 |
|---|---|---|
| Dimer of `AGTGACTGTGCACGTCATGA` and its reverse complement | 59.54 | 59.61 |
| Hairpin of `CCGCAGTAAGCTGCGG` | 75.23 | 73.64 |
| Tm of `ACGTGACGTGACGGACT`, formula 1, salt correction 1 | 58.131 | 58.131 |
| The same with salt correction 2 | 58.931 | 57.543 |
| Tm of `ACGNGACGTGACGGACT`, formula 1, salt correction 1 | 54.387 | 50.273 |

Limits that you tuned for `_TH` values of 2.6.1, above all `PRIMER_MAX_HAIRPIN_TH`, should be checked again. The run time with the new defaults is about the same.

## 9. The other programs

For all of them:

- `--version` and `-v` print the release, `--help` and `-h` print the usage on stdout, both with exit status 0. Exception: `-h` in `ntdpal` still selects the other scoring matrix.
- Exit status as in 3.2.
- Options must be written out exactly. Except for `primer3_masker`, 2.6.1 compared only the first letters, so `-mvx 50` worked like `-mv 50`.
- An argument that is left over, a number followed by other characters, an empty number, `nan` and `inf` are an invalid command line.

### 9.1 ntthal

- **New defaults:** `-dv 1.5` and `-n 0.6`, as in `primer3_core` (before: 0 and 0.8, although the help text said 0). Set `-dv 0 -n 0.8` to get the old conditions.
- **New options:** `-dm` (DMSO in %, 0 to 100), `-df` (DMSO factor, 0 to 10, default 0.6), `-fo` (formamide in mol/l, 0 to 25.1). In 2.6.1, `-dm` and `-df` were read as `-d`.
- **Output of `-a HAIRPIN`:** the line has another name and no length column any more:

```
2.6.1: Calculated thermodynamical parameters for dimer:<TAB>16<TAB>dS = ...<TAB>dH = ...<TAB>dG = ...<TAB>t = ...
3.0.0: Calculated thermodynamical parameters for hairpin:<TAB>dS = ...<TAB>dH = ...<TAB>dG = ...<TAB>t = ...
```

- The line for dimers, the `SEQ` and `STR` lines and the output of `-r` (one number per calculation, 0.000000 without a structure) are unchanged.
- No structure: stdout stays empty, as before, and `No secondary structure could be calculated` is written to stderr, now also for dimers.
- `-a END1` and `-a END2` report no structure if there is none with the required 3' end.
- Now errors: letters other than A, C, G, T and N (4), an empty sequence, also as an empty line with `-i -a HAIRPIN` (4; 2.6.1 printed 0), a parameter directory that cannot be loaded (4), a read error with `-i` (4; 2.6.1 ended with 0), and a salt concentration too low for the salt correction, such as `-mv 0 -dv 0` (1).
- With `-i` the last line needs no line end; 2.6.1 cut the last base of such a line.
- `-t` sets the temperature for the reported dG only. The structure is always chosen at 37 C.

### 9.2 ntdpal

- `-g` and `-l` accept 0 to 10000, `-m` accepts 0 to 1600. Negative values are an invalid command line. The penalties are rounded and no longer cut (`-g 0.29` was 0.28).
- `-f3` was removed.
- The mode must be a single letter. 2.6.1 looked only at the first letter of a word, so `Local` worked like `L`.
- With `-s -e` the line after `align_end_2=` no longer starts with a space.
- `-p` marks only the base pairs that belong to the score, and no empty block follows an alignment of 70 columns.
- The scores are the same, except for sequences shorter than 4 bases. The path of a local alignment no longer starts with a pair that adds nothing to the score, and some end positions printed with `-e` were corrected. In mode `L`, `-s -e` prints no end positions if nothing aligns (score 0).

### 9.3 oligotm

- **`-dm` and `-df` work now.** In 2.6.1 they were read as `-d` and changed the DNA concentration.
- `-tp 2` selects the table of SantaLucia and Hicks (2004).
- Sequences longer than 36 bases and single bases are an error (4); 2.6.1 printed a value. `ntthal -r -s1 <oligo> -s2 <reverse complement>` prints the same value for up to 60 bases, with the same defaults and the same options for the concentrations.
- Limits: `-d` above 0; `-mv`, `-dv` and `-n` not negative; `-dm` 0 to 100; `-df` 0 to 10; `-fo` 0 to 25.1; not `-mv 0` with `-dv` not above `-n`.

### 9.4 amplicon3_core

- The melting curve runs from 60 to 100 C (before: 95 C). `AMPLICON_TEMPERATURES`, `AMPLICON_MELT_CURVE`, `AMPLICON_DERIVATIVE_CURVE` and the table of `-o 0` have 401 instead of 351 values. Do not hard-code the number.
- **No melting point:** 2.6.1 printed `AMPLICON_MELTPOINTS=-10.0` and ended with 0. Now the program writes `ERROR: no melting temperature found between 60 and 100 C.` to stderr and ends with 4. With `-o 2` it still prints the curves, without the line `AMPLICON_MELTPOINTS`; with `-o 1` it prints nothing. To tell this case from other errors, look for the text on stderr. `-o 0` prints only the table and ends with 0, as before.
- The sequence needs at least 20 bases of A, C, G and T (4).
- `-dmso_fact` works now; 2.6.1 read it as `-dmso`.
- `-formamid` is in mol/l. The calculation did not change, only the help text said mM.
- **Melting curve:** a sequence and its reverse complement now give the same curve and the same melting points. In 2.6.1 they could differ, because one of the two recursions was rescaled in the wrong step, as it is in DECIPHER. Of 400 random amplicons, 18 got another melting point, 15 of them by 0.1 C and 3 with flat peaks by 0.4 C.
- `-mf 1`, the default, otherwise gives the same melting points as before, except at the end of the old curve: points between 95 and 100 C are new and come first in the list, and a point of 2.6.1 just below 95 C can be missing. `-mf 0` gives lower ones, because dNTPs are considered and a rounding error was fixed: 84.8 instead of 86.9 C for one amplicon of 126 bases with the default salt.
- `-sc 0` applies the salt correction to the whole curve, so it now finds melting points at normal salt concentrations.
- A low `-mv` is accepted if the divalent cations make up for it.
- `-fs` accepts 0 to 100 and reports a temperature that cannot be reached as an error (4). It also finds the concentration if the melting point is below 60 C with 10 mM sodium; 2.6.1 stopped with `no melting temperature found` then.

### 9.5 primer3_masker

- Built and tested on Windows, too.
- After an error the usage text goes to stderr together with the reason, so stdout holds only masked sequence. A call without arguments ends with 1 (before: 0).
- FASTA from a pipe keeps its header lines. 2.6.1 lost all of them; with a file name or `<` it kept them.
- The path of `-lh` does not have to end with `/`.
- Now errors (1): `-p 0`, `-a 0`, `-m5` above the longest k-mer length, 16 with the default lists, `-m3` above 5000 (before: a crash), an unknown direction after `-d` (before: a warning), more than four values after `-l`, `nan` as coefficient, and a missing value of `-p`, `-a`, `-m5`, `-m3`, `-c` or `-d` (before: a warning and the default value, for `-c` a crash). An input file that does not exist ends with 4 (before: 1), and so does a read error (before: 0, with the masked sequence cut off at that point).
- The debugging output of `-D` on stderr uses the new names of the fields (10.9).
- The default model masks the same bases as before. With lists of k-mers longer than 16 and formula terms for one or two mismatches, more k-mers are counted, so more bases can be masked.

## 10. C library

The library is still a set of static libraries without a stable binary interface. Compile your program again with the new headers.

### 10.1 Minimal migration

2.6.1:

```c
#include "libprimer3.h"
#include "thal_parameters.h"

p3_global_settings *pa = p3_create_global_settings();
thal_results o;
if (get_thermodynamic_values(&pa->thermodynamic_parameters, &o)) { /* error */ }
```

3.0.0:

```c
#include "libprimer3.h"

p3_global_settings *pa = p3_create_global_settings();  /* the tables are built in */
```

Only for your own parameter files:

```c
thal_results o;
if (thal_load_parameters(path, &pa->thal_parameters, &o) != 0
    || get_thermodynamic_values(&pa->thal_parameters, &o) != 0) {
  /* o.msg holds the reason; go back to the built-in tables: */
  thal_restore_default_values();
}
```

One record, with every object used once:

```c
seq_args *sa = create_seq_arg();
p3_set_sa_sequence(sa, template_sequence);
p3retval *retval = choose_primers(pa, sa);
if (retval != NULL) {      /* NULL: out of memory */
  /* retval->glob_err.data, per_sequence_err.data and warnings.data are NULL if empty */
}
destroy_p3retval(retval);  /* also frees the structure strings now */
destroy_seq_args(sa);      /* do not use sa for a second call */
```

The same with tags and values, as in a Boulder-IO record but without a file or text (new in 3.0.0). The values are checked as in `primer3_core`; for strings with other letters than ASCII see Encoding in Section 7:

```c
#include "read_boulder.h"

seq_args *sa = create_seq_arg();
p3_record_state *rec = p3_begin_record(pa, sa, NULL, NULL);
p3_set_tag(rec, "SEQUENCE_TEMPLATE", template_sequence);  /* 1: unknown tag, 4: wrong value */
p3_set_tag(rec, "PRIMER_PRODUCT_SIZE_RANGE", "75-150 100-200");
p3retval *retval = p3_run_record(rec);
p3_destroy_record(rec);
if (retval != NULL) {      /* NULL: out of memory */
  /* read the results, see below */
}
destroy_p3retval(retval);
destroy_seq_args(sa);
```

`p3_run_record()` does everything that `primer3_core` does between reading and printing a record. It checks the tags, loads the k-mer lists for `PRIMER_MASK_TEMPLATE=1`, calls `choose_primers()` and writes the list files for `P3_FILE_FLAG=1`. After an error in a tag it calculates nothing, and the message is in the result: in `retval->glob_err` for `PRIMER_` tags (do not use `pa` any more), in `retval->per_sequence_err` for `SEQUENCE_` tags. To see these errors before the calculation, give two empty `pr_append_str` for them to `p3_begin_record()` instead of `NULL` and call `p3_end_record(rec)`, which returns 0 or 4.

A mispriming library from sequences in memory, between `p3_begin_record()` and `p3_run_record()` (new in 3.0.0). `p3_init_library()` deletes the old library and creates an empty one. The name can have a weight, as in a FASTA file:

```c
p3_init_library(rec, "PRIMER_MISPRIMING_LIBRARY");   /* or "PRIMER_INTERNAL_MISHYB_LIBRARY" */
p3_add_library_sequence(rec, "PRIMER_MISPRIMING_LIBRARY", "ALU*2.5", alu_sequence);  /* for each sequence */
```

The library also applies to later records; `p3_delete_library(rec, tag)` deletes it, so that there is none. The three functions return 0, 2 (out of memory) or 4 (error); the message is in the result.

The results as values, without printing or parsing text (new in 3.0.0). `p3_output_tags()` calls one of your functions for each output tag of `primer3_core`, in the same order. There is one function for each type of value; numbers are not rounded:

```c
#include "print_boulder.h"

/* PRIMER_LEFT_0_TM comes as tag_group "PRIMER_LEFT", tag_number 0 and tag_field "TM" */
static int store_number(void *callback_data, const char *tag_group, int tag_number,
                        const char *tag_field, double double_val)
{
  /* store double_val in *callback_data */
  return 0;   /* any other value stops the output */
}

p3_output_functions output_functions = {
  store_text, store_integer, store_number, store_position, store_library_hit
};
int error_code = p3_output_tags(pa, sa, retval, &output_functions, callback_data);
/* 0: all tags, 1: stopped by your function, 2: out of memory, 4: an argument is NULL, 6: program error */
```

Only the first function is needed. If another one is `NULL`, `store_text` gets its values as `primer3_core` prints them. An error of the record comes as the tag `PRIMER_ERROR`, with the return value 0.

In Cython, for a dictionary with the names of the manual as keys. Two kinds of tags need care: those without a number (`PRIMER_WARNING`) and the position (`PRIMER_LEFT_0`), whose `tag_field` is empty:

```cython
cdef int store(void *callback_data, const char *tag_group, int tag_number, const char *tag_field, tag_val) noexcept:
    try:
        tag = tag_group.decode("utf-8")
        if tag_number != P3_NO_NUMBER:   # PRIMER_LEFT_0
            tag += "_%d" % tag_number
        if tag_field[0] != 0:            # PRIMER_LEFT_0_TM
            tag += "_" + tag_field.decode("utf-8")
        (<dict> callback_data)[tag] = tag_val
    except Exception:
        return 1                         # stops the output
    return 0

cdef int store_text(void *callback_data, const char *tag_group, int tag_number, const char *tag_field, const char *tag_val) noexcept:
    return store(callback_data, tag_group, tag_number, tag_field, tag_val.decode("utf-8", errors="replace"))

cdef int store_number(void *callback_data, const char *tag_group, int tag_number, const char *tag_field, double double_val) noexcept:
    return store(callback_data, tag_group, tag_number, tag_field, double_val)

# store_integer in the same way; store_position with (start, length) and store_library_hit with (score, name) as tag_val

output_tags = {}
error_code = p3_output_tags(pa, sa, retval, &output_functions, <void *> output_tags)
```

`p3_get_boulder_text(pa, sa, retval)` returns the same output as one string, for example for a program in the browser. Free it with `free()`.

A hairpin with all values:

```c
thal_args a;
thal_results r;
set_thal_default_args(&a);  /* also sets the new fields */
a.align_type = thal_hairpin;
a.dimer = 0;
a.salt_conc = 50.0;         /* mM, as before */
a.divalent_conc = 1.5;
a.dntp_conc = 0.6;
thal((const unsigned char *) seq, (const unsigned char *) seq, &a, THL_FAST, &r);
if (r.tm == THAL_ERROR_SCORE) { /* r.msg holds the reason */ }
/* r.tm in C, r.dh and r.dg in cal/mol, r.ds in cal/(mol K) */
```

### 10.2 Headers and libraries

- Removed: `thal_parameters.h` and `libthalpara.a`. `libthal.a` contains everything.
- New: `p3_version.h` (`P3_RELEASE`) and `p3_exit_codes.h` (`P3_EXIT_*`). `thal_internal.h` and `thal_default_params.h` are private.
- `read_boulder.o` is now part of `libprimer3.a`, so you need not link it separately. `read_boulder.h` can be included from C++.
- `thal.h` and `masker.h` can be included directly from C++. With 2.6.1 you had to put `extern "C"` around the `#include`; that still works. `amplicontm.h` no longer needs a standard header before it.
- Link order: `libprimer3.a libdpal.a libthal.a liboligotm.a libmasker.a -lm`, with the C++ compiler or with `-lstdc++`. On Windows `libmasker.a` is needed now, too.
- `libthal.a` exports helper functions and tables with short names, among them `safe_malloc`, `safe_calloc`, `safe_realloc`, `base2int`, `getStack`, `getLoop`, `getDangle` and `stackEntropies`. Rename your own global functions with these names. `thal.h` now declares `struct triloop` and `struct tetraloop`.

### 10.3 Removed and renamed functions

Functions that only got a new name are in 10.9.

| 2.6.1 | 3.0.0 |
|---|---|
| `destroy_secundary_structures()` | `destroy_secondary_structures()`, same arguments; optional, because `destroy_p3retval()` frees the strings, too |
| `set_default_thal_parameters()` | Not needed; `thal_restore_default_values()` returns to the built-in tables after other files were loaded |
| `p3_create_global_settings_default_version_1()` | `p3_create_global_settings()`, then set the fields |
| `add_seq_and_rev_comp_to_seq_lib()`, `create_empty_seq_lib()` | `p3_init_library()` and `p3_add_library_sequence()` in `read_boulder.h`, see 10.1; the reverse complements are added automatically |
| `get_header_name_from_input()`, `word_to_string()` (`masker.h`) | None |
| `p3_set_gs_max_diff_tm()` | `p3_set_gs_primer_max_diff_tm()` |
| `oligo_max_template_mispriming_thermod()` | `oligo_max_template_mispriming()`, same argument and same value; whether it is a score or a Tm depends on `thermodynamic_template_alignment` |

The helper functions for argument holders and structures in `libprimer3.cc` that no header declared (`create_dpal_arg_holder()`, `create_thal_arg_holder()`, `recalc_secundary_structures()` and others) are static now.

### 10.4 Changed signatures

| Function | Change |
|---|---|
| `int p3_set_gs_primer_task(p3_global_settings *, const char *)` | Returned `void`. Now 0, or 1 for an unknown task |
| `int p3_sa_add_to_quality_array(seq_args *, int)` | Returned `void`. Now 0, or 1 if memory runs out |
| `int add_must_use_warnings(pr_append_str *, const char *, const oligo_stats *)` | Returned `void`. Now 0, or 1 if memory runs out |
| `void p3_set_gs_max_end_stability(p3_global_settings *, double)` | Took an `int` and cut the decimals |
| `void p3_set_gs_primer_annealing_temp(p3_global_settings *, double)` | The prototype had the wrong type, so the call did not link |
| `read_boulder_record(boulder_file, strict_tags, echo_input, ...)` | The third argument `io_version` was removed. Returns 2 (`P3_EXIT_OUT_OF_MEMORY`) if memory runs out; 2.6.1 ended the program. Check for it: the record is incomplete then, so destroy `pa` and `sa` and do not read on. `P3_FILE_FLAG` and `PRIMER_EXPLAIN_FLAG` are now stored in `pa`, too |
| `read_p3_file(...)` | Same arguments. Returns 2 if memory runs out, as `read_boulder_record()` |
| `int print_boulder(pa, sa, retval, explain_flag)` | The first argument `io_version` was removed. Returned `void`. Now 0, 2 (`P3_EXIT_OUT_OF_MEMORY`) or 5 (`P3_EXIT_OUTPUT_ERROR`: stdout cannot be written, `errno` tells the reason); 2.6.1 ended the program. Check for it, there is no message |
| `int print_boulder_error(const char *)`, `int print_boulder_warning(const char *)` | Returned `void`. Now 0 or 5, as `print_boulder()` |
| `int print_format_output(report_file, pa, sa, retval, pr_release, explain_flag)` | The second argument `io_version` was removed. Returned `void`. Now 0, 2 or 5, as `print_boulder()` |
| `int format_error(FILE *, const char *, const char *)` | Returned `void`. Now 0 or 5, as `print_boulder()` |
| `write_header_to_output(output_seq, fasta_header, fasta_header_len, mp, error_text)` | New argument `size_t fasta_header_len` |

### 10.5 New functions

| Function | Purpose |
|---|---|
| `p3_begin_record()`, `p3_set_tag()`, `p3_run_record()`, `p3_destroy_record()` | One record as pairs of tag and value: set the tags and calculate the result, see the example in 10.1 and `read_boulder.h` |
| `p3_init_library(rec, tag)`, `p3_add_library_sequence(rec, tag, library_seq_name, library_seq)`, `p3_delete_library(rec, tag)` | A mispriming library from sequences instead of a file, see 10.1 |
| `p3_read_record(boulder_file, rec, strict_tags, echo_input)` | Sets the tags of the next record of a Boulder-IO file. Returns 0 if there is none any more, 1 otherwise, 2 if memory runs out |
| `p3_end_record(rec)` | Only needed to check the tags before `p3_run_record()`, which otherwise calls it itself. Returns 0, 2 if memory runs out or 4 after an error in a tag |
| `create_p3retval()` | An empty result, to report an error of your own without `choose_primers()` |
| `p3_output_tags(pa, sa, retval, output_functions, callback_data)` | Gives each output tag with its value to functions of your program, see the example in 10.1 and `print_boulder.h` |
| `p3_get_boulder_text(pa, sa, retval)` | The output as one string, as `print_boulder()` prints it |
| `p3_get_rv_error_code(retval)` | How `choose_primers()` ended: 0, 2 (`retval` is `NULL`: out of memory), 4 (error in the input) or 6 (program error, a bug in Primer3) |
| `p3_set_sa_first_base_index(sa, i)` | `SEQUENCE_FIRST_BASE_INDEX` |
| `p3_get_first_base_index(pa, sa)` | The index that applies to a record. Position in your output = `start` + `sa->incl_start` + this value |
| `pr_revcomp_intl_sequence(sa, oligo)` | Sequence of an internal oligo with `is_revcomp` set |
| `thal_restore_default_values()` | Puts the built-in thermodynamic tables back |
| `dpal_set_ambiguity_codes_like_n(args)` | Scores ambiguity codes like N |
| `free_split_string(chunks, num_chunks)` | Frees the result of `split_string()` |

These functions could not be linked from C with 2.6.1, because they were declared wrongly, not declared or missing. They work now: `p3_get_sa_intl_overlap_junctions()`, `p3_sa_add_to_intl_overlap_junctions_array()`, `p3_set_gs_primer_explain_flag()`, `p3_set_gs_primer_internal_oligo_opt_gc_percent()`, `p3_set_gs_primer_internal_oligo_hairpin_th()` and, with a new name, `p3_get_gs_primer_args()` (in the header of 2.6.1 `p3_get_global_settings_p_args()`, in the library `p3_get_gs_p_args()`), `p3_get_gs_intl_args()` (the same with `o_args`), `p3_get_sa_num_quality_vals()` (`p3_get_sa_n_quality()`), `p3_set_gs_primer_io_wt_compl_any()` and `p3_set_gs_primer_io_wt_compl_any_th()` (in the header `p3_set_gs_primer_io_wt_wt_coml_any()`, in the library `p3_set_gs_primer_io_wt_wt_compl_any()`, also with `_th`).

### 10.6 Structs, enums and macros

This table lists new and removed fields and new types of fields. The new names of the other fields are in 10.9.

| Name | Change |
|---|---|
| `thal_args` | New at the end: `dmso_conc`, `dmso_fact`, `formamide_conc`. Neutral values are 0, 0.6 and 0 |
| `thal_results` | New after `tm`: `dg`, `ds`, `dh` (all `double`, 0 without a structure). For a hairpin `align_end_1` and `align_end_2` are -1. `num_memory_blocks` and `memory_blocks` at the end are only for `thal()` |
| `thal_parameters` | `tstack_dh` and `tstack_tm_inf_ds` removed |
| `_INFINITY` (`thal.h`) | A macro, was a variable. Use it as before, but do not declare it yourself |
| `p3_global_settings` | New: `revcomp_intl_g_rich`, `no_intl_5_prime_g`, `explain_flag`; `saved_pick_valid`, `saved_pick_left`, `saved_pick_right` and `saved_pick_intl` are only for reading `check_primers` records, `kmer_lists_loaded` only for `p3_run_record()` |
| `seq_args` | New: `first_base_index`, `ok_regs_given`, `used_by_choose_primers`. Removed: `sequence_file`. Always create it with `create_seq_arg()`: a zeroed `first_base_index` would mean index 0 and not "not set" |
| `p3retval` | New at the end: `program_error`, see `p3_get_rv_error_code()`, and `tag_error`, 1 if `p3_run_record()` calculated nothing because of an error in a tag. `checked_oligo` and `best_checked_oligo` are only for `choose_primers()`, not a result |
| `args_for_one_oligo_or_primer` | New after `seq_lib`: `seq_lib_out_of_memory`, see `p3_set_gs_primer_mispriming_library()` in 10.7 |
| `primer_rec` | New: `is_revcomp` (1 if the oligo is printed as reverse complement of the template; always 1 for right primers) |
| `primer_pair` | `template_mispriming_struct` removed; it was never filled |
| `pair_stats` | All fields are `long long` (were `int`) |
| `rep_sim` | `min_index` and `max_index` are `int` (were `short`) |
| `dpal_args` | `fail_stop`, `force_long_maxgap1` and `score_max` removed |
| `dpal_results` | `path` has one more row |
| `pr_append_str` | `storage_size` is `size_t`. New at the end: `out_of_memory`, 1 if memory ran out while appending. Set up the struct with `init_pr_append_str()` or `create_pr_append_str()`, not by hand |
| `masking_buffer` | Arrays twice as large (`MAX_BUFFER_SIZE` 10000) |
| `tm_method_type` | New value `santalucia_2004` = 2 |
| `PR_DEFAULT_PRODUCT_MAX_TM`, `PR_DEFAULT_PRODUCT_MIN_TM` | 100.0 and 0.0. Compare with `<` and `>`, not with `!=` |
| `PR_OPT_NOT_SET` | New, -1: no optimum for `primer_args.opt_gc_content`, `intl_args.opt_gc_content`, `product_opt_size` and `product_opt_tm`. The old mark `DBL_MIN` for `product_opt_tm` would now be an optimum of 0 C |
| `PR_FIRST_BASE_INDEX_NOT_SET`, `PR_MAX_FIRST_BASE_INDEX`, `PR_MAX_PRODUCT_SIZE` | New |
| `_PR_DEFAULT_POSITION_PENALTIES(PA)` | Uses its argument. 2.6.1 always read a variable named `pa` |
| `DPAL_EXIT_ON_ERROR`, `PR_ASSERT` | Removed |

### 10.7 Changed behavior

- **Defaults.** `p3_create_global_settings()` sets the defaults of Section 2. The old values as fields:

```c
pa->max_end_stability = 100.0;
pa->primer_args.max_template_mispriming = -1.0;
pa->pair_max_template_mispriming = -1.0;
pa->min_left_three_prime_distance = -1;
pa->min_right_three_prime_distance = -1;
pa->liberal_base = 0;
pa->intl_args.divalent_conc = 0.0;
pa->intl_args.dntp_conc = 0.0;
pa->intl_args.min_tm = 57.0;
pa->intl_args.opt_tm = 60.0;
pa->intl_args.max_tm = 63.0;
```

  `explain_flag` is 1 by default. It needs no change: in the library only the value 2 has an effect.

- **`choose_primers()`** checks most values of 4.3 itself and returns fatal errors in `glob_err`, errors of the record in `per_sequence_err`. The classes changed as in 3.3. It returns `NULL` only if memory runs out.
- **`set_thal_default_args()`** sets `divalent_conc` 1.5 and `dntp_conc` 0.6 (before: 0 and 0.8), `set_thal_oligo_default_args()` the same (before: 0 and 0).
- **`thal()`** always sets `sec_struct`; it is `NULL` unless a structure was drawn (`THL_STRUCT`). A hairpin of more than 60 bases, a `maxLoop` outside 0 to 30, a DNA concentration of 0 or less (except for hairpins) and too little salt are errors: `tm` is `THAL_ERROR_SCORE` and `msg` holds the reason. For a dimer `THL_DEBUG_F` now prints the line with the values to stdout (before: nothing), and `THL_DEBUG` no longer prints the drawing.
- **`oligotm()`** returns `OLIGOTM_ERROR` for a single base, more than 36 bases, a DNA concentration of 0 or less, a negative salt concentration and no salt at all. 2.6.1 returned a number. `oligodg()` has the same length limit. `seqtm()` uses `oligotm()` up to `nn_max_len` bases, so it returns `OLIGOTM_ERROR` for 37 to `nn_max_len` bases if you pass more than 36.
- **`long_seq_tm()`** returns `OLIGOTM_ERROR` if there is no salt (before: -inf).
- **`divalent_to_monovalent()`**, `oligotm()`, `seqtm()` and `long_seq_tm()` return `OLIGOTM_ERROR` for a negative dNTP concentration, now also without divalent cations.
- **`is_self_complementary()`** returns 0 for every sequence with an N. In 2.6.1 an N opposite an N counted as a match.
- **Lowercase letters** count like uppercase letters in `oligotm()`, `oligodg()`, `end_oligodg()`, `seqtm()`, `long_seq_tm()` and `is_self_complementary()`. 2.6.1 returned `OLIGOTM_ERROR` for a short sequence in lowercase letters, and a far too low Tm for one longer than `nn_max_len`.
- **`dpal()`** never ends the program. It sets `score` to `DPAL_ERROR_SCORE` and `msg` to the reason. A negative `max_gap` is an error.
- **`p3_print_oligo_lists()`** uses its argument `oligo_list_prefix` as base name (before: always `sa->sequence_name`). Unless `choose_primers()` returned lists, `p3_set_gs_primer_file_flag(pa, 1)` must be called before `choose_primers()`; otherwise it returns an error.
- **`p3_set_gs_primer_mispriming_library()`** and `p3_set_gs_primer_internal_oligo_mishyb_library()` free the previous library, so do not keep a pointer to it. `NULL` or `""` removes the library. A file that cannot be read is reported by `choose_primers()` in `glob_err`. If the memory is too small for the library, `choose_primers()` returns `NULL`; 2.6.1 calculated without the library.
- **`p3_set_gs_pair_compl_end_th()`** sets `pair_max_compl_end_th`. In 2.6.1 it overwrote the value without `_th`.
- **`p3_read_line()`** returns `NULL` at the end of the file and on errors. `errno` is 0 at the end of the file, otherwise it tells the error.
- **`p3_get_rv_and_gs_warnings()`** returns `NULL` if there are no warnings (`errno` is 0) or if memory runs out (`errno` is `ENOMEM`).
- **Wrong arguments** ended in `abort()` in 2.6.1. Now `pr_oligo_sequence()` and the four similar functions return `NULL` if the oligo does not lie in the sequence, and `interval_array_t2_get_interval()` if there is no such interval. `choose_primers()` reports `NULL` for `pa` or `sa` in `glob_err`. In `pr_append_external()` and the similar functions a `NULL` text appends nothing.
- **`p3_set_program_name()`** has no effect any more; you can delete the call.
- **`p3_reverse_complement()`** writes N for an unknown letter. 2.6.1 left that position of the output unset. U is an unknown letter, too; 2.6.1 wrote A for it.
- **`retval->stop_codon_pos`** is 0-based in the full sequence and -1 without a stop codon. 2.6.1 returned another number if the included region did not start at 0.
- **Template masking** (`mask_template`): the strand is chosen from the picked sides; `mp.masking_direction` is ignored. `create_default_kmer_lists()` returns `NULL` on error, with the reason in `error_text`. `p3_run_record()` loads the k-mer lists itself, and `p3_destroy_global_settings()` frees them. If you set `mp.kmer_lists` yourself, your lists are used, and you free them as before.
- NaN as concentration of salt, DNA or dNTPs or as DMSO or formamide setting is a fatal error in `glob_err`, and `amp_error` 9 in `amplicontm()`. 2.6.1 calculated with it.
- `repeat_sim.min_index` in `primer_rec` is the index of the library sequence with the smallest score. In 2.6.1 it was always 0.
- `amplicontm()` and `ampliconfindsalt()` have the new error codes 6 to 11, explained in `amplicontm.h`. `amp_error` 3 (no melting point) is now also set by `amplicontm()`. The melting curve changed slightly, see 9.4.

The library never calls `exit()` or `abort()`. A bug in Primer3 that a check in `choose_primers()` finds is a fatal error in `glob_err` (`Program error (...)`), and the library can be used again. `oligotm()`, `oligodg()` and `seqtm()` can now be called in several threads at the same time, and so can `thal()`, `dpal()` and `choose_primers()` if the library is compiled with `-DP3_THREADS` (Section 11); without it `choose_primers()` is not reentrant, as before. Each thread needs its own settings and `seq_args` and calls `destroy_dpal_thal_arg_holder()` before it ends; otherwise it leaves 1.3 MB behind. All threads share the thermodynamic parameters and the path of the k-mer lists: load other parameter files and set `PRIMER_MASK_KMERLIST_PATH` before the threads start. `destroy_thal_structures()` and `destroy_dpal_thal_arg_holder()` free what the library keeps between two calls. Both can now be called at any time, and the library can be used again afterwards; after `destroy_thal_structures()` load your own parameter files again.

### 10.8 JavaScript modules (new)

Primer3 and Amplicon3 also run in the browser or in Node, without a server. `make wasm` in `src/` builds two WebAssembly modules in `wasm/dist/`; it needs Emscripten (tested with 7.0.5). `wasm/README.md` explains the build and the use in a web page. Each module has two files, which must be in the same directory: `primer3.mjs` and `primer3.wasm`, `amplicon3.mjs` and `amplicon3.wasm`. The module `amplicon3` is under GPL 3, as `amplicontm.c` is.

Each call takes an object and returns an object. A calculation can take seconds, so make the calls in a Web Worker, otherwise the page does not respond meanwhile:

```js
// primer3_worker.mjs, started with new Worker(url, { type: 'module' })
import createPrimer3 from './primer3.mjs';

const primer3 = createPrimer3();   // a promise

onmessage = async (event) => {
  postMessage((await primer3).run(event.data));
};
```

| Call | Argument and result |
|---|---|
| `primer3.run(tags)` | The input tags, for example `{ SEQUENCE_TEMPLATE: template, PRIMER_OPT_SIZE: 20 }`; the values are strings, numbers or booleans. Returns the output tags with values in their types: `PRIMER_LEFT_0_TM` is a number, not rounded, `PRIMER_LEFT_0` is `[start, length]` and `PRIMER_LEFT_0_LIBRARY_MISPRIMING` is `[score, name]` |
| `primer3.runText(tags)` | The same with all values as strings, as `primer3_core` prints them: `'59.023'`, `'3,20'` |
| `primer3.version()` | The release |
| `amplicon3.run(options)` | The sequence and the options of `amplicon3_core` without the `-`, for example `{ sequence: amplicon, mv: 50, dv: 1.5 }`. Returns the tags that `amplicon3_core` prints with `-o 2`; melting points and curves are lists of numbers |

- An error is in `PRIMER_ERROR` or `AMPLICON_ERROR`. Unknown tags and options are errors.
- Every call starts with the default settings, unlike the records of a Boulder-IO file.
- `PRIMER_MISPRIMING_LIBRARY` and `PRIMER_INTERNAL_MISHYB_LIBRARY` can be lists: `[['ALU*2.5', sequence], ...]`.
- The module `primer3` has a file system of its own in memory. Write the files that a tag names into it first, such as the k-mer lists: `primer3.FS.writeFile('/homo_sapiens_11.list', bytes)`. A module has at most 2 GB of memory, too little for the full 16-mer list of a mammalian genome.

### 10.9 New names

Struct fields, functions, types and constants were renamed, so that a name says what it holds and the same thing has the same name everywhere. Each table lists the name in 2.6.1 and the name in 3.0.0. Here only the name changed; other changes are in the sections before.

Work with the compiler: every old name is an error now, and none of them has another meaning in the same struct. Three rules:

- Replace a field only in its own struct. Some old names stay valid elsewhere: `quality` is now `penalty` in `primer_rec`, but not in `seq_args`, and `compl_any` is now `self_any` in `oligo_weights` and `oligo_stats`, but not in `primer_pair`, `pair_weights` and `pair_stats`.
- Code that copies the struct layouts without the headers (ctypes, cffi, other languages) gets no error. Compare it with the tables in 10.6 and here.
- The setters `p3_set_gs_...()` and `p3_set_sa_...()` keep their names, except for those in the table.

Fields of structs:

| Struct | 2.6.1 → 3.0.0 |
|---|---|
| `seq_args` | `tar2` → `targets`, `excl2` → `excluded_regs`, `excl_internal2` → `intl_excluded_regs`, `ok_regions` → `ok_regs`, `primer_overlap_junctions_count` → `num_primer_overlap_junctions`, `intl_overlap_junctions_count` → `num_intl_overlap_junctions`, `incl_s` → `incl_start`, `incl_l` → `incl_length`, `n_quality` → `num_quality_vals`, `trimmed_masked_seq` → `trimmed_masked_seq_left`, `trimmed_masked_seq_r` → `trimmed_masked_seq_right`, `upcased_seq_r` → `upcased_seq_revcomp`, `internal_input` → `intl_input`, `overhang_right_rv` → `overhang_right_revcomp` |
| `interval_array_t2` | `pairs` → `intervals`, `count` → `num_intervals` |
| `interval_array_t4` | `left_pairs` → `left_intervals`, `right_pairs` → `right_intervals`, `count` → `num_intervals` |
| `p3_global_settings` | `pick_internal_oligo` → `pick_intl_oligo`, `p_args` → `primer_args`, `o_args` → `intl_args`, `tm_santalucia` → `tm_method`, `pr_min` → `product_min_sizes`, `pr_max` → `product_max_sizes`, `num_intervals` → `num_product_size_ranges`, `pair_repeat_compl` → `pair_max_repeat_sim`, `pair_compl_any` → `pair_max_compl_any`, `pair_compl_any_th` → `pair_max_compl_any_th`, `pair_compl_end` → `pair_max_compl_end`, `pair_compl_end_th` → `pair_max_compl_end_th`, `thermodynamic_parameters` → `thal_parameters`, `max_diff_tm` → `pair_max_diff_tm`, `min_internal_three_prime_distance` → `min_intl_three_prime_distance`, `masking_parameters_changed` → `reload_kmer_lists`, `dump` → `dump_args` |
| `args_for_one_oligo_or_primer` | `repeat_lib` → `seq_lib`, `max_gc` → `max_gc_content`, `min_gc` → `min_gc_content`, `num_ns_accepted` → `max_num_ns`, `min_end_quality` → `min_seq_end_quality`, `min_quality` → `min_seq_quality`, `max_repeat_compl` → `max_repeat_sim` |
| `oligo_weights` | `compl_any` → `self_any`, `compl_any_th` → `self_any_th`, `compl_end` → `self_end`, `compl_end_th` → `self_end_th`, `end_quality` → `seq_end_quality`, `pos_penalty` → `position_penalty`, `temp_cutoff` → `tm_cutoff`, `temp_gt` → `tm_gt`, `temp_lt` → `tm_lt` |
| `pair_weights` | `primer_quality` → `primer_penalty`, `io_quality` → `intl_penalty`, `temp_cutoff` → `tm_cutoff` |
| `p3retval` | `fwd` → `left_list`, `intl` → `intl_list`, `rev` → `right_list`, `upstream_stop_codon` → `upstream_stop_codon_pos` |
| `oligo_array` | `oligo` → `oligos`, `num_elem` → `num_oligos`, `type` → `oligo_type`, `expl` → `oligo_stats` |
| `pair_array_t` | `expl` → `pair_stats` |
| `primer_rec` | `temp` → `tm`, `quality` → `penalty`, `template_mispriming` → `template_mispriming_own`, `template_mispriming_r` → `template_mispriming_other`, `template_mispriming_struct` → `template_mispriming_own_struct`, `template_mispriming_r_struct` → `template_mispriming_other_struct`, `overlaps` → `too_close`, `overlaps_overlap_position` → `spans_junction` |
| `primer_pair` | `pair_quality` → `penalty`, `target` → `spans_target`, `rep_name` → `library_seq_name` |
| `oligo_problems` | `prob` → `bits` |
| `rep_sim` | `name` → `library_seq_name`, `min` → `min_index`, `max` → `max_index`, `score` → `scores` |
| `oligo_stats` | `ns` → `num_ns`, `target` → `overlaps_target`, `gc` → `gc_content`, `gc_end_high` → `high_end_gc`, `temp_min` → `low_tm`, `temp_max` → `high_tm`, `bound_min` → `low_bound`, `bound_max` → `high_bound`, `size_min` → `too_short`, `size_max` → `too_long`, `compl_any` → `self_any`, `compl_end` → `self_end`, `repeat_score` → `repeat_sim`, `stability` → `end_stability`, `gmasked` → `masked_3_prime`, `not_in_any_left_ok_region` → `not_in_any_left_ok_reg`, `not_in_any_right_ok_region` → `not_in_any_right_ok_reg`, `does_not_overlap_a_required_point` → `spans_no_junction` |
| `pair_stats` | `product` → `product_size`, `target` → `spans_no_target`, `temp_diff` → `diff_tm`, `internal` → `no_intl`, `high_tm` → `high_product_tm`, `low_tm` → `low_product_tm`, `does_not_overlap_a_required_point` → `spans_no_junction`, `overlaps_oligo_in_better_pair` → `too_close`, `not_in_any_ok_region` → `not_in_any_ok_reg` |
| `seq_lib` | `rev_compl_seqs` → `seqs_revcomp`, `weight` → `weights`, `repeat_file` → `library_path`, `error` → `error_text`, `warning` → `warnings`, `seq_num` → `num_seqs` |
| `tm_ret` | `Tm` → `tm` |
| `thal_args` | `type` → `align_type`, `mv` → `salt_conc`, `dv` → `divalent_conc`, `dntp` → `dntp_conc`, `temp` → `temp_kelvin` |
| `thal_results` | `temp` → `tm` |
| `dpal_args` | `flag` → `align_type`, `gap` → `gap_open`, `gapl` → `gap_extend`, `ssm` → `score_matrix` |
| `amplicon_result` | `error` → `amp_error`, `mv` → `salt_conc`, `dv` → `divalent_conc`, `dntp` → `dntp_conc`, `dmso` → `dmso_conc`, `formamid` → `formamide_conc`, `seq_gc` → `gc_content`, `temp_len` → `num_temps`, `temp` → `temps`, `melt_len` → `num_melt_points` |
| `masker_parameters` | `mdir` → `masking_direction`, `failure_rate` → `failure_rate_cutoff`, `abs_cutoff` → `kmer_count_cutoff`, `nucl_masked_in_5p_direction` → `num_masked_5p`, `nucl_masked_in_3p_direction` → `num_masked_3p`, `nlists` → `num_lists`, `fp` → `kmer_lists` |
| `formula_parameters`, now `kmer_list` | `oligo_length` → `kmer_length`, `words_in_list` → `num_kmers`, `word_list` → `kmer_records`, `pointer` → `mapped_data`, `size` → `mapped_size`, `mm0` → `coefficient_mm0`, `mm1` → `coefficient_mm1`, `mm2` → `coefficient_mm2`, `mm0_2` → `coefficient_mm0_squared`, `mm1_2` → `coefficient_mm1_squared`, `mm2_2` → `coefficient_mm2_squared` |
| `parameters_builder` | `fp_array` → `kmer_lists`, `intercept` → `formula_intercept`, `used_lists` → `list_file_names`, `nslots` → `storage_size`, `nfp` → `num_lists` |
| `masking_buffer` | `non_nucleotide_positions` → `is_non_nucleotide`, `mask_positions_fwd` → `is_masked_fwd`, `mask_positions_rev` → `is_masked_rev`, `ri` → `read_index`, `wi` → `write_index`, `ei` → `keep_index`, `mi` → `num_to_mask_3p` |
| `oligo_pair`, now `kmer_pair` | `fwd` → `kmer_word_fwd`, `rev` → `kmer_word_rev`, `score_fwd` → `failure_rate_fwd`, `score_rev` → `failure_rate_rev`, `abs_score` → `kmer_count` |
| `oligo_counts`, now `kmer_counts` | `oligo_length` → `kmer_length` |
| `output_sequence` | `sequence` → `masked_seq`, `pos` → `write_pos`, `sequence_fwd` → `masked_seq_fwd`, `sequence_rev` → `masked_seq_rev` |
| `input_sequence` | `input_size` → `seq_len`, `current_pos` → `read_pos` |

Functions; the arguments are the same:

| 2.6.1 | 3.0.0 |
|---|---|
| `p3_get_rv_fwd()` | `p3_get_rv_left_list()` |
| `p3_get_rv_rev()` | `p3_get_rv_right_list()` |
| `p3_get_rv_intl()` | `p3_get_rv_intl_list()` |
| `pr_oligo_rev_c_sequence()` | `pr_right_sequence()` |
| `pr_oligo_rev_c_overhang_sequence()` | `pr_right_overhang_sequence()` |
| `p3_get_sa_tar2()` | `p3_get_sa_targets()` |
| `p3_get_sa_excl2()` | `p3_get_sa_excluded_regs()` |
| `p3_get_sa_excl_internal2()` | `p3_get_sa_intl_excluded_regs()` |
| `p3_add_to_sa_tar2()` | `p3_add_to_sa_targets()` |
| `p3_add_to_sa_excl2()` | `p3_add_to_sa_excluded_regs()` |
| `p3_add_to_sa_excl_internal2()` | `p3_add_to_sa_intl_excluded_regs()` |
| `p3_set_sa_incl_s()` | `p3_set_sa_incl_start()` |
| `p3_set_sa_incl_l()` | `p3_set_sa_incl_length()` |
| `p3_set_sa_internal_input()` | `p3_set_sa_intl_input()` |
| `p3_set_gs_prmin()` | `p3_set_gs_product_min_size()` |
| `p3_set_gs_prmax()` | `p3_set_gs_product_max_size()` |
| `p3_ol_is_ok()` | `p3_ol_is_completely_checked()` |
| `interval_array_t2_get_pair()` | `interval_array_t2_get_interval()` |
| `seq_lib_num_seq()` | `seq_lib_num_seqs()` |
| `symmetry()` | `is_self_complementary()` |
| `set_dpal_args()` | `set_dpal_primer_args()` |
| `dpal_set_default_nt_args()` | `dpal_set_ntdpal_args()` |
| `dpal_set_h_nt_matrix()` | `dpal_set_gc_matrix()` |
| `add_variable_to_formula_parameters()` | `add_term_to_formula()` |
| `get_oligo_frequencies()` | `get_kmer_counts()` |
| `mask_oligo_region()` | `mask_kmer_reg()` |
| `empty_buffer()` | `write_buffer()` |
| `strip_string()` | `strip_line_end()` |
| `mmap_by_filename()` | `map_list_file()` |
| `p3_get_sa_ok_regions()` | `p3_get_sa_ok_regs()` |
| `p3_add_to_sa_ok_regions()` | `p3_add_to_sa_ok_regs()` |
| `get_nucl_value()` | `get_nucl_val()` |
| `create_formula_parameters_from_list_file_name()` | `create_kmer_list_from_file_name()` |
| `create_formula_parameters_from_list_file_prefix()` | `create_kmer_list_from_prefix()` |
| `create_default_formula_parameters()` | `create_default_kmer_lists()` |
| `read_formula_parameters_from_file()` | `read_formula_from_file()` |
| `delete_formula_parameters()` | `delete_kmer_lists()` |
| `pr_oligo_overhang_sequence()` | `pr_left_overhang_sequence()` |
| `calculate_scores()` | `calculate_failure_rates()` |
| `amp_init_all()` | `amp_init_memory_blocks()` |
| `amp_free_all()` | `amp_free_memory_blocks()` |

Types, enum values and macros:

| 2.6.1 | 3.0.0 |
|---|---|
| `oligo_pair` | `kmer_pair` |
| `oligo_counts` | `kmer_counts` |
| `amp_tm_method_type` | `amp_tm_formula_type` |
| `formula_parameters` | `kmer_list` |
| `breslauer_auto` | `breslauer_1986` |
| `santalucia_auto` | `santalucia_1998` |
| `schildkraut_amps` | `schildkraut_salt_amp` |
| `santalucia_amps` | `santalucia_salt_amp` |
| `owczarzy_amps` | `owczarzy_salt_amp` |
| `FWD` | `STRAND_FWD` |
| `REV` | `STRAND_REV` |
| `BOTH` | `STRAND_BOTH` |
| `MASKED_CHAR` | `OTHER_CHAR` |
| `DEFAULT_M5P` | `DEFAULT_NUM_MASKED_5P` |
| `DEFAULT_M3P` | `DEFAULT_NUM_MASKED_3P` |
| `DEFAULT_MASK_CHAR` | `DEFAULT_MASKING_CHAR` |
| `DEFAULT_LIST_FILE_PREFIX` | `DEFAULT_LIST_PREFIX` |
| `DEFAULT_WORD_LEN_1` | `DEFAULT_KMER_LENGTH_1` |
| `DEFAULT_WORD_LEN_2` | `DEFAULT_KMER_LENGTH_2` |
| `DEFAULT_NLIST_PARAMETERS` | `DEFAULT_NUM_TERMS` |
| `KEEP_UNCERTAIN_REGION` | `KEEP_UNCERTAIN_REG` |
| `DEFAULT_NLISTS` | `DEFAULT_NUM_LISTS` |
| `DEFAULT_INTERCEPT` | `DEFAULT_FORMULA_INTERCEPT` |
| `DEFAULT_FAILURE_RATE` | `DEFAULT_FAILURE_RATE_CUTOFF` |
| `DEFAULT_ABS_CUTOFF` | `DEFAULT_KMER_COUNT_CUTOFF` |

## 11. Building, packaging, tests

- **Programs:** `primer3_core`, `ntthal`, `ntdpal`, `oligotm`, `amplicon3_core`, `primer3_masker`. `long_seq_tm_test` is gone; `primer3_masker` is now also built on Windows. `make install` still copies only the programs to `$(PREFIX)/bin`.
- **Compilers:** the code compiles with compilers that use C23 by default, such as GCC 15. (2.6.1 needs `-std=gnu17` there.) `libprimer3.cc` needs C++11, as before. The files of the library also compile with the Microsoft compiler (`cl /c /TP /EHsc libprimer3.cc`), so patches for it can be dropped.
- **Flags:** `CPPFLAGS`, `CFLAGS`, `CXXFLAGS` and `LDFLAGS` are taken from the environment or the command line and are added after the options of the Makefile. In 2.6.1, `make CFLAGS=...` replaced them. Patches of distributions for this can be dropped. `P_DEFINES` and the rules for shared libraries, which did not work, were removed.
- **`P3_THREADS`** is new: `make CPPFLAGS=-DP3_THREADS`, or the same option in your own build, gives each thread its own copy of the static variables of `thal()`, `dpal()` and `choose_primers()`. The programs of Primer3 do not need it.
- **After a change of flags** run `make clean_src` first.
- **Update of an old build:** `make` deletes each library before it builds it, so it also works in a directory with a build of 2.6.1, whose object files had other names.
- **`make test`** runs all suites, prints a summary that ends with a `RESULT:` line and returns non-zero if a test fails. In 2.6.1 the output had to be searched for `FAILED`. It needs Perl and takes about two minutes.
- **Windows:** a native `mingw32-make` selects `TESTOPTS=--windows` by itself.

If you build from your own list of source files:

| | Files in `src/` |
|---|---|
| Removed | `thal_parameters.c`, `thal_parameters.h`, `thal_parameters_c_create.pl`, `long_seq_tm_test_main.c` |
| New | `thal_draw.c`, `thal_params.c`, `thal_trace.c`, `thal_util.c`, `thal_internal.h`, `thal_default_params.h`, `thal_default_params_create.py` (writes `thal_default_params.h`), `p3_version.h`, `p3_exit_codes.h`, `p3_threads.h` |
| Needed for the library | `libprimer3.cc` (C++), `dpal.c`, `masker.c`, `oligotm.c`, `p3_seq_lib.c`, `print_boulder.c`, `read_boulder.c`, `thal.c`, `thal_draw.c`, `thal_params.c`, `thal_trace.c`, `thal_util.c`, with the headers of the same names and `thal_internal.h`, `thal_default_params.h`, `p3_exit_codes.h`, `p3_threads.h` and `p3_version.h` |
| Needed in addition for `primer3_core` | `primer3_boulder_main.c`, `format_output.c` and its header |

Compile all files with `-ffp-contract=off` (GCC and Clang, new in the Makefile), and `thal.c` also with `-ffloat-store` if the compiler knows it (GCC), so that results do not depend on the platform. Without `-ffp-contract=off`, oligos with the same penalty can come in another order on ARM64 than on x86-64.

`src/primer3_config/` lost `tstack.dh`, `tstack_tm_inf.ds` and the directory `interpretations/`. It is not needed at run time.

The environment variables `THAL_DPT_DUMP_MD` and `THAL_DPT_DUMP_JSON` are new. They write debugging output of the thermodynamic alignment; leave them unset.

## 12. What did not change

- The Boulder-IO format, the echo of the input, the order of the output lines and the number format of all tags not named above.
- All input tags of 2.6.1, the split into `SEQUENCE_` tags for one record and `PRIMER_` tags for all following records, and unknown tags being ignored without `--strict_tags`.
- Positions: 0-based by default, start and length for each oligo, for right primers the position of the 5' end (their rightmost base).
- `PRIMER_LEFT_n` and `PRIMER_RIGHT_n` do not include overhangs, `PRIMER_*_n_SEQUENCE` and `PRIMER_PAIR_n_PRODUCT_SIZE` do.
- The limits of 36 bases for an oligo, 60 with its overhang, 200 intervals per tag and 10000 bases for thermodynamic template alignment.
- Numbers use a decimal point. A program that links the library must run it with `LC_NUMERIC` set to `C`.

## 13. Checking the adaptation

Run these in the root directory of Primer3 after the build. They need no other files.

```sh
src/primer3_core --version; echo $?      # one line, 0
src/primer3_core < example | grep -E '^PRIMER_(PAIR_NUM_RETURNED|LEFT_0|RIGHT_0)='
#   PRIMER_PAIR_NUM_RETURNED=4   PRIMER_LEFT_0=3,20   PRIMER_RIGHT_0=108,20
src/primer3_core --p3_settings_file=settings_files/primer3_v2_6_1_default_settings.txt < example \
  | grep -E '^PRIMER_(PAIR_NUM_RETURNED|LEFT_0|RIGHT_0)='
#   PRIMER_PAIR_NUM_RETURNED=5   PRIMER_LEFT_0=5,20   PRIMER_RIGHT_0=108,20   (as in 2.6.1)
src/ntthal -r -s1 AGTGACTGTGCACGTCATGA -s2 TCATGACGTGCACAGTCACT      # 59.610975
src/ntthal -r -a HAIRPIN -s1 CCGCAGTAAGCTGCGG                        # 73.643183
src/oligotm ACGTGACGTGACGGACT                                        # 58.131001
```

Then check in the adapted program:

1. A record with an error, for example a `SEQUENCE_TARGET` beyond the end of the sequence, is reported although the exit status is 0, and the records after it are read.
2. A fatal error, for example `PRIMER_WT_TM_GT=-1`, is reported (exit status 4).
3. A run with a given `SEQUENCE_PRIMER` returns as many pairs as expected.
4. `check_primers` returns the values of a primer with a G/C-rich 3' end, such as `ggtgaagcctcaggtagtgc`, if the program shows them.
5. Structures are shown if the program uses `PRIMER_SECONDARY_STRUCTURE_ALIGNMENT=1`.
6. The primers match those of 2.6.1 as far as Section 2 says, if the old defaults were kept.
