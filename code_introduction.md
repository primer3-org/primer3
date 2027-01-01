# An Introduction to Primer3 for Programmers

This document explains how Primer3 works: what the program computes, how the source code is organized, which functions do the work, and how they interact. It is written for programmers who can read C but know neither this code nor the molecular biology behind it.

It describes the principle, not every special rule. The reference for the individual input and output tags is the manual (`src/primer3_manual.htm`); rules and pitfalls for changing the code are in `CLAUDE.md` in the root directory.

As of release 3.0.0. All numbers in the examples come from runs of the programs of that release and can be reproduced with the commands shown.

**Contents**

1. What it is about
2. Structure of the source code
3. The pipeline in `primer3_core`
4. Melting temperature: `oligotm`
5. Secondary structures: `thal`
6. Classic alignment: `dpal`
7. Template masking: `masker`
8. Other components
9. How it all fits together
10. Getting into the code
11. Glossary

---

## 1. What it is about

### 1.1 The task

Primer3 is given a DNA sequence, the *template*, and a set of requirements. It searches the template for short substrings that are suitable as primers for a PCR and reports the best primer pairs together with their computed properties. On request it also picks a probe between the primers, picks single primers for sequencing, or checks primers the user already has.

The main program is `primer3_core`. It has no user interface: it reads text lines of the form `TAG=VALUE` and writes lines of the same form. Web services such as Primer3Plus call it in the background.

### 1.2 The minimum of biology you need

**To the program, DNA is a string** over the alphabet A, C, G, T. The letters are called *bases*; N stands for "unknown". Three properties of DNA determine almost everything that happens in the code:

- **Two strands.** DNA exists as a double strand. The bases of the two strands face each other in pairs: A pairs with T, C pairs with G. A G·C pair binds more strongly than an A·T pair.
- **Direction.** Each strand has a reading direction, from its so-called 5' end to its 3' end. Sequences are always written in this direction. The two strands run in opposite directions.
- **Reverse complement.** You get the opposite strand of a sequence by reversing the string and replacing each base with its partner. `GTGAAG` becomes `CTTCAC`. In the code, `p3_reverse_complement()` does this.

**PCR** (polymerase chain reaction) makes many copies of a section of the template. It needs two *primers*: short, synthetic pieces of DNA of about 18 to 27 bases. Each primer attaches to the place on a strand to which it is complementary. An enzyme, the polymerase, then extends it at its 3' end along that strand. The section from one primer to the other, primers included, is the *product* (also called amplicon).

- The **left primer** is a copy of the template at the left edge of the product.
- The **right primer** is the reverse complement of the template at the right edge.

The figure shows the template from the file `example` with the primer pair that Primer3 reports as the best one for it:

```
                 0  3                  22                 89                 108
                 |  |                  |                  |                  |
Template      5'-TATTGGTGAAGCCTCAGGTAGTGCAGAATA ... GCATTATGGTGGCAAAGTCGACAGAGTTTA-3'
Other strand  3'-ATAACCACTTCGGAGTCCATCACGTCTTAT ... CGTAATACCACCGTTTCAGCTGTCTCAAAT-5'

                    TGGTGAAGCCTCAGGTAGTG-->   left primer
                                                       <--ACCACCGTTTCAGCTGTCTC   right primer
```

The right primer is to be read from right to left here. Written in the usual way from 5' to 3', it is `CTCTGTCGACTTTGCCACCA`. The arrows show the direction in which the polymerase extends. The product runs from position 3 to 108 and is 106 bases long.

In each cycle of the PCR the sample is heated until the strands separate. Then it is cooled to the *annealing temperature*, at which the primers bind, and the polymerase extends them.

Three terms come up again and again after that:

- **Melting temperature (Tm).** The temperature at which half of the molecules of a double strand are separated. The longer a primer is and the more G and C it contains, the higher its Tm. Both primers of a pair should have a similar Tm that fits the annealing temperature.
- **Secondary structure.** Instead of binding to the template, a primer can bind to itself. If it folds back on itself, it forms a *hairpin*. If two primer molecules bind to each other, they form a *dimer*. Both interfere with the PCR, especially when the 3' end is involved: the polymerase then extends the primer in the wrong place.
- **Mispriming.** The primer binds somewhere other than the intended place: in the template, or to sequences that occur very often in the genome (repeats). This produces wrong products.

A **probe** (in the code *internal oligo*, also hybridization probe) is a third piece of DNA that binds between the two primers and is used to detect the product. **Oligo** is the generic term for primers and probes.

### 1.3 What makes a good primer

The requirements follow from the biology, and each requirement has its place in the code:

| Requirement | Reason | Computed by |
|---|---|---|
| Length and melting temperature within the desired range, similar for both primers | Both must bind at the annealing temperature | `oligotm.c` |
| No hairpin, no dimer with itself or with its partner | The primer would be blocked or extended wrongly | `thal*.c` (thermodynamic) or `dpal.c` (classic) |
| Binds in one place only | Otherwise wrong products appear | `thal*.c` or `dpal.c` against the template, `dpal.c` against libraries, `masker.c` |
| GC content, no long runs of the same base, 3' end not too stable | Empirical rules | directly in `libprimer3.cc` |
| Position: include the target, avoid excluded regions, keep to the product size | Set by the user | `libprimer3.cc` |

### 1.4 The basic idea of the program

Primer3 solves the task by brute force:

1. **Generate candidates.** Every substring of the template with an allowed length is a candidate for a left primer, and its reverse complement is a candidate for a right primer.
2. **Reject.** For each property there are hard limits, for example a Tm between 57 and 63 °C. A candidate that violates a limit is dropped.
3. **Score.** Each remaining candidate gets a *penalty*: the weighted sum of its deviations from the optimum. 0 is ideal.
4. **Form pairs.** From the left and right candidates the program looks for the pairs with the smallest penalty that also meet all limits as a pair.
5. **Report.**

Two tricks keep this fast. First, cheap checks (counting characters) come before expensive ones (alignments), and the expensive ones are computed only once a candidate could really end up in a pair. Second, the pair search goes through the candidates in order of their penalties and stops as soon as no better pair is possible.

### 1.5 An example run

The file `example` in the root directory contains one record:

```
SEQUENCE_ID=example
SEQUENCE_TEMPLATE=tattggtgaagcctcaggtagtgcagaatatgaaacttcaggatccagtgggcatgctactggtagtgctgccggccttacaggcattatggtggcaaagtcgacagagttta
PRIMER_TASK=generic
PRIMER_PICK_LEFT_PRIMER=1
PRIMER_PICK_INTERNAL_OLIGO=0
PRIMER_PICK_RIGHT_PRIMER=1
PRIMER_OPT_SIZE=20
PRIMER_MIN_SIZE=18
PRIMER_MAX_SIZE=22
PRIMER_PRODUCT_SIZE_RANGE=75-150
PRIMER_EXPLAIN_FLAG=1
=
```

Tags starting with `SEQUENCE_` describe this one record; tags starting with `PRIMER_` are settings. The line with the single `=` ends the record. The call `src/primer3_core < example` first repeats the input and then writes the result. For the best pair (number 0) it looks like this, shortened:

```
PRIMER_LEFT_EXPLAIN=considered 168, low tm 122, high tm 5, high 3' stability 8, ok 33
PRIMER_RIGHT_EXPLAIN=considered 149, low tm 47, high tm 36, high 3' stability 16, ok 50
PRIMER_PAIR_EXPLAIN=considered 279, unacceptable product size 275, primer in pair overlaps a primer in a better pair 552, ok 4
PRIMER_PAIR_NUM_RETURNED=4
PRIMER_PAIR_0_PENALTY=1.226509
PRIMER_LEFT_0_PENALTY=0.976641
PRIMER_RIGHT_0_PENALTY=0.249868
PRIMER_LEFT_0_SEQUENCE=tggtgaagcctcaggtagtg
PRIMER_RIGHT_0_SEQUENCE=ctctgtcgactttgccacca
PRIMER_LEFT_0=3,20
PRIMER_RIGHT_0=108,20
PRIMER_LEFT_0_TM=59.023
PRIMER_RIGHT_0_TM=60.250
PRIMER_LEFT_0_SELF_ANY_TH=0.00
PRIMER_RIGHT_0_SELF_ANY_TH=12.58
PRIMER_LEFT_0_HAIRPIN_TH=38.35
PRIMER_RIGHT_0_HAIRPIN_TH=2.19
PRIMER_PAIR_0_COMPL_ANY_TH=0.00
PRIMER_PAIR_0_PRODUCT_SIZE=106
PRIMER_PAIR_0_PRODUCT_TM=84.1
```

The basic idea can be read from these lines:

- **Candidates and rejection.** 168 candidates were generated for the left primer. 122 had a Tm that was too low, 5 one that was too high, 8 a 3' end that binds too stably (`PRIMER_MAX_END_STABILITY`), and 33 remained.
- **Scoring.** The penalty of the left primer is `0.976641`. That is the deviation of its Tm (`59.023`) from the optimum of 60 °C. Its length of 20 is the optimum and costs nothing.
- **Forming pairs.** The penalty of the pair is the sum of the two primers. 33 left and 50 right candidates could form 1,650 pairs. The program looked at 279 of them; for 275 the product was outside the range of 75 to 150 bases. After each chosen pair, primers whose 3' end lies less than 3 bases from that of a chosen primer are blocked (Section 3.9). The counter "primer in pair overlaps a primer in a better pair" (552) adds up two things: 520 pairs whose left primer was blocked, and 32 blocked right primers, each counted once. No fifth pair was left, so 4 pairs were returned instead of 5.
- **Positions.** `PRIMER_LEFT_0=3,20` means: start at position 3, length 20. Positions count from 0. For the right primer the position is its 5' end, that is, its *rightmost* base in the template (`108,20`).
- **Structures.** The values with `_TH` are melting temperatures of the most stable unwanted structure. The left primer can form a hairpin that melts at 38.35 °C. That is below the limit of 47 °C and well below the annealing temperature, so it does no harm.

With `--format_output` the program writes a readable report instead of the tag lines, in which the primers are marked under the template.

---

## 2. Structure of the source code

### 2.1 Programs and files

The code is in `src/`. It is C, with one exception: `libprimer3.cc` is C++11 (`masker_main.c` is compiled as C++, too). That file, too, is written in C style; it needs C++ almost only for a hash table in the pair search. Everything is built with `make` in `src/`.

The build produces six command-line programs. Five of them are thin wrappers around one module each and are a good way to try a module on its own:

| Program | `main()` in | Module | Purpose |
|---|---|---|---|
| `primer3_core` | `primer3_boulder_main.c` | all | Pick primers |
| `oligotm` | `oligotm_main.c` | `oligotm.c` | Melting temperature of an oligo |
| `ntthal` | `thal_main.c` | `thal*.c` | Most stable structure of two sequences, or of one sequence with itself |
| `ntdpal` | `ntdpal_main.c` | `dpal.c` | Classic alignment of two sequences |
| `primer3_masker` | `masker_main.c` | `masker.c` | Mask a template |
| `amplicon3_core` | `amplicontm_main.c` | `amplicontm.c` | Melting curve of a product |

The directory `wasm/` makes JavaScript modules of the library and of Amplicon3 (Section 8.3).

The remaining files belong to `primer3_core`:

| File | Task |
|---|---|
| `read_boulder.c` | Read the input, store it in the data structures and run a record (`p3_run_record()`). Part of `libprimer3.a`, so that other programs can set tags without a file |
| `libprimer3.cc`, `libprimer3.h` | The core: generate candidates, check them, score them, search pairs (about 12,000 lines) |
| `print_boulder.c` | Write the result as `TAG=VALUE` lines. Part of `libprimer3.a`, so that other programs can get the tags without printing |
| `format_output.c` | Write the result as a readable report (`--format_output`) |
| `p3_seq_lib.c` | Load libraries of repeat sequences |
| `p3_exit_codes.h` | The exit codes of all programs |

### 2.2 Layers

```
                     primer3_boulder_main.c
                     main(): loop over the records
                    /                      \
         read_boulder.c                print_boulder.c, format_output.c
         read input                    write output
                    \                      /
                         libprimer3.cc
                         choose_primers(): candidates, checks, pair search
          ________________|_______________________________________
         |             |             |             |              |
     oligotm.c      thal*.c        dpal.c       masker.c     p3_seq_lib.c
     Tm and ΔG      structures     alignment    masking      libraries
```

The bottom row consists of calculation modules that know nothing about Primer3. They take strings and numbers and return numbers. What those numbers mean for a primer is decided by `libprimer3.cc` alone.

### 2.3 The most important data structures

All of them are in `libprimer3.h`.

| Structure | Usual variable | Content |
|---|---|---|
| `p3_global_settings` | `pa` | All settings (tags starting with `PRIMER_`). Contains `primer_args` for primers and `intl_args` for probes, both of type `args_for_one_oligo_or_primer`: limits, optima and the weights for the penalty (`weights`). Also the limits and weights for pairs and the parameters of the masker (`mp`). |
| `seq_args` | `sa` | One record (tags starting with `SEQUENCE_`): template, targets, excluded regions, primers given by the user. |
| `primer_rec` | `oligo`, `left`, `right`, `intl` | One candidate: position (`start`, `length`), computed values (`tm`, `gc_content`, `self_any`, `self_end`, `hairpin_th`, `template_mispriming_own` …), `penalty` and a bit field `problems` with the violated limits. |
| `oligo_array` | `oligo_list`; in the result `left_list`, `right_list`, `intl_list` | List of `primer_rec` of one kind, plus the statistics `oligo_stats`: how many candidates failed at which limit. |
| `primer_pair` | `pair` | Pointers to the left primer, the right primer and the probe, plus the values of the pair: `product_size`, `product_tm`, `diff_tm`, `compl_any`, `compl_end`, `penalty`. |
| `p3retval` | `retval` | The result of one record: the three lists `left_list`, `right_list`, `intl_list`, the chosen pairs `best_pairs`, error and warning texts. |

The most important difference is lifetime: `p3_global_settings` stays in effect for all following records of the input, while `seq_args` and `p3retval` are created anew for each record.

The same words mean the same thing everywhere in the code:

| Name | Meaning |
|---|---|
| `oligo` | A left primer, a right primer or a probe |
| `left`, `right`, `intl` | The left primer, the right primer, the probe (*internal oligo*) |
| `_revcomp` | The reverse complement of what comes before: `full_seq_revcomp` belongs to `full_seq` |
| `oligo_seq` | The oligo from 5' to 3', without its overhang |
| `full_seq` | The oligo from 5' to 3' with its overhang, if it has one |
| `site_seq` | The template at the place of the oligo; for a right primer this is the reverse complement of the primer |
| `strand_own`, `strand_other` | The strand of the template with the primer's own binding site, and the other one |

### 2.4 Coordinates and copies of the sequence

Positions are the most common source of errors, so here are the rules up front:

- In the input, positions count from `SEQUENCE_FIRST_BASE_INDEX` or, if the record does not set it, from `PRIMER_FIRST_BASE_INDEX` (default 0). `p3_get_first_base_index()` returns the index that applies.
- With `SEQUENCE_INCLUDED_REGION` the user can restrict the search to a part of the template, the *included region*. `_adjust_seq_args()` copies this part to `sa->trimmed_seq`. From then on **all** internal positions are 0-based and refer to `trimmed_seq`; only the two positions of stop codons in `p3retval` refer to the whole template. `sa->incl_start` remembers where the part starts in the template.
- The output converts back: `incl_start` + this index + position.
- `primer_rec.start` is the 5' end of the oligo: the leftmost base for a left primer and a probe, the **rightmost** base for a right primer. For a probe that is printed as its reverse complement (`is_revcomp`) it is still the leftmost base, which is then the 3' end.

`seq_args` holds several versions of the sequence, each for one purpose:

| Field | Content | Used for |
|---|---|---|
| `sequence` | Template as entered | Output |
| `trimmed_seq` | Included region, in upper case, unknown characters as N | Cutting out candidates |
| `trimmed_orig_seq` | Included region in its original case | Evaluating lower-case letters as masking |
| `upcased_seq`, `upcased_seq_revcomp` | Whole template and its reverse complement | Mispriming in the template |
| `trimmed_masked_seq_left`, `trimmed_masked_seq_right` | Included region after the masker, one for left and one for right primers | Detecting masked 3' ends |

---

## 3. The pipeline in `primer3_core`

### 3.1 Overview

```
main()                                     primer3_boulder_main.c
 ├─ p3_create_global_settings()            set defaults
 ├─ read_p3_file()                         optional settings file
 └─ for each record:
     ├─ create_seq_arg()
     ├─ p3_begin_record()                  read_boulder.c
     ├─ p3_read_record()
     │   ├─ p3_set_tag()                   store one tag, once per line
     │   └─ p3_end_record()                task, picking flags, libraries
     ├─ p3_run_record()
     │   ├─ load_kmer_lists()              only for masking
     │   ├─ choose_primers()               libprimer3.cc
     │   │   ├─ _adjust_seq_args()             coordinates, copies, masking
     │   │   ├─ _pr_data_control()             validate the input
     │   │   ├─ make_primer_lists()            candidates, left and right
     │   │   │   └─ pick_oligos_in_range()
     │   │   │       ├─ calc_and_check_oligo_features()   check one candidate
     │   │   │       └─ calc_oligo_penalty()              score one candidate
     │   │   ├─ make_intl_list()               candidates for probes
     │   │   ├─ sort_oligo_list()              sort by penalty
     │   │   ├─ choose_pair_or_triple()        search pairs
     │   │   │   ├─ check_pair_position_and_tm()  check a pair: position and Tm
     │   │   │   ├─ choose_intl_oligo()        choose the probe for a pair
     │   │   │   ├─ characterize_pair()        check a pair: alignments
     │   │   │   └─ calc_pair_penalty()        score one pair
     │   │   └─ recalc_secondary_structures()  draw structures (only on request)
     │   └─ p3_print_oligo_lists()         only with P3_FILE_FLAG=1
     ├─ print_boulder() or print_format_output()
     └─ destroy_p3retval(), destroy_seq_args()
```

### 3.2 `main()`: the loop over the records

`main()` reads the command line, creates the settings with default values and reads a settings file if `--p3_settings_file` is given. Then, in a loop, it processes one record after another from standard input until the input ends. For each record it only reads, calls `p3_run_record()` and prints. Everything in between is in the library, so that other programs, for example a Python binding, get the same results with the same call.

The default values are in `pr_set_default_global_args()`. Older releases had a second set, selected with `--default_version=1`; it differed in a few points (older Tm formula, classic instead of thermodynamic alignment, no magnesium) and was removed. Release 3.0.0 changed twelve more defaults: primer3_core now checks the stability of the 3' end and mispriming within the template, keeps the 3' ends of the returned primers at least 3 bases apart, accepts unknown bases with a warning, prints the explain statistics, looks for probes with a Tm of 63 to 69 °C and calculates them with the magnesium and dNTP concentrations of the primers. Most tests still use the old values; they set them at the top of the first record of their input. `settings_files/primer3_v2_6_1_input_v1.txt`, `primer3_v2_6_1_default_settings.txt` and `primer3_v3_0_0_default_settings.txt` hold the defaults of release 2.2.3 and before, of releases 2.3.5 to 2.6.1 and of release 3.0.0 as settings files. Like all files in `settings_files/`, each lists all tags in the same order, so `diff` shows which defaults changed.

Because the settings persist across the loop, a `PRIMER_` tag from the first record also applies to all later ones until a record sets it again. This makes it easy to process many sequences with the same requirements.

### 3.3 Reading and running a record: `p3_read_record()` and `p3_run_record()`

The input format is called Boulder-IO: one line per value, `TAG=VALUE`, and a single `=` as the end of the record. `p3_read_record()` only reads the lines and cuts each one at the first `=` into tag and value. Three functions that know nothing about lines and files do the rest: `p3_begin_record()` starts a record, `p3_set_tag()` stores the value of one tag, and `p3_end_record()` finishes the record. A program that has its input in memory, for example in a Python dictionary, calls `p3_set_tag()` itself.

`p3_set_tag()` compares the tag against a long chain of macros:

```c
COMPARE_INT("PRIMER_OPT_SIZE", pa->primer_args.opt_size);
COMPARE_FLOAT("PRIMER_OPT_TM", pa->primer_args.opt_tm);
COMPARE_AND_MALLOC("SEQUENCE_PRIMER", sa->left_input);
```

Each macro checks whether it is the right tag, converts the value and stores it in the named field. Tags starting with `SEQUENCE_` end up in `sa`, tags starting with `PRIMER_` in `pa`. The result says whether the value was stored (0), the tag is unknown (`P3_UNKNOWN_TAG`), memory ran out or the value is wrong (`P3_EXIT_INPUT_ERROR`, with a message). With `--strict_tags` an unknown tag is an error; otherwise the line is skipped.

`p3_end_record()` does two more things. It translates `PRIMER_TASK` into the task type and the three switches "pick a left primer", "pick a right primer", "pick a probe". For `check_primers` the switches follow from the oligos in the record; the values of the user are kept in the settings, and `p3_begin_record()` restores them for the next record. And it loads library files if a tag names one, or completes a library whose sequences a program has added with `p3_add_library_sequence()`.

`p3_read_record()` returns 1 for a record, 0 at the end of the input and `P3_EXIT_OUT_OF_MEMORY` if memory runs out.

`p3_run_record()` turns the record into a result (`p3retval`). It loads the k-mer lists if the template is masked (Section 7.5), calls `choose_primers()` and writes the list files if `P3_FILE_FLAG=1` is set. If a tag was wrong, it calculates nothing and returns a result that only holds the message. The caller therefore finds all errors in one place.

Settings files (`settings_files/*.txt`) have the same format with three fixed header lines. `read_p3_file()` checks the header and then calls `read_boulder_record()`, which reads the lines with the same code as `p3_read_record()`.

### 3.4 `choose_primers()`: the calculation

`choose_primers(pa, sa)` does the calculation and returns a `p3retval`. A program that fills `pa` and `sa` itself, without tags, calls it directly. Its steps:

1. Create the result structure and decide whether the result will be pairs or lists of single oligos (`output_type`).
2. Call `_adjust_seq_args()` and `_pr_data_control()` (Section 3.5).
3. Fill the candidate lists. Which function does this depends on the task (Sections 3.6 and 3.11).
4. Sort the lists by penalty.
5. If pairs are wanted: call `choose_pair_or_triple()` (Section 3.9), unless step 3 shows that no pair is possible, for example because there is no left primer.
6. If requested: have the structures of the chosen oligos drawn as text.

### 3.5 Preparing and validating

`_adjust_seq_args()` brings the record into its internal form: it determines the included region, converts all positions to it, creates the copies of the sequence from Section 2.4 and, if `PRIMER_MASK_TEMPLATE=1` is set, runs the masker (Chapter 7).

`_pr_data_control()` then checks whether settings and record fit together: value ranges, minimum below maximum, targets inside the sequence, allowed characters. The order of the two functions has a consequence: `_adjust_seq_args()` works on input that has not been validated yet.

### 3.6 Generating candidates

For the usual task (`generic`), `make_primer_lists()` fills the lists `left_list` and `right_list`. It first narrows down the region in which a primer can lie at all. A left primer that starts so far to the right that no product of the minimum size fits into the template any more is not generated in the first place.

After that there are three cases for each side:

- The user has given the primer (`SEQUENCE_PRIMER`): `add_given_oligo()` searches for the sequence in the template and adds every place where it is found.
- The user has forced a position (`SEQUENCE_FORCE_LEFT_START` and similar tags): `pick_primers_by_position()` generates candidates only at that place.
- The normal case: `pick_oligos_in_range()` generates all candidates.

`pick_oligos_in_range()` consists of two nested loops: the outer one over every position where the 3' end can lie, the inner one over every length from the smallest to the largest. For each combination it fills a `primer_rec`, calls `calc_and_check_oligo_features()` and, if the candidate passes, `calc_oligo_penalty()` for the penalty. Then it appends the candidate to the list.

There is a small shortcut in the inner loop. If a candidate fails at something that extending it at the 5' end cannot fix, such as a problem at its 3' end, the loop over the lengths stops. All longer candidates with the same 3' end would have the same problem.

`make_intl_list()` does the same for probes, with the settings from `pa->intl_args`.

### 3.7 Checking one candidate: `calc_and_check_oligo_features()`

This function computes the properties of a candidate and compares each one with its limit right away. At the first violation it sets a bit in `oligo->problems`, increments a counter in the statistics and returns. That is why the statistics (`PRIMER_LEFT_EXPLAIN`) show only the first limit at which a candidate fails.

The checks are ordered by cost:

| Group | Examples | Cost |
|---|---|---|
| Position | Overlaps a target or an excluded region, 3' end lies on a masked base | Comparing positions |
| Composition | Number of Ns, GC content, G and C at the 3' end, long run of the same base | One pass over the characters |
| Thermodynamics | Tm with `seqtm()`, stability of the 3' end with `end_oligodg()` | Table lookups |
| Structures | Dimer with itself, hairpin: `thal_oligo_compl()`, `thal_oligo_hairpin()`, or classic `dpal_oligo_compl()` | Alignment, expensive |
| Mispriming | Library: `oligo_repeat_library_mispriming()`, template: `oligo_template_mispriming()` | Alignment against long sequences, very expensive |

The last two groups run at this point only if their result is needed immediately: if the value enters the penalty (its weight is not 0), if a list of all primers is written, or if the user has given the primer. Otherwise the field stays at the placeholder `ALIGN_SCORE_UNDEF`, and `characterize_pair()` performs the calculation later, as soon as the candidate is checked in a pair. With thousands of candidates and a few reported pairs, this saves most of the run time.

A function and a macro query the state: `p3_ol_has_any_problem(oligo)` reports whether a bit is set, and `OK_OR_MUST_USE(oligo)` additionally lets through primers that the user has given and forced with `PRIMER_PICK_ANYWAY=1`. For such primers all checks run to the end, and the output names the violations.

### 3.8 Scoring one candidate: `calc_oligo_penalty()`

The penalty is a weighted sum of deviations:

```
penalty =   weight · |Tm − optimal Tm|
          + weight · |length − optimal length|
          + further terms whose weight is 0 by default
```

There are separate weights for deviations upward and downward (`weights.tm_gt`, `weights.tm_lt` and so on; tags `PRIMER_WT_…`). With the defaults only Tm and length count, both with weight 1. If you want structures, mispriming or the GC content to influence the ranking as well, set their weights.

The result is in the field `penalty`, in the output `PENALTY`; smaller is better.

### 3.9 Searching pairs: `choose_pair_or_triple()`

Before the call, `left_list` and `right_list` are sorted by ascending penalty. In each pass the function looks for the best pair not chosen yet. In pseudocode:

```
repeat until enough pairs have been found:
    best = none
    for each right primer r, by ascending penalty:
        if penalty(r) + penalty(best left primer) > penalty(best):
            stop                           # no later r can be better
        for each left primer l, by ascending penalty:
            if penalty(l) + penalty(r) > penalty(best):
                go on with the next r      # no later l can be better
            if the product size is outside the current size range:
                go on with the next l
            if pair (l, r) was rejected before:
                go on with the next l
            take pair (l, r) from the cache, or:
                check it with check_pair_position_and_tm() and
                characterize_pair(), score it with
                calc_pair_penalty(), store it
            if it is better than best: remember it
    if best == none:
        switch to the next size range; if there is none left: done
    else:
        add best to best_pairs and mark it as taken
```

Three things characterize the method:

- **Stopping at a bound.** The penalty of a pair is never smaller than the sum of the penalties of its primers times `PRIMER_PAIR_WT_PR_PENALTY` (default 1.0; the pseudocode leaves the factor out). Because the lists are sorted, the search can stop as soon as that sum alone is worse than the best pair found so far. In the example from Section 1.5 the program looked at 279 of the 1,650 possible pairs, and 275 of them failed already at the cheap check of the product size.
- **Cache.** Checking a pair is expensive, and every pass of the outer loop would check the same pairs again. So for each right primer there is a hash table (`std::unordered_map`) that holds, for a left primer, the scored pair or the mark "already taken". Rejected pairs are not stored, because there can be millions of them. A pair without an entry was rejected if it had its turn before: in the current size range (`left_max_index_seen` remembers how far the search got for each right primer) or in an earlier one.
- **Size ranges.** `PRIMER_PRODUCT_SIZE_RANGE` may name several ranges. The search takes the first one and moves on to the next only when no more pairs can be found in the current one.

So that the output contains clearly different pairs, the function blocks, after each choice, all primers whose 3' end is too close to that of a chosen one (`PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE` and its counterpart for the right side; since release 3.0.0 the default is 3 bases). A side whose 3' end the user has fixed, with a given primer or a tag such as `SEQUENCE_FORCE_LEFT_END`, is left out, because all its pairs share this end. With -1 several pairs may contain the same primer.

A pair is checked again from cheap to expensive. **`check_pair_position_and_tm()`** takes the first two steps, **`characterize_pair()`** the others:

1. Position: does the product span a target, and do both primers lie in the allowed regions.
2. Tm of the product with `long_seq_tm()`, and the difference between the Tm of the two primers.
3. The postponed checks of the single primers: structures and mispriming (Section 3.7). A primer that fails here is out for all further pairs.
4. Sums for the pair: mispriming of both primers together.
5. Dimer of the two primers with each other: `thal_align()`, or classic `dpal_align()`.

Both return `PAIR_OK` or `PAIR_FAILED`. **`calc_pair_penalty()`** then computes the penalty of the pair: the weighted sum of the penalties of the primers and of terms for the pair (difference in Tm, product size, dimer and others). By default only the sum of the primers has a weight.

### 3.10 Probes

If every pair should come with a probe, `choose_intl_oligo()` searches the list `intl_list` for the oligo with the smallest penalty that lies completely between the two primers. If there is none, the pair is discarded. Each search goes through the whole list, so it runs after `check_pair_position_and_tm()`, which costs almost nothing, and before the alignments of `characterize_pair()`. The penalty of the probe enters that of the pair with its own weight (`PRIMER_PAIR_WT_IO_PENALTY`). Hence the name of the function: it chooses a pair or a triple.

### 3.11 Other tasks

`PRIMER_TASK` selects how the candidate lists are built. Checking and scoring of the single oligos stay the same.

| `PRIMER_TASK` | What happens | Function |
|---|---|---|
| `generic` (default) | Pairs, single primers or probes, depending on the three switches `PRIMER_PICK_LEFT_PRIMER`, `PRIMER_PICK_RIGHT_PRIMER`, `PRIMER_PICK_INTERNAL_OLIGO` | `make_primer_lists()`, `make_intl_list()` |
| `pick_cloning_primers` | The 5' end of both primers is fixed; only the length is free | `pick_primers_by_position()` |
| `pick_discriminative_primers` | The 3' end of both primers is fixed, right next to the target | `pick_primers_by_position()` |
| `pick_sequencing_primers` | Primers at fixed intervals along the target, the best one at each place | `pick_sequencing_primer_list()`, `pick_only_best_primer()` |
| `pick_primer_list` | All acceptable oligos as lists, no pairs | `make_complete_oligo_lists()` |
| `check_primers` | Only check and score given primers. If the template is missing, `fake_a_sequence()` builds one from the primers | `add_oligos_to_check()` |

Older names such as `pick_pcr_primers` or `pick_left_only` are translated into `generic` with the matching switches when the input is read.

### 3.12 Output

`print_boulder()` writes the lines `PRIMER_PAIR_n_…`, `PRIMER_LEFT_n_…`, `PRIMER_RIGHT_n_…` and, where applicable, `PRIMER_INTERNAL_n_…` for each chosen pair. `print_format_output()` writes the same content as a report. A new output value therefore usually needs changes in both files.

In `print_boulder.c`, `output_all_tags()` goes through the results. It prints nothing itself, but calls one function per type of value, such as `output_number()` for a Tm. These pass the value on to functions that the caller chose: `print_boulder()` prints it, `p3_get_boulder_text()` appends it to a string, and a program that uses the library gives its own functions to `p3_output_tags()`, for example to fill a Python dictionary with the unrounded numbers.

The tag names are an interface: other programs read them. Renaming a tag breaks those programs. With `P3_FILE_FLAG=1`, `p3_print_oligo_lists()` additionally writes all candidates to files.

### 3.13 Errors

There are four levels:

| Level | Example | Consequence |
|---|---|---|
| Warning | A given primer occurs more than once in the template | `PRIMER_WARNING=…`, the calculation continues |
| Error in the record | Target outside the sequence | `PRIMER_ERROR=…` for this record; the next one is processed |
| Fatal error | Invalid value in a `PRIMER_` tag | `PRIMER_ERROR=…`, the program ends with exit code 4 |
| Program error | A check in the code fails, so Primer3 has a bug | `PRIMER_ERROR=Program error (…)`, the program ends with exit code 6 |

The distinction follows lifetime: a wrong `SEQUENCE_` value affects only its record, while a wrong `PRIMER_` value would corrupt all following ones.

Three techniques are worth knowing before reading the code:

- **`setjmp`/`longjmp`.** If memory runs out, `thal` reports an error or a check in the code fails (`PROGRAM_CHECK()`), the code jumps with `longjmp` from any depth back to the start of `choose_primers()`. This replaces error checks in hundreds of places. Unlike an exception in Python, the jump frees nothing: memory that only a local variable knows would be lost. So `p3retval`, `seq_args` or a variable with file scope owns it before the next call that can jump, or a function gets all it needs in one block. The jump buffer and a few other variables have file scope, which is why `choose_primers()` is not reentrant. Compiled with `-DP3_THREADS`, each thread has its own copy of them.
- **Sentinel values instead of status codes.** The calculation modules report errors through a special return value: `OLIGOTM_ERROR` (−999999.9999), `THAL_ERROR_SCORE` (minus infinity), `DPAL_ERROR_SCORE`. Code that goes on to use such a value must check for it first.
- **A flag that remembers.** The functions that read the input append many messages to a `pr_append_str` without checking for memory each time. Like `ferror()` for a file, the member `out_of_memory` remembers that one of them failed, and `p3_set_tag()` looks at it once at the end.

Only the programs themselves call `exit()`, that is, the `*_main.c` files. All other files return an error. The codes are in `p3_exit_codes.h`: 0 success, 1 invalid command line, 2 out of memory, 3 no input, 4 unusable input, 5 output cannot be written, 6 program error.

---

## 4. Melting temperature: `oligotm`

`oligotm.c` is the smallest module (about 650 lines) and a good first read. It answers one question: at what temperature does an oligo come off its perfectly matching opposite strand?

### 4.1 The nearest-neighbor model

How strongly a double strand holds together depends not only on which base pairs it contains but also on which pairs lie next to each other: neighboring pairs stack and stabilize each other. The nearest-neighbor model therefore splits a sequence into overlapping two-base groups. `GTGAA` consists of `GT`, `TG`, `GA`, `AA`.

For each of the 16 possible two-base groups, a table holds two measured values:

- **ΔH (enthalpy):** the binding energy released when the bases pair.
- **ΔS (entropy):** the loss of freedom of movement that pairing costs.

The values of the whole sequence are the sums over all two-base groups, plus a correction for each of the two ends. The tables are `static const int` arrays at the top of `oligotm.c`. There are three sets from three publications: Breslauer 1986, SantaLucia 1998 (default) and SantaLucia 2004. `PRIMER_TM_FORMULA` selects the set. For N there is a fifth row and column with cautiously estimated values.

### 4.2 From ΔH and ΔS to the Tm

The melting temperature follows from the two sums:

```
Tm = ΔH / (ΔS + R · ln(C / 4)) − 273.15
```

`R` is the gas constant (1.987 cal/(mol·K)), `C` the concentration of the primers (`PRIMER_DNA_CONC`, default 50 nM). The formula says: a lot of binding energy raises the Tm, a large loss of freedom of movement lowers it, and the more primers there are in the solution, the more easily two strands find each other.

The salt in the solution shields the charges of the DNA and stabilizes the double strand. The default correction (SantaLucia) changes ΔS for this:

```
ΔS = ΔS + 0.368 · (length − 1) · ln([Na⁺])        [Na⁺] in mol/l
```

Divalent ions such as magnesium are first converted by `divalent_to_monovalent()` into an equally effective amount of monovalent ions: `120 · √([Mg²⁺] − [dNTP])`, all in mM. The dNTPs, the building blocks for the new strands, bind magnesium and are therefore subtracted.

**The example worked through.** For the left primer `TGGTGAAGCCTCAGGTAGTG` with the default values (50 mM monovalent ions, 1.5 mM magnesium, 0.6 mM dNTPs, 50 nM primers):

```
Sum over 19 two-base groups and both ends:
    ΔH = −153,300 cal/mol
    ΔS = −412.7 cal/(mol·K)

Salt: 50 + 120 · √(1.5 − 0.6) = 163.8 mM
    ΔS = −412.7 + 0.368 · 19 · ln(0.1638) = −425.35

Concentration: 1.987 · ln(50 · 10⁻⁹ / 4) = −36.16

Tm = −153,300 / (−425.35 − 36.16) − 273.15 = 59.02 °C
```

`src/oligotm TGGTGAAGCCTCAGGTAGTG` prints `59.023359`, and the same number appears as `PRIMER_LEFT_0_TM=59.023` in the output of Section 1.5.

### 4.3 The functions

| Function | Task |
|---|---|
| `seqtm()` | Entry point for any length. Up to 36 bases it calls `oligotm()`, above that `long_seq_tm()`. |
| `oligotm()` | Tm by the nearest-neighbor model, for 2 to 36 bases. Returns a `tm_ret` with `tm` and `bound`. |
| `long_seq_tm()` | Rule-of-thumb formula for long sequences. Primer3 uses it for the Tm of the product. |
| `oligodg()` | ΔG of an oligo: its stability as a single number in kcal/mol. |
| `end_oligodg()` | ΔG of the last bases. Primer3 uses it to check the stability of the five bases at the 3' end (`PRIMER_MAX_END_STABILITY`). |
| `is_self_complementary()` | Is the oligo complementary to itself? Then a slightly different formula applies. |
| `divalent_to_monovalent()` | Converts magnesium into monovalent ions. |

The nearest-neighbor model holds only for short pieces. For long sequences such as the product, `long_seq_tm()` uses a formula that knows only the length and the GC content:

```
Tm = 81.5 + 16.6 · log10([Na⁺]) + 41 · (fraction of G and C) − 600 / length
```

For the product of the example (106 bases, 55 of them G or C) this gives 84.1 °C, as in `PRIMER_PAIR_0_PRODUCT_TM`.

Three additions:

- **Salt corrections.** `PRIMER_SALT_CORRECTIONS` selects one of three formulas (Schildkraut, SantaLucia, Owczarzy). The third one does not change ΔS but corrects the reciprocal of the Tm.
- **Additives.** DMSO and formamide lower the Tm. Both enter as simple subtractions.
- **Fraction bound.** If `PRIMER_ANNEALING_TEMP` is set, `oligotm()` also computes what fraction of the primers sits on the template at that temperature (`bound`, in percent). At the Tm it is 50% by definition. For the left primer of the example it is 38.4% at 60 °C.

---

## 5. Secondary structures: `thal`

### 5.1 What `thal` computes

`thal` stands for *thermodynamic alignment*. The function `thal()` answers this question: what is the most stable structure that two pieces of DNA can form with each other, or one piece of DNA with itself, and at what temperature does it melt?

The result is a melting temperature in °C. The higher it is, the more likely the structure exists at the annealing temperature of the PCR as well, and the more it interferes. The limits in Primer3 are accordingly temperatures: `PRIMER_MAX_HAIRPIN_TH=47` rejects primers whose hairpin melts only above 47 °C.

The difference from Chapter 4: `oligotm()` already knows the structure, namely the perfectly paired double strand, and only has to add up. `thal()` has to find the structure first. Which bases pair? Where do bases stay unpaired? To answer that, it tries all possibilities using dynamic programming.

There are four task types (`thal_alignment_type`):

| Type | Question | Primer3 uses it for |
|---|---|---|
| `thal_any` | Most stable dimer of two sequences, anywhere | `…_SELF_ANY_TH`, `PRIMER_PAIR_n_COMPL_ANY_TH` |
| `thal_end1` | Most stable dimer in which the 3' end of the first sequence is paired | `…_SELF_END_TH`, `…_COMPL_END_TH`, mispriming in the template |
| `thal_end2` | The same for the 3' end of the second sequence | `…_COMPL_END_TH` (the larger of the two values) |
| `thal_hairpin` | Most stable folding of one sequence onto itself | `…_HAIRPIN_TH` |

The types with the 3' end exist because these structures are the most harmful ones: the polymerase can extend a paired 3' end.

### 5.2 The energy model: building blocks of a structure

`thal` extends the nearest-neighbor model to imperfect structures. A structure is split into building blocks, each building block has a ΔH and a ΔS from a table, and the values of the structure are the sums.

```
Sequence 1  5'- A G C T A   C G T T A G C A   -3'
                  | | | |   | | |     | | |
Sequence 2  3'-   C G A T A G C A C C C G T T -5'
                a b b b b c b b b d d b b b a

a  dangling end: an unpaired base next to the last base pair
b  stem: stacked base pairs (stack)
c  bulge: a base without a partner on one strand
d  internal loop: unpaired bases on both strands
```

A hairpin adds one more building block: the loop in which the strand turns around. It needs at least three bases. Here is the hairpin of the left primer from the example, with a stem of two pairs and a loop of five bases (`TGAAG`):

```
                  5'- T G G T G
                        | |     A
3'- G T G A T G G A C T C C G A
```

Stacked pairs stabilize the structure most. Loops and bulges cost: unpaired bases contribute no binding energy but still restrict freedom of movement.

The tables and their files in `src/primer3_config/` are listed below. Each row names the table for ΔH; for ΔS there is a second one with `Entropies` in its name. Each file exists in a `.dh` and a `.ds` version.

| Building block | Table in the code | File |
|---|---|---|
| Two stacked base pairs | `stackEnthalpies` | `stack` |
| Single mismatch between two pairs | `stackmmEnthalpies` | `stackmm` |
| Bulge, internal loop, hairpin loop: base value depending on length | `bulgeLoopEnthalpies`, `internalLoopEnthalpies`, `hairpinLoopEnthalpies` | `loops` (three columns) |
| Mismatch at the edge of a loop or at the end | `tstack2Enthalpies` | `tstack2` |
| Dangling end | `dangleEnthalpies3`, `dangleEnthalpies5` | `dangle` |
| Bonus for particularly stable loops of 3 or 4 bases | `triloopEnthalpies`, `tetraloopEnthalpies` | `triloop`, `tetraloop` |
| A·T pair at the end; start of the binding of two molecules | `atpH`; `dplx_init_H_dimer` | Constants in `thal_params.c` and `thal.c` |

The indices of the tables are bases as numbers: A = 0, C = 1, G = 2, T = 3, anything else = 4 (`base2int()`). So `stackEnthalpies[i][ii][j][jj]` is the value for two neighbors on one strand and their two partners on the other. Which bases pair is stored in the small table `is_complement`. An N pairs with nothing and therefore never becomes part of a base pair.

### 5.3 Dimers: dynamic programming over two sequences

If you know the Smith–Waterman alignment, you will recognize the pattern. The difference: instead of one score, each cell carries two values, ΔH and ΔS, and what counts is "complementary" instead of "equal".

**Preparation.** `thal()` reverses the second sequence without complementing it. It then runs from 3' to 5', and pairing bases face each other when both sequences are read in step.

**The table.** `dpt[i][j]` (type `struct dpt_entry`) describes the best structure whose last base pair consists of base `i` of the first sequence and base `j` of the second. The cell holds ΔH (`H`), ΔS (`S`) and a reference to the pair before it (`prev_i`, `prev_j`). If `i` and `j` cannot pair, it is set to "infinity".

**Filling** (`fill_dpt_dimer()`). For each cell `(i, j)` with complementary bases there are three possibilities for what the structure to its left looks like:

```
        j →   sequence 2, reversed (3'→5')
      . . . . . . .
 i    . A . . . . .     A  earlier pair (ii, jj): a loop lies in between
 ↓    . . . . . . .
      . . . B . . .     B  pair (i−1, j−1): direct neighbor, the pairs stack
      . . . . X . .     X  pair (i, j): being computed
      . . . . . . .
sequence 1 (5'→3')
```

1. **Start.** `(i, j)` is the first pair of the structure. Only the left edge counts, which `left_end_SH()` computes: dangling ends or a mismatch at the end.
2. **Stack.** The pair `(i−1, j−1)` lies directly before it (B in the figure). The value of cell B plus the table value for the four bases involved.
3. **Loop.** An earlier pair `(ii, jj)` lies before it (A in the figure), with up to 30 unpaired bases in between (`maxLoop`). The value of cell A plus the value of the bulge or internal loop, which `calc_bulge_internal_dimer()` takes from the tables.

Which possibility is the best? Two numbers cannot be compared directly. `thal` therefore converts them into the free energy at a fixed temperature of 37 °C, `ΔG = ΔH − T · ΔS`, and takes the possibility with the smallest ΔG. The more negative ΔG is, the more stable the structure.

**End of the structure.** Once the table is filled, `thal()` goes through all cells and asks for each one: how stable would the structure be if it ended with this pair? This adds the right edge (`right_end_SH()`) and the value for the start of the binding. The cell with the smallest ΔG wins. For `thal_any` all cells are candidates. For `thal_end1` only the last row is: there the last base of the first sequence is paired, that is, its 3' end.

**Traceback** (`traceback_dimer()`). Starting from the winning cell, the function follows the references `prev_i`, `prev_j` back to the first pair. The result is two arrays that name the partner of each base. The drawing is made from them.

**Cost.** The table has length 1 times length 2 cells, and for each cell a few hundred earlier cells are examined for the loops. For two primers that is little. Against a whole template it is a lot, and that is the reason for postponing these checks (Section 3.7). Fixed limits: one of the two sequences may have at most 60 bases (`THAL_MAX_ALIGN`), the other at most 10,000 (`THAL_MAX_SEQ`).

### 5.4 Hairpins: one sequence folds

A hairpin has only one sequence, and the table takes on a different meaning: `dpt[i][j]` with `i < j` describes the best structure **enclosed** by the base pair `(i, j)`, that is, everything between bases `i` and `j`.

**Filling** (`fill_dpt_hairpin()`). For each possible pair `(i, j)` there are again three possibilities, this time seen from the outside in:

1. **Closing the loop.** Nothing pairs between `i` and `j`; the bases in between form the hairpin loop. `calc_hairpin_loop()` takes the base value for the length of the loop, adds the mismatch at its edge and, for loops of 3 or 4 bases, looks up a bonus in the tables `triloop` and `tetraloop` with `bsearch()`.
2. **Stack.** The pair `(i+1, j−1)` lies directly inside. Its value plus the table value for stacking.
3. **Loop in the stem.** A pair `(ii, jj)` lies further inside, with unpaired bases in between. `calc_bulge_internal_hairpin()` supplies the value of the bulge or internal loop.

The table is filled in an order in which each cell needs only cells that lie further inside and have already been computed. As for dimers, the possibilities are compared by their free energy at 37 °C.

**Choosing the hairpin** (`choose_hairpin()`). A sequence can form stems in several places. A second, one-dimensional pair of tables decides between them: `prefix_H[i]` and `prefix_S[i]` hold the best single hairpin within the first `i` bases, that is, the one with the highest melting temperature. For each `i` the function checks: does base `i` stay free, or does a stem end here? A stem can end with or without a dangling end or a mismatch next to it; `hairpin_SH()` supplies the values of these four variants. The stem replaces the best one so far if it melts at a higher temperature. Two hairpins side by side are not added up, and the hairpin does not have to be stable at 37 °C, so nearly every oligo has a hairpin value. The last entry applies to the whole sequence.

**Traceback** (`traceback_hairpin()`). It follows the stem from its outer base pair to the loop, one pair after the other, and fills an array `partner` that names the partner of each base.

### 5.5 From the result to the temperature

In the end there are the ΔH and ΔS of the structure found. ΔS already contains the salt correction: while the table is filled, every base pair after the first one adds `0.368 · ln([Na⁺])`. So the structure is chosen for the given salt concentrations. In sum this is the same correction as in `oligotm()`, and the temperature follows in the same way:

```
Salt:      ΔS contains 0.368 · (number of base pairs − 1) · ln([Na⁺])

Dimer:     Tm = ΔH / (ΔS + R · ln(C / 4)) − 273.15
Hairpin:   Tm = ΔH / ΔS − 273.15
```

The hairpin has no concentration term: one molecule folds on its own and does not have to find a partner.

That both modules use the same model can be checked. If `thal` is given a primer and its perfect opposite strand, the Tm from Chapter 4 must come out. Here is the first line of the output:

```
$ ./ntthal -a ANY -dv 1.5 -n 0.6 -s1 TGGTGAAGCCTCAGGTAGTG -s2 CACTACCTGAGGCTTCACCA
Calculated thermodynamical parameters for dimer:  dS = -425.347  dH = -153300  dG = -21378.5  t = 59.0234
```

ΔH, ΔS and Tm agree with the hand calculation in Section 4.2. So `thal` is the generalization of `oligotm` to structures with gaps.

### 5.6 Call and result

```c
void thal(const unsigned char *seq1, const unsigned char *seq2,
          const thal_args *thal_args, const thal_mode thal_mode,
          thal_results *thal_res);
```

| Part | Content |
|---|---|
| `seq1`, `seq2` | The two sequences, both from 5' to 3'. For a hairpin the same sequence is passed twice. |
| `thal_args` | Task type (`align_type`), concentrations of salt, magnesium, dNTPs and DNA (`salt_conc`, `divalent_conc`, `dntp_conc`, `dna_conc`), largest bulge or internal loop (`maxLoop`), temperature for the reported ΔG (`temp_kelvin`). |
| `thal_mode` | `THL_FAST`: numbers only. `THL_STRUCT`: additionally the drawing as text. `THL_GENERAL`, `THL_DEBUG`: values and drawing to standard output, for `ntthal` (`THL_DEBUG` draws only hairpins). |
| `thal_results` | `tm` (Tm of the structure), `dg`, `dh`, `ds`, the position of the last pair of a dimer (`align_end_1`, `align_end_2`; -1 for a hairpin), the drawing (`sec_struct`), an error message (`msg`). |

On an error `tm` is set to `THAL_ERROR_SCORE` and `msg` gives the reason. The caller must free the drawing in `sec_struct`.

During the search Primer3 calls `thal()` only with `THL_FAST`. Only for the few oligos that are reported does it run a second time with `THL_STRUCT`, if `PRIMER_SECONDARY_STRUCTURE_ALIGNMENT=1` is set, and fill the `…_STRUCT` tags. Their text contains the character sequence `\n` and placeholders such as `U+2510`, which the calling program has to turn into line breaks and lines.

### 5.7 Trying it out with `ntthal`

The hairpin of the left primer from the example:

```
$ ./ntthal -a HAIRPIN -dv 1.5 -n 0.6 -s1 TGGTGAAGCCTCAGGTAGTG
Calculated thermodynamical parameters for hairpin:  dS = -64.2057  dH = -20000  dG = -86.6152  t = 38.349
SEQ	-//-----\\----------
STR	TGGTGAAGCCTCAGGTAGTG
```

The line above the sequence shows the pairing: `/` and `\` are paired bases, `-` are free ones. Bases 2 and 3 pair with bases 9 and 10, and the loop lies in between. The Tm of 38.35 °C appears as `PRIMER_LEFT_0_HAIRPIN_TH` in Section 1.5.

The dimer of the right primer with itself:

```
$ ./ntthal -a ANY -dv 1.5 -n 0.6 -s1 CTCTGTCGACTTTGCCACCA -s2 CTCTGTCGACTTTGCCACCA
Calculated thermodynamical parameters for dimer:  dS = -159.128  dH = -55800  dG = -6446.36  t = 12.5836
SEQ	      CTCT      TTTGCCACCA
SEQ	          GTCGAC
STR	          CAGCTG
STR	ACCACCGTTT      TCTC------
```

The first sequence is in the upper two lines, the second one, reversed, in the lower two. Paired bases are in the middle lines, free ones on the outside. The primer contains `GTCGAC`, which is its own reverse complement; two molecules can bind to each other there. The structure melts at 13 °C and is harmless.

### 5.8 Parameters

The tables from Section 5.2 exist in three forms:

1. **Source:** the text files in `src/primer3_config/`. Each file states in a comment which publication its values come from. The values are read by their order; the label at the start of each line is for orientation only. Exception: in `triloop` and `tetraloop` the first column is the loop with its closing pair, and `calc_hairpin_loop()` looks the bonus up with it.
2. **Built in:** `thal_default_params.h`. The script `thal_default_params_create.py` generates this file from the text files. It is not edited by hand. It holds each table twice: the table that `thal` uses, with the built-in values as initial values, and a constant copy named `default...`.
3. **Loaded at run time:** with `PRIMER_THERMODYNAMIC_PARAMETERS_PATH` or `ntthal -path`, `thal_load_parameters()` reads a directory of such files, and `get_thermodynamic_values()` overwrites the tables with them. They then apply for the rest of the program run, unless a later record sets `PRIMER_THERMODYNAMIC_PARAMETERS_PATH` to an empty value: then `thal_restore_default_values()` copies the built-in values back from the constant copies.

Every change to the values changes results of `thal` and with them the output of Primer3.

### 5.9 The files of the module

| File | Content |
|---|---|
| `thal.h` | Public interface: `thal()`, `thal_args`, `thal_results` |
| `thal.c` | The core: `thal()` and all functions of the dynamic programming |
| `thal_params.c` | The tables and the loading of the parameter files |
| `thal_draw.c` | Drawing the structures as text: `drawDimer()`, `report_hairpin()` |
| `thal_trace.c` | Dumping the table for debugging |
| `thal_util.c` | Memory allocation with an error jump; the memory of one `thal()` call is listed in `thal_results` and freed together |
| `thal_internal.h` | Declarations shared by these files, not meant for others |

For debugging, `thal` can write out every intermediate state of the table. `THAL_DPT_DUMP_MD=-` writes Markdown tables to standard error, `THAL_DPT_DUMP_MD=<file>` to a file. For a primer of 20 bases that is about 500 lines, in which the filling can be followed step by step.

### 5.10 How `libprimer3.cc` uses `thal`

All calls that need only the value go through a small wrapper, `thal_align()`; the drawings come from direct calls with `THL_STRUCT`. The wrapper calls `thal()` with `THL_FAST`, reports a negative Tm as 0 and, on an error, jumps out of the calculation with `longjmp`.

| Function | Call | Meaning | Limit |
|---|---|---|---|
| `thal_oligo_compl()` | Oligo against itself, `thal_any` and `thal_end1` | Dimer with itself | `PRIMER_MAX_SELF_ANY_TH`, `PRIMER_MAX_SELF_END_TH` |
| `thal_oligo_hairpin()` | Oligo, `thal_hairpin` | Hairpin | `PRIMER_MAX_HAIRPIN_TH` |
| `characterize_pair()` | Left against right primer, `thal_any`, `thal_end1`, `thal_end2` | Dimer of the two primers | `PRIMER_PAIR_MAX_COMPL_ANY_TH`, `PRIMER_PAIR_MAX_COMPL_END_TH` |
| `thal_primer_mispriming_to_template()` | Primer against parts of the template, `thal_end1` | Binding in another place | `PRIMER_MAX_TEMPLATE_MISPRIMING_TH` |

The concentrations for these calls are kept in prepared `thal_args`, one set for primers and one for probes.

Mispriming in the template has one subtlety: at its own site the primer of course binds perfectly, and that site must not count. `thal_template_strands()` therefore determines which strand the primer binds to and where its own site lies on it. `thal` then runs separately against the part before the site and the part after it, and once against the whole other strand.

---

## 6. Classic alignment: `dpal`

`dpal` (dynamic programming alignment) is the older and simpler method. It compares two sequences with fixed scores:

| Case | Score |
|---|---|
| Same base | +1 |
| Different base | −1 |
| N against any base | −0.25 |
| Gap | −2, at most one base long |

In `primer3_core` the other ambiguity codes (R, Y and so on) score like N. They can occur in a library and in the template. Only with `PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS=1` does a code in a library match every base it stands for.

Internally `dpal` works with one hundred times these values as integers; `dpal_align()` in `libprimer3.cc` divides the result by 100 again. So `PRIMER_MAX_SELF_ANY=8` means: more than 8 matching bases, after subtracting the mismatches, is too much.

`dpal` looks for similarity, not complementarity. To check whether an oligo can bind to a sequence, the caller therefore passes the reverse complement of one of the two. For the dimer of a primer with itself, `dpal_oligo_compl()` compares the primer with its own reverse complement.

There are four kinds (`align_type` in `dpal_args`):

| Kind | Meaning | Used for |
|---|---|---|
| `DPAL_LOCAL` | Best section anywhere in both sequences | `…_SELF_ANY`, `…_COMPL_ANY`, mispriming of probes in their library |
| `DPAL_GLOBAL_END` | Alignment that ends at the end of the first sequence | `…_SELF_END`, `…_COMPL_END` |
| `DPAL_LOCAL_END` | Best section that includes the end of the first sequence | Mispriming of primers in libraries and in the template |
| `DPAL_GLOBAL` | Alignment up to the end of one of the two sequences | only in `ntdpal` |

`dpal()` itself is a dispatcher. Depending on kind and length it calls one of several versions of the same algorithm: `_dpal_generic()` with the full table and a traceback for the drawing, `_dpal_long_nopath_generic()` with little memory for long sequences, and three versions tuned for speed for the most common case with gaps of length 1.

When does Primer3 use which method?

| Check | Method |
|---|---|
| Dimer with itself, dimer of the two primers | `thal` if `PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT=1` (default), otherwise `dpal` |
| Hairpin | `thal` only |
| Mispriming in the template | `dpal` (default); `thal` with `PRIMER_THERMODYNAMIC_TEMPLATE_ALIGNMENT=1` |
| Mispriming in libraries | always `dpal` |

Mispriming in the template is checked if a limit or a weight is set for it; since release 3.0.0 the limits `PRIMER_MAX_TEMPLATE_MISPRIMING=12` and `PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING=24` are set by default.

The two methods return different units: `dpal` a score, `thal` a temperature. That is why all related tags exist twice, with and without `_TH`. `dpal` knows nothing about G·C binding more strongly than A·T; in return it is much faster.

---

## 7. Template masking: `masker`

### 7.1 The idea

Many primers fail because their 3' end also binds in many other places of the genome. The masker estimates this risk from one simple quantity: how often the last bases of the primer occur in the genome. For this it needs *k-mer lists* counted in advance. These are tables that state, for every word of k bases, how often it occurs in the genome.

Places in the template where a primer with a high risk would end are *masked*: the masker writes the base in lower case (soft masking) or replaces it with a character such as `N` (hard masking). Primer3 afterwards picks no primer whose 3' end lies on a masked base.

### 7.2 The model

The risk is the estimated *failure rate*: the probability that a PCR with this primer fails. The model behind it has the form of a logistic regression; it is described in Kõressaar et al., Bioinformatics 2018. The default model has two inputs:

```
x = −4.336 + 0.1772 · ln(n11) + 0.239 · ln(n16)

failure rate = e^x / (1 + e^x)
```

`n11` is how often the word made of the last 11 bases of the primer occurs in the genome, `n16` the same for the word made of the last 16. A position is masked if the failure rate is above the threshold (`PRIMER_MASK_FAILURE_RATE`, default 0.1). Two numerical examples:

| `n11` | `n16` | Failure rate | Masked |
|---|---|---|---|
| 100 | 10 | 0.049 | no |
| 1,000 | 100 | 0.118 | yes |

A word that is not in the list counts as occurring once. If both words count as 1, the failure rate is set to 0 instead of the 0.013 of the formula, so such a position is never masked. `calculate_failure_rates()` computes the failure rate; `get_kmer_counts()` fetches the counts.

The command-line program `primer3_masker` can compose the model differently with `-l` and `-lf`: other lists, other coefficients, and also counts of words with one or two differing bases. These terms are stored in `kmer_list`, one for each list.

### 7.3 The k-mer lists

The lists are binary files of the program GenomeTester4. They are named `<prefix>_<k>.list`, by default `homo_sapiens_11.list` and `homo_sapiens_16.list`.

- **Layout.** A header with a magic number, the word length, the number of words and the size of the header (0 in some lists, which means 40). Then records of 12 bytes, sorted by word: 8 bytes for the word, 4 bytes for its count.
- **Encoding.** A word is an integer with 2 bits per base: A = 0, C = 1, G = 2, T = 3. A word of 16 bases takes 32 bits.
- **Access.** `create_kmer_list_from_file_name()` maps the file into memory with `mmap` and checks header and size. `get_count_in_list()` looks up a word in the sorted sequence.
- **Both strands.** The lists keep a word and its reverse complement as one entry. `get_kmer_count()` therefore looks up the word first and then its reverse complement.

The files in `kmer_lists/` are test files. Complete lists have to be downloaded; `kmer_lists/readme.txt` names the source. `primer3_core` looks for the lists in `PRIMER_MASK_KMERLIST_PATH`, then in `../kmer_lists/`, then in `/opt/kmer_lists/`.

### 7.4 The procedure: `read_and_mask_sequence()`

The function reads the sequence character by character and slides a window of the length of the longest word (16) over it:

1. **Maintaining the window.** Each new base is taken into the word `kmer_word_fwd` with a shift and an OR. In parallel the function maintains `kmer_word_rev`, the reverse complement of the window. This way it never has to rebuild a word from the characters. A character that is not a base empties the window; spaces and line ends are skipped.
2. **Scoring.** As soon as the window is full, it calls `mask_kmer_reg()`, which computes the failure rate for both strands with `calculate_failure_rates()`. For the shorter word (11) it takes the last bits of the window.
3. **Marking.** If the failure rate is above the threshold, the place where the 3' end of a primer would lie is marked. For the forward strand that is the **last** base of the window: a left primer ends there. For the reverse strand it is the **first** base: a right primer ends there. How many bases around this place are marked is set by `PRIMER_MASK_5P_DIRECTION` (default 1) and `PRIMER_MASK_3P_DIRECTION` (default 0).
4. **Writing out.** The characters are held in a ring buffer (`masking_buffer`, 10,000 characters, about half of them for line ends). A character may be written out only when no later window can mark it any more. `write_buffer()` writes everything that is final. This lets `primer3_masker` process sequences of any length as a stream.

The direction (`masking_direction`) determines which strands are scored: forward only, reverse only, both into one common output, or both into two separate outputs.

### 7.5 Integration into `primer3_core`

With `PRIMER_MASK_TEMPLATE=1` the masker runs as part of the primer search:

1. `p3_run_record()` loads the lists with `create_default_kmer_lists()`, for each record that sets `PRIMER_MASK_TEMPLATE=1` and whenever path or prefix change.
2. `_adjust_seq_args()` calls `read_and_mask_sequence()` for the included region, with lower-case letters as the mark and a separate output per strand. The result is in `sa->trimmed_masked_seq_left` and `sa->trimmed_masked_seq_right`. The masker leaves letters that are already lower case as they are. Without `PRIMER_LOWERCASE_MASKING=1` it therefore gets an upper-case copy of the region, so that lower-case letters of the input do not count as masked.
3. `calc_and_check_oligo_features()` uses `is_lowercase_masked()` to check the base at the 3' end of each candidate in the matching version. If it is lower case, the candidate is dropped.
4. In addition, the same function computes for each candidate the failure rate of its last 16 bases (`oligo->failure_rate`). With `PRIMER_WT_MASK_FAILURE_RATE` it enters the penalty.

The check in step 3 is the same as with `PRIMER_LOWERCASE_MASKING=1`. There the user supplies a template in which another program has already written regions in lower case. Both settings can be combined: the masker then gets the region in its original case, and the lower-case letters of the input count in addition to the masked ones. Probes are not masked by the masker; for them only `PRIMER_LOWERCASE_MASKING=1` has an effect.

Since release 3.0.0 the masker is also built on Windows; the lists are mapped there with `CreateFileMapping()` instead of `mmap()`.

### 7.6 Example

The file `demo.fa` for this example contains the header line `>demo` and, on one line, the sequence shown below in upper case. It consists of the start of the template from Section 1.5 followed by the start of an Alu element, a sequence that occurs about a million times in the human genome. The forward strand was masked with lower-case letters, using the test lists from `kmer_lists/`:

```
$ ./primer3_masker -lh ../kmer_lists/ -s -d fwd demo.fa
>demo
   0  TATTGGTGAAGCCTCAGGTAGTGCAGAATATGAAACTTCAGGATCCAGTGGGCATGCTAC
  60  TGGGCCGGGCGCGGTGGCTCACGCCTGtaatcccagcactttgggaggccgaggCGGGCG
 120  GATCACGAGGTCAGGAgatCGAGACCATCCCGGCTAAAACGGTGAAACCCCGTCTCtact
 180  aaaaatacaaaaaattagccGGGCGTGG
```

The program writes the sequence on one line; the line breaks and the positions at the start of each line were added here. The first part stays unmasked. In the Alu element 54 bases are in lower case: according to the model, a left primer ending at one of these places would have a failure rate above 10%.

The same sequence in `primer3_core` shows the effect in the statistics. The input, run from `src/`:

```
SEQUENCE_ID=demo
SEQUENCE_TEMPLATE=(the sequence from above on one line)
PRIMER_MASK_TEMPLATE=1
PRIMER_MASK_KMERLIST_PATH=../kmer_lists/
PRIMER_EXPLAIN_FLAG=1
PRIMER_NUM_RETURN=1
PRIMER_PRODUCT_SIZE_RANGE=75-200
=
```

The output line for the left primer, wrapped here:

```
PRIMER_LEFT_EXPLAIN=considered 1228, GC content failed 91, low tm 166, high tm 464,
    high hairpin stability 1, high 3' stability 14, lowercase masking of 3' end 300, ok 192
```

300 of the 1,228 candidates for the left primer are dropped because their 3' end is masked.

---

## 8. Other components

### 8.1 Libraries of repeat sequences: `p3_seq_lib.c`

The user can name a file of sequences that no primer should bind to, typically the known repeats of a species (`PRIMER_MISPRIMING_LIBRARY`, for probes `PRIMER_INTERNAL_MISHYB_LIBRARY`).

`read_and_create_seq_lib()` reads the file in FASTA format into a `seq_lib`: names, sequences and, per sequence, a weight that can follow a `*` in the header line. For each sequence the function also creates the reverse complement right away.

`oligo_repeat_library_mispriming()` then compares a candidate with every sequence of the library. The method is `dpal`; the result is the score times the weight. If it is above `PRIMER_MAX_LIBRARY_MISPRIMING`, the candidate is dropped. For a pair, the sum of both primers against the same sequence counts (`pair_repeat_sim()`).

The difference from the masker: the library is a short list of known problem sequences against which an exact comparison is made. The masker knows the whole genome, but only as counts of short words.

### 8.2 Melting curves of products: `amplicontm.c`

`amplicon3_core` is a program of its own and not part of the primer search. It computes how a whole PCR product melts. This matters for measurement methods that tell products apart by their melting curve.

A long piece of DNA does not melt all at once but in sections: regions with a lot of A and T open earlier. `amplicontm()` therefore computes, for every temperature from 60 to 100 °C in steps of 0.1 °C and for every position, the probability that the position is still paired. This gives the melting curve and its derivative. The peaks of the derivative are the melting points. `ampliconfindsalt()` does the reverse and searches for the salt concentration at which a desired melting point comes out.

The code comes from the DECIPHER package and is therefore under GPL 3, while the rest of Primer3 is under GPL 2 or later.

### 8.3 Primer3 in the browser: `wasm/`

`make wasm` compiles the library and `amplicontm.c` with Emscripten to WebAssembly, which runs in the browser or in Node without a server. The result is two JavaScript modules, `primer3` and `amplicon3`; `wasm/README.md` explains how to build and use them.

`primer3_wasm.cc` does for JavaScript what `main()` does for files. Its function `run()` takes an object with the input tags, passes each of them to `p3_set_tag()` and calls `p3_run_record()`. Then `p3_output_tags()` fills a new object with the output tags. No other file knows about JavaScript. `amplicon3_wasm.cc` does the same for `amplicontm()`; it is a module of its own because of its license.

The test `wasm_test.mjs` calculates the records of `test/*_input` with the module and with `primer3_core` and compares the results.

### 8.4 Tests

The tests in `test/` are Perl scripts. Each one calls a program with an input file and compares the output character by character with a stored expected output. Three exceptions: `oligotm_test.pl` allows a difference of 0.00001, `thal_test.pl` rounds the thermodynamic values to one decimal, and `p3test.pl` ignores the release number. `cd src && make test` builds everything and runs all tests.

For work on the code this means: every change to a formula, a table or an order of operations shows up as a difference in these files. An intended change requires renewing the expected outputs and checking the differences one by one. Details are in `CLAUDE.md`.

---

## 9. How it all fits together

The table maps the most important output values to the function in `libprimer3.cc` that computes them and to the module that does the calculation. The examples are for the left primer; the same applies to the right primer and the probe. A probe has no `END_STABILITY` and no `TEMPLATE_MISPRIMING`, and its library value is called `LIBRARY_MISHYB`.

| Output | Function in `libprimer3.cc` | Calls | Module |
|---|---|---|---|
| `PRIMER_LEFT_0_TM` | `calc_and_check_oligo_features()` | `seqtm()` | `oligotm` |
| `PRIMER_LEFT_0_BOUND` | `calc_and_check_oligo_features()` | `seqtm()` | `oligotm` |
| `PRIMER_LEFT_0_END_STABILITY` | `calc_and_check_oligo_features()` | `end_oligodg()` | `oligotm` |
| `PRIMER_LEFT_0_GC_PERCENT` | `gc_and_n_content()` | | |
| `PRIMER_LEFT_0_SELF_ANY_TH`, `…_SELF_END_TH` | `thal_oligo_compl()` | `thal()` | `thal` |
| `PRIMER_LEFT_0_HAIRPIN_TH` | `thal_oligo_hairpin()` | `thal()` | `thal` |
| `PRIMER_LEFT_0_SELF_ANY`, `…_SELF_END` | `dpal_oligo_compl()` | `dpal()` | `dpal` |
| `PRIMER_LEFT_0_LIBRARY_MISPRIMING` | `oligo_repeat_library_mispriming()` | `dpal()` | `dpal`, `p3_seq_lib` |
| `PRIMER_LEFT_0_TEMPLATE_MISPRIMING` | `dpal_primer_mispriming_to_template()` | `dpal()` | `dpal` |
| `PRIMER_LEFT_0_TEMPLATE_MISPRIMING_TH` | `thal_primer_mispriming_to_template()` | `thal()` | `thal` |
| `PRIMER_LEFT_0_PENALTY` | `calc_oligo_penalty()` | | |
| `PRIMER_PAIR_0_PRODUCT_TM` | `check_pair_position_and_tm()` | `long_seq_tm()` | `oligotm` |
| `PRIMER_PAIR_0_COMPL_ANY_TH`, `…_COMPL_END_TH` | `characterize_pair()` | `thal()` | `thal` |
| `PRIMER_PAIR_0_PENALTY` | `calc_pair_penalty()` | | |
| `…_STRUCT` | `recalc_secondary_structures()` | `thal()` with `THL_STRUCT` or `dpal()` with `DPM_STRUCT` | `thal`, `dpal` |

If you do not understand a value in the output, this table leads you to the place where it is produced, and you can recompute it on its own with `oligotm`, `ntthal` or `ntdpal`.

---

## 10. Getting into the code

### 10.1 Reading order

1. `primer3_boulder_main.c`: read `main()` completely, and then `p3_run_record()` in `read_boulder.c`. Together they are about 420 lines, and after that you know the overall framework.
2. `libprimer3.h`: the structures from Section 2.3.
3. `libprimer3.cc` in the order of the pipeline: `choose_primers()`, `pick_oligos_in_range()`, `calc_and_check_oligo_features()`, `calc_oligo_penalty()`, `choose_pair_or_triple()`, `characterize_pair()`, `calc_pair_penalty()`.
4. `oligotm.c`: `oligotm()`. Short and self-contained.
5. `thal.c`: `thal()`, then `fill_dpt_dimer()` and `calc_bulge_internal_dimer()`. The hairpin after that.
6. `masker.c`: `read_and_mask_sequence()`, `mask_kmer_reg()`, `calculate_failure_rates()`.

### 10.2 Trying things out

All commands are run in `src/` after `make`:

```sh
./primer3_core < ../example                    # result as TAG=VALUE
./primer3_core --format_output < ../example    # readable report
./oligotm TGGTGAAGCCTCAGGTAGTG                 # Tm of an oligo
./ntthal -a HAIRPIN -dv 1.5 -n 0.6 -s1 TGGTGAAGCCTCAGGTAGTG
./ntthal -a ANY -dv 1.5 -n 0.6 -s1 CTCTGTCGACTTTGCCACCA -s2 CTCTGTCGACTTTGCCACCA
THAL_DPT_DUMP_MD=- ./ntthal -a HAIRPIN -s1 TGGTGAAGCCTCAGGTAGTG 2> table.md
```

Since release 3.0.0, `ntthal` uses the same salt concentrations as `primer3_core` by default (`-dv 1.5 -n 0.6`). With older releases, these options are needed for the values to agree.

Three settings of `primer3_core` help with understanding:

- `PRIMER_EXPLAIN_FLAG=1` (the default since release 3.0.0) shows how many candidates failed at which limit.
- `PRIMER_SECONDARY_STRUCTURE_ALIGNMENT=1` prints the structures as drawings.
- `PRIMER_PICK_ANYWAY=1` together with `SEQUENCE_PRIMER=…` scores one specific primer and names its violations.

### 10.3 Peculiarities worth knowing

- **Postponed values.** Fields such as `self_any` or `template_mispriming_own` can contain `ALIGN_SCORE_UNDEF` as long as nobody has needed them (Section 3.7).
- **`start` of the right primer.** It is the rightmost base (Section 2.4).
- **State across records.** Settings, loaded libraries, the parameters of `thal` and the k-mer lists stay in effect for all following records. Anything derived from one record does not belong in the settings.
- **Sentinel values.** Errors of the calculation modules come as a return value, not as a status code (Section 3.13).
- **The output is an interface.** Tag names and number formats are read by other programs and compared character by character by the tests.
- **Formatting.** All C and C++ files are formatted with `clang-format` (version 20 or later) and the rules in `.clang-format`. After a change run `clang-format -i <file>`.
- **Same numbers on all systems.** The tests run on Linux, macOS and Windows against the same expected outputs. Floating-point calculations must therefore produce the same printed digits everywhere.

---

## 11. Glossary

| Term | Meaning |
|---|---|
| Template | The DNA sequence in which primers are searched (`SEQUENCE_TEMPLATE`, `sa->sequence`) |
| Primer | Short piece of DNA at which the polymerase starts; there is a left and a right primer |
| Probe | Third oligo between the primers; in the code *internal oligo* or `intl`, also hybridization probe |
| Oligo | Generic term for primer and probe |
| Product | The amplified section, including both primers; also called amplicon |
| 5' end, 3' end | Start and end of a strand in reading direction. The polymerase extends at the 3' end. |
| Reverse complement | The opposite strand, written in reading direction |
| Melting temperature (Tm) | Temperature at which half of the double strands are separated |
| Annealing temperature | Temperature in the PCR at which the primers should bind |
| ΔH, ΔS, ΔG | Enthalpy, entropy and free energy of a structure (`dh`, `ds`, `dg`). ΔG = ΔH − T · ΔS; the more negative, the more stable. |
| Nearest neighbor | Model that computes stability from neighboring base pairs |
| Hairpin | An oligo pairs with itself and forms a stem and a loop |
| Dimer | Two oligos pair with each other: two copies of the same oligo (self dimer) or the two primers (primer dimer) |
| Stem, loop | Paired and unpaired part of a structure |
| Bulge | Unpaired bases on one strand only |
| Internal loop | Unpaired bases on both strands |
| Dangling end | Unpaired base next to the last base pair |
| Mispriming | Binding in a place that is not intended; for probes the code says mishyb |
| Repeat | Sequence that occurs very often in the genome |
| Penalty | Weighted deviation from the optimum; smaller is better (`penalty` in the code, `PENALTY` in the output) |
| Target | Region that the product must include (`SEQUENCE_TARGET`) |
| Excluded region | Region that no primer may overlap (`SEQUENCE_EXCLUDED_REGION`) |
| Included region | Part of the template in which the search takes place (`SEQUENCE_INCLUDED_REGION`, `trimmed_seq`) |
| Record | A sequence of `TAG=VALUE` lines up to the `=` |
| Boulder-IO | The input and output format made of `TAG=VALUE` lines |
| k-mer | Word of k bases |
| Masking | Marking places of the template as unsuitable for a 3' end |
| Failure rate | Estimated probability that a PCR with the primer fails |
