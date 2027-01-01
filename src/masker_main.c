/*
 Copyright (c) 1996-2027
 Whitehead Institute for Biomedical Research, Steve Rozen
 (http://purl.com/STEVEROZEN/), Andreas Untergasser and Helen Skaletsky
 All rights reserved.

       This file is part of the primer3 software suite.

       This software suite is free software;
       you can redistribute it and/or modify it under the terms
       of the GNU General Public License as published by the Free
       Software Foundation; either version 2 of the License, or (at
       your option) any later version.

       This software is distributed in the hope that it will be useful,
       but WITHOUT ANY WARRANTY; without even the implied warranty of
       MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
       GNU General Public License for more details.

       You should have received a copy of the GNU General Public License
       along with this software (file LICENSE in the source
       distribution); if not, write to the Free Software
       Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

 THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
 "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
 LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
 A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
 OWNERS OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
 SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
 LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
 DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY
 OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
 OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <limits.h>
#include <math.h>
#ifdef _WIN32
#include <fcntl.h> /* _O_BINARY */
#include <io.h>    /* _setmode() */
#endif

#include "libprimer3.h"

#include "p3_exit_codes.h"
#include "p3_version.h"
/* maximum number of -l options; a lists file (-lf) can have more terms */
#define MAX_VARIABLES 100

/* flags for choosing between hard and soft masking */
#define HARD_MASKING 0
#define SOFT_MASKING 1

static void print_help(int exit_code);
static void print_version(void);
static void print_error_and_help(const pr_append_str *error_text);
static int parse_count(const char *number_text, double upper_limit, unsigned int *int_val);
void print_parameters(masker_parameters *mp);

const char *pr_program_name = "primer3_masker";

#ifdef __MINGW32__
/* The runtime of some MinGW toolchains replaces wildcards in the
   arguments by file names, also quoted ones, so -c "*" got a file name
   instead of the character. On Linux only the shell expands them. */
#ifdef __cplusplus
extern "C" {
#endif
int _dowildcard = 0;
#ifdef __cplusplus
}
#endif
#endif

/* The functions of the masker report a lack of memory only in the
   message */
static int
error_exit_code(const pr_append_str *error_text)
{
  if (strstr(error_text->data, "Memory allocation") != NULL) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  return P3_EXIT_INPUT_ERROR;
}

int
main(int argc, const char *argv[])
{
  unsigned int i;
  char *rest;
  int debug_level = 0;
  int has_wrong_val = 0; /* 1: the formula fails because of an option value */

  /* sequence file name specified by the user, otherwise STDIN will be used */
  const char *sequence_file_name = NULL;
  const char *lists_file_name = NULL;
  const char *kmer_lists_path = NULL;

  /* data structure for all k-mer lists used for masking */
  unsigned int num_lists = 0;
  unsigned int num_terms = 0;
  unsigned int num_list_options = 0;
  unsigned int list_option_index[MAX_VARIABLES], list_option_num_vals[MAX_VARIABLES];

  masker_parameters mp = {};
  parameters_builder parameters_builder = {};
  input_sequence *input_seq = NULL;

  pr_append_str error_text;

  init_pr_append_str(&error_text);

  /* fill mp with default parameters */
  mp.masking_direction = DEFAULT_MASKING_DIRECTION;
  mp.failure_rate_cutoff = DEFAULT_FAILURE_RATE_CUTOFF;
  mp.kmer_count_cutoff = DEFAULT_KMER_COUNT_CUTOFF;
  mp.num_masked_5p = DEFAULT_NUM_MASKED_5P;
  mp.num_masked_3p = DEFAULT_NUM_MASKED_3P;
  mp.print_sequence = PRINT_SEQUENCE;
  mp.do_soft_masking = HARD_MASKING;
  mp.masking_char = DEFAULT_MASKING_CHAR;
  mp.list_prefix = DEFAULT_LIST_PREFIX;
  kmer_lists_path = "../kmer_lists/";
  /* Without arguments the command line is invalid, as in the other
     programs: stdin is only read with at least one option */
  if (argc < 2) {
    print_help(P3_EXIT_USAGE); /* usage on stderr, exit 1 */
  }

  /* parsing and checking the commandline arguments */
  for (i = 1; (int) i < argc; i++) {

    if (!strcmp(argv[i], "-h") || !strcmp(argv[i], "--help") || !strcmp(argv[i], "-?")) {
      print_help(P3_EXIT_OK);

    } else if (!strcmp(argv[i], "-v") || !strcmp(argv[i], "--version")) {
      print_version();

    } else if ((int) i == argc - 1 && argv[i][0] != '-') {
      /* Opened only once, below: with a named pipe the data would be
         lost after a first open for a test */
      sequence_file_name = argv[i];

    } else if (!strcmp(argv[i], "-lf") || !strcmp(argv[i], "--lists_file")) {
      /* lists specified from the file */
      if (!argv[i + 1] || argv[i + 1][0] == '-') {
        pr_append_new_chunk_external(&error_text, "No lists file specified with -lf");
        print_error_and_help(&error_text);
      }
      lists_file_name = argv[i + 1];
      i += 1;

    } else if (!strcmp(argv[i], "-l") || !strcmp(argv[i], "--list")) {
      /* lists specified from the commandline */
      if (num_list_options == MAX_VARIABLES) {
        pr_append_new_chunk_external(&error_text, "Maximum number of list variables reached.");
        print_error_and_help(&error_text);
      }

      if (!argv[i + 1]) {
        pr_append_new_chunk_external(&error_text, "No list name specified with -l");
        print_error_and_help(&error_text);
      }

      /* Count the values of this -l. An argument that does not fit, for
         example the input file, is not part of it; a negative number is a
         value and not an option. */
      list_option_index[num_list_options] = i;
      while (argv[i + 1]) {
        /* At most four values: name, coefficient, mismatches and "sq";
           a further argument is parsed as the next option */
        if (i - list_option_index[num_list_options] == 4) {
          break;
        }
        if (argv[i + 1][0] == '-') {
          if (!argv[i + 1][1]) {
            break;
          }
          strtod(argv[i + 1] + 1, &rest);
          if (*rest != 0) {
            break;
          }
        } else if (i + 1 != list_option_index[num_list_options] + 1
                   && i + 1 != list_option_index[num_list_options] + 4) {
          strtod(argv[i + 1], &rest);
          if (*rest != 0) {
            break;
          }
        } else if (i + 1 == list_option_index[num_list_options] + 4 && strcmp(argv[i + 1], "sq")) {
          break;
        }
        i += 1;
      }
      if (i == list_option_index[num_list_options]) {
        fprintf(stderr, "%s: No list name specified with -l\n", pr_program_name);
        exit(P3_EXIT_USAGE);
      }
      list_option_num_vals[num_list_options] = i - list_option_index[num_list_options];
      num_list_options += 1;

    } else if (!strcmp(argv[i], "-lp") || !strcmp(argv[i], "--list_prefix")) {
      /* lists specified by the prefix */
      if (!argv[i + 1] || argv[i + 1][0] == '-') {
        pr_append_new_chunk_external(&error_text, "No list prefix specified with -lp");
        print_error_and_help(&error_text);
      }
      mp.list_prefix = (char *) argv[i + 1];
      i += 1;
    } else if (!strcmp(argv[i], "-lh") || !strcmp(argv[i], "--kmer_lists_path")) {
      /* kmer lists path */
      if (!argv[i + 1] || argv[i + 1][0] == '-') {
        pr_append_new_chunk_external(&error_text, "No k-mer lists path specified with -lh");
        print_error_and_help(&error_text);
      }
      kmer_lists_path = (char *) argv[i + 1];
      i += 1;
    } else if (!strcmp(argv[i], "-p") || !strcmp(argv[i], "--probability_cutoff")) {
      if (!argv[i + 1]) {
        pr_append_new_chunk_external(&error_text, "No cutoff value specified with -p");
        print_error_and_help(&error_text);
      }
      mp.failure_rate_cutoff = strtod(argv[i + 1], &rest);
      mp.kmer_count_cutoff = 0;
      /* The negated test also rejects NaN */
      if (rest == argv[i + 1] || *rest != 0
          || !(mp.failure_rate_cutoff > 0 && mp.failure_rate_cutoff <= 1)) {
        pr_append_new_chunk_external(&error_text, "Invalid cutoff value: ");
        pr_append_external(&error_text, argv[i + 1]);
        print_error_and_help(&error_text);
      }
      i += 1;

    } else if (!strcmp(argv[i], "-a") || !strcmp(argv[i], "--absolute_value_cutoff")) {
      if (!argv[i + 1]) {
        pr_append_new_chunk_external(&error_text, "No absolute cutoff value specified with -a");
        print_error_and_help(&error_text);
      }
      mp.failure_rate_cutoff = 0.0;
      if (!parse_count(argv[i + 1], (double) UINT_MAX, &mp.kmer_count_cutoff)
          || mp.kmer_count_cutoff == 0) {
        pr_append_new_chunk_external(&error_text, "Invalid absolute cutoff value: ");
        pr_append_external(&error_text, argv[i + 1]);
        print_error_and_help(&error_text);
      }
      i += 1;

    } else if (!strcmp(argv[i], "-m5") || !strcmp(argv[i], "--mask_5p")) {
      if (!argv[i + 1]) {
        pr_append_new_chunk_external(
            &error_text, "Number of nucleotides masked in 5' direction not specified with -m5");
        print_error_and_help(&error_text);
      }
      unsigned int int_val;
      if (!parse_count(argv[i + 1], MAX_NUM_MASKED_5P, &int_val)) {
        pr_append_new_chunk_external(&error_text,
                                     "Invalid number of nucleotides masked in 5' direction: ");
        pr_append_external(&error_text, argv[i + 1]);
        print_error_and_help(&error_text);
      }
      mp.num_masked_5p = int_val;
      i += 1;

    } else if (!strcmp(argv[i], "-m3") || !strcmp(argv[i], "--mask_3p")) {
      if (!argv[i + 1]) {
        pr_append_new_chunk_external(
            &error_text, "Number of nucleotides masked in 3' direction not specified with -m3");
        print_error_and_help(&error_text);
      }
      unsigned int int_val;
      if (!parse_count(argv[i + 1], MAX_NUM_MASKED_3P, &int_val)) {
        pr_append_new_chunk_external(&error_text,
                                     "Invalid number of nucleotides masked in 3' direction: ");
        pr_append_external(&error_text, argv[i + 1]);
        print_error_and_help(&error_text);
      }
      mp.num_masked_3p = int_val;
      i += 1;

    } else if (!strcmp(argv[i], "-c") || !strcmp(argv[i], "--masking_char")) {
      /* A dash is a valid masking character */
      if (!argv[i + 1]) {
        pr_append_new_chunk_external(&error_text, "Character for masking not specified with -c");
        print_error_and_help(&error_text);
      }
      mp.masking_char = argv[i + 1][0];
      if (strlen(argv[i + 1]) > 1 || mp.masking_char < 33 || mp.masking_char > 126) {
        pr_append_new_chunk_external(&error_text, "Invalid character for masking: ");
        pr_append_external(&error_text, argv[i + 1]);
        print_error_and_help(&error_text);
      }
      i += 1;

    } else if (!strcmp(argv[i], "-d") || !strcmp(argv[i], "--masking_direction")) {
      if (!argv[i + 1] || argv[i + 1][0] == '-') {
        pr_append_new_chunk_external(&error_text, "Masking direction not specified with -d");
        print_error_and_help(&error_text);
      } else if (!strcmp(argv[i + 1], "both")) {
        mp.masking_direction = both_on_same;
      } else if (!strcmp(argv[i + 1], "fwd")) {
        mp.masking_direction = fwd;
      } else if (!strcmp(argv[i + 1], "rev")) {
        mp.masking_direction = rev;
      } else {
        pr_append_new_chunk_external(&error_text, "Unknown masking direction: ");
        pr_append_external(&error_text, argv[i + 1]);
        print_error_and_help(&error_text);
      }
      i += 1;

    } else if (!strcmp(argv[i], "-s") || !strcmp(argv[i], "--soft_mask")) {
      mp.do_soft_masking = SOFT_MASKING;

    } else if (!strcmp(argv[i], "-D")) {
      debug_level += 1;

    } else {
      pr_append_new_chunk_external(&error_text, "Unknown parameter: ");
      pr_append_external(&error_text, argv[i]);
      print_error_and_help(&error_text);
    }
  }
  input_seq = create_input_sequence_from_file_name(sequence_file_name, &error_text);

  if (error_text.data != NULL) {
    fprintf(stderr, "%s -> parsing commandline: ERROR: %s\n", pr_program_name, error_text.data);
    exit(error_exit_code(&error_text));
  }

  if (lists_file_name) {
    /* if lists are given in a text file */
    mp.kmer_lists = read_formula_from_file(lists_file_name, &num_terms, &parameters_builder,
                                           &mp.formula_intercept, &error_text);
    num_lists = parameters_builder.num_lists;
  }

  if (num_list_options != 0) {
    /* if lists are given by commandline arguments (can be added to the ones given in a file) */
    parameters_builder.kmer_lists = mp.kmer_lists;

    for (i = 0; i < num_list_options; i++) {
      unsigned int first_val_index = list_option_index[i] + 1;
      char *term_vals[4];
      unsigned int num_vals = list_option_num_vals[i];
      char *rest;
      memcpy(&term_vals, &argv[first_val_index], num_vals * sizeof(*argv));

      if (num_vals == 1) {
        double double_val = strtod(term_vals[0], &rest);
        if (rest != term_vals[0] && *rest == 0 && isfinite(double_val)) {
          mp.formula_intercept = double_val;
          continue;
        }
      }
      /* Above 1: a value is wrong, not the list file */
      if (add_term_to_formula(term_vals, num_vals, &parameters_builder, &error_text) > 1) {
        has_wrong_val = 1;
      }
    }
    num_lists = parameters_builder.num_lists;
    num_terms += num_list_options;
    mp.kmer_lists = parameters_builder.kmer_lists;

  } else if (num_lists == 0 && !lists_file_name) {
    /* if there are no lists specified use the default formula */
    mp.kmer_lists = create_default_kmer_lists(mp.list_prefix, kmer_lists_path, &error_text);
    mp.formula_intercept = DEFAULT_FORMULA_INTERCEPT;
    num_lists = DEFAULT_NUM_LISTS;
    num_terms = DEFAULT_NUM_TERMS;
  }

  mp.num_lists = num_lists;

  if (num_lists == 0) {
    if (lists_file_name && error_text.data == NULL) {
      pr_append_new_chunk_external(&error_text, "No k-mer list in lists file: ");
      pr_append_external(&error_text, lists_file_name);
    } else {
      pr_append_new_chunk_external(&error_text, "No k-mer list given");
    }
  }

  /* read_and_mask_sequence() checks this, too, but not as a wrong option */
  if (error_text.data == NULL) {
    unsigned int window_size = 0;
    for (i = 0; i < num_lists; i++) {
      if (mp.kmer_lists[i]->kmer_length > window_size) {
        window_size = mp.kmer_lists[i]->kmer_length;
      }
    }
    if (mp.num_masked_5p > (int) window_size) {
      pr_append_new_chunk_external(
          &error_text,
          "Nucleotides masked in 5' direction must not exceed the longest k-mer length");
      has_wrong_val = 1;
    }
  }

  if (error_text.data != NULL) {
    fprintf(stderr, "%s -> building formula: ERROR: %s\n", pr_program_name, error_text.data);
    delete_input_sequence(input_seq);
    if (has_wrong_val) {
      exit(P3_EXIT_USAGE);
    }
    exit(error_exit_code(&error_text));
  }

  /* After an error above, the lists and terms are not all counted */
  if (mp.kmer_count_cutoff > 0 && num_terms != 1) {
    fprintf(
        stderr,
        "Error: Absolute value cutoff works with one list and one k-mer frequency parameter only. Currently you are using %u lists and %u parameters.\n",
        num_lists, num_terms);
    print_help(P3_EXIT_USAGE);
  }

  if (debug_level > 0) {
    print_parameters(&mp);
  }

#ifdef _WIN32
  /* Read and write the sequence unchanged, as on the other platforms:
     in text mode, Windows would write every line end as CRLF and stop
     reading at a Ctrl-Z */
  _setmode(_fileno(stdin), _O_BINARY);
  _setmode(_fileno(stdout), _O_BINARY);
#endif
  read_and_mask_sequence(input_seq, NULL, &mp, &error_text, debug_level);

  if (error_text.data != NULL) {
    fprintf(stderr, "%s -> masking sequence: ERROR: %s\n", pr_program_name, error_text.data);
    delete_input_sequence(input_seq);
    delete_kmer_lists(mp.kmer_lists, num_lists);
    exit(error_exit_code(&error_text));
  }

  destroy_pr_append_str_data(&error_text);
  delete_input_sequence(input_seq);
  delete_kmer_lists(mp.kmer_lists, num_lists);
  free(parameters_builder.list_file_names);

  if (debug_level > 0) {
    fprintf(stderr, "Done!\n");
  }
  if (fflush(stdout) == EOF || ferror(stdout)) {
    perror("writing stdout failed");
    exit(P3_EXIT_OUTPUT_ERROR);
  }
  return 0;
}

void
print_parameters(masker_parameters *mp)
{
  unsigned int i;
  fprintf(stderr, "Current masker parameters:\n");
  fprintf(stderr, "    masking_direction = %s\n",
          mp->masking_direction == both_on_same ? "both"
                                                : (mp->masking_direction == fwd ? "fwd" : "rev"));
  fprintf(stderr, "    failure_rate_cutoff = %f\n", mp->failure_rate_cutoff);
  fprintf(stderr, "    kmer_count_cutoff = %u\n", mp->kmer_count_cutoff);
  fprintf(stderr, "    num_masked_5p = %u\n", mp->num_masked_5p);
  fprintf(stderr, "    num_masked_3p = %u\n", mp->num_masked_3p);
  fprintf(stderr, "    print_sequence = %d\n", mp->print_sequence);
  fprintf(stderr, "    do_soft_masking = %d\n", mp->do_soft_masking);
  fprintf(stderr, "    masking_char = %c\n", mp->masking_char);
  fprintf(stderr, "    num_lists = %u\n", mp->num_lists);
  fprintf(stderr, "    formula_intercept = %f\n", mp->formula_intercept);
  for (i = 0; i < mp->num_lists; i++) {
    fprintf(stderr, "    LIST: %u\n", i);
    kmer_list *kmer_list = mp->kmer_lists[i];
    if (!kmer_list) {
      continue;
    }
    fprintf(stderr, "        list_file_name = %s\n", kmer_list->list_file_name);
    fprintf(stderr, "        kmer_length = %u\n", kmer_list->kmer_length);
    fprintf(stderr, "        num_kmers = %llu\n", kmer_list->num_kmers);
    fprintf(
        stderr,
        "        coefficient_mm0 %f coefficient_mm1 %f coefficient_mm2 %f coefficient_mm0_squared %f coefficient_mm1_squared %f coefficient_mm2_squared %f\n",
        kmer_list->coefficient_mm0, kmer_list->coefficient_mm1, kmer_list->coefficient_mm2,
        kmer_list->coefficient_mm0_squared, kmer_list->coefficient_mm1_squared,
        kmer_list->coefficient_mm2_squared);
  }
  return;
}

/* Print the parse error to stderr, then the usage text, and exit with
   P3_EXIT_USAGE */
static void
print_error_and_help(const pr_append_str *error_text)
{
  if (error_text->data != NULL) {
    fprintf(stderr, "%s -> parsing commandline: ERROR: %s\n", pr_program_name, error_text->data);
  }
  print_help(P3_EXIT_USAGE);
}

/* Parse a whole number in [0, upper_limit]. Returns 0 for empty, non-numeric,
   fractional, out-of-range and non-finite values. */
static int
parse_count(const char *number_text, double upper_limit, unsigned int *int_val)
{
  char *rest;
  double double_val = strtod(number_text, &rest);
  if (rest == number_text || *rest != 0) {
    return 0;
  }
  /* The negated test also rejects NaN */
  if (!(double_val >= 0 && double_val <= upper_limit)) {
    return 0;
  }
  if (double_val != (double) (unsigned int) double_val) {
    return 0;
  }
  *int_val = (unsigned int) double_val;
  return 1;
}

static void
print_help(int exit_code)
{
  /* After an error the usage text goes to stderr; stdout carries the
     masked sequence */
  FILE *usage_output = stdout;
  if (exit_code != P3_EXIT_OK) {
    usage_output = stderr;
  }
  fprintf(usage_output, "Usage: ./primer3_masker [OPTIONS] [INPUTFILE]\n");
  fprintf(
      usage_output,
      "Reads FASTA from INPUTFILE, or from stdin if no INPUTFILE is given (needs at least one option).\n");
  fprintf(usage_output, "Options:\n");
  fprintf(usage_output, "    -h, --help                   - print this usage screen and exit\n");
  fprintf(usage_output, "    -v, --version                - print the version and exit\n\n");
  fprintf(
      usage_output,
      "    -p, --probability_cutoff     - masking cutoff, greater than 0 and at most 1 (default: 0.1)\n");
  fprintf(
      usage_output,
      "    -lh, --kmer_lists_path       - path to the kmer list files (default: ../kmer_lists/)\n");
  fprintf(
      usage_output,
      "    -lp, --list_prefix           - prefix of the k-mer lists to use with default model (default: homo_sapiens)\n\n");
  fprintf(
      usage_output,
      "    -a, --absolute_value_cutoff  - masking cutoff based on k-mer count; requires a single list name, defined with -l\n");
  fprintf(
      usage_output,
      "    -l, --list                   - add a term to the masking formula, may be repeated:\n");
  fprintf(
      usage_output,
      "                                   -l LIST [COEFFICIENT [MISMATCHES [sq]]], MISMATCHES 0, 1 or 2,\n");
  fprintf(usage_output,
          "                                   or -l INTERCEPT for the constant term;\n");
  fprintf(
      usage_output,
      "                                   MISMATCHES 2 counts only k-mers whose two mismatches are of\n");
  fprintf(
      usage_output,
      "                                   the same kind: A<->C/G<->T, A<->G/C<->T or A<->T/C<->G\n");
  fprintf(
      usage_output,
      "    -lf, --lists_file            - file with the formula terms, one -l value list per line\n\n");
  fprintf(
      usage_output,
      "    -m5, --mask_5p               - nucleotides to mask in 5' direction (default: 1, at most the longest k-mer length)\n");
  fprintf(usage_output,
          "    -m3, --mask_3p               - nucleotides to mask in 3' direction (default: 0)\n");
  fprintf(usage_output,
          "    -c, --masking_char           - character used for masking (default: N)\n");
  fprintf(usage_output, "    -s, --soft_mask              - use soft masking (default: false)\n");
  fprintf(usage_output,
          "    -d, --masking_direction      - a strand to mask (fwd, rev, both) (default: both)\n");
  fprintf(
      usage_output,
      "    -D                           - print the parameters and debug information to stderr; repeat for more\n\n");
  /* With -h the usage text is the output: report a failed write */
  if (exit_code == P3_EXIT_OK && (fflush(stdout) == EOF || ferror(stdout))) {
    perror("fflush(stdout) failed");
    exit(P3_EXIT_OUTPUT_ERROR);
  }
  exit(exit_code);
}

/* Print the version for -v and --version and exit */
static void
print_version(void)
{
  fputs(P3_VERSION_LINE("primer3_masker"), stdout);
  if (fflush(stdout) == EOF || ferror(stdout)) {
    perror("fflush(stdout) failed");
    exit(P3_EXIT_OUTPUT_ERROR);
  }
  exit(P3_EXIT_OK);
}
