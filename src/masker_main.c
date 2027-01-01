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


static void print_help (int exit_value);
static void print_version (void);
static void print_error_and_help (const pr_append_str *err);
static int parse_count (const char *s, double max, unsigned int *value);
void print_parameters (masker_parameters *mp);

const char *pr_programme_name = "primer3_masker";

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
error_exit_status (const pr_append_str *parse_err)
{
  if (strstr (parse_err->data, "Memory allocation") != NULL) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  return P3_EXIT_INPUT_ERROR;
}

int
main (int argc, const char *argv[])
{
  unsigned int idx;
  char *end;
  int debug = 0;
  int wrong_value = 0; /* 1: the formula fails because of an option value */

  /* sequence file name specified by the user, otherwise STDIN will be used */
  const char *sequence_file_name = NULL;
  const char *lists_file_name = NULL;
  const char *kmer_lists_path = NULL;

  /* data structure for all k-mer lists used for masking */
  unsigned int nlists = 0;
  unsigned int nlist_parameters = 0;
  unsigned int npos = 0;
  unsigned int list_pos[MAX_VARIABLES], list_components[MAX_VARIABLES];

  masker_parameters mp = {};
  parameters_builder pbuilder = {};
  input_sequence *input_seq = NULL;

  pr_append_str parse_err;

  init_pr_append_str (&parse_err);

  /* fill mp with default parameters */
  mp.mdir = DEFAULT_MASKING_DIRECTION;
  mp.failure_rate = DEFAULT_FAILURE_RATE;
  mp.abs_cutoff = DEFAULT_ABS_CUTOFF;
  mp.nucl_masked_in_5p_direction = DEFAULT_M5P;
  mp.nucl_masked_in_3p_direction = DEFAULT_M3P;
  mp.print_sequence = PRINT_SEQUENCE;
  mp.do_soft_masking = HARD_MASKING;
  mp.masking_char = DEFAULT_MASK_CHAR;
  mp.list_prefix = DEFAULT_LIST_FILE_PREFIX;
  kmer_lists_path = "../kmer_lists/";
  /* Without arguments the command line is invalid, as in the other
     programs: stdin is only read with at least one option */
  if (argc < 2) {
    print_help(P3_EXIT_USAGE); /* usage on stderr, exit 1 */
  }

  /* parsing and checking the commandline arguments */
  for (idx = 1; (int)idx < argc; idx++) {

      if (!strcmp (argv[idx], "-h") || !strcmp (argv[idx], "--help")
          || !strcmp (argv[idx], "-?")) {
      print_help(P3_EXIT_OK);

    } else if (!strcmp (argv[idx], "-v") || !strcmp (argv[idx], "--version")) {
      print_version();

    } else if ((int)idx == argc - 1 && argv[idx][0] != '-') {
      /* Opened only once, below: with a named pipe the data would be
         lost after a first open for a test */
      sequence_file_name = argv[idx];

    } else if (!strcmp (argv[idx], "-lf") || !strcmp (argv[idx], "--lists_file")) {
      /* lists specified from the file */
      if (!argv[idx + 1] || argv[idx + 1][0] == '-') {
        pr_append_new_chunk_external (&parse_err, "No lists file specified with -lf");
        print_error_and_help (&parse_err);
      }
      lists_file_name = argv[idx + 1];
      idx += 1;

    } else if (!strcmp (argv[idx], "-l") || !strcmp (argv[idx], "--list")) {
      /* lists specified from the commandline */
      if (nlist_parameters == MAX_VARIABLES) {
        pr_append_new_chunk_external (&parse_err, "Maximum number of list variables reached.");
        print_error_and_help (&parse_err);
      }

      if (!argv[idx + 1]) {
        pr_append_new_chunk_external (&parse_err, "No list name specified with -l");
        print_error_and_help (&parse_err);
      }

      /* Count the values of this -l. An argument that does not fit, for
         example the input file, is not part of it; a negative number is a
         value and not an option. */
      list_pos[nlist_parameters] = idx;
      while (argv[idx + 1]) {
        /* At most four values: name, coefficient, mismatches and "sq";
           a further argument is parsed as the next option */
        if (idx - list_pos[nlist_parameters] == 4) break;
        if (argv[idx + 1][0] == '-') {
          if (!argv[idx + 1][1]) break;
            strtod (argv[idx + 1] + 1, &end);
          if (*end != 0) break;
        } else if (idx + 1 != list_pos[nlist_parameters] + 1 && idx + 1 != list_pos[nlist_parameters] + 4) {
          strtod (argv[idx + 1], &end);
          if (*end != 0) break;
        } else if (idx + 1 == list_pos[nlist_parameters] + 4 && strcmp (argv[idx + 1], "sq")) {
          break;
        }
        idx += 1;
      }
      if (idx == list_pos[nlist_parameters]) {
        fprintf(stderr, "%s: No list name specified with -l\n", pr_programme_name);
        exit(P3_EXIT_USAGE);
      }
      list_components[nlist_parameters] = idx - list_pos[nlist_parameters];
      nlist_parameters += 1;
      npos += 1;

    } else if (!strcmp (argv[idx], "-lp") || !strcmp (argv[idx], "--list_prefix")) {
      /* lists specified by the prefix */
      if (!argv[idx + 1] || argv[idx + 1][0] == '-') {
        pr_append_new_chunk_external (&parse_err, "No list prefix specified with -lp");
        print_error_and_help (&parse_err);
      }
      mp.list_prefix = (char *)argv[idx + 1];
      idx += 1;
    } else if (!strcmp (argv[idx], "-lh") || !strcmp (argv[idx], "--kmer_lists_path")) {
      /* kmer lists path */
      if (!argv[idx + 1] || argv[idx + 1][0] == '-') {
         pr_append_new_chunk_external (&parse_err, "No k-mer lists path specified with -lh");
         print_error_and_help (&parse_err);
      }
         kmer_lists_path = (char *)argv[idx + 1];
         idx += 1;
    } else if (!strcmp (argv[idx], "-p") || !strcmp (argv[idx], "--probability_cutoff")) {
      if (!argv[idx + 1]) {
        pr_append_new_chunk_external (&parse_err, "No cutoff value specified with -p");
        print_error_and_help (&parse_err);
      }
      mp.failure_rate = strtod (argv[idx + 1], &end);
      mp.abs_cutoff = 0;
      /* The negated test also rejects NaN */
      if (end == argv[idx + 1] || *end != 0
          || !(mp.failure_rate > 0 && mp.failure_rate <= 1)) {
        pr_append_new_chunk_external (&parse_err, "Invalid cutoff value: ");
        pr_append_external (&parse_err, argv[idx + 1]);
        print_error_and_help (&parse_err);
      }
      idx += 1;

    } else if (!strcmp (argv[idx], "-a") || !strcmp (argv[idx], "--absolute_value_cutoff")) {
      if (!argv[idx + 1]) {
        pr_append_new_chunk_external (&parse_err, "No absolute cutoff value specified with -a");
        print_error_and_help (&parse_err);
      }
      mp.failure_rate = 0.0;
      if (!parse_count (argv[idx + 1], (double) UINT_MAX, &mp.abs_cutoff)
          || mp.abs_cutoff == 0) {
        pr_append_new_chunk_external (&parse_err, "Invalid absolute cutoff value: ");
        pr_append_external (&parse_err, argv[idx + 1]);
        print_error_and_help (&parse_err);
      }
      idx += 1;

    } else if (!strcmp (argv[idx], "-m5") || !strcmp (argv[idx], "--mask_5p")) {
      if (!argv[idx + 1]) {
        pr_append_new_chunk_external (&parse_err, "Number of nucleotides masked in 5' direction not specified with -m5");
        print_error_and_help (&parse_err);
      }
      unsigned int n;
      if (!parse_count (argv[idx + 1], MAX_NUCL_MASKED_5P, &n)) {
        pr_append_new_chunk_external (&parse_err, "Invalid number of nucleotides masked in 5' direction: ");
        pr_append_external (&parse_err, argv[idx + 1]);
        print_error_and_help (&parse_err);
      }
      mp.nucl_masked_in_5p_direction = n;
      idx += 1;

    } else if (!strcmp (argv[idx], "-m3") || !strcmp (argv[idx], "--mask_3p")) {
      if (!argv[idx + 1]) {
        pr_append_new_chunk_external (&parse_err, "Number of nucleotides masked in 3' direction not specified with -m3");
        print_error_and_help (&parse_err);
      }
      unsigned int n;
      if (!parse_count (argv[idx + 1], MAX_NUCL_MASKED, &n)) {
        pr_append_new_chunk_external (&parse_err, "Invalid number of nucleotides masked in 3' direction: ");
        pr_append_external (&parse_err, argv[idx + 1]);
        print_error_and_help (&parse_err);
      }
      mp.nucl_masked_in_3p_direction = n;
      idx += 1;

    } else if (!strcmp (argv[idx], "-c") || !strcmp (argv[idx], "--masking_char")) {
      /* A dash is a valid masking character */
      if (!argv[idx + 1]) {
        pr_append_new_chunk_external (&parse_err, "Character for masking not specified with -c");
        print_error_and_help (&parse_err);
      }
      mp.masking_char = argv[idx + 1][0];
      if (strlen(argv[idx + 1]) > 1 || mp.masking_char < 33 || mp.masking_char > 126) {
        pr_append_new_chunk_external (&parse_err, "Invalid character for masking: ");
        pr_append_external (&parse_err, argv[idx + 1]);
        print_error_and_help (&parse_err);
      }
      idx += 1;

    } else if (!strcmp (argv[idx], "-d") || !strcmp (argv[idx], "--masking_direction")) {
      if (!argv[idx + 1] || argv[idx + 1][0] == '-') {
        pr_append_new_chunk_external (&parse_err, "Masking direction not specified with -d");
        print_error_and_help (&parse_err);
      } else if (!strcmp (argv[idx + 1], "both")) {
        mp.mdir = both_on_same;
      } else if (!strcmp (argv[idx + 1], "fwd")) {
        mp.mdir = fwd;
      } else if (!strcmp (argv[idx + 1], "rev")) {
        mp.mdir = rev;
      } else {
        pr_append_new_chunk_external (&parse_err, "Unknown masking direction: ");
        pr_append_external (&parse_err, argv[idx + 1]);
        print_error_and_help (&parse_err);
      }
      idx += 1;

    } else if (!strcmp (argv[idx], "-s") || !strcmp (argv[idx], "--soft_mask")) {
      mp.do_soft_masking = SOFT_MASKING;

    } else if (!strcmp (argv[idx], "-D")) {
      debug += 1;

    } else {
      pr_append_new_chunk_external (&parse_err, "Unknown parameter: ");
      pr_append_external (&parse_err, argv[idx]);
      print_error_and_help (&parse_err);
    }
  }
  input_seq = create_input_sequence_from_file_name (sequence_file_name, &parse_err);

  if (parse_err.data != NULL) {
    fprintf(stderr, "%s -> parsing commandline: ERROR: %s\n", pr_programme_name, parse_err.data);
    exit(error_exit_status (&parse_err));
  }

  if (lists_file_name) {
    /* if lists are given in a text file */
    mp.fp = read_formula_parameters_from_file (lists_file_name, &nlist_parameters, &pbuilder, &mp.formula_intercept, &parse_err);
    nlists = pbuilder.nfp;
  }

  if (npos != 0) {
    /* if lists are given by commandline arguments (can be added to the ones given in a file) */
    pbuilder.fp_array = mp.fp;

    for (idx = 0; idx < npos; idx++) {
      unsigned int pos = list_pos[idx] + 1;
      char *values[4];
      unsigned int nvalues = list_components[idx];
      char *end;
      memcpy (&values, &argv[pos], nvalues * sizeof(*argv));

      if (nvalues == 1) {
        double ic = strtod (values[0], &end);
        if (end != values[0] && *end == 0 && isfinite (ic)) {
          mp.formula_intercept = ic;
          continue;
        }
      }
      /* Above 1: a value is wrong, not the list file */
      if (add_variable_to_formula_parameters (values, nvalues, &pbuilder, &parse_err) > 1) {
        wrong_value = 1;
      }
    }
    nlists = pbuilder.nfp;
    mp.fp = pbuilder.fp_array;

  } else if (nlists == 0 && !lists_file_name) {
    /* if there are no lists specified use the default formula */
    mp.fp = create_default_formula_parameters (mp.list_prefix, kmer_lists_path, &parse_err);
    mp.formula_intercept = DEFAULT_INTERCEPT;
    nlists = DEFAULT_NLISTS;
    nlist_parameters = DEFAULT_NLIST_PARAMETERS;
  }

  mp.nlists = nlists;

  if (nlists == 0) {
    if (lists_file_name && parse_err.data == NULL) {
      pr_append_new_chunk_external (&parse_err, "No k-mer list in lists file: ");
      pr_append_external (&parse_err, lists_file_name);
    } else {
      pr_append_new_chunk_external (&parse_err, "No k-mer list given");
    }
  }

  /* read_and_mask_sequence() checks this, too, but not as a wrong option */
  if (parse_err.data == NULL) {
    unsigned int longest = 0;
    for (idx = 0; idx < nlists; idx++) {
      if (mp.fp[idx]->oligo_length > longest) {
        longest = mp.fp[idx]->oligo_length;
      }
    }
    if (mp.nucl_masked_in_5p_direction > (int) longest) {
      pr_append_new_chunk_external (&parse_err,
          "Nucleotides masked in 5' direction must not exceed the longest k-mer length");
      wrong_value = 1;
    }
  }

  if (parse_err.data != NULL) {
    fprintf(stderr, "%s -> building formula: ERROR: %s\n", pr_programme_name, parse_err.data);
    delete_input_sequence (input_seq);
    if (wrong_value) {
      exit(P3_EXIT_USAGE);
    }
    exit(error_exit_status (&parse_err));
  }

  /* After an error above, the lists and terms are not all counted */
  if (mp.abs_cutoff > 0 && nlist_parameters != 1) {
    fprintf (stderr, "Error: Absolute value cutoff works with one list and one k-mer frequency parameter only. Currently you are using %u lists and %u parameters.\n", nlists, nlist_parameters);
    print_help(P3_EXIT_USAGE);
  }

  if (debug > 0) print_parameters (&mp);

#ifdef _WIN32
  /* Read and write the sequence unchanged, as on the other platforms:
     in text mode, Windows would write every line end as CRLF and stop
     reading at a Ctrl-Z */
  _setmode (_fileno (stdin), _O_BINARY);
  _setmode (_fileno (stdout), _O_BINARY);
#endif
  read_and_mask_sequence (input_seq, NULL, &mp, &parse_err, debug);

  if (parse_err.data != NULL) {
    fprintf(stderr, "%s -> masking sequence: ERROR: %s\n", pr_programme_name, parse_err.data);
    delete_input_sequence (input_seq);
    delete_formula_parameters (mp.fp, nlists);
    exit(error_exit_status (&parse_err));
  }

  destroy_pr_append_str_data (&parse_err);
  delete_input_sequence (input_seq);
  delete_formula_parameters (mp.fp, nlists);
  free(pbuilder.used_lists);

  if (debug > 0) fprintf (stderr, "Done!\n");
  if (fflush(stdout) == EOF || ferror(stdout)) {
    perror("writing stdout failed");
    exit(P3_EXIT_OUTPUT_ERROR);
  }
  return 0;
}

void
print_parameters (masker_parameters *mp)
{
  unsigned int i;
  fprintf (stderr, "Current masker parameters:\n");
  fprintf (stderr, "    masking_direction = %s\n", mp->mdir == both_on_same ? "both" : (mp->mdir == fwd ? "fwd" : "rev"));
  fprintf (stderr, "    failure_rate = %f\n", mp->failure_rate);
  fprintf (stderr, "    abs_cutoff = %u\n", mp->abs_cutoff);
  fprintf (stderr, "    m5p = %u\n", mp->nucl_masked_in_5p_direction);
  fprintf (stderr, "    m3p = %u\n", mp->nucl_masked_in_3p_direction);
  fprintf (stderr, "    print_sequence = %d\n", mp->print_sequence);
  fprintf (stderr, "    do_soft_masking = %d\n", mp->do_soft_masking);
  fprintf (stderr, "    masking_char = %c\n", mp->masking_char);
  fprintf (stderr, "    nlists = %u\n", mp->nlists);
  fprintf (stderr, "    intercept = %f\n", mp->formula_intercept);
  for (i = 0; i < mp->nlists; i++) {
    fprintf (stderr, "    LIST: %u\n", i);
    formula_parameters *fp = mp->fp[i];
    if (!fp) continue;
    fprintf (stderr, "        name = %s\n", fp->list_file_name);
    fprintf (stderr, "        oligo_length = %u\n", fp->oligo_length);
    fprintf (stderr, "        words_in_list = %llu\n", fp->words_in_list);
    fprintf (stderr, "        mm0 %f mm1 %f mm2 %f mm0_2 %f mm1_2 %f mm2_2 %f\n", fp->mm0, fp->mm1, fp->mm2, fp->mm0_2, fp->mm1_2, fp->mm2_2);
  }
  return;

}

/* Print the parse error to stderr, then the usage text, and exit with
   P3_EXIT_USAGE */
static void
print_error_and_help (const pr_append_str *err)
{
  if (err->data != NULL) {
    fprintf (stderr, "%s -> parsing commandline: ERROR: %s\n", pr_programme_name, err->data);
  }
  print_help(P3_EXIT_USAGE);
}

/* Parse a whole number in [0, max]. Returns 0 for empty, non-numeric,
   fractional, out-of-range and non-finite values. */
static int
parse_count (const char *s, double max, unsigned int *value)
{
  char *end;
  double v = strtod (s, &end);
  if (end == s || *end != 0) {
    return 0;
  }
  /* The negated test also rejects NaN */
  if (!(v >= 0 && v <= max)) {
    return 0;
  }
  if (v != (double) (unsigned int) v) {
    return 0;
  }
  *value = (unsigned int) v;
  return 1;
}

static void
print_help (int exit_value)
{
  /* After an error the usage text goes to stderr; stdout carries the
     masked sequence */
  FILE *out = stdout;
  if (exit_value != P3_EXIT_OK) {
    out = stderr;
  }
  fprintf (out, "Usage: ./primer3_masker [OPTIONS] [INPUTFILE]\n");
  fprintf (out, "Reads FASTA from INPUTFILE, or from stdin if no INPUTFILE is given (needs at least one option).\n");
  fprintf (out, "Options:\n");
  fprintf (out, "    -h, --help                   - print this usage screen and exit\n");
  fprintf (out, "    -v, --version                - print the version and exit\n\n");
  fprintf (out, "    -p, --probability_cutoff     - masking cutoff, greater than 0 and at most 1 (default: 0.1)\n");
  fprintf (out, "    -lh, --kmer_lists_path       - path to the kmer list files (default: ../kmer_lists/)\n");
  fprintf (out, "    -lp, --list_prefix           - prefix of the k-mer lists to use with default model (default: homo_sapiens)\n\n");
  fprintf (out, "    -a, --absolute_value_cutoff  - masking cutoff based on k-mer count; requires a single list name, defined with -l\n");
  fprintf (out, "    -l, --list                   - add a term to the masking formula, may be repeated:\n");
  fprintf (out, "                                   -l LIST [COEFFICIENT [MISMATCHES [sq]]], MISMATCHES 0, 1 or 2,\n");
  fprintf (out, "                                   or -l INTERCEPT for the constant term;\n");
  fprintf (out, "                                   MISMATCHES 2 counts only k-mers whose two mismatches are of\n");
  fprintf (out, "                                   the same kind: A<->C/G<->T, A<->G/C<->T or A<->T/C<->G\n");
  fprintf (out, "    -lf, --lists_file            - file with the formula terms, one -l value list per line\n\n");
  fprintf (out, "    -m5, --mask_5p               - nucleotides to mask in 5' direction (default: 1, at most the longest k-mer length)\n");
  fprintf (out, "    -m3, --mask_3p               - nucleotides to mask in 3' direction (default: 0)\n");
  fprintf (out, "    -c, --masking_char           - character used for masking (default: N)\n");
  fprintf (out, "    -s, --soft_mask              - use soft masking (default: false)\n");
  fprintf (out, "    -d, --masking_direction      - a strand to mask (fwd, rev, both) (default: both)\n");
  fprintf (out, "    -D                           - print the parameters and debug information to stderr; repeat for more\n\n");
  /* With -h the usage text is the output: report a failed write */
  if (exit_value == P3_EXIT_OK
      && (fflush (stdout) == EOF || ferror (stdout))) {
    perror ("fflush(stdout) failed");
    exit (P3_EXIT_OUTPUT_ERROR);
  }
  exit (exit_value);
}

/* Print the version for -v and --version and exit */
static void
print_version (void)
{
  fputs (P3_VERSION_LINE ("primer3_masker"), stdout);
  if (fflush (stdout) == EOF || ferror (stdout)) {
    perror ("fflush(stdout) failed");
    exit (P3_EXIT_OUTPUT_ERROR);
  }
  exit (P3_EXIT_OK);
}
