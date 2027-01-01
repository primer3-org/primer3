/*
Copyright (c) 1996-2027
Whitehead Institute for Biomedical Research, Steve Rozen
(http://purl.com/STEVEROZEN/), Andreas Untergasser and Helen Skaletsky
All rights reserved.

    This file is part of primer3 and the libprimer3 library.

    Primer3 and the libprimer3 library are free software;
    you can redistribute them and/or modify them under the terms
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
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/

#include <ctype.h>
#include <string.h> /* strcmp() */
#include <stdlib.h> /* free() */
#include <getopt.h> /* getopt() */
#include <unistd.h>
#include "libprimer3.h"
#include "format_output.h"
#include "read_boulder.h"
#include "print_boulder.h"

#include "p3_exit_codes.h"
#include "p3_version.h"

/* Some function prototypes */
static void   print_usage(FILE *usage_output);
static void   exit_ok_after_output(void);
static void   out_of_memory_exit(void);
static void   exit_if_print_failed(int error_code);

/* Other global variables. */
static const char *pr_release;
static const char *pr_program_name;

int
main(int argc, char *argv[])
{
  /* Setup the input data structures handlers */
  int format_output = 0;
  int strict_tags = 0;
  int echo_settings = 0;
  int io_version = 4;
  int default_version = 2;
  int dump_args = 0;

  p3_global_settings *pa;
  seq_args *sa;
  /* Defaults: PRIMER_EXPLAIN_FLAG=1, P3_FILE_FLAG=0 */
  read_boulder_record_results record_flags = {1,0};

  pr_append_str p3_settings_path;
  pr_append_str output_path;
  pr_append_str error_path;
  pr_append_str glob_err;
  pr_append_str per_sequence_err;
  pr_append_str settings_warnings;

  /* Some variables needed by getopt */
  int option_letter, option_index = 0;
  struct option long_options[] = {
    {"about", no_argument, 0, 'a'},
    {"help", no_argument, 0, 'h'},
    {"version", no_argument, 0, 'v'},
    {"format_output", no_argument, &format_output, 1},
    {"strict_tags", no_argument, &strict_tags, 1},
    {"p3_settings_file", required_argument, 0, 'p'},
    {"echo_settings_file", no_argument, &echo_settings, 1},
    {"io_version", required_argument, 0, 'i'},
    {"default_version", required_argument, 0, 'd'},
    {"Dump_args", no_argument, 0, 'D'},
    {"2x_compat", no_argument, 0, '2'},
    {"output", required_argument, 0, 'o'},
    {"error", required_argument, 0, 'e'},
    {0, 0, 0, 0}
  };
  int show_about = 0, compat_2x = 0, invalid_flag = 0;
  int show_help = 0, show_version = 0;

  p3_record_state *rec = NULL;
  /* Retval will point to the return value from p3_run_record(). */
  p3retval *retval = NULL;
  int input_found=0;
  int read_status;
  int error_code;

  init_pr_append_str(&glob_err);
  init_pr_append_str(&per_sequence_err);
  init_pr_append_str(&settings_warnings);
  init_pr_append_str(&p3_settings_path);
  init_pr_append_str(&output_path);
  init_pr_append_str(&error_path);

  /* Get the program name for correct error messages */
  pr_release = libprimer3_release();
  pr_program_name = argv[0];

  /* Read in the flags provided with the program call */
  opterr = 0;
  while ((option_letter = getopt_long_only(argc, argv, "", long_options, &option_index)) != -1) {
    switch (option_letter) {
    case 'a':
      show_about = 1;
      break;
    case 'h':
      show_help = 1;
      break;
    case 'v':
      show_version = 1;
      break;
    case 'p':
      /* An empty name, for example from an unset shell variable, would
         silently run with the defaults */
      if (optarg[0] == '\0') {
        fprintf(stderr, "%s: --p3_settings_file needs a file name\n",
                pr_program_name);
        exit(P3_EXIT_USAGE);
      }
      /* A repeated option replaces the earlier value */
      pr_set_empty(&p3_settings_path);
      if (pr_append_external(&p3_settings_path, optarg)) {
        out_of_memory_exit();
      }
      break;
    case 'i': /* io_version */
      /* Only 4 is accepted. The option has no effect and is not in the
         usage list; it is kept so that old scripts still run. */
      if (!strcmp(optarg, "4")) {
        io_version = 4;
      } else {
        io_version = -1;
      }
      break;

    case 'd': /* default_version */
      /* Only 2 is accepted. The option has no effect and is not in the
         usage list; it is kept so that old scripts still run. It does not
         restore the defaults of releases 2.3.5 to 2.6.1, see
         settings_files/primer3_v2_6_1_default_settings.txt. */
      if (!strcmp(optarg, "2")) {
        default_version = 2;
      } else {
        default_version = -1;
      }
      break;

    case 'D':  /* Undocumented flag for testing; causes 
                  values of arguments to be echoed to
                  stdout. */
      dump_args = 1;
      break;
    case '2':
      compat_2x = 1;
      break;
    case 'o':
      pr_set_empty(&output_path);
      if (pr_append_external(&output_path, optarg)) {
        out_of_memory_exit();
      }

      break;
    case 'e':
      pr_set_empty(&error_path);
      if (pr_append_external(&error_path, optarg)) {
        out_of_memory_exit();
      }

      break;
    case '?':
      invalid_flag = 1;
      break;
    }
  }
  /* Open the output and error files specified */

  if (!pr_is_empty(&error_path)) {
    /* A failed freopen() closes stderr, so keep a copy for the message.
       Do not open the file for a test before: with a named pipe the
       second open can wait forever. */
    int stderr_copy = dup(fileno(stderr));
    /* reassign stderr */
    if (freopen(pr_append_str_chars(&error_path), "w", stderr)
        == NULL) {
      FILE *old_stderr = fdopen(stderr_copy, "w");
      if (old_stderr != NULL) {
        fprintf(old_stderr, "Error creating file %s\n",
                pr_append_str_chars(&error_path));
        fclose(old_stderr);
      }
      exit(P3_EXIT_OUTPUT_ERROR);
    }
    close(stderr_copy);
    destroy_pr_append_str_data(&error_path);
  }

  if (!pr_is_empty(&output_path)) {
    /* reassign stdout */
    if (freopen(pr_append_str_chars(&output_path), "w", stdout)
        == NULL) {
      fprintf(stderr, "Error creating file %s\n",
              pr_append_str_chars(&output_path));
      exit(P3_EXIT_OUTPUT_ERROR);
    }
    destroy_pr_append_str_data(&output_path);
  }
  /* We do any printing after redirecting stdout and stderr */
  if ((io_version == -1) || (invalid_flag == 1) || (default_version == -1)) {
    print_usage(stderr);
    exit(P3_EXIT_USAGE);
  }
  if (show_help == 1) {
    print_usage(stdout);
    exit_ok_after_output();
  }
  if (show_version == 1) {
    fputs(P3_VERSION_LINE("primer3_core"), stdout);
    exit_ok_after_output();
  }
  if (show_about == 1) {
    printf("%s\n", pr_release);
    if (fflush(stdout) == EOF || ferror(stdout)) {
      perror("fflush(stdout) failed");
      exit(P3_EXIT_OUTPUT_ERROR);
    }
    exit(P3_EXIT_OK);
  }
  if (compat_2x == 1) {
    printf("PRIMER_ERROR=flag -2x_compat is no longer supported\n=\n");
    fprintf(stderr, "%s: flag -2x_compat is no longer supported\n", pr_program_name);
    exit(P3_EXIT_USAGE);
  }

  /* Check if an input file has been specified on the command line. */
  if (optind < argc) {
    if (optind + 1 != argc) {
      print_usage(stderr);
      exit(P3_EXIT_USAGE);
    }
    if (freopen(argv[optind], "r", stdin) == NULL) {
      fprintf(stderr, "Error opening file %s\n", argv[optind]);
      exit(P3_EXIT_INPUT_ERROR);
    }
  }

  /* Allocate the space for global settings and fill in default parameters */
  pa = p3_create_global_settings();
  if (!pa) {
    out_of_memory_exit();
  }
  pa->dump_args = dump_args ;

  /* Settings files have to be read in just below, and
     the functions need a temporary sa */
  if (!(sa = create_seq_arg())) {
    out_of_memory_exit();
  }

  /* Read data from the settings file until a "=" line occurs.  Assign
     parameter values for primer picking to pa. */
  if (!pr_is_empty(&p3_settings_path)) {
    read_status = read_p3_file(pr_append_str_chars(&p3_settings_path),
                               settings,
                               echo_settings && !format_output,
                               strict_tags,
                               pa, sa, &glob_err,
                               &per_sequence_err, &settings_warnings,
                               &record_flags);
    if (read_status == P3_EXIT_OUT_OF_MEMORY) {
      out_of_memory_exit();
    }
    destroy_pr_append_str_data(&p3_settings_path);
  }
  /* We also need to print out errors here because the loop erases all
     errors at start. If there are fatal errors, write the proper
     message and exit */
  if (glob_err.data != NULL) {
    if (format_output) {
        error_code = format_error(stdout, sa->sequence_name,
                                    glob_err.data);
    } else {
        error_code = print_boulder_error(glob_err.data);
    }
    exit_if_print_failed(error_code);
    fprintf(stderr, "%s: %s\n",
              pr_program_name, glob_err.data);
    destroy_seq_args(sa);
    exit(P3_EXIT_INPUT_ERROR);
  }

  /* Errors in SEQUENCE_... tags do not end the program. A settings file
     cannot cause them, because only its PRIMER_... tags are read. */
  if (!pr_is_empty(&per_sequence_err)) {
    if (format_output) {
        error_code = format_error(stdout, sa->sequence_name,
                                    per_sequence_err.data);
    } else {
        error_code = print_boulder_error(per_sequence_err.data);
    }
    exit_if_print_failed(error_code);
  }

  /* The temporary sa is not needed any more */
  destroy_seq_args(sa);
  sa = NULL;

  /* Read the data from input stream record by record and process it if
   * there are no errors. This is where the work is done. */
  while (1) {
    /* Create and initialize a seq_args data structure. sa (seq_args *) is
     * initialized here because Values are _not_ retained across different
     * input records. */
    if (!(sa = create_seq_arg())) {
      out_of_memory_exit();
    }

    /* Reset all errors handlers */
    pr_set_empty(&glob_err);
    pr_set_empty(&per_sequence_err);

    /* See read_boulder.h for documentation on these functions. */
    rec = p3_begin_record(pa, sa, &glob_err,
                          &per_sequence_err);
    read_status = p3_read_record(stdin, rec, strict_tags, !format_output);
    if (read_status == P3_EXIT_OUT_OF_MEMORY) {
      out_of_memory_exit();
    }
    if (read_status == 0) {
      p3_destroy_record(rec);
      break; /* There were no more boulder records */
    }
    input_found = 1;

    /* Check the record and pick the primers */
    retval = p3_run_record(rec);
    if (NULL == retval) {
      out_of_memory_exit();
    }
    p3_destroy_record(rec);

    /* The warnings from the settings file are printed with the first
       record without an error in its tags, before its own warnings */
    if (!pr_is_empty(&settings_warnings)
        && pr_is_empty(&glob_err)
        && pr_is_empty(&per_sequence_err)) {
      if (format_output) {
        format_warning(stdout, sa->sequence_name, settings_warnings.data);
        destroy_pr_append_str_data(&settings_warnings);
      } else {
        if (pr_append_new_chunk_external(&settings_warnings,
                                         retval->warnings.data)) {
          out_of_memory_exit();
        }
        destroy_pr_append_str_data(&retval->warnings);
        retval->warnings = settings_warnings;
        init_pr_append_str(&settings_warnings);
      }
    }

    /* The report does not say which limits a given oligo violates
       (PRIMER_PICK_ANYWAY=1), so add them to the warnings. print_boulder()
       prints them as PRIMER_..._PROBLEMS. */
    if (pa->pick_anyway && format_output
        /* These two tasks do not use given primers */
        && pa->primer_task != pick_primer_list
        && pa->primer_task != pick_sequencing_primers) {
      if (sa->left_input && (pa->pick_left_primer
                               || pa->primer_task == check_primers)) {
        if (add_must_use_warnings(&retval->warnings,
                                  "Left primer", &retval->left_list.oligo_stats)) {
          out_of_memory_exit();
        }
      }
      if (sa->right_input && (pa->pick_right_primer
                                || pa->primer_task == check_primers)) {
        if (add_must_use_warnings(&retval->warnings,
                                  "Right primer", &retval->right_list.oligo_stats)) {
          out_of_memory_exit();
        }
      }
      if (sa->intl_input
          && (pa->pick_intl_oligo
              || pa->primer_task == check_primers)) {
        if (add_must_use_warnings(&retval->warnings,
                                  "Hybridization probe", &retval->intl_list.oligo_stats)) {
          out_of_memory_exit();
        }
      }
    }

    if (format_output) {
      error_code = print_format_output(stdout, pa,
                                         sa, retval, pr_release,
                                         pa->explain_flag);
    } else {
      /* Use boulder output */
      error_code = print_boulder(pa, sa, retval,
                                   pa->explain_flag);
    }
    exit_if_print_failed(error_code);

    /* A fatal error ends the program */
    if (!pr_is_empty(&retval->glob_err)) {
      int exit_code = p3_get_rv_error_code(retval);
      fprintf(stderr, "%s: %s\n", pr_program_name, retval->glob_err.data);
      destroy_p3retval(retval);
      destroy_seq_args(sa);
      exit(exit_code);
    }
    destroy_p3retval(retval);
    destroy_seq_args(sa);
    sa = NULL;

  }   /* while (1) (processing boulder io records) ...
         End of the primary working loop */

  /* To avoid being distracted when looking for leaks: */
  destroy_thal_structures();

  p3_destroy_global_settings(pa);
  pa = NULL;
  destroy_seq_args(sa);
  destroy_pr_append_str_data(&per_sequence_err);
  destroy_pr_append_str_data(&glob_err);
  destroy_pr_append_str_data(&settings_warnings);
  destroy_dpal_thal_arg_holder();
  free(kmer_lists_path);
  /* If it could not read input, then complain and die */
  if (0 == input_found) {
    print_usage(stderr);
    exit(P3_EXIT_EMPTY_INPUT);
  }
  return 0;
}

/* Out of memory: end with a message, as for every other error */
static void
out_of_memory_exit(void)
{
  fprintf(stderr, "%s: out of memory\n", pr_program_name);
  exit(P3_EXIT_OUT_OF_MEMORY);
}

/* error_code is the return value of a function in print_boulder.c or
   format_output.c */
static void
exit_if_print_failed(int error_code)
{
  if (error_code == P3_EXIT_OUT_OF_MEMORY) {
    out_of_memory_exit();
  }
  if (error_code == P3_EXIT_PROGRAM_ERROR) {
    fprintf(stderr, "%s: Program error in the output\n", pr_program_name);
    exit(P3_EXIT_PROGRAM_ERROR);
  }
  if (error_code != P3_EXIT_OK) {
    perror("fflush(stdout) failed");
    exit(P3_EXIT_OUTPUT_ERROR);
  }
}

/* Print out copyright and a short usage message*/
static void
print_usage(FILE *usage_output)
{
  fprintf(usage_output, "%s", primer3_copyright());

  fprintf(usage_output, "\n\nUSAGE: %s %s %s %s %s %s %s %s %s %s %s\n", pr_program_name,
          "[--format_output]", 
          "[--p3_settings_file=<file_path>]",
          "[--echo_settings_file]",
          "[--strict_tags]", 
          "[--output=<file_path>]", 
          "[--error=<file_path>]",
          "[--about]",
          "[--help]",
          "[--version]",
          "[input_file]");
  fprintf(usage_output, "This is primer3 (%s)\n", pr_release);
  fprintf(usage_output, "Input can also be provided on standard input.\n");
  fprintf(usage_output, "For example:\n");
  fprintf(usage_output, "$ primer3_core < my_input_file\n");
}

/* End the program after the output of --help or --version */
static void
exit_ok_after_output(void)
{
  if (fflush(stdout) == EOF || ferror(stdout)) {
    perror("fflush(stdout) failed");
    exit(P3_EXIT_OUTPUT_ERROR);
  }
  exit(P3_EXIT_OK);
}

