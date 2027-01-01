/*
Copyright (c) 1996-2027
Whitehead Institute for Biomedical Research, Steve Rozen
(http://purl.com/STEVEROZEN/), Andreas Untergasser and Helen Skaletsky.
All rights reserved.

    This file is part of primer3 and the primer3 suite.

    Primer3 and the primer3 suite are free software;
    you can redistribute them and/or modify them under the terms
    of the GNU General Public License as published by the Free
    Software Foundation; either version 2 of the License, or (at
    your option) any later version.

    This software is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this file (file LICENSE in the source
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

#include <errno.h>
#include <limits.h>
#include <stdlib.h>  /* strtod, strtol,... */
#include <ctype.h> /* toupper, isspace */
#include <string.h> /* memset, strlen,  strcmp, ... */
#include <float.h>
#include <math.h> /* isfinite */
#include <sys/stat.h>
#include <sys/types.h>
#include "read_boulder.h"
#include "masker.h"

#include "p3_exit_codes.h"

/* Characters that would lead the list files of P3_FILE_FLAG=1 out of the
   working directory; on Windows, "C:x" is a file on another drive */
#ifdef _WIN32
#define PATH_CHARACTERS "/\\:"
#else
#define PATH_CHARACTERS "/\\"
#endif

/* The Microsoft compiler has stat(), but not this macro */
#ifndef S_ISDIR
#define S_ISDIR(MODE) (((MODE) & S_IFMT) == S_IFDIR)
#endif

char *kmer_lists_path = NULL;

/* What is kept while the tags of one record are set. The values go to
   pa and sa, which belong to the caller; the other members are notes
   that last until the end of the record. */
struct p3_record_state {
  p3_global_settings *pa;             /* PRIMER_... tags */
  seq_args *sa;                       /* SEQUENCE_... tags */
  pr_append_str *glob_err;            /* Errors in PRIMER_... tags */
  pr_append_str *per_sequence_err;    /* Errors in SEQUENCE_... tags */
  pr_append_str own_glob_err;         /* Used if the caller gives none */
  pr_append_str own_per_sequence_err;

  int out_of_memory;                  /* 1 after memory ran out */
  int ended;                          /* 1 after the last tag */

  /* 1 if the tag was read */
  int read_start_codon_seq;           /* SEQUENCE_START_CODON_SEQUENCE */
  int read_min_three_prime_distance;  /* PRIMER_MIN_THREE_PRIME_DISTANCE */
  int read_single_min_three_prime_distance;  /* One of the tags for a single distance */

  /* Values for p3_end_record(); NULL without the tag */
  char *task_name;                    /* PRIMER_TASK */
  char *library_path;                 /* PRIMER_MISPRIMING_LIBRARY */
  char *intl_library_path;            /* PRIMER_INTERNAL_MISHYB_LIBRARY */
};

/* Static functions. */
static int    store_tag(p3_record_state *rec, const char *tag,
                        const char *tag_val);
static int    finish_record(p3_record_state *rec);
static seq_lib **find_library(p3_record_state *rec, const char *tag);
static int    complete_library(p3_record_state *rec, const char *tag,
                               char **library_path, seq_lib **seq_lib);
static int    load_kmer_lists(p3_record_state *rec);
static int    find_kmer_lists(void);
static p3retval *retval_with_error(const char *glob_err_msg,
                                   const char *per_sequence_err_msg);
static int    check_memory(p3_record_state *rec, int return_code);
static size_t length_of_messages(const p3_record_state *rec);
static int    copy_text(char **text_copy, const char *new_text);
static int    read_line_error(pr_append_str *error_text, const char *file_name);
static void   add_bad_line(pr_append_str *error_text, const char *error_msg,
                           const char *input_line);

static void   parse_double(const char *, const char *, double *,
                           pr_append_str *);

static void   parse_int(const char *, const char *, int *, pr_append_str *);

static const char *parse_int_pair(const char *, const char *,
                                  char, int *, int *,
                                  pr_append_str *);

static const char *parse_2_int_pair(const char*, const char*, char,
                                    char, int*, int*, int*, int*,
                                    pr_append_str*); 

static void   parse_interval_list(const char *tag,
                                  const char *tag_val,
                                  interval_array_t2 *interval_list,
                                  pr_append_str *error_text);

static void   parse_2_interval_list(const char *tag,
                                    const char *tag_val,
                                    interval_array_t4 *ok_regs,
                                    pr_append_str *error_text);   

static int    parse_junction_list(const char *, int *, int *, int);

static void   parse_product_size_ranges(const char *, const char *,
                                 p3_global_settings *, pr_append_str *);

static void   parse_unquoted_product_size_ranges(const char *, const char *,
                                      p3_global_settings *, pr_append_str *);

static void   pr_append(pr_append_str *, const char *);
static void   pr_append_new_chunk(pr_append_str *append_str, const char *new_text);

static void   tag_syntax_error(const char *, const char *,  pr_append_str *);
static int    parse_seq_quality(const char *, seq_args *);


/* The macros for store_tag(). Each one compares the tag; if it is the
   right one, the macro stores the value and leaves the function. They use
   the local variables of store_tag(), among them error_text: it decides
   whether a wrong value ends only the record (SEQUENCE_... tags, first part
   of the chain) or the program (PRIMER_... tags, second part). So a new tag
   must stand in the right part. */
#define COMPARE(TAG) (!strcmp(tag, TAG))

/* For a string that is NULL at the start of each record, in sa or rec. If it
   is set already, the tag came twice, which is an error. */
#define COMPARE_AND_MALLOC(TAG,T)                  \
   if (COMPARE(TAG)) {                             \
       if (T) {                                    \
           pr_append_new_chunk(error_text,         \
                               "Duplicate tag: "); \
           pr_append(error_text, TAG);             \
       } else {                                    \
           return copy_text(&(T), tag_val);        \
       }                                           \
       return P3_EXIT_OK;                          \
   }

/* For a string in pa, which can hold the value of an earlier record: the new
   value replaces it. An empty value means that the tag is not set (NULL). */
#define OVERWRITE_COMPARE_AND_MALLOC(TAG,T)          \
   if (COMPARE(TAG)) {                               \
       if (T) {                                      \
         free(T);                                    \
         T = NULL;                                   \
       }                                             \
       if (tag_val_len > 0) {                        \
         return copy_text(&(T), tag_val);            \
       }                                             \
       return P3_EXIT_OK;                            \
   }

#define COMPARE_FLOAT(TAG,T)                      \
   if (COMPARE(TAG)) {                            \
       parse_double(TAG, tag_val, &(T), error_text); \
       return P3_EXIT_OK;                         \
   }

/* For a value that is stored with a function of libprimer3.h */
#define COMPARE_FLOAT_USE_FN(TAG, set_function)        \
   if (COMPARE(TAG)) {                                 \
     parse_double(TAG, tag_val, &double_val, error_text); \
     set_function(pa, double_val);                     \
     return P3_EXIT_OK;                                \
   }

#define COMPARE_INT(TAG,T)                     \
   if (COMPARE(TAG)) {                         \
       parse_int(TAG, tag_val, &(T), error_text); \
       return P3_EXIT_OK;                      \
   }

/* For flags that are only allowed to be 0 or 1. The code compares
   some of them with 1, so other values must not get through. */
#define COMPARE_INT_0_OR_1(TAG,T)                           \
   if (COMPARE(TAG)) {                                      \
       parse_int(TAG, tag_val, &(T), error_text);           \
       if ((T) != 0 && (T) != 1) {                          \
           pr_append_new_chunk(glob_err,                    \
                               "Illegal value for " TAG);   \
       }                                                    \
       return P3_EXIT_OK;                                   \
   }

#define COMPARE_INTERVAL_LIST(TAG, PLACE)                  \
   if (COMPARE(TAG)) {                                     \
       parse_interval_list(TAG, tag_val, PLACE, error_text);  \
       return P3_EXIT_OK;                                  \
   }

#define COMPARE_2_INTERVAL_LIST(TAG, PLACE)                \
   if (COMPARE(TAG)) {                                     \
       parse_2_interval_list(TAG, tag_val, PLACE, error_text); \
       return P3_EXIT_OK;                                  \
   }

/* c-basic-offset in emacs is set to 2 */

/* See read_boulder.h for this function and the next seven */
p3_record_state *
p3_begin_record(p3_global_settings *pa,
                seq_args *sa,
                pr_append_str *glob_err,
                pr_append_str *per_sequence_err)
{
  p3_record_state *rec = (p3_record_state *) malloc(sizeof(*rec));

  if (NULL == rec) {
    return NULL;
  }
  memset(rec, 0, sizeof(*rec));
  rec->pa = pa;
  rec->sa = sa;
  init_pr_append_str(&rec->own_glob_err);
  init_pr_append_str(&rec->own_per_sequence_err);
  if (NULL == glob_err) {
    rec->glob_err = &rec->own_glob_err;
  } else {
    rec->glob_err = glob_err;
  }
  if (NULL == per_sequence_err) {
    rec->per_sequence_err = &rec->own_per_sequence_err;
  } else {
    rec->per_sequence_err = per_sequence_err;
  }

  /* Undo the picking flags that a check_primers record set */
  if (pa->saved_pick_valid) {
    pa->pick_left_primer = pa->saved_pick_left;
    pa->pick_right_primer = pa->saved_pick_right;
    pa->pick_intl_oligo = pa->saved_pick_intl;
    pa->saved_pick_valid = 0;
  }
  return rec;
}

int
p3_set_tag(p3_record_state *rec, const char *tag, const char *tag_val)
{
  size_t old_messages_len;
  int tag_status;

  if (NULL == rec || rec->out_of_memory) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  if (NULL == tag || NULL == tag_val) {
    pr_append_new_chunk(rec->glob_err, "Tag or value missing");
    return check_memory(rec, P3_EXIT_INPUT_ERROR);
  }
  old_messages_len = length_of_messages(rec);
  tag_status = store_tag(rec, tag, tag_val);
  if (length_of_messages(rec) > old_messages_len) {
    tag_status = P3_EXIT_INPUT_ERROR;
  }
  return check_memory(rec, tag_status);
}

int
p3_delete_library(p3_record_state *rec, const char *tag)
{
  seq_lib **seq_lib;

  if (NULL == rec || rec->out_of_memory) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  seq_lib = find_library(rec, tag);
  if (NULL == seq_lib) {
    return check_memory(rec, P3_EXIT_INPUT_ERROR);
  }
  /* Without a path, these two remove the library */
  if (seq_lib == &rec->pa->intl_args.seq_lib) {
    p3_set_gs_primer_internal_oligo_mishyb_library(rec->pa, NULL);
  } else {
    p3_set_gs_primer_mispriming_library(rec->pa, NULL);
  }
  return P3_EXIT_OK;
}

int
p3_init_library(p3_record_state *rec, const char *tag)
{
  seq_lib **seq_lib;
  int error_code = p3_delete_library(rec, tag);

  if (error_code != P3_EXIT_OK) {
    return error_code;
  }
  seq_lib = find_library(rec, tag);
  *seq_lib = create_empty_seq_lib();
  if (NULL == *seq_lib) {
    return check_memory(rec, P3_EXIT_OUT_OF_MEMORY);
  }
  /* The report prints it after "Using mispriming library" */
  return check_memory(rec, copy_text(&(*seq_lib)->library_path,
                                      "given as sequences"));
}

int
p3_add_library_sequence(p3_record_state *rec,
                        const char *tag,
                        const char *library_seq_name,
                        const char *library_seq)
{
  seq_lib **seq_lib;
  const char *library_name = "mispriming library";
  int error_code;

  if (NULL == rec || rec->out_of_memory) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  seq_lib = find_library(rec, tag);
  if (NULL == seq_lib) {
    return check_memory(rec, P3_EXIT_INPUT_ERROR);
  }
  /* A library with reverse complements is complete: it comes from a file
     or an earlier record */
  if (NULL == *seq_lib || NULL != (*seq_lib)->seqs_revcomp) {
    pr_append_new_chunk(rec->glob_err, "p3_init_library() missing for ");
    pr_append(rec->glob_err, tag);
    return check_memory(rec, P3_EXIT_INPUT_ERROR);
  }
  if (NULL == library_seq_name || NULL == library_seq) {
    pr_append_new_chunk(rec->glob_err, "Name or sequence missing in ");
    pr_append(rec->glob_err, tag);
    return check_memory(rec, P3_EXIT_INPUT_ERROR);
  }
  if (seq_lib == &rec->pa->intl_args.seq_lib) {
    library_name = "internal oligo mishyb library";
  }
  error_code = seq_lib_add_seq(*seq_lib, library_seq_name, library_seq, library_name);
  if (error_code == P3_EXIT_INPUT_ERROR) {
    /* "Empty sequence" or "Illegal weight" */
    pr_append_new_chunk(rec->glob_err, (*seq_lib)->error_text.data);
    pr_append(rec->glob_err, " in ");
    pr_append(rec->glob_err, tag);
    pr_append(rec->glob_err, ", entry ");
    pr_append(rec->glob_err, library_seq_name);
    destroy_pr_append_str_data(&(*seq_lib)->error_text);
  }
  return check_memory(rec, error_code);
}

int
p3_end_record(p3_record_state *rec)
{
  int error_code = P3_EXIT_OK;

  if (NULL == rec || rec->out_of_memory) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  if (!rec->ended) {
    rec->ended = 1;
    error_code = finish_record(rec);
  }
  if (error_code == P3_EXIT_OK && length_of_messages(rec) > 0) {
    error_code = P3_EXIT_INPUT_ERROR;
  }
  return check_memory(rec, error_code);
}

p3retval *
p3_run_record(p3_record_state *rec)
{
  const p3_global_settings *pa;
  seq_args *sa;
  p3retval *retval;

  if (p3_end_record(rec) == P3_EXIT_OUT_OF_MEMORY
      || load_kmer_lists(rec) == P3_EXIT_OUT_OF_MEMORY) {
    return NULL;
  }
  pa = rec->pa;
  sa = rec->sa;

  /* With P3_FILE_FLAG=1, SEQUENCE_ID is the base name of the files,
     which must not end up in other directories */
  if (pa->file_flag
      && sa->sequence_name != NULL
      && strpbrk(sa->sequence_name, PATH_CHARACTERS) != NULL) {
    pr_append_new_chunk(rec->per_sequence_err,
                        "SEQUENCE_ID must not contain a path");
    if (check_memory(rec, P3_EXIT_INPUT_ERROR) == P3_EXIT_OUT_OF_MEMORY) {
      return NULL;
    }
  }

  /* After an error in the tags nothing is calculated */
  if (!pr_is_empty(rec->glob_err)) {
    return retval_with_error(rec->glob_err->data, NULL);
  }
  if (!pr_is_empty(rec->per_sequence_err)) {
    return retval_with_error(NULL, rec->per_sequence_err->data);
  }
  if (pa->file_flag
      && (sa->sequence_name == NULL || sa->sequence_name[0] == '\0')) {
    /* We will not have a base name for the files. An empty name is no
       name: the report prints no heading then. */
    free(sa->sequence_name);
    sa->sequence_name = NULL;
    return retval_with_error(NULL,
                             "Need SEQUENCE_ID if P3_FILE_FLAG is not 0");
  }

  /* Pick the primers - the central function */
  retval = choose_primers(pa, sa);
  if (retval == NULL
      || !pa->file_flag
      || p3_get_rv_error_code(retval) != P3_EXIT_OK) {
    return retval;
  }

  /* Create files with left, right, and internal oligos. A file that
     cannot be opened or written is reported in per_sequence_err; an
     error without a message is out of memory. */
  if (p3_print_oligo_lists(retval, sa, pa, &retval->per_sequence_err,
                           sa->sequence_name)
      && pr_is_empty(&retval->per_sequence_err)) {
    destroy_p3retval(retval);
    return NULL;
  }
  return retval;
}

void
p3_destroy_record(p3_record_state *rec)
{
  if (NULL == rec) {
    return;
  }
  destroy_pr_append_str_data(&rec->own_glob_err);
  destroy_pr_append_str_data(&rec->own_per_sequence_err);
  free(rec->task_name);
  free(rec->library_path);
  free(rec->intl_library_path);
  free(rec);
}

/* The work of p3_set_tag(): store the value (tag_val) of one tag. Returns
   P3_EXIT_OK, also if the value is wrong and there is a new message,
   P3_UNKNOWN_TAG or P3_EXIT_OUT_OF_MEMORY. */
static int
store_tag(p3_record_state *rec, const char *tag, const char *tag_val)
{
  p3_global_settings *pa = rec->pa;
  seq_args *sa = rec->sa;
  pr_append_str *glob_err = rec->glob_err;
  pr_append_str *per_sequence_err = rec->per_sequence_err;
  int tag_val_len = strlen(tag_val);
  const char *rest;
  pr_append_str *error_text;
  int int_val;
  int num_vals;  /* in a list; 0 or -1 after an error */
  int min_three_prime_distance;           /* holder for the value of this tag */
  double double_val;

  /* Process "Sequence" (i.e. Per-Record) Arguments". */
  error_text = per_sequence_err;
          
  if (COMPARE("SEQUENCE_TEMPLATE")) {
    if (sa->sequence) {
      pr_append_new_chunk(error_text, "Duplicate tag: ");
      pr_append(error_text, "SEQUENCE_TEMPLATE"); 
    } else {
      if (p3_set_sa_sequence(sa, tag_val)) {
        return P3_EXIT_OUT_OF_MEMORY;
      }
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("SEQUENCE_QUALITY")) {
    num_vals = parse_seq_quality(tag_val, sa);
    if (num_vals == -1) {
      return P3_EXIT_OUT_OF_MEMORY;
    }
    sa->num_quality_vals = num_vals;
    if (num_vals == 0
        && tag_val[strspn(tag_val, " \t")] != '\0') {
      /* No values, but the tag is not empty */
      pr_append_new_chunk(error_text,
                          "Error in sequence quality data");
    }
    return P3_EXIT_OK;
  }
  COMPARE_AND_MALLOC("SEQUENCE_ID", sa->sequence_name);
  COMPARE_AND_MALLOC("SEQUENCE_PRIMER", sa->left_input);
  COMPARE_AND_MALLOC("SEQUENCE_PRIMER_REVCOMP", sa->right_input);
  COMPARE_AND_MALLOC("SEQUENCE_INTERNAL_OLIGO", sa->intl_input);
  COMPARE_AND_MALLOC("SEQUENCE_OVERHANG_LEFT", sa->overhang_left);
  COMPARE_AND_MALLOC("SEQUENCE_OVERHANG_RIGHT", sa->overhang_right);
  COMPARE_2_INTERVAL_LIST("SEQUENCE_PRIMER_PAIR_OK_REGION_LIST", &sa->ok_regs);
  COMPARE_INTERVAL_LIST("SEQUENCE_TARGET", &sa->targets);
  COMPARE_INTERVAL_LIST("SEQUENCE_EXCLUDED_REGION", &sa->excluded_regs);
  COMPARE_INTERVAL_LIST("SEQUENCE_INTERNAL_EXCLUDED_REGION",
                          &sa->intl_excluded_regs);
  if (COMPARE("SEQUENCE_OVERLAP_JUNCTION_LIST")) {
    num_vals = parse_junction_list(tag_val, sa->primer_overlap_junctions,
                                &sa->num_primer_overlap_junctions,
                                PR_MAX_INTERVAL_ARRAY);
    if (num_vals == -1) {
      pr_append_new_chunk(error_text,
                          "Too many elements for tag SEQUENCE_OVERLAP_JUNCTION_LIST");
    } else if (num_vals == 0
               && tag_val[strspn(tag_val, " \t")] != '\0') {
      /* No values, but the tag is not empty */
      pr_append_new_chunk(error_text,
                          "Error in SEQUENCE_OVERLAP_JUNCTION_LIST");
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("SEQUENCE_INTERNAL_OVERLAP_JUNCTION_LIST")) {
    num_vals = parse_junction_list(tag_val, sa->intl_overlap_junctions,
                                &sa->num_intl_overlap_junctions,
                                PR_MAX_INTERVAL_ARRAY);
    if (num_vals == -1) {
      pr_append_new_chunk(error_text,
                          "Too many elements for tag SEQUENCE_INTERNAL_OVERLAP_JUNCTION_LIST");
    } else if (num_vals == 0
               && tag_val[strspn(tag_val, " \t")] != '\0') {
      /* No values, but the tag is not empty */
      pr_append_new_chunk(error_text,
                          "Error in SEQUENCE_INTERNAL_OVERLAP_JUNCTION_LIST");
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("SEQUENCE_INCLUDED_REGION")) {
    rest = parse_int_pair("SEQUENCE_INCLUDED_REGION", tag_val, ',',
                       &sa->incl_start, &sa->incl_length, error_text);
    if (NULL == rest) { /* An error; the message is already
                         * in error_text.  */
      return P3_EXIT_OK;
    }
    /* A length of -1 would mean "no included region" */
    if (sa->incl_length < 0) {
      pr_append_new_chunk(error_text,
                          "Illegal value for SEQUENCE_INCLUDED_REGION");
      sa->incl_length = -1;
      return P3_EXIT_OK;
    }
    while (' ' == *rest || '\t' == *rest) rest++;
    if (*rest != '\n' && *rest != '\0')
        tag_syntax_error("SEQUENCE_INCLUDED_REGION", tag_val,
                         error_text);
    return P3_EXIT_OK;
  }
  COMPARE_INT("SEQUENCE_START_CODON_POSITION", sa->start_codon_pos);
  if (COMPARE("SEQUENCE_START_CODON_SEQUENCE")) {
    if (rec->read_start_codon_seq) {
       pr_append_new_chunk(error_text, "Duplicate tag: SEQUENCE_START_CODON_SEQUENCE");
    } else {
       rec->read_start_codon_seq = 1;
       if (tag_val_len == 3) {
         sa->start_codon_seq[0] = (char) toupper((unsigned char) tag_val[0]);
         sa->start_codon_seq[1] = (char) toupper((unsigned char) tag_val[1]);
         sa->start_codon_seq[2] = (char) toupper((unsigned char) tag_val[2]);
       } else {
         /* No codon: _pr_data_control() reports it if the record has a start
            codon position */
         sa->start_codon_seq[0] = 'X';
       }
    }
    return P3_EXIT_OK;
   }
  COMPARE_INT("SEQUENCE_FORCE_LEFT_START", sa->force_left_start);
  COMPARE_INT("SEQUENCE_FORCE_LEFT_END", sa->force_left_end);
  COMPARE_INT("SEQUENCE_FORCE_RIGHT_START", sa->force_right_start);
  COMPARE_INT("SEQUENCE_FORCE_RIGHT_END", sa->force_right_end);
  if (COMPARE("SEQUENCE_FIRST_BASE_INDEX")) {
    int_val = 0;  /* a valid value, so a syntax error gives no second error */
    parse_int("SEQUENCE_FIRST_BASE_INDEX", tag_val, &int_val, error_text);
    /* PR_NULL_FORCE_POSITION marks an unset forced position, so it
       must not be a valid position */
    if (int_val <= PR_NULL_FORCE_POSITION) {
      pr_append_new_chunk(error_text, "Value too small at tag SEQUENCE_FIRST_BASE_INDEX");
    } else if (int_val > PR_MAX_FIRST_BASE_INDEX) {
      pr_append_new_chunk(error_text, "Value too large at tag SEQUENCE_FIRST_BASE_INDEX");
    } else {
      sa->first_base_index = int_val;
    }
    return P3_EXIT_OK;
  }
  /* Process "Global" Arguments (those that persist between boulder
   * records). */
  error_text = glob_err;  /* These errors are considered fatal. */
  if (COMPARE("PRIMER_PRODUCT_SIZE_RANGE")) {
    parse_product_size_ranges("PRIMER_PRODUCT_SIZE_RANGE", tag_val, pa,
                       error_text);
    return P3_EXIT_OK;
  }
  COMPARE_INT("PRIMER_OPT_SIZE", pa->primer_args.opt_size);
  COMPARE_INT("PRIMER_MIN_SIZE", pa->primer_args.min_size);
  COMPARE_INT("PRIMER_MAX_SIZE", pa->primer_args.max_size);
  COMPARE_INT("PRIMER_MAX_POLY_X", pa->primer_args.max_poly_x);
  COMPARE_FLOAT("PRIMER_OPT_TM", pa->primer_args.opt_tm);
  COMPARE_FLOAT("PRIMER_OPT_GC_PERCENT", pa->primer_args.opt_gc_content);
  COMPARE_FLOAT("PRIMER_MIN_TM", pa->primer_args.min_tm);
  COMPARE_FLOAT("PRIMER_MAX_TM", pa->primer_args.max_tm);
  COMPARE_FLOAT("PRIMER_OPT_BOUND", pa->primer_args.opt_bound);
  COMPARE_FLOAT("PRIMER_MIN_BOUND", pa->primer_args.min_bound);
  COMPARE_FLOAT("PRIMER_MAX_BOUND", pa->primer_args.max_bound);
  COMPARE_FLOAT("PRIMER_PAIR_MAX_DIFF_TM", pa->pair_max_diff_tm);
  if (COMPARE("PRIMER_TM_FORMULA")) {
      int_val = -1;  /* stays invalid if the number does not fit */
      parse_int("PRIMER_TM_FORMULA", tag_val, &int_val, error_text);
      if (int_val < (int) breslauer_1986 || int_val > (int) santalucia_2004) {
        pr_append_new_chunk(glob_err, "Illegal value for PRIMER_TM_FORMULA");
      } else {
        pa->tm_method = (tm_method_type) int_val;        /* added by T.Koressaar */
      }
      return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_SALT_CORRECTIONS")) {
    int_val = -1;  /* stays invalid if the number does not fit */
    parse_int("PRIMER_SALT_CORRECTIONS", tag_val, &int_val, error_text);
    if (int_val < (int) schildkraut || int_val > (int) owczarzy) {
      pr_append_new_chunk(glob_err, "Illegal value for PRIMER_SALT_CORRECTIONS");
    } else {
      pa->salt_corrections = (salt_correction_type) int_val; /* added by T.Koressaar */
    }
    return P3_EXIT_OK;
  }
  COMPARE_FLOAT("PRIMER_ANNEALING_TEMP", pa->annealing_temp);
  COMPARE_FLOAT("PRIMER_MIN_GC", pa->primer_args.min_gc_content);
  COMPARE_FLOAT("PRIMER_MAX_GC", pa->primer_args.max_gc_content);
  COMPARE_FLOAT("PRIMER_SALT_MONOVALENT", pa->primer_args.salt_conc);
  COMPARE_FLOAT("PRIMER_SALT_DIVALENT", pa->primer_args.divalent_conc);
  COMPARE_FLOAT("PRIMER_DNTP_CONC", pa->primer_args.dntp_conc);
  COMPARE_FLOAT("PRIMER_DNA_CONC", pa->primer_args.dna_conc);
  COMPARE_FLOAT("PRIMER_DMSO_CONC", pa->primer_args.dmso_conc);
  COMPARE_FLOAT("PRIMER_DMSO_FACTOR", pa->primer_args.dmso_fact);
  COMPARE_FLOAT("PRIMER_FORMAMIDE_CONC", pa->primer_args.formamide_conc);
  COMPARE_INT("PRIMER_MAX_NS_ACCEPTED", pa->primer_args.max_num_ns);
  if (COMPARE("PRIMER_PRODUCT_OPT_SIZE")) {
    /* An empty value means that the tag is not set, as without it */
    if (tag_val_len == 0) {
      pa->product_opt_size = PR_OPT_NOT_SET;
      return P3_EXIT_OK;
    }
    /* 0 and negative values mean that there is no optimum; the
       product size weights are then ignored. */
    parse_int("PRIMER_PRODUCT_OPT_SIZE", tag_val, &pa->product_opt_size, error_text);
    if (pa->product_opt_size > PR_MAX_PRODUCT_SIZE) {
      pr_append_new_chunk(glob_err, "Value too large at tag PRIMER_PRODUCT_OPT_SIZE (maximum "
                          MACRO_VAL_AS_STRING(PR_MAX_PRODUCT_SIZE) ")");
    }
    return P3_EXIT_OK;
  }
  COMPARE_FLOAT("PRIMER_MAX_SELF_ANY", pa->primer_args.max_self_any);

  COMPARE_FLOAT_USE_FN("PRIMER_MAX_SELF_END", p3_set_gs_primer_self_end)

  COMPARE_FLOAT("PRIMER_MAX_SELF_ANY_TH", pa->primer_args.max_self_any_th);
  COMPARE_FLOAT("PRIMER_MAX_SELF_END_TH", pa->primer_args.max_self_end_th);
  COMPARE_FLOAT("PRIMER_MAX_HAIRPIN_TH", pa->primer_args.max_hairpin_th);   
  COMPARE_FLOAT("PRIMER_PAIR_MAX_COMPL_ANY", pa->pair_max_compl_any);
  COMPARE_FLOAT("PRIMER_PAIR_MAX_COMPL_END", pa->pair_max_compl_end);
  COMPARE_FLOAT("PRIMER_PAIR_MAX_COMPL_ANY_TH", pa->pair_max_compl_any_th);
  COMPARE_FLOAT("PRIMER_PAIR_MAX_COMPL_END_TH", pa->pair_max_compl_end_th);
  COMPARE_INT_0_OR_1("P3_FILE_FLAG", pa->file_flag);
  COMPARE_INT_0_OR_1("PRIMER_PICK_ANYWAY", pa->pick_anyway);
  COMPARE_INT("PRIMER_GC_CLAMP", pa->gc_clamp);
  COMPARE_INT("PRIMER_MAX_END_GC", pa->max_end_gc);
  COMPARE_INT("PRIMER_EXPLAIN_FLAG", pa->explain_flag);
  COMPARE_INT_0_OR_1("PRIMER_LIBERAL_BASE", pa->liberal_base);
  if (COMPARE("PRIMER_FIRST_BASE_INDEX")) {
    parse_int("PRIMER_FIRST_BASE_INDEX", tag_val, &pa->first_base_index, error_text);
    /* PR_NULL_FORCE_POSITION marks an unset forced position, so it
       must not be a valid position */
    if (pa->first_base_index <= PR_NULL_FORCE_POSITION) {
      pr_append_new_chunk(glob_err, "Value too small at tag PRIMER_FIRST_BASE_INDEX");
    } else if (pa->first_base_index > PR_MAX_FIRST_BASE_INDEX) {
      pr_append_new_chunk(glob_err, "Value too large at tag PRIMER_FIRST_BASE_INDEX");
    }
    return P3_EXIT_OK;
  }
  COMPARE_INT("PRIMER_NUM_RETURN", pa->num_return);
  COMPARE_INT("PRIMER_MIN_QUALITY", pa->primer_args.min_seq_quality);
  COMPARE_INT("PRIMER_MIN_END_QUALITY", pa->primer_args.min_seq_end_quality);
  if (COMPARE("PRIMER_MIN_THREE_PRIME_DISTANCE")) {
    parse_int("PRIMER_MIN_THREE_PRIME_DISTANCE", tag_val, &(min_three_prime_distance), error_text);
    /* check if specific tag also specified - error in this case */
    if (rec->read_single_min_three_prime_distance == 1) {
      pr_append_new_chunk(glob_err,
                          "Both PRIMER_MIN_THREE_PRIME_DISTANCE and PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE, "
                          "PRIMER_INTERNAL_MIN_THREE_PRIME_DISTANCE or PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE specified");
    } else {
      rec->read_min_three_prime_distance = 1;
      /* This tag has no setting of its own */
      pa->min_left_three_prime_distance = min_three_prime_distance;
      pa->min_intl_three_prime_distance = min_three_prime_distance;
      pa->min_right_three_prime_distance = min_three_prime_distance;
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE")) {
    parse_int("PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE", tag_val, &(pa->min_left_three_prime_distance), error_text);
    /* check if global tag also specified - error in this case */
    if (rec->read_min_three_prime_distance == 1) {
      pr_append_new_chunk(glob_err,
                          "Both PRIMER_MIN_THREE_PRIME_DISTANCE and PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE specified");
    } else {
      rec->read_single_min_three_prime_distance = 1;
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_INTERNAL_MIN_THREE_PRIME_DISTANCE")) {
    parse_int("PRIMER_INTERNAL_MIN_THREE_PRIME_DISTANCE", tag_val, &(pa->min_intl_three_prime_distance), error_text);
    /* check if global tag also specified - error in this case */
    if (rec->read_min_three_prime_distance == 1) {
      pr_append_new_chunk(glob_err,
                          "Both PRIMER_MIN_THREE_PRIME_DISTANCE and PRIMER_INTERNAL_MIN_THREE_PRIME_DISTANCE specified");
    } else {
      rec->read_single_min_three_prime_distance = 1;
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE")) {
    parse_int("PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE", tag_val, &(pa->min_right_three_prime_distance), error_text);
    /* check if global tag also specified - error in this case */
    if (rec->read_min_three_prime_distance == 1) {
      pr_append_new_chunk(glob_err,
                          "Both PRIMER_MIN_THREE_PRIME_DISTANCE and PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE specified");
    } else {
      rec->read_single_min_three_prime_distance = 1;
    }
    return P3_EXIT_OK;
  }
  COMPARE_INT("PRIMER_QUALITY_RANGE_MIN", pa->quality_range_min);
  COMPARE_INT("PRIMER_QUALITY_RANGE_MAX", pa->quality_range_max);
  COMPARE_FLOAT("PRIMER_PRODUCT_MAX_TM", pa->product_max_tm);
  COMPARE_FLOAT("PRIMER_PRODUCT_MIN_TM", pa->product_min_tm);
  COMPARE_FLOAT("PRIMER_PRODUCT_OPT_TM", pa->product_opt_tm);
  COMPARE_INT("PRIMER_SEQUENCING_LEAD", pa->sequencing.lead);
  COMPARE_INT("PRIMER_SEQUENCING_SPACING", pa->sequencing.spacing);
  COMPARE_INT("PRIMER_SEQUENCING_INTERVAL", pa->sequencing.interval);
  COMPARE_INT("PRIMER_SEQUENCING_ACCURACY", pa->sequencing.accuracy);
  if (COMPARE("PRIMER_MIN_5_PRIME_OVERLAP_OF_JUNCTION")) {
    parse_int("PRIMER_MIN_5_PRIME_OVERLAP_OF_JUNCTION", tag_val,
              &pa->primer_args.min_5_prime_overlap_of_junction, error_text);
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_MIN_3_PRIME_OVERLAP_OF_JUNCTION")) {
    parse_int("PRIMER_MIN_3_PRIME_OVERLAP_OF_JUNCTION", tag_val,
              &pa->primer_args.min_3_prime_overlap_of_junction, error_text);
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_INTERNAL_MIN_5_PRIME_OVERLAP_OF_JUNCTION")) {
    parse_int("PRIMER_INTERNAL_MIN_5_PRIME_OVERLAP_OF_JUNCTION", tag_val,
              &pa->intl_args.min_5_prime_overlap_of_junction, error_text);
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_INTERNAL_MIN_3_PRIME_OVERLAP_OF_JUNCTION")) {
    parse_int("PRIMER_INTERNAL_MIN_3_PRIME_OVERLAP_OF_JUNCTION", tag_val,
              &pa->intl_args.min_3_prime_overlap_of_junction, error_text);
    return P3_EXIT_OK;
  }
  COMPARE_AND_MALLOC("PRIMER_TASK", rec->task_name);
  COMPARE_INT_0_OR_1("PRIMER_PICK_RIGHT_PRIMER", pa->pick_right_primer);
  COMPARE_INT_0_OR_1("PRIMER_PICK_INTERNAL_OLIGO", pa->pick_intl_oligo);
  COMPARE_INT_0_OR_1("PRIMER_PICK_LEFT_PRIMER", pa->pick_left_primer);

  COMPARE_INT_0_OR_1("PRIMER_INTERNAL_REV_COMP_G_RICH",
                     pa->revcomp_intl_g_rich);
  COMPARE_INT_0_OR_1("PRIMER_INTERNAL_NO_5_PRIME_G", pa->no_intl_5_prime_g);

  COMPARE_INT("PRIMER_INTERNAL_OPT_SIZE", pa->intl_args.opt_size);
  COMPARE_INT("PRIMER_INTERNAL_MAX_SIZE", pa->intl_args.max_size);
  COMPARE_INT("PRIMER_INTERNAL_MIN_SIZE", pa->intl_args.min_size);
  COMPARE_INT("PRIMER_INTERNAL_MAX_POLY_X", pa->intl_args.max_poly_x);
  COMPARE_FLOAT("PRIMER_INTERNAL_OPT_TM", pa->intl_args.opt_tm);
  COMPARE_FLOAT("PRIMER_INTERNAL_OPT_GC_PERCENT",
                pa->intl_args.opt_gc_content);
  COMPARE_FLOAT("PRIMER_INTERNAL_MAX_TM", pa->intl_args.max_tm);
  COMPARE_FLOAT("PRIMER_INTERNAL_MIN_TM", pa->intl_args.min_tm);
  COMPARE_FLOAT("PRIMER_INTERNAL_OPT_BOUND", pa->intl_args.opt_bound);
  COMPARE_FLOAT("PRIMER_INTERNAL_MAX_BOUND", pa->intl_args.max_bound);
  COMPARE_FLOAT("PRIMER_INTERNAL_MIN_BOUND", pa->intl_args.min_bound);
  COMPARE_FLOAT("PRIMER_INTERNAL_MIN_GC", pa->intl_args.min_gc_content);
  COMPARE_FLOAT("PRIMER_INTERNAL_MAX_GC", pa->intl_args.max_gc_content);
  COMPARE_FLOAT("PRIMER_INTERNAL_SALT_MONOVALENT",
                    pa->intl_args.salt_conc);
  COMPARE_FLOAT("PRIMER_INTERNAL_SALT_DIVALENT",
                pa->intl_args.divalent_conc);
  COMPARE_FLOAT("PRIMER_INTERNAL_DNTP_CONC",
                pa->intl_args.dntp_conc);
  COMPARE_FLOAT("PRIMER_INTERNAL_DNA_CONC", pa->intl_args.dna_conc);
  COMPARE_FLOAT("PRIMER_INTERNAL_DMSO_CONC", pa->intl_args.dmso_conc);
  COMPARE_FLOAT("PRIMER_INTERNAL_DMSO_FACTOR", pa->intl_args.dmso_fact);
  COMPARE_FLOAT("PRIMER_INTERNAL_FORMAMIDE_CONC", pa->intl_args.formamide_conc);
  COMPARE_INT("PRIMER_INTERNAL_MAX_NS_ACCEPTED", pa->intl_args.max_num_ns);
  COMPARE_INT("PRIMER_INTERNAL_MIN_QUALITY", pa->intl_args.min_seq_quality);
  COMPARE_FLOAT("PRIMER_INTERNAL_MAX_SELF_ANY",
                pa->intl_args.max_self_any);

  COMPARE_FLOAT_USE_FN("PRIMER_INTERNAL_MAX_SELF_END",
                       p3_set_gs_primer_internal_oligo_self_end);

  COMPARE_FLOAT("PRIMER_INTERNAL_MAX_SELF_ANY_TH",
                       pa->intl_args.max_self_any_th);
  COMPARE_FLOAT("PRIMER_INTERNAL_MAX_SELF_END_TH",
                             pa->intl_args.max_self_end_th);
  COMPARE_FLOAT("PRIMER_INTERNAL_MAX_HAIRPIN_TH",
                           pa->intl_args.max_hairpin_th);
  COMPARE_FLOAT("PRIMER_MAX_LIBRARY_MISPRIMING",
                pa->primer_args.max_repeat_sim);
  COMPARE_FLOAT("PRIMER_INTERNAL_MAX_LIBRARY_MISHYB",
                pa->intl_args.max_repeat_sim);
  COMPARE_FLOAT("PRIMER_PAIR_MAX_LIBRARY_MISPRIMING",
                pa->pair_max_repeat_sim);
  /* Mispriming / mishybing in the template. */
  COMPARE_FLOAT("PRIMER_MAX_TEMPLATE_MISPRIMING",
                pa->primer_args.max_template_mispriming);
  COMPARE_FLOAT("PRIMER_MAX_TEMPLATE_MISPRIMING_TH",
                      pa->primer_args.max_template_mispriming_th);
  COMPARE_FLOAT("PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING",
                pa->pair_max_template_mispriming);
  COMPARE_FLOAT("PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING_TH",
                pa->pair_max_template_mispriming_th);
   /* Control interpretation of ambiguity codes in mispriming
      and mishyb libraries. */
  COMPARE_INT_0_OR_1("PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS",
                     pa->lib_ambiguity_codes_consensus);
  COMPARE_FLOAT("PRIMER_INSIDE_PENALTY", pa->inside_penalty);
  COMPARE_FLOAT("PRIMER_OUTSIDE_PENALTY", pa->outside_penalty);
  if (COMPARE("PRIMER_MISPRIMING_LIBRARY")) {
    if (rec->library_path != NULL) {
      pr_append_new_chunk(glob_err,
                          "Duplicate PRIMER_MISPRIMING_LIBRARY tag");
      free(rec->library_path);
      rec->library_path = NULL;
    } else {
      return copy_text(&rec->library_path, tag_val);
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_INTERNAL_MISHYB_LIBRARY")) {
    if (rec->intl_library_path != NULL) {
      pr_append_new_chunk(glob_err,
                          "Duplicate PRIMER_INTERNAL_MISHYB_LIBRARY tag");
      free(rec->intl_library_path);
      rec->intl_library_path = NULL;
    } else {
      return copy_text(&rec->intl_library_path, tag_val);
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("P3_COMMENT")) {
    return P3_EXIT_OK;
  }
  COMPARE_FLOAT("PRIMER_MAX_END_STABILITY", pa->max_end_stability);
  COMPARE_INT_0_OR_1("PRIMER_LOWERCASE_MASKING", pa->lowercase_masking);

  /* added by T. Koressaar */
  if (COMPARE("PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT")) {
    parse_int("PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT", tag_val, &pa->thermodynamic_oligo_alignment, error_text);
    if (pa->thermodynamic_oligo_alignment != 0 && pa->thermodynamic_oligo_alignment != 1)
      pr_append_new_chunk(glob_err, "Illegal value for PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT");
    return P3_EXIT_OK;
  }
  COMPARE_INT_0_OR_1("PRIMER_THERMODYNAMIC_TEMPLATE_ALIGNMENT", pa->thermodynamic_template_alignment);
  if (COMPARE("PRIMER_THERMODYNAMIC_PARAMETERS_PATH")) {
    /* An empty value means the built-in tables: they replace the
       tables loaded by an earlier record or the settings file */
    if (tag_val_len == 0) {
      thal_free_parameters(&pa->thal_parameters);
      thal_restore_default_values();
      return P3_EXIT_OK;
    }
    thal_results thal_res;
    errno = 0;
    if (thal_load_parameters(tag_val, &pa->thal_parameters, &thal_res) == -1
        || get_thermodynamic_values(&pa->thal_parameters, &thal_res)) {
      if (errno == ENOMEM) {
        return P3_EXIT_OUT_OF_MEMORY;
      }
      pr_append_new_chunk(glob_err, thal_res.msg);
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_MASK_KMERLIST_PATH")) {
    /* An empty value means the default directories: before the next
       masking they are searched again and the lists loaded again */
    if (tag_val_len == 0) {
      if (kmer_lists_path != NULL) {
        free(kmer_lists_path);
        kmer_lists_path = NULL;
        pa->reload_kmer_lists = 1;
      }
      return P3_EXIT_OK;
    }
    /* A changed path replaces the old one (or the default directory)
       and the lists are loaded again */
    if (kmer_lists_path == NULL || strcmp(kmer_lists_path, tag_val)) {
      free(kmer_lists_path);
      pa->reload_kmer_lists = 1;
      return copy_text(&kmer_lists_path, tag_val);
    }
    return P3_EXIT_OK;
  }
  /* added by A. Untergasser */
  COMPARE_INT_0_OR_1("PRIMER_SECONDARY_STRUCTURE_ALIGNMENT",
                     pa->show_secondary_structure_alignment);
  OVERWRITE_COMPARE_AND_MALLOC("PRIMER_MUST_MATCH_FIVE_PRIME", pa->primer_args.must_match_five_prime);
  OVERWRITE_COMPARE_AND_MALLOC("PRIMER_MUST_MATCH_THREE_PRIME", pa->primer_args.must_match_three_prime);
  OVERWRITE_COMPARE_AND_MALLOC("PRIMER_INTERNAL_MUST_MATCH_FIVE_PRIME", pa->intl_args.must_match_five_prime);
  OVERWRITE_COMPARE_AND_MALLOC("PRIMER_INTERNAL_MUST_MATCH_THREE_PRIME", pa->intl_args.must_match_three_prime);
  /* weights for objective functions  */
  COMPARE_FLOAT("PRIMER_WT_TM_GT", pa->primer_args.weights.tm_gt);
  COMPARE_FLOAT("PRIMER_WT_TM_LT", pa->primer_args.weights.tm_lt);
  COMPARE_FLOAT("PRIMER_WT_BOUND_GT", pa->primer_args.weights.bound_gt);
  COMPARE_FLOAT("PRIMER_WT_BOUND_LT", pa->primer_args.weights.bound_lt);
  COMPARE_FLOAT("PRIMER_WT_GC_PERCENT_GT", pa->primer_args.weights.gc_content_gt);
  COMPARE_FLOAT("PRIMER_WT_GC_PERCENT_LT", pa->primer_args.weights.gc_content_lt);
  COMPARE_FLOAT("PRIMER_WT_SIZE_LT", pa->primer_args.weights.length_lt);
  COMPARE_FLOAT("PRIMER_WT_SIZE_GT", pa->primer_args.weights.length_gt);
  COMPARE_FLOAT("PRIMER_WT_SELF_ANY", pa->primer_args.weights.self_any);
  COMPARE_FLOAT("PRIMER_WT_SELF_END", pa->primer_args.weights.self_end);
  COMPARE_FLOAT("PRIMER_WT_SELF_ANY_TH", pa->primer_args.weights.self_any_th);
  COMPARE_FLOAT("PRIMER_WT_SELF_END_TH", pa->primer_args.weights.self_end_th);
  COMPARE_FLOAT("PRIMER_WT_HAIRPIN_TH", pa->primer_args.weights.hairpin_th);
  COMPARE_FLOAT("PRIMER_WT_NUM_NS", pa->primer_args.weights.num_ns);
  COMPARE_FLOAT("PRIMER_WT_LIBRARY_MISPRIMING", pa->primer_args.weights.repeat_sim);
  COMPARE_FLOAT("PRIMER_WT_SEQ_QUAL", pa->primer_args.weights.seq_quality);
  COMPARE_FLOAT("PRIMER_WT_END_QUAL", pa->primer_args.weights.seq_end_quality);
  COMPARE_FLOAT("PRIMER_WT_POS_PENALTY", pa->primer_args.weights.position_penalty);
  COMPARE_FLOAT("PRIMER_WT_END_STABILITY",
                pa->primer_args.weights.end_stability);
  COMPARE_FLOAT("PRIMER_WT_TEMPLATE_MISPRIMING",
                pa->primer_args.weights.template_mispriming);
  COMPARE_FLOAT("PRIMER_WT_TEMPLATE_MISPRIMING_TH",
                                    pa->primer_args.weights.template_mispriming_th);
  COMPARE_FLOAT("PRIMER_WT_MASK_FAILURE_RATE",
                                          pa->primer_args.weights.failure_rate);                        
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_TM_GT", pa->intl_args.weights.tm_gt);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_TM_LT", pa->intl_args.weights.tm_lt);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_BOUND_GT", pa->intl_args.weights.bound_gt);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_BOUND_LT", pa->intl_args.weights.bound_lt);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_GC_PERCENT_GT", pa->intl_args.weights.gc_content_gt);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_GC_PERCENT_LT", pa->intl_args.weights.gc_content_lt);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_SIZE_LT", pa->intl_args.weights.length_lt);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_SIZE_GT", pa->intl_args.weights.length_gt);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_SELF_ANY", pa->intl_args.weights.self_any);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_SELF_END", pa->intl_args.weights.self_end);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_SELF_ANY_TH", pa->intl_args.weights.self_any_th);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_SELF_END_TH", pa->intl_args.weights.self_end_th);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_HAIRPIN_TH", pa->intl_args.weights.hairpin_th);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_NUM_NS", pa->intl_args.weights.num_ns);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_LIBRARY_MISHYB", pa->intl_args.weights.repeat_sim);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_SEQ_QUAL", pa->intl_args.weights.seq_quality);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_END_QUAL", pa->intl_args.weights.seq_end_quality);

  COMPARE_FLOAT("PRIMER_PAIR_WT_PR_PENALTY", 
                pa->pr_pair_weights.primer_penalty);
  COMPARE_FLOAT("PRIMER_PAIR_WT_IO_PENALTY",
                pa->pr_pair_weights.intl_penalty);
  COMPARE_FLOAT("PRIMER_PAIR_WT_DIFF_TM",
                pa->pr_pair_weights.diff_tm);
  COMPARE_FLOAT("PRIMER_PAIR_WT_COMPL_ANY",
                pa->pr_pair_weights.compl_any);
  COMPARE_FLOAT("PRIMER_PAIR_WT_COMPL_END",
                pa->pr_pair_weights.compl_end);
  COMPARE_FLOAT("PRIMER_PAIR_WT_COMPL_ANY_TH",
                pa->pr_pair_weights.compl_any_th);
  COMPARE_FLOAT("PRIMER_PAIR_WT_COMPL_END_TH",
                pa->pr_pair_weights.compl_end_th);
  COMPARE_FLOAT("PRIMER_PAIR_WT_PRODUCT_TM_LT",
                pa->pr_pair_weights.product_tm_lt);
  COMPARE_FLOAT("PRIMER_PAIR_WT_PRODUCT_TM_GT",
                pa->pr_pair_weights.product_tm_gt);
  COMPARE_FLOAT("PRIMER_PAIR_WT_PRODUCT_SIZE_GT",
                pa->pr_pair_weights.product_size_gt);
  COMPARE_FLOAT("PRIMER_PAIR_WT_PRODUCT_SIZE_LT",
                pa->pr_pair_weights.product_size_lt);
  COMPARE_FLOAT("PRIMER_PAIR_WT_LIBRARY_MISPRIMING",
                pa->pr_pair_weights.repeat_sim);
  COMPARE_FLOAT("PRIMER_PAIR_WT_TEMPLATE_MISPRIMING",
                pa->pr_pair_weights.template_mispriming);
  COMPARE_FLOAT("PRIMER_PAIR_WT_TEMPLATE_MISPRIMING_TH",
                pa->pr_pair_weights.template_mispriming_th);
  if (COMPARE("PRIMER_MASK_TEMPLATE")) {
                parse_int("PRIMER_MASK_TEMPLATE", tag_val, &pa->mask_template, error_text);
                if (pa->mask_template != 0 && pa->mask_template != 1)
                  pr_append_new_chunk(glob_err, "Illegal value for PRIMER_MASK_TEMPLATE");
                /* Load the lists for each record with this tag, also if path
                   and prefix are unchanged */
                pa->reload_kmer_lists = pa->mask_template;
                return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_MASK_FAILURE_RATE")) {
    parse_double("PRIMER_MASK_FAILURE_RATE", tag_val, &pa->mp.failure_rate_cutoff, error_text);
    /* 0 would switch off the masking: the masker uses it to mark the
       absolute cutoff of primer3_masker -a. The negated test also
       rejects NaN. */
    if (!(pa->mp.failure_rate_cutoff > 0.0 && pa->mp.failure_rate_cutoff <= 1.0)) {
      pr_append_new_chunk(glob_err, "PRIMER_MASK_FAILURE_RATE must be > 0 and <= 1");
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_MASK_5P_DIRECTION")) {
    parse_int("PRIMER_MASK_5P_DIRECTION", tag_val, &pa->mp.num_masked_5p, error_text);
    if (pa->mp.num_masked_5p < 0
        || pa->mp.num_masked_5p > MAX_NUM_MASKED_5P) {
      pr_append_new_chunk(glob_err, "PRIMER_MASK_5P_DIRECTION must be between 0 and 32");
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_MASK_3P_DIRECTION")) {
    parse_int("PRIMER_MASK_3P_DIRECTION", tag_val, &pa->mp.num_masked_3p, error_text);
    if (pa->mp.num_masked_3p < 0
        || pa->mp.num_masked_3p > MAX_NUM_MASKED_3P) {
      pr_append_new_chunk(glob_err, "PRIMER_MASK_3P_DIRECTION must be between 0 and 5000");
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_MASK_KMERLIST_PREFIX")) {
    if (pa->mp.list_prefix == NULL
        || strcmp(pa->mp.list_prefix, tag_val)) {
      free(pa->mp.list_prefix);
      pa->reload_kmer_lists = 1;
      return copy_text(&pa->mp.list_prefix, tag_val);
    }
    return P3_EXIT_OK;
  }

  return P3_UNKNOWN_TAG;
} /* store_tag */
#undef COMPARE
#undef COMPARE_AND_MALLOC
#undef COMPARE_INT
#undef COMPARE_FLOAT
#undef COMPARE_INTERVAL_LIST

/* The work of p3_end_record(): apply PRIMER_TASK, set the picking flags
   for check_primers and load the libraries. Returns P3_EXIT_OK, also if
   there is a new message, or P3_EXIT_OUT_OF_MEMORY. */
static int
finish_record(p3_record_state *rec)
{
  p3_global_settings *pa = rec->pa;
  seq_args *sa = rec->sa;
  pr_append_str *glob_err = rec->glob_err;

  /* PRIMER_TASK is applied only after the last tag, so that the order of the
     tags does not matter. Names such as pick_left_only also set the picking
     flags and win over the PRIMER_PICK_... tags of the same record. */
  if (rec->task_name != NULL) {
    if (p3_set_gs_primer_task(pa, rec->task_name) != 0) {
      pr_append_new_chunk(glob_err, "Unrecognized PRIMER_TASK");
    }
  }

  /* check_primers sets the picking flags from the oligos of each
     record, also when the task was set in an earlier record or in
     a settings file. p3_begin_record() restores the user's flags for
     the next record. */
  if (pa->primer_task == check_primers) {
    pa->saved_pick_left = pa->pick_left_primer;
    pa->saved_pick_right = pa->pick_right_primer;
    pa->saved_pick_intl = pa->pick_intl_oligo;
    pa->saved_pick_valid = 1;
    pa->pick_left_primer = (sa->left_input != NULL);
    pa->pick_right_primer = (sa->right_input != NULL);
    pa->pick_intl_oligo = (sa->intl_input != NULL);
  }

  /* Libraries given as sequences */
  if (complete_library(rec, "PRIMER_MISPRIMING_LIBRARY",
                       &rec->library_path,
                       &pa->primer_args.seq_lib) != P3_EXIT_OK
      || complete_library(rec, "PRIMER_INTERNAL_MISHYB_LIBRARY",
                          &rec->intl_library_path,
                          &pa->intl_args.seq_lib) != P3_EXIT_OK) {
    return P3_EXIT_OUT_OF_MEMORY;
  }

  /* The library files are read only now, after the last line of the record:
     read_and_create_seq_lib() uses p3_read_line(), too, and would overwrite
     the line on which read_lines() is working. */

  /* Read in the repeat libraries; an empty path means no library */
  if (NULL != rec->library_path) {
    p3_set_gs_primer_mispriming_library(pa, rec->library_path);
    if (pa->primer_args.seq_lib_out_of_memory) {
      return P3_EXIT_OUT_OF_MEMORY;
    }
    if (NULL != pa->primer_args.seq_lib
        && pa->primer_args.seq_lib->error_text.data != NULL) {
      pr_append_new_chunk(glob_err, pa->primer_args.seq_lib->error_text.data);
    }
  }

  /* Read in the repeat libraries for internal oligo */
  if (NULL != rec->intl_library_path) {
    p3_set_gs_primer_internal_oligo_mishyb_library(pa,
                                                   rec->intl_library_path);
    if (pa->intl_args.seq_lib_out_of_memory) {
      return P3_EXIT_OUT_OF_MEMORY;
    }
    if (NULL != pa->intl_args.seq_lib
        && pa->intl_args.seq_lib->error_text.data != NULL) {
      pr_append_new_chunk(glob_err, pa->intl_args.seq_lib->error_text.data);
    }
  }

  /* PRIMER_MIN_3_PRIME_OVERLAP_OF_JUNCTION or
     PRIMER_MIN_5_PRIME_OVERLAP_OF_JUNCTION without
     SEQUENCE_OVERLAP_JUNCTION_LIST gives no warning on purpose: it was
     excessively compulsive, especially for input from web pages. */
  return P3_EXIT_OK;
} /* finish_record */

/* The library in the settings that tag names. Any other tag is an error;
   returns NULL then. */
static seq_lib **
find_library(p3_record_state *rec, const char *tag)
{
  if (NULL != tag && !strcmp(tag, "PRIMER_MISPRIMING_LIBRARY")) {
    return &rec->pa->primer_args.seq_lib;
  }
  if (NULL != tag && !strcmp(tag, "PRIMER_INTERNAL_MISHYB_LIBRARY")) {
    return &rec->pa->intl_args.seq_lib;
  }
  pr_append_new_chunk(rec->glob_err, "Unknown library \"");
  if (NULL != tag) {
    pr_append(rec->glob_err, tag);
  }
  pr_append(rec->glob_err, "\"");
  return NULL;
}

/* Add the reverse complements to a library from p3_init_library(). An
   empty library means no library. library_path is the value of the tag, NULL
   without it. Returns P3_EXIT_OK or P3_EXIT_OUT_OF_MEMORY. */
static int
complete_library(p3_record_state *rec, const char *tag,
                 char **library_path, seq_lib **seq_lib)
{
  if (NULL == *seq_lib || NULL != (*seq_lib)->seqs_revcomp) {
    return P3_EXIT_OK;  /* No library, or one that is complete */
  }
  if (NULL != *library_path && '\0' != **library_path) {
    pr_append_new_chunk(rec->glob_err, tag);
    pr_append(rec->glob_err, " is given both as a file and as sequences");
    return P3_EXIT_OK;
  }
  /* An empty tag would delete the new library */
  free(*library_path);
  *library_path = NULL;
  if (seq_lib_num_seqs(*seq_lib) == 0) {
    destroy_seq_lib(*seq_lib);
    *seq_lib = NULL;
    return P3_EXIT_OK;
  }
  return seq_lib_add_revcomp(*seq_lib);
}

/* Load the k-mer lists if the template is masked and they are not loaded
   yet or a tag changed them. Lists that the program loaded itself are kept.
   Returns the same values as finish_record(). */
static int
load_kmer_lists(p3_record_state *rec)
{
  p3_global_settings *pa = rec->pa;

  if (pa->mask_template != 1) {
    return P3_EXIT_OK;
  }
  /* The 16 bases at the 3' end of a primer give its failure rate. The masking
     direction is set for each record in _adjust_seq_args(). */
  pa->mp.window_size = DEFAULT_KMER_LENGTH_2;
  if (pa->mp.kmer_lists != NULL
      && (!pa->kmer_lists_loaded || !pa->reload_kmer_lists)) {
    return P3_EXIT_OK;
  }

  if (find_kmer_lists() == P3_EXIT_OUT_OF_MEMORY) {
    return check_memory(rec, P3_EXIT_OUT_OF_MEMORY);
  }
  if (kmer_lists_path == NULL) {
    pr_append_new_chunk(rec->glob_err,
                        "masking template chosen, but path to kmer lists not specified");
    return check_memory(rec, P3_EXIT_OK);
  }

  delete_kmer_lists(pa->mp.kmer_lists, pa->mp.num_lists);
  pa->mp.kmer_lists = create_default_kmer_lists(pa->mp.list_prefix,
                                                kmer_lists_path,
                                                rec->glob_err);
  pa->kmer_lists_loaded = 1;
  pa->reload_kmer_lists = 0;
  /* masker.c reports a lack of memory only in the message: all these messages
     contain this text */
  if (rec->glob_err->data != NULL
      && strstr(rec->glob_err->data, "Memory allocation") != NULL) {
    return check_memory(rec, P3_EXIT_OUT_OF_MEMORY);
  }
  return check_memory(rec, P3_EXIT_OK);
}

/* Set kmer_lists_path to ../kmer_lists/ or /opt/kmer_lists/ (on Windows on
   the current drive) if PRIMER_MASK_KMERLIST_PATH has not set it. It stays
   NULL if neither exists. Returns P3_EXIT_OK, also then, or
   P3_EXIT_OUT_OF_MEMORY. */
static int
find_kmer_lists(void)
{
  struct stat file_status;

  if (kmer_lists_path != NULL) {
    return P3_EXIT_OK;
  }
  if ((stat("../kmer_lists", &file_status) == 0) && S_ISDIR(file_status.st_mode)) {
    return copy_text(&kmer_lists_path, "../kmer_lists/");
  }
  if ((stat("/opt/kmer_lists", &file_status) == 0) && S_ISDIR(file_status.st_mode)) {
    return copy_text(&kmer_lists_path, "/opt/kmer_lists/");
  }
  /* no default directory found */
  return P3_EXIT_OK;
}

/* The result of a record with an error in its tags. Returns NULL if
   memory runs out. */
static p3retval *
retval_with_error(const char *glob_err_msg, const char *per_sequence_err_msg)
{
  p3retval *retval = create_p3retval();

  if (NULL == retval) {
    return NULL;
  }
  retval->tag_error = 1;
  if (pr_append_new_chunk_external(&retval->glob_err, glob_err_msg)
      || pr_append_new_chunk_external(&retval->per_sequence_err,
                                      per_sequence_err_msg)) {
    destroy_p3retval(retval);
    return NULL;
  }
  return retval;
}

/* Of the lines of a record that cannot be read, only the first ones are
   listed, and only the start of each; the others are counted. Otherwise a
   file in another format, such as FASTA, would be repeated completely,
   in quadratic time. */
#define MAX_LISTED_LINES 10
#define MAX_LISTED_LENGTH 200

/* The work of read_boulder_record() and p3_read_record(): read the lines
   of one record and store the tags in rec. record_flags can be NULL. */
static int
read_lines(FILE *boulder_file,
           p3_record_state *rec,
           int strict_tags,
           int echo_input,
           const p3_file_type expected_file_type,
           read_boulder_record_results *record_flags)
{
  p3_global_settings *pa = rec->pa;
  pr_append_str *glob_err = rec->glob_err;
  int tag_status;
  int read_status;
  int data_found = 0;
  int num_bad_lines = 0;  /* Lines without '=' or with an unknown tag */
  char error_msg[100];
  char *input_line, *tag_val;
  const char *tag;

  while (((input_line = p3_read_line(boulder_file)) != NULL) && (strcmp(input_line,"="))) {
    /* If we are reading from a settings file, then skip every 
       line except those beginning "PRIMER_" or "P3_FILE_ID".
       Hint: strncmp returns 0 if both strings are equal */
     if (expected_file_type == settings 
         && strncmp(input_line, "PRIMER_", 7) /* "input_line does not begin with 'PRIMER_'" */
         && strncmp(input_line, "P3_FILE_ID", 10) /* "input_line does not begin with
                                                     'P3_FILE_ID'" */
         ) {
      continue;
    }

    data_found = 1;
    /* Print out the input */
    if (echo_input) printf("%s\n", input_line);
    if ((tag_val = strchr(input_line,'=')) == NULL) {
      /* The input line is illegal because it has no
       * "=" in it, but we still will read to the end
       * of the record. */
      num_bad_lines++;
      if (num_bad_lines <= MAX_LISTED_LINES) {
        add_bad_line(glob_err, "Input line with no '=': ", input_line);
      }
      continue;
    } 
    /* Cut the line at the "=" into tag and value */
    *tag_val = '\0';
    tag_val++;
    tag = input_line;

    if (expected_file_type == settings && !strcmp(tag, "P3_FILE_ID")) {
      continue;
    }

    tag_status = p3_set_tag(rec, tag, tag_val);
    if (tag_status == P3_EXIT_OUT_OF_MEMORY) {
      return P3_EXIT_OUT_OF_MEMORY;
    }
    /*  Complain about unrecognized tags */
    if (tag_status == P3_UNKNOWN_TAG && strict_tags == 1) {
      num_bad_lines++;
      if (num_bad_lines <= MAX_LISTED_LINES) {
        *(tag_val - 1) = '=';  /* input_line is the whole line again */
        add_bad_line(glob_err, "Unrecognized tag: ", input_line);
      }
    }
    /* These two are also returned in record_flags */
    if (NULL != record_flags && !strcmp(tag, "P3_FILE_FLAG")) {
      record_flags->file_flag = pa->file_flag;
    } else if (NULL != record_flags && !strcmp(tag, "PRIMER_EXPLAIN_FLAG")) {
      record_flags->explain_flag = pa->explain_flag;
    }
  }  /* End of the loop over the lines */

  /* Check if the record was terminated by "=" */
  if (NULL == input_line) { /* End of file or read error. */
    rec->ended = 1;  /* The tags of an incomplete record are not applied */
    read_status = read_line_error(glob_err, NULL);
    if (!read_status && data_found) {
      if (expected_file_type == settings) {
        pr_append_new_chunk(glob_err,
                            "Settings file not terminated by '='");
      } else {
        pr_append_new_chunk(glob_err,
                            "Final record not terminated by '='");
      }
      read_status = 1;
    }
  } else {
    read_status = 1;
    if (p3_end_record(rec) == P3_EXIT_OUT_OF_MEMORY) {
      read_status = P3_EXIT_OUT_OF_MEMORY;
    }
  }
  if (num_bad_lines > MAX_LISTED_LINES) {
    snprintf(error_msg, sizeof(error_msg),
             "only the first %d of %d bad lines are listed",
             MAX_LISTED_LINES, num_bad_lines);
    pr_append_new_chunk(glob_err, error_msg);
  }
  return check_memory(rec, read_status);
}

/*
 * See read_boulder.h for description.
 */
int
read_boulder_record(FILE *boulder_file,
                    const int *strict_tags,
                    int   echo_input,  /* should be echo_input */
                    const p3_file_type expected_file_type,
                    p3_global_settings *pa,
                    seq_args *sa,
                    pr_append_str *glob_err,
                    pr_append_str *per_sequence_err,
                    pr_append_str *settings_warnings,
                    read_boulder_record_results *record_flags)
{
  p3_record_state *rec = p3_begin_record(pa, sa, glob_err, per_sequence_err);
  int read_status;

  if (NULL == rec) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  read_status = read_lines(boulder_file, rec, *strict_tags, echo_input,
                           expected_file_type, record_flags);
  p3_destroy_record(rec);
  return read_status;
}

/*
 * See read_boulder.h for description.
 */
int
p3_read_record(FILE *boulder_file,
               p3_record_state *rec,
               int strict_tags,
               int echo_input)
{
  if (NULL == rec || rec->out_of_memory) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  return read_lines(boulder_file, rec, strict_tags, echo_input,
                    all_parameters, NULL);
}

/* Add a message with the start of the line to error_text */
static void
add_bad_line(pr_append_str *error_text, const char *error_msg, const char *input_line)
{
  char line_start[MAX_LISTED_LENGTH + 1];
  size_t line_start_len = MAX_LISTED_LENGTH;

  pr_append_new_chunk(error_text, error_msg);
  if (strlen(input_line) <= MAX_LISTED_LENGTH) {
    pr_append(error_text, input_line);
    return;
  }
  /* Do not cut inside a UTF-8 character */
  while (line_start_len > 0 && ((unsigned char) input_line[line_start_len] & 0xC0) == 0x80) {
    line_start_len--;
  }
  memcpy(line_start, input_line, line_start_len);
  line_start[line_start_len] = '\0';
  pr_append(error_text, line_start);
  pr_append(error_text, "...");
}

static void
pr_append_new_chunk2(pr_append_str *append_str,
           const char* new_text1, 
           const char* new_text2) {
    pr_append_new_chunk(append_str, new_text1);
    pr_append(append_str, new_text2);
}  

/* The work of read_p3_file(), after the file was opened */
static int 
read_open_p3_file(FILE *settings_file,
                  const char *file_name,
                  const p3_file_type expected_file_type,
                  int echo_input,
                  int strict_tags,
                  p3_global_settings *pa, 
                  seq_args *sa,
                  pr_append_str *glob_err,
                  pr_append_str *per_sequence_err,
                  pr_append_str *settings_warnings,
                  read_boulder_record_results *record_flags) 
{
  int read_status = 0;
  char *input_line1;
  char *input_line2;
  char *input_line3;
  p3_file_type file_type = all_parameters;
    
  /* Parse and interpret the first 3 lines */

  /* Line 1 */
  input_line1 = p3_read_line(settings_file);
  if (!input_line1 && read_line_error(glob_err, file_name)) {
    return read_status;
  }
  if (!input_line1) {
    pr_append_new_chunk2(glob_err, 
               "Settings file is empty: ", 
               file_name);
    return read_status;
  }
  if ((strcmp(input_line1,"Primer3 File - http://primer3.org") != 0) &&
      (strcmp(input_line1,"Primer3 File - http://primer3.sourceforge.net") != 0)) {
      pr_append_new_chunk2(glob_err,
                 "First line must be \"Primer3 File - http://primer3.org\" in ",
                 file_name);
      return read_status;
  }

  /* Line 2 */
  input_line2 = p3_read_line(settings_file);
  if (!input_line2 && read_line_error(glob_err, file_name)) {
    return read_status;
  }
  if (!input_line2) {
    pr_append_new_chunk2(glob_err, 
               "Incorrect file format (too few lines) in ", 
               file_name);
    return read_status;
  }
  if (!strcmp(input_line2,"P3_FILE_TYPE=all_parameters")) {
    file_type = all_parameters;
  } else if (!strcmp(input_line2,"P3_FILE_TYPE=sequence")) {
    file_type = sequence;
  } else if (!strcmp(input_line2,"P3_FILE_TYPE=settings")) {
    file_type = settings;
  } else {
    pr_append_new_chunk2(glob_err, 
               "Unknown file type at line 2 (line2='", input_line2);
    pr_append(glob_err, "') in ");
    pr_append(glob_err, file_name);
    return read_status;
  }
  if (echo_input) {
    printf("P3_SETTINGS_FILE_USED=%s\n", file_name);
    printf("%s\n", input_line2);
  }

  /* Line 3 */
  input_line3 = p3_read_line(settings_file);
  if (!input_line3 && read_line_error(glob_err, file_name)) {
    return read_status;
  }
  if (!input_line3) {
    pr_append_new_chunk2(glob_err, 
               "Incorrect file format (too few lines) in ", 
               file_name);
      return read_status;
  }
  if (strcmp(input_line3, "")) {
    pr_append_new_chunk2(glob_err, "Line 3 must be empty in ",
               file_name);
    return read_status;
  }

  /* Another type than the expected one gives only a warning. main() prints it
     with the first record, so that no extra output record is written. The
     lines are read as the expected type. */
  if (file_type != expected_file_type){
    pr_append_new_chunk2(settings_warnings, "Unexpected P3_FILE_TYPE in ", file_name);
  }

  /* read the file */
  read_status = read_boulder_record(settings_file, &strict_tags,
                                echo_input, expected_file_type,
                                pa, sa, glob_err, 
                                per_sequence_err, settings_warnings, 
                                record_flags);
  if (echo_input) printf("P3_SETTINGS_FILE_END=\n");
  /* The end of the file came before any setting and without "=" */
  if (read_status == 0 && pr_is_empty(glob_err)) {
    pr_append_new_chunk(glob_err, "Settings file not terminated by '='");
  }
  /* A second record would be ignored */
  if (read_status == 1 && expected_file_type == settings
      && pr_is_empty(glob_err)) {
    const char *input_line = p3_read_line(settings_file);
    while (input_line != NULL && strspn(input_line, " \t") == strlen(input_line)) {
      input_line = p3_read_line(settings_file);
    }
    if (input_line != NULL) {
      pr_append_new_chunk(glob_err, "Settings file has data after '='");
    } else {
      read_line_error(glob_err, file_name);
    }
  }
  
  return read_status;
}

/*
 * See read_boulder.h for description.
 */
int 
read_p3_file(const char *file_name,
             const p3_file_type expected_file_type,
             int echo_input,
             int strict_tags,
             p3_global_settings *pa, 
             seq_args *sa,
             pr_append_str *glob_err,
             pr_append_str *per_sequence_err,
             pr_append_str *settings_warnings,
             read_boulder_record_results *record_flags) 
{
  FILE *settings_file;
  int read_status = 0;

  /* Open the file */
  if (NULL == file_name) {
    pr_append_new_chunk(glob_err, "No file name given");
  } else if (!(settings_file = fopen(file_name,"r"))) {
    if (errno == ENOMEM) {
      return P3_EXIT_OUT_OF_MEMORY;
    }
    pr_append_new_chunk2(glob_err, "Cannot open ", file_name);
  } else {
    read_status = read_open_p3_file(settings_file, file_name, expected_file_type,
                                echo_input, strict_tags, pa, sa,
                                glob_err, per_sequence_err, settings_warnings,
                                record_flags);
    fclose(settings_file);
  }
  if (glob_err->out_of_memory || per_sequence_err->out_of_memory
      || settings_warnings->out_of_memory) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  return read_status;
}

static void
tag_syntax_error(const char *tag, const char *tag_val,
                 pr_append_str *error_text)
{
    pr_append_new_chunk(error_text, "Illegal ");
    pr_append(error_text, tag);
    pr_append(error_text, " value: ");
    pr_append(error_text, tag_val);
}

/* Read the number in tag_val into *double_val; only spaces and tabs may follow
   it. An error is a message in error_text; *double_val is 0 then, or the number
   if something else follows it. */
static void
parse_double(const char *tag, const char *tag_val,
             double *double_val, pr_append_str *error_text)
{
    char *rest;
    *double_val = strtod(tag_val, &rest);
    if (rest == tag_val || !isfinite(*double_val)) {
        /* Empty string, complete junk, nan or inf. */
        tag_syntax_error(tag, tag_val, error_text);
        *double_val = 0.0;
        return;
    }
    /* Look for trailing junk. */
    while (*rest != '\n' && *rest != '\0') {
        if (*rest != ' ' && *rest != '\t') {
            tag_syntax_error(tag, tag_val, error_text);
            break;
        }
        rest++;
    }
}

/* The same for an int. A number that does not fit leaves *int_val unchanged. */
static void
parse_int(const char *tag, const char *tag_val,
          int *int_val, pr_append_str *error_text)
{
    char *rest;
    long long_val;
    errno = 0;
    long_val = strtol(tag_val, &rest, 10);
    if (errno == ERANGE || long_val > INT_MAX || long_val < INT_MIN) {
        tag_syntax_error(tag, tag_val, error_text);
        pr_append(error_text, " (value too large or too small)");
        return;
    }
    *int_val = long_val;
    if (rest == tag_val) {
        /* Empty string or complete junk. */
        tag_syntax_error(tag, tag_val, error_text);
        return;
    }
    /* Look for trailing junk. */
    while (*rest != '\n' && *rest != '\0') {
        if (*rest != ' ' && *rest != '\t') {
            tag_syntax_error(tag, tag_val, error_text);
            break;
        }
        rest++;
    }
}

/* 
 * For correct input, return a pointer to the first non-tab, non-space
 * character after the second integer, and place the integers in int_val1 and
 * int_val2.  On incorrect input, return NULL;
 */
static const char *
parse_int_pair(const char    *tag, const char *tag_val,
               char          separator,        /* The separator, e.g. ',' or '-'. */
               int           *int_val1, int *int_val2, /* The 2 integers. */
               pr_append_str *error_text)      /* Error messages. */
{
    char *rest, *number_text;
    long long_val;
    errno = 0;
    long_val = strtol(tag_val, &rest, 10);
    if (errno == ERANGE || long_val > INT_MAX || long_val < INT_MIN) {
        tag_syntax_error(tag, tag_val, error_text);
        pr_append(error_text, " (value too large or too small)");
        return NULL;
    }
    *int_val1 = long_val;
    if (rest == tag_val) {
        tag_syntax_error(tag, tag_val, error_text);
        return NULL;
    }
    while (' ' == *rest || '\t' == *rest) rest++;
    if (separator != *rest) {
        tag_syntax_error(tag, tag_val, error_text);
        return NULL;
    }
    rest++; /* Advance past separator. */
    while (' ' == *rest || '\t' == *rest) rest++;
    number_text = rest;
    errno = 0;
    long_val = strtol(number_text, &rest, 10);
    if (errno == ERANGE || long_val > INT_MAX || long_val < INT_MIN) {
        tag_syntax_error(tag, tag_val, error_text);
        pr_append(error_text, " (value too large or too small)");
        return NULL;
    }
    *int_val2 = long_val;
    if (rest == number_text) {
        tag_syntax_error(tag, tag_val, error_text);
        return NULL;
    }
    while (' ' == *rest || '\t' == *rest) rest++;

    return rest;
}

/* Add the intervals of a tag, "start,length" separated by spaces, to
   interval_list; those of an earlier tag of the same name are kept. The
   positions stay as given. Errors are messages in error_text. */
static void
parse_interval_list(const char *tag,
                    const char *tag_val,
                    interval_array_t2 *interval_list,
                    pr_append_str *error_text)
{
  const char *rest = tag_val;
  int interval_start, interval_length;
  int add_status = 0;
  while (' ' == *rest || '\t' == *rest) rest++;
  while (*rest != '\0' && *rest != '\n') {
    rest = parse_int_pair(tag, rest, ',', &interval_start, &interval_length, error_text);
    if (NULL == rest) return;
    add_status = p3_add_to_interval_array(interval_list, interval_start, interval_length);
    if (add_status) {
      pr_append_new_chunk(error_text, "Too many elements for tag ");
      pr_append(error_text, tag); return;
    }
  }
}

/*
 * For correct input, return a pointer to the first non-tab, non-space
 * character after the fourth integer and after the separator pair_separator,
 * and place the integers in int_val1, int_val2, int_val3 and int_val4. On
 * incorrect input, return NULL; If any of the 4 integers is not specified, the
 * corresponding output value will be -1. A pair (start and length)
 * is given completely or left empty completely; with a negative
 * PRIMER_FIRST_BASE_INDEX, -1 is a valid start.
 */
static const char *
parse_2_int_pair(const char    *tag, const char *tag_val,
                 char          separator,        /* The separator between 2 numbers, e.g. ',' or '-'. */
                 char          pair_separator,   /* Separator between 2 intervals */
                 int           *int_val1, int *int_val2, 
                 int           *int_val3, int *int_val4, /* The 4 integers. */
                 pr_append_str *error_text)      /* Error messages. */
{
    char *rest, *number_text;
    long long_val;
    int empty1 = 0, empty2 = 0, empty3 = 0, empty4 = 0;

    rest = (char *) tag_val;  /* strtol() needs a char *; it changes nothing */

    if (*rest == separator) {
      *int_val1 = -1;
      empty1 = 1;
    } else {
      errno = 0;
      long_val = strtol(tag_val, &rest, 10);
      if (errno == ERANGE || long_val > INT_MAX || long_val < INT_MIN) {
        tag_syntax_error(tag, tag_val, error_text);
        pr_append(error_text, " (value too large or too small)");
        return NULL;
      }
      *int_val1 = long_val;
      if (rest == tag_val) {
        tag_syntax_error(tag, tag_val, error_text);
        return NULL;
      }
    }
    while (' ' == *rest || '\t' == *rest) rest++;
    if (separator != *rest) {
        tag_syntax_error(tag, tag_val, error_text);
        return NULL;
    }
    rest++; /* Advance past separator. */
    while (' ' == *rest || '\t' == *rest) rest++;
    number_text = rest;
    if (*rest == separator) {
      *int_val2 = -1;
      empty2 = 1;
    } else {
      errno = 0;
      long_val = strtol(number_text, &rest, 10);
      if (errno == ERANGE || long_val > INT_MAX || long_val < INT_MIN) {
        tag_syntax_error(tag, tag_val, error_text);
        pr_append(error_text, " (value too large or too small)");
        return NULL;
      }
      *int_val2 = long_val;
      if (rest == number_text) {
        tag_syntax_error(tag, tag_val, error_text);
        return NULL;
      }
    }
    /* Only one value of the pair is empty */
    if (empty1 != empty2) {
      tag_syntax_error(tag, tag_val, error_text);
      return NULL;
    }
    while (' ' == *rest || '\t' == *rest) rest++;
    if (separator != *rest) {
        tag_syntax_error(tag, tag_val, error_text);
        return NULL;
    }
    rest++; /* Advance past separator. */
    while (' ' == *rest || '\t' == *rest) rest++;
    number_text = rest;
    if (*rest == separator) {
      *int_val3 = -1;
      empty3 = 1;
    } else {
      errno = 0;
      long_val = strtol(number_text, &rest, 10);
      if (errno == ERANGE || long_val > INT_MAX || long_val < INT_MIN) {
        tag_syntax_error(tag, tag_val, error_text);
        pr_append(error_text, " (value too large or too small)");
        return NULL;
      }
      *int_val3 = long_val;
      if (rest == number_text) {
        tag_syntax_error(tag, tag_val, error_text);
        return NULL;
      }
    }
    while (' ' == *rest || '\t' == *rest) rest++;
    if (separator != *rest) {
        tag_syntax_error(tag, tag_val, error_text);
        return NULL;
    }
    rest++; /* Advance past separator. */
    while (' ' == *rest || '\t' == *rest) rest++;
    number_text = rest;
    if ((*rest == '\n') || (*rest == '\0') || (*rest == pair_separator)) {
      *int_val4 = -1;
      empty4 = 1;
    } else {
      errno = 0;
      long_val = strtol(number_text, &rest, 10);
      if (errno == ERANGE || long_val > INT_MAX || long_val < INT_MIN) {
        tag_syntax_error(tag, tag_val, error_text);
        pr_append(error_text, " (value too large or too small)");
        return NULL;
      }
      *int_val4 = long_val;
      if (rest == number_text) {
        tag_syntax_error(tag, tag_val, error_text);
        return NULL;
      }
    }
    /* Only one value of the pair is empty */
    if (empty3 != empty4) {
      tag_syntax_error(tag, tag_val, error_text);
      return NULL;
    }
    while (' ' == *rest || '\t' == *rest) rest++;
    /* Should have reached an interval separator or end of line/string */
    if ((*rest != pair_separator) && (*rest != '\0') && (*rest != '\n')) {
      tag_syntax_error(tag, tag_val, error_text);
      return NULL;
    }
    if (*rest == pair_separator) {
      /* Advance past the interval separator */
      rest++;
    }
    while (' ' == *rest || '\t' == *rest) rest++;

    return rest;
}

/* Read "left_start,left_length,right_start,right_length;..." into
   ok_regs. Unlike in parse_interval_list() the new list replaces an
   earlier one. An empty pair, as in ",,300,50", is stored as -1, -1. Errors
   are messages in error_text. */
static void
parse_2_interval_list(const char *tag,
                      const char *tag_val,
                      interval_array_t4 *ok_regs,
                      pr_append_str *error_text)
{
  const char *rest = tag_val;
  int left_reg_start, left_reg_length, right_reg_start, right_reg_length;
  int add_status = 0;

  ok_regs->num_intervals = 0;
  ok_regs->any_pair = 0;
  ok_regs->any_left = ok_regs->any_right = 0;

  while (' ' == *rest || '\t' == *rest) rest++;
  while (*rest != '\0' && *rest != '\n') {
    rest = parse_2_int_pair(tag, rest, ',', ';', &left_reg_start, &left_reg_length, &right_reg_start, &right_reg_length, error_text);
    if (NULL == rest) return;
    add_status = p3_add_to_2_interval_array(ok_regs, left_reg_start, left_reg_length, right_reg_start, right_reg_length);
    if (add_status == 1) {
      pr_append_new_chunk(error_text, "Too many elements for tag ");
      pr_append(error_text, tag); return;
    } else if (add_status == 2) {
      pr_append_new_chunk(error_text, "Invalid range at tag ");
      pr_append(error_text, tag); return;
    }
  }
}

/* Returns the number of values read, 0 on a syntax error and for an
   empty list, and -1 if the list has more than max_junctions values. */
static int
parse_junction_list(const char *tag_val,
                  int *junctions,
                  int *num_junctions,
                  int max_junctions)
{
  long long_val;
  char *number_text, *rest;

  *num_junctions = 0;

  number_text = rest = (char *) tag_val;  /* strtol() needs a char *; it changes nothing */

  while (*rest != '\0' && *rest != '\n') {
    errno = 0;
    long_val = strtol(number_text, &rest, 10);
    if (rest == number_text) {
      while (*rest != '\0') {
        if (!isspace((unsigned char) *rest)) {
          *num_junctions = 0;
          return 0; 
        }
        rest++;
      }
      return *num_junctions;
    }
    if (errno == ERANGE || long_val > INT_MAX || long_val < INT_MIN) {
      return 0;
    }
    if (*num_junctions >= max_junctions) {
      return -1;
    }
    junctions[*num_junctions] = long_val;
    (*num_junctions)++;

    number_text = rest;
  }
  return *num_junctions;
}

/* Store the value of PRIMER_PRODUCT_SIZE_RANGE, which may stand in double
   quotes */
static void
parse_product_size_ranges(const char *tag, const char *tag_val,
                   p3_global_settings *pa,
                   pr_append_str *error_text)
{
    const char *closing_quote;
    char *tag_val_copy;
    /* 
     * Handle possible double quotes around the value.
     * (This handling is needed for backward compatibility with v2.)
     */
    if ('"' != *tag_val)  {
      parse_unquoted_product_size_ranges(tag, tag_val, pa, error_text);
      return;
    }
    tag_val++;
    closing_quote = strchr(tag_val, '"');
    if (NULL == closing_quote) {
      pr_append_new_chunk(error_text, tag);
      pr_append(error_text, " begins but does not end with a quote");
      return;
    }
    /* Ignore the " and everything after it. */
    if (copy_text(&tag_val_copy, tag_val) != P3_EXIT_OK) {
      error_text->out_of_memory = 1;
      return;
    }
    tag_val_copy[closing_quote - tag_val] = '\0';
    parse_unquoted_product_size_ranges(tag, tag_val_copy, pa, error_text);
    free(tag_val_copy);
}

/* The work of parse_product_size_ranges(), without the quotes */
static void
parse_unquoted_product_size_ranges(const char *tag, const char *tag_val,
                        p3_global_settings *pa,
                        pr_append_str *error_text)
{
    const char *rest;
    int i;

    rest = tag_val;
    while (' ' == *rest || '\t' == *rest) rest++;
    i = 0;
    while (*rest != '\0' && *rest != '\n') {
        if (i >= PR_MAX_INTERVAL_ARRAY) {
            pr_append_new_chunk(error_text, "Too many values for ");
            pr_append(error_text, tag);
            return;
        }
        rest = parse_int_pair(tag, rest, '-',
                           &pa->product_min_sizes[i], &pa->product_max_sizes[i], error_text);
        if (NULL == rest) return;
        if (pa->product_min_sizes[i] > PR_MAX_PRODUCT_SIZE
            || pa->product_max_sizes[i] > PR_MAX_PRODUCT_SIZE) {
            pr_append_new_chunk(error_text, "Value too large at tag ");
            pr_append(error_text, tag);
            pr_append(error_text, " (maximum " MACRO_VAL_AS_STRING(PR_MAX_PRODUCT_SIZE) ")");
            return;
        }
        i++;
    }
    pa->num_product_size_ranges = i;
}

/* Read the quality values in tag_val, separated by spaces, into sa->quality;
   they replace earlier ones. Returns their number, -1 if memory runs out, and
   0 for an empty value and for a syntax error; the caller tells these two
   apart and writes the message. */
static int
parse_seq_quality(const char *tag_val,
                  seq_args *sa) 
{
  long long_val;
  char *number_text, *rest;

  p3_set_sa_empty_quality(sa);

  number_text = rest = (char *) tag_val;  /* strtol() needs a char *; it changes nothing */

  while (*rest != '\0' && *rest != '\n') {
    errno = 0;
    long_val = strtol(number_text, &rest, 10);
    if (rest == number_text) {
      while (*rest != '\0') {
        if (!isspace((unsigned char) *rest)) {
          p3_set_sa_empty_quality(sa);
          return 0; 
        }
        rest++;
      }
      return sa->num_quality_vals;
    }
    if (errno == ERANGE || long_val > INT_MAX || long_val < INT_MIN) {
      p3_set_sa_empty_quality(sa);
      return 0;
    }
    if (p3_sa_add_to_quality_array(sa, long_val)) {
      return -1;
    }

    number_text = rest;
  }
  return sa->num_quality_vals;
}

/* =========================================================== */
/* Functions that can run out of memory                        */
/* =========================================================== */

/* Store a copy of new_text in *text_copy (NULL if memory runs out). Returns
   P3_EXIT_OK or P3_EXIT_OUT_OF_MEMORY. */
static int
copy_text(char **text_copy, const char *new_text)
{
  *text_copy = (char *) malloc(strlen(new_text) + 1);
  if (NULL == *text_copy) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  strcpy(*text_copy, new_text);
  return P3_EXIT_OK;
}

/* The next two functions return nothing if memory runs out: append_str
   remembers it, and check_memory() finds it when the tag is done. */
static void
pr_append(pr_append_str *append_str,
          const char *new_text)
{
  pr_append_external(append_str, new_text);
}

static void
pr_append_new_chunk(pr_append_str *append_str,
                    const char *new_text)
{
  pr_append_new_chunk_external(append_str, new_text);
}

/* Return return_code, or P3_EXIT_OUT_OF_MEMORY if memory also ran out while a
   message was appended. After that the record cannot be used any more. */
static int
check_memory(p3_record_state *rec, int return_code)
{
  if (rec->glob_err->out_of_memory || rec->per_sequence_err->out_of_memory) {
    return_code = P3_EXIT_OUT_OF_MEMORY;
  }
  if (return_code == P3_EXIT_OUT_OF_MEMORY) {
    rec->out_of_memory = 1;
  }
  return return_code;
}

/* The number of characters in all messages: it grows with each error */
static size_t
length_of_messages(const p3_record_state *rec)
{
  size_t messages_len = 0;

  if (!pr_is_empty(rec->glob_err)) {
    messages_len += strlen(rec->glob_err->data);
  }
  if (!pr_is_empty(rec->per_sequence_err)) {
    messages_len += strlen(rec->per_sequence_err->data);
  }
  return messages_len;
}

/* Call after p3_read_line() returned NULL. Return 0 at the end of the
   file. On a read error, add a message to error_text (naming file_name if it
   is not NULL) and return 1. If memory ran out, mark it in error_text. */
static int
read_line_error(pr_append_str *error_text, const char *file_name)
{
  int saved_errno = errno;

  if (0 == saved_errno) {
    return 0;
  }
  if (ENOMEM == saved_errno) {
    error_text->out_of_memory = 1;
    return 1;
  }
  if (EOVERFLOW == saved_errno) {
    pr_append_new_chunk(error_text, "Input line too long");
  } else if (EILSEQ == saved_errno) {
    pr_append_new_chunk(error_text, "Input line contains a NUL byte");
  } else {
    pr_append_new_chunk(error_text, "Error reading input: ");
    pr_append(error_text, strerror(saved_errno));
  }
  if (NULL != file_name) {
    pr_append(error_text, " in ");
    pr_append(error_text, file_name);
  }
  return 1;
}
