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
  pr_append_str *nonfatal_err;        /* Errors in SEQUENCE_... tags */
  pr_append_str own_glob_err;         /* Used if the caller gives none */
  pr_append_str own_nonfatal_err;

  int out_of_memory;                  /* 1 after memory ran out */
  int ended;                          /* 1 after the last tag */

  /* 1 if the tag was read */
  int read_start_codon;               /* SEQUENCE_START_CODON_SEQUENCE */
  int min_3_prime_distance_global;    /* PRIMER_MIN_THREE_PRIME_DISTANCE */
  int min_3_prime_distance_specific;  /* One of the tags for a single distance */

  /* Values for p3_end_record(); NULL without the tag */
  char *task;                         /* PRIMER_TASK */
  char *repeat_file_path;             /* PRIMER_MISPRIMING_LIBRARY */
  char *int_repeat_file_path;         /* PRIMER_INTERNAL_MISHYB_LIBRARY */
};

/* Static functions. */
static int    store_tag(p3_record_state *rec, const char *tag,
                        const char *datum);
static int    finish_record(p3_record_state *rec);
static seq_lib **find_library(p3_record_state *rec, const char *tag);
static int    complete_library(p3_record_state *rec, const char *tag,
                               char **file_path, seq_lib **lib);
static int    load_kmer_lists(p3_record_state *rec);
static int    find_kmer_lists(void);
static p3retval *retval_with_error(const char *glob_err,
                                   const char *per_sequence_err);
static int    check_memory(p3_record_state *rec, int status);
static size_t length_of_messages(const p3_record_state *rec);
static int    copy_value(char **target, const char *value);
static int    read_line_error(pr_append_str *err, const char *file_name);
static void   add_bad_line(pr_append_str *err, const char *message,
                           const char *line);

static void   parse_double(const char *, const char *, double *,
                           pr_append_str *);

static void   parse_int(const char *, const char *, int *, pr_append_str *);

static const char *parse_int_pair(const char *, const char *,
                                  char, int *, int *,
                                  pr_append_str *);

static const char *parse_2_int_pair(const char*, const char*, char,
                                    char, int*, int*, int*, int*,
                                    pr_append_str*); 

static void   parse_interval_list(const char *tag_name,
                                  const char *datum,
                                  interval_array_t2 *interval_arr,
                                  pr_append_str *err);

static void   parse_2_interval_list(const char *tag_name,
                                    const char *datum,
                                    interval_array_t4 *interval_arr,
                                    pr_append_str *err);   

static int    parse_intron_list(const char *, int *, int *, int);

static void   parse_product_size(const char *, const char *,
                                 p3_global_settings *, pr_append_str *);

static void   parse_product_size_list(const char *, const char *,
                                      p3_global_settings *, pr_append_str *);

static void   pr_append(pr_append_str *, const char *);
static void   pr_append_new_chunk(pr_append_str *x, const char *s);

static void   tag_syntax_error(const char *, const char *,  pr_append_str *);
static int    parse_seq_quality(const char *, seq_args *);


/* The macros for store_tag(). Each one compares the tag; if it is the
   right one, the macro stores the value and leaves the function. They use
   the local variables of store_tag(), among them parse_err: it decides
   whether a wrong value ends only the record (SEQUENCE_... tags, first part
   of the chain) or the program (PRIMER_... tags, second part). So a new tag
   must stand in the right part. */
#define COMPARE(TAG) (!strcmp(tag, TAG))

/* For a string that is NULL at the start of each record, in sa or rec. If it
   is set already, the tag came twice, which is an error. */
#define COMPARE_AND_MALLOC(TAG,T)                  \
   if (COMPARE(TAG)) {                             \
       if (T) {                                    \
           pr_append_new_chunk(parse_err,          \
                               "Duplicate tag: "); \
           pr_append(parse_err, TAG);              \
       } else {                                    \
           return copy_value(&(T), datum);         \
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
       if (datum_len > 0) {                          \
         return copy_value(&(T), datum);             \
       }                                             \
       return P3_EXIT_OK;                            \
   }

#define COMPARE_FLOAT(TAG,T)                      \
   if (COMPARE(TAG)) {                            \
       parse_double(TAG, datum, &(T), parse_err); \
       return P3_EXIT_OK;                         \
   }

/* For a value that is stored with a function of libprimer3.h */
#define COMPARE_FLOAT_USE_FN(TAG, set_function)        \
   if (COMPARE(TAG)) {                                 \
     parse_double(TAG, datum, &tmp_double, parse_err); \
     set_function(pa, tmp_double);                     \
     return P3_EXIT_OK;                                \
   }

#define COMPARE_INT(TAG,T)                     \
   if (COMPARE(TAG)) {                         \
       parse_int(TAG, datum, &(T), parse_err); \
       return P3_EXIT_OK;                      \
   }

/* For flags that are only allowed to be 0 or 1. The code compares
   some of them with 1, so other values must not get through. */
#define COMPARE_INT_0_OR_1(TAG,T)                           \
   if (COMPARE(TAG)) {                                      \
       parse_int(TAG, datum, &(T), parse_err);              \
       if ((T) != 0 && (T) != 1) {                          \
           pr_append_new_chunk(glob_err,                    \
                               "Illegal value for " TAG);   \
       }                                                    \
       return P3_EXIT_OK;                                   \
   }

#define COMPARE_INTERVAL_LIST(TAG, PLACE)                  \
   if (COMPARE(TAG)) {                                     \
       parse_interval_list(TAG, datum, PLACE, parse_err);  \
       return P3_EXIT_OK;                                  \
   }

#define COMPARE_2_INTERVAL_LIST(TAG, PLACE)                \
   if (COMPARE(TAG)) {                                     \
       parse_2_interval_list(TAG, datum, PLACE, parse_err);\
       return P3_EXIT_OK;                                  \
   }

/* c-basic-offset in emacs is set to 2 */

/* See read_boulder.h for this function and the next seven */
p3_record_state *
p3_begin_record(p3_global_settings *pa,
                seq_args *sa,
                pr_append_str *fatal_err,
                pr_append_str *nonfatal_err)
{
  p3_record_state *rec = (p3_record_state *) malloc(sizeof(*rec));

  if (NULL == rec) {
    return NULL;
  }
  memset(rec, 0, sizeof(*rec));
  rec->pa = pa;
  rec->sa = sa;
  init_pr_append_str(&rec->own_glob_err);
  init_pr_append_str(&rec->own_nonfatal_err);
  if (NULL == fatal_err) {
    rec->glob_err = &rec->own_glob_err;
  } else {
    rec->glob_err = fatal_err;
  }
  if (NULL == nonfatal_err) {
    rec->nonfatal_err = &rec->own_nonfatal_err;
  } else {
    rec->nonfatal_err = nonfatal_err;
  }

  /* Undo the picking flags that a check_primers record set */
  if (pa->saved_pick_valid) {
    pa->pick_left_primer = pa->saved_pick_left;
    pa->pick_right_primer = pa->saved_pick_right;
    pa->pick_internal_oligo = pa->saved_pick_intl;
    pa->saved_pick_valid = 0;
  }
  return rec;
}

int
p3_set_tag(p3_record_state *rec, const char *tag, const char *value)
{
  size_t old_length;
  int status;

  if (NULL == rec || rec->out_of_memory) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  if (NULL == tag || NULL == value) {
    pr_append_new_chunk(rec->glob_err, "Tag or value missing");
    return check_memory(rec, P3_EXIT_INPUT_ERROR);
  }
  old_length = length_of_messages(rec);
  status = store_tag(rec, tag, value);
  if (length_of_messages(rec) > old_length) {
    status = P3_EXIT_INPUT_ERROR;
  }
  return check_memory(rec, status);
}

int
p3_delete_library(p3_record_state *rec, const char *tag)
{
  seq_lib **lib;

  if (NULL == rec || rec->out_of_memory) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  lib = find_library(rec, tag);
  if (NULL == lib) {
    return check_memory(rec, P3_EXIT_INPUT_ERROR);
  }
  /* Without a path, these two remove the library */
  if (lib == &rec->pa->o_args.repeat_lib) {
    p3_set_gs_primer_internal_oligo_mishyb_library(rec->pa, NULL);
  } else {
    p3_set_gs_primer_mispriming_library(rec->pa, NULL);
  }
  return P3_EXIT_OK;
}

int
p3_init_library(p3_record_state *rec, const char *tag)
{
  seq_lib **lib;
  int status = p3_delete_library(rec, tag);

  if (status != P3_EXIT_OK) {
    return status;
  }
  lib = find_library(rec, tag);
  *lib = create_empty_seq_lib();
  if (NULL == *lib) {
    return check_memory(rec, P3_EXIT_OUT_OF_MEMORY);
  }
  /* The report prints it after "Using mispriming library" */
  return check_memory(rec, copy_value(&(*lib)->repeat_file,
                                      "given as sequences"));
}

int
p3_add_library_sequence(p3_record_state *rec,
                        const char *tag,
                        const char *name,
                        const char *sequence)
{
  seq_lib **lib;
  const char *library = "mispriming library";
  int status;

  if (NULL == rec || rec->out_of_memory) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  lib = find_library(rec, tag);
  if (NULL == lib) {
    return check_memory(rec, P3_EXIT_INPUT_ERROR);
  }
  /* A library with reverse complements is complete: it comes from a file
     or an earlier record */
  if (NULL == *lib || NULL != (*lib)->rev_compl_seqs) {
    pr_append_new_chunk(rec->glob_err, "p3_init_library() missing for ");
    pr_append(rec->glob_err, tag);
    return check_memory(rec, P3_EXIT_INPUT_ERROR);
  }
  if (NULL == name || NULL == sequence) {
    pr_append_new_chunk(rec->glob_err, "Name or sequence missing in ");
    pr_append(rec->glob_err, tag);
    return check_memory(rec, P3_EXIT_INPUT_ERROR);
  }
  if (lib == &rec->pa->o_args.repeat_lib) {
    library = "internal oligo mishyb library";
  }
  status = seq_lib_add_seq(*lib, name, sequence, library);
  if (status == P3_EXIT_INPUT_ERROR) {
    /* "Empty sequence" or "Illegal weight" */
    pr_append_new_chunk(rec->glob_err, (*lib)->error.data);
    pr_append(rec->glob_err, " in ");
    pr_append(rec->glob_err, tag);
    pr_append(rec->glob_err, ", entry ");
    pr_append(rec->glob_err, name);
    destroy_pr_append_str_data(&(*lib)->error);
  }
  return check_memory(rec, status);
}

int
p3_end_record(p3_record_state *rec)
{
  int status = P3_EXIT_OK;

  if (NULL == rec || rec->out_of_memory) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  if (!rec->ended) {
    rec->ended = 1;
    status = finish_record(rec);
  }
  if (status == P3_EXIT_OK && length_of_messages(rec) > 0) {
    status = P3_EXIT_INPUT_ERROR;
  }
  return check_memory(rec, status);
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
    pr_append_new_chunk(rec->nonfatal_err,
                        "SEQUENCE_ID must not contain a path");
    if (check_memory(rec, P3_EXIT_INPUT_ERROR) == P3_EXIT_OUT_OF_MEMORY) {
      return NULL;
    }
  }

  /* After an error in the tags nothing is calculated */
  if (!pr_is_empty(rec->glob_err)) {
    return retval_with_error(rec->glob_err->data, NULL);
  }
  if (!pr_is_empty(rec->nonfatal_err)) {
    return retval_with_error(NULL, rec->nonfatal_err->data);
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
  destroy_pr_append_str_data(&rec->own_nonfatal_err);
  free(rec->task);
  free(rec->repeat_file_path);
  free(rec->int_repeat_file_path);
  free(rec);
}

/* The work of p3_set_tag(): store the value (datum) of one tag. Returns
   P3_EXIT_OK, also if the value is wrong and there is a new message,
   P3_UNKNOWN_TAG or P3_EXIT_OUT_OF_MEMORY. */
static int
store_tag(p3_record_state *rec, const char *tag, const char *datum)
{
  p3_global_settings *pa = rec->pa;
  seq_args *sa = rec->sa;
  pr_append_str *glob_err = rec->glob_err;
  pr_append_str *non_fatal_err = rec->nonfatal_err;
  int datum_len = strlen(datum);
  const char *p;
  pr_append_str *parse_err;
  int tmp_int;
  int min_three_prime_distance;           /* holder for the value of this tag */
  double tmp_double;

  /* Process "Sequence" (i.e. Per-Record) Arguments". */
  parse_err = non_fatal_err;
          
  if (COMPARE("SEQUENCE_TEMPLATE")) {
    if (sa->sequence) {
      pr_append_new_chunk(parse_err, "Duplicate tag: ");
      pr_append(parse_err, "SEQUENCE_TEMPLATE"); 
    } else {
      if (p3_set_sa_sequence(sa, datum)) {
        return P3_EXIT_OUT_OF_MEMORY;
      }
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("SEQUENCE_QUALITY")) {
    tmp_int = parse_seq_quality(datum, sa);
    if (tmp_int == -1) {
      return P3_EXIT_OUT_OF_MEMORY;
    }
    sa->n_quality = tmp_int;
    if (tmp_int == 0
        && datum[strspn(datum, " \t")] != '\0') {
      /* No values, but the tag is not empty */
      pr_append_new_chunk(parse_err,
                          "Error in sequence quality data");
    }
    return P3_EXIT_OK;
  }
  COMPARE_AND_MALLOC("SEQUENCE_ID", sa->sequence_name);
  COMPARE_AND_MALLOC("SEQUENCE_PRIMER", sa->left_input);
  COMPARE_AND_MALLOC("SEQUENCE_PRIMER_REVCOMP", sa->right_input);
  COMPARE_AND_MALLOC("SEQUENCE_INTERNAL_OLIGO", sa->internal_input);
  COMPARE_AND_MALLOC("SEQUENCE_OVERHANG_LEFT", sa->overhang_left);
  COMPARE_AND_MALLOC("SEQUENCE_OVERHANG_RIGHT", sa->overhang_right);
  COMPARE_2_INTERVAL_LIST("SEQUENCE_PRIMER_PAIR_OK_REGION_LIST", &sa->ok_regions);
  COMPARE_INTERVAL_LIST("SEQUENCE_TARGET", &sa->tar2);
  COMPARE_INTERVAL_LIST("SEQUENCE_EXCLUDED_REGION", &sa->excl2);
  COMPARE_INTERVAL_LIST("SEQUENCE_INTERNAL_EXCLUDED_REGION",
                          &sa->excl_internal2);
  if (COMPARE("SEQUENCE_OVERLAP_JUNCTION_LIST")) {
    tmp_int = parse_intron_list(datum, sa->primer_overlap_junctions,
                                &sa->primer_overlap_junctions_count,
                                PR_MAX_INTERVAL_ARRAY);
    if (tmp_int == -1) {
      pr_append_new_chunk(parse_err,
                          "Too many elements for tag SEQUENCE_OVERLAP_JUNCTION_LIST");
    } else if (tmp_int == 0
               && datum[strspn(datum, " \t")] != '\0') {
      /* No values, but the tag is not empty */
      pr_append_new_chunk(parse_err,
                          "Error in SEQUENCE_OVERLAP_JUNCTION_LIST");
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("SEQUENCE_INTERNAL_OVERLAP_JUNCTION_LIST")) {
    tmp_int = parse_intron_list(datum, sa->intl_overlap_junctions,
                                &sa->intl_overlap_junctions_count,
                                PR_MAX_INTERVAL_ARRAY);
    if (tmp_int == -1) {
      pr_append_new_chunk(parse_err,
                          "Too many elements for tag SEQUENCE_INTERNAL_OVERLAP_JUNCTION_LIST");
    } else if (tmp_int == 0
               && datum[strspn(datum, " \t")] != '\0') {
      /* No values, but the tag is not empty */
      pr_append_new_chunk(parse_err,
                          "Error in SEQUENCE_INTERNAL_OVERLAP_JUNCTION_LIST");
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("SEQUENCE_INCLUDED_REGION")) {
    p = parse_int_pair("SEQUENCE_INCLUDED_REGION", datum, ',',
                       &sa->incl_s, &sa->incl_l, parse_err);
    if (NULL == p) { /* An error; the message is already
                      * in parse_err.  */
      return P3_EXIT_OK;
    }
    /* A length of -1 would mean "no included region" */
    if (sa->incl_l < 0) {
      pr_append_new_chunk(parse_err,
                          "Illegal value for SEQUENCE_INCLUDED_REGION");
      sa->incl_l = -1;
      return P3_EXIT_OK;
    }
    while (' ' == *p || '\t' == *p) p++;
    if (*p != '\n' && *p != '\0')
        tag_syntax_error("SEQUENCE_INCLUDED_REGION", datum,
                         parse_err);
    return P3_EXIT_OK;
  }
  COMPARE_INT("SEQUENCE_START_CODON_POSITION", sa->start_codon_pos);
  if (COMPARE("SEQUENCE_START_CODON_SEQUENCE")) {
    if (rec->read_start_codon) {
       pr_append_new_chunk(parse_err, "Duplicate tag: SEQUENCE_START_CODON_SEQUENCE");
    } else {
       rec->read_start_codon = 1;
       if (datum_len == 3) {
         sa->start_codon_seq[0] = (char) toupper((unsigned char) datum[0]);
         sa->start_codon_seq[1] = (char) toupper((unsigned char) datum[1]);
         sa->start_codon_seq[2] = (char) toupper((unsigned char) datum[2]);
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
    tmp_int = 0;  /* a valid value, so a syntax error gives no second error */
    parse_int("SEQUENCE_FIRST_BASE_INDEX", datum, &tmp_int, parse_err);
    /* PR_NULL_FORCE_POSITION marks an unset forced position, so it
       must not be a valid position */
    if (tmp_int <= PR_NULL_FORCE_POSITION) {
      pr_append_new_chunk(parse_err, "Value too small at tag SEQUENCE_FIRST_BASE_INDEX");
    } else if (tmp_int > PR_MAX_FIRST_BASE_INDEX) {
      pr_append_new_chunk(parse_err, "Value too large at tag SEQUENCE_FIRST_BASE_INDEX");
    } else {
      sa->first_base_index = tmp_int;
    }
    return P3_EXIT_OK;
  }
  /* Process "Global" Arguments (those that persist between boulder
   * records). */
  parse_err = glob_err;  /* These errors are considered fatal. */
  if (COMPARE("PRIMER_PRODUCT_SIZE_RANGE")) {
    parse_product_size("PRIMER_PRODUCT_SIZE_RANGE", datum, pa,
                       parse_err);
    return P3_EXIT_OK;
  }
  COMPARE_INT("PRIMER_OPT_SIZE", pa->p_args.opt_size);
  COMPARE_INT("PRIMER_MIN_SIZE", pa->p_args.min_size);
  COMPARE_INT("PRIMER_MAX_SIZE", pa->p_args.max_size);
  COMPARE_INT("PRIMER_MAX_POLY_X", pa->p_args.max_poly_x);
  COMPARE_FLOAT("PRIMER_OPT_TM", pa->p_args.opt_tm);
  COMPARE_FLOAT("PRIMER_OPT_GC_PERCENT", pa->p_args.opt_gc_content);
  COMPARE_FLOAT("PRIMER_MIN_TM", pa->p_args.min_tm);
  COMPARE_FLOAT("PRIMER_MAX_TM", pa->p_args.max_tm);
  COMPARE_FLOAT("PRIMER_OPT_BOUND", pa->p_args.opt_bound);
  COMPARE_FLOAT("PRIMER_MIN_BOUND", pa->p_args.min_bound);
  COMPARE_FLOAT("PRIMER_MAX_BOUND", pa->p_args.max_bound);
  COMPARE_FLOAT("PRIMER_PAIR_MAX_DIFF_TM", pa->max_diff_tm);
  if (COMPARE("PRIMER_TM_FORMULA")) {
      tmp_int = -1;  /* stays invalid if the number does not fit */
      parse_int("PRIMER_TM_FORMULA", datum, &tmp_int, parse_err);
      if (tmp_int < (int) breslauer_auto || tmp_int > (int) santalucia_2004) {
        pr_append_new_chunk(glob_err, "Illegal value for PRIMER_TM_FORMULA");
      } else {
        pa->tm_santalucia = (tm_method_type) tmp_int;    /* added by T.Koressaar */
      }
      return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_SALT_CORRECTIONS")) {
    tmp_int = -1;  /* stays invalid if the number does not fit */
    parse_int("PRIMER_SALT_CORRECTIONS", datum, &tmp_int, parse_err);
    if (tmp_int < (int) schildkraut || tmp_int > (int) owczarzy) {
      pr_append_new_chunk(glob_err, "Illegal value for PRIMER_SALT_CORRECTIONS");
    } else {
      pa->salt_corrections = (salt_correction_type) tmp_int; /* added by T.Koressaar */
    }
    return P3_EXIT_OK;
  }
  COMPARE_FLOAT("PRIMER_ANNEALING_TEMP", pa->annealing_temp);
  COMPARE_FLOAT("PRIMER_MIN_GC", pa->p_args.min_gc);
  COMPARE_FLOAT("PRIMER_MAX_GC", pa->p_args.max_gc);
  COMPARE_FLOAT("PRIMER_SALT_MONOVALENT", pa->p_args.salt_conc);
  COMPARE_FLOAT("PRIMER_SALT_DIVALENT", pa->p_args.divalent_conc);
  COMPARE_FLOAT("PRIMER_DNTP_CONC", pa->p_args.dntp_conc);
  COMPARE_FLOAT("PRIMER_DNA_CONC", pa->p_args.dna_conc);
  COMPARE_FLOAT("PRIMER_DMSO_CONC", pa->p_args.dmso_conc);
  COMPARE_FLOAT("PRIMER_DMSO_FACTOR", pa->p_args.dmso_fact);
  COMPARE_FLOAT("PRIMER_FORMAMIDE_CONC", pa->p_args.formamide_conc);
  COMPARE_INT("PRIMER_MAX_NS_ACCEPTED", pa->p_args.num_ns_accepted);
  if (COMPARE("PRIMER_PRODUCT_OPT_SIZE")) {
    /* An empty value means that the tag is not set, as without it */
    if (datum_len == 0) {
      pa->product_opt_size = PR_OPT_NOT_SET;
      return P3_EXIT_OK;
    }
    /* 0 and negative values mean that there is no optimum; the
       product size weights are then ignored. */
    parse_int("PRIMER_PRODUCT_OPT_SIZE", datum, &pa->product_opt_size, parse_err);
    if (pa->product_opt_size > PR_MAX_PRODUCT_SIZE) {
      pr_append_new_chunk(glob_err, "Value too large at tag PRIMER_PRODUCT_OPT_SIZE (maximum "
                          MACRO_VALUE_AS_STRING(PR_MAX_PRODUCT_SIZE) ")");
    }
    return P3_EXIT_OK;
  }
  COMPARE_FLOAT("PRIMER_MAX_SELF_ANY", pa->p_args.max_self_any);

  COMPARE_FLOAT_USE_FN("PRIMER_MAX_SELF_END", p3_set_gs_primer_self_end)

  COMPARE_FLOAT("PRIMER_MAX_SELF_ANY_TH", pa->p_args.max_self_any_th);
  COMPARE_FLOAT("PRIMER_MAX_SELF_END_TH", pa->p_args.max_self_end_th);
  COMPARE_FLOAT("PRIMER_MAX_HAIRPIN_TH", pa->p_args.max_hairpin_th);   
  COMPARE_FLOAT("PRIMER_PAIR_MAX_COMPL_ANY", pa->pair_compl_any);
  COMPARE_FLOAT("PRIMER_PAIR_MAX_COMPL_END", pa->pair_compl_end);
  COMPARE_FLOAT("PRIMER_PAIR_MAX_COMPL_ANY_TH", pa->pair_compl_any_th);
  COMPARE_FLOAT("PRIMER_PAIR_MAX_COMPL_END_TH", pa->pair_compl_end_th);
  COMPARE_INT_0_OR_1("P3_FILE_FLAG", pa->file_flag);
  COMPARE_INT_0_OR_1("PRIMER_PICK_ANYWAY", pa->pick_anyway);
  COMPARE_INT("PRIMER_GC_CLAMP", pa->gc_clamp);
  COMPARE_INT("PRIMER_MAX_END_GC", pa->max_end_gc);
  COMPARE_INT("PRIMER_EXPLAIN_FLAG", pa->explain_flag);
  COMPARE_INT_0_OR_1("PRIMER_LIBERAL_BASE", pa->liberal_base);
  if (COMPARE("PRIMER_FIRST_BASE_INDEX")) {
    parse_int("PRIMER_FIRST_BASE_INDEX", datum, &pa->first_base_index, parse_err);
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
  COMPARE_INT("PRIMER_MIN_QUALITY", pa->p_args.min_quality);
  COMPARE_INT("PRIMER_MIN_END_QUALITY", pa->p_args.min_end_quality);
  if (COMPARE("PRIMER_MIN_THREE_PRIME_DISTANCE")) {
    parse_int("PRIMER_MIN_THREE_PRIME_DISTANCE", datum, &(min_three_prime_distance), parse_err);
    /* check if specific tag also specified - error in this case */
    if (rec->min_3_prime_distance_specific == 1) {
      pr_append_new_chunk(glob_err,
                          "Both PRIMER_MIN_THREE_PRIME_DISTANCE and PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE, "
                          "PRIMER_INTERNAL_MIN_THREE_PRIME_DISTANCE or PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE specified");
    } else {
      rec->min_3_prime_distance_global = 1;
      /* This tag has no setting of its own */
      pa->min_left_three_prime_distance = min_three_prime_distance;
      pa->min_internal_three_prime_distance = min_three_prime_distance;
      pa->min_right_three_prime_distance = min_three_prime_distance;
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE")) {
    parse_int("PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE", datum, &(pa->min_left_three_prime_distance), parse_err);
    /* check if global tag also specified - error in this case */
    if (rec->min_3_prime_distance_global == 1) {
      pr_append_new_chunk(glob_err,
                          "Both PRIMER_MIN_THREE_PRIME_DISTANCE and PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE specified");
    } else {
      rec->min_3_prime_distance_specific = 1;
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_INTERNAL_MIN_THREE_PRIME_DISTANCE")) {
    parse_int("PRIMER_INTERNAL_MIN_THREE_PRIME_DISTANCE", datum, &(pa->min_internal_three_prime_distance), parse_err);
    /* check if global tag also specified - error in this case */
    if (rec->min_3_prime_distance_global == 1) {
      pr_append_new_chunk(glob_err,
                          "Both PRIMER_MIN_THREE_PRIME_DISTANCE and PRIMER_INTERNAL_MIN_THREE_PRIME_DISTANCE specified");
    } else {
      rec->min_3_prime_distance_specific = 1;
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE")) {
    parse_int("PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE", datum, &(pa->min_right_three_prime_distance), parse_err);
    /* check if global tag also specified - error in this case */
    if (rec->min_3_prime_distance_global == 1) {
      pr_append_new_chunk(glob_err,
                          "Both PRIMER_MIN_THREE_PRIME_DISTANCE and PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE specified");
    } else {
      rec->min_3_prime_distance_specific = 1;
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
    parse_int("PRIMER_MIN_5_PRIME_OVERLAP_OF_JUNCTION", datum,
              &pa->p_args.min_5_prime_overlap_of_junction, parse_err);
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_MIN_3_PRIME_OVERLAP_OF_JUNCTION")) {
    parse_int("PRIMER_MIN_3_PRIME_OVERLAP_OF_JUNCTION", datum,
              &pa->p_args.min_3_prime_overlap_of_junction, parse_err);
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_INTERNAL_MIN_5_PRIME_OVERLAP_OF_JUNCTION")) {
    parse_int("PRIMER_INTERNAL_MIN_5_PRIME_OVERLAP_OF_JUNCTION", datum,
              &pa->o_args.min_5_prime_overlap_of_junction, parse_err);
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_INTERNAL_MIN_3_PRIME_OVERLAP_OF_JUNCTION")) {
    parse_int("PRIMER_INTERNAL_MIN_3_PRIME_OVERLAP_OF_JUNCTION", datum,
              &pa->o_args.min_3_prime_overlap_of_junction, parse_err);
    return P3_EXIT_OK;
  }
  COMPARE_AND_MALLOC("PRIMER_TASK", rec->task);
  COMPARE_INT_0_OR_1("PRIMER_PICK_RIGHT_PRIMER", pa->pick_right_primer);
  COMPARE_INT_0_OR_1("PRIMER_PICK_INTERNAL_OLIGO", pa->pick_internal_oligo);
  COMPARE_INT_0_OR_1("PRIMER_PICK_LEFT_PRIMER", pa->pick_left_primer);

  COMPARE_INT_0_OR_1("PRIMER_INTERNAL_REV_COMP_G_RICH",
                     pa->rev_comp_internal_oligo_g_c);
  COMPARE_INT_0_OR_1("PRIMER_INTERNAL_NO_5_PRIME_G", pa->no_internal_oligo_5_G);

  COMPARE_INT("PRIMER_INTERNAL_OPT_SIZE", pa->o_args.opt_size);
  COMPARE_INT("PRIMER_INTERNAL_MAX_SIZE", pa->o_args.max_size);
  COMPARE_INT("PRIMER_INTERNAL_MIN_SIZE", pa->o_args.min_size);
  COMPARE_INT("PRIMER_INTERNAL_MAX_POLY_X", pa->o_args.max_poly_x);
  COMPARE_FLOAT("PRIMER_INTERNAL_OPT_TM", pa->o_args.opt_tm);
  COMPARE_FLOAT("PRIMER_INTERNAL_OPT_GC_PERCENT",
                pa->o_args.opt_gc_content);
  COMPARE_FLOAT("PRIMER_INTERNAL_MAX_TM", pa->o_args.max_tm);
  COMPARE_FLOAT("PRIMER_INTERNAL_MIN_TM", pa->o_args.min_tm);
  COMPARE_FLOAT("PRIMER_INTERNAL_OPT_BOUND", pa->o_args.opt_bound);
  COMPARE_FLOAT("PRIMER_INTERNAL_MAX_BOUND", pa->o_args.max_bound);
  COMPARE_FLOAT("PRIMER_INTERNAL_MIN_BOUND", pa->o_args.min_bound);
  COMPARE_FLOAT("PRIMER_INTERNAL_MIN_GC", pa->o_args.min_gc);
  COMPARE_FLOAT("PRIMER_INTERNAL_MAX_GC", pa->o_args.max_gc);
  COMPARE_FLOAT("PRIMER_INTERNAL_SALT_MONOVALENT",
                    pa->o_args.salt_conc);
  COMPARE_FLOAT("PRIMER_INTERNAL_SALT_DIVALENT",
                pa->o_args.divalent_conc);
  COMPARE_FLOAT("PRIMER_INTERNAL_DNTP_CONC",
                pa->o_args.dntp_conc);
  COMPARE_FLOAT("PRIMER_INTERNAL_DNA_CONC", pa->o_args.dna_conc);
  COMPARE_FLOAT("PRIMER_INTERNAL_DMSO_CONC", pa->o_args.dmso_conc);
  COMPARE_FLOAT("PRIMER_INTERNAL_DMSO_FACTOR", pa->o_args.dmso_fact);
  COMPARE_FLOAT("PRIMER_INTERNAL_FORMAMIDE_CONC", pa->o_args.formamide_conc);
  COMPARE_INT("PRIMER_INTERNAL_MAX_NS_ACCEPTED", pa->o_args.num_ns_accepted);
  COMPARE_INT("PRIMER_INTERNAL_MIN_QUALITY", pa->o_args.min_quality);
  COMPARE_FLOAT("PRIMER_INTERNAL_MAX_SELF_ANY",
                pa->o_args.max_self_any);

  COMPARE_FLOAT_USE_FN("PRIMER_INTERNAL_MAX_SELF_END",
                       p3_set_gs_primer_internal_oligo_self_end);

  COMPARE_FLOAT("PRIMER_INTERNAL_MAX_SELF_ANY_TH",
                       pa->o_args.max_self_any_th);
  COMPARE_FLOAT("PRIMER_INTERNAL_MAX_SELF_END_TH",
                             pa->o_args.max_self_end_th);
  COMPARE_FLOAT("PRIMER_INTERNAL_MAX_HAIRPIN_TH",
                           pa->o_args.max_hairpin_th);
  COMPARE_FLOAT("PRIMER_MAX_LIBRARY_MISPRIMING",
                pa->p_args.max_repeat_compl);
  COMPARE_FLOAT("PRIMER_INTERNAL_MAX_LIBRARY_MISHYB",
                pa->o_args.max_repeat_compl);
  COMPARE_FLOAT("PRIMER_PAIR_MAX_LIBRARY_MISPRIMING",
                pa->pair_repeat_compl);
  /* Mispriming / mishybing in the template. */
  COMPARE_FLOAT("PRIMER_MAX_TEMPLATE_MISPRIMING",
                pa->p_args.max_template_mispriming);
  COMPARE_FLOAT("PRIMER_MAX_TEMPLATE_MISPRIMING_TH",
                      pa->p_args.max_template_mispriming_th);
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
    if (rec->repeat_file_path != NULL) {
      pr_append_new_chunk(glob_err,
                          "Duplicate PRIMER_MISPRIMING_LIBRARY tag");
      free(rec->repeat_file_path);
      rec->repeat_file_path = NULL;
    } else {
      return copy_value(&rec->repeat_file_path, datum);
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_INTERNAL_MISHYB_LIBRARY")) {
    if (rec->int_repeat_file_path != NULL) {
      pr_append_new_chunk(glob_err,
                          "Duplicate PRIMER_INTERNAL_MISHYB_LIBRARY tag");
      free(rec->int_repeat_file_path);
      rec->int_repeat_file_path = NULL;
    } else {
      return copy_value(&rec->int_repeat_file_path, datum);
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
    parse_int("PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT", datum, &pa->thermodynamic_oligo_alignment, parse_err);
    if (pa->thermodynamic_oligo_alignment != 0 && pa->thermodynamic_oligo_alignment != 1)
      pr_append_new_chunk(glob_err, "Illegal value for PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT");
    return P3_EXIT_OK;
  }
  COMPARE_INT_0_OR_1("PRIMER_THERMODYNAMIC_TEMPLATE_ALIGNMENT", pa->thermodynamic_template_alignment);
  if (COMPARE("PRIMER_THERMODYNAMIC_PARAMETERS_PATH")) {
    /* An empty value means the built-in tables: they replace the
       tables loaded by an earlier record or the settings file */
    if (datum_len == 0) {
      thal_free_parameters(&pa->thermodynamic_parameters);
      thal_restore_default_values();
      return P3_EXIT_OK;
    }
    thal_results o;
    errno = 0;
    if (thal_load_parameters(datum, &pa->thermodynamic_parameters, &o) == -1
        || get_thermodynamic_values(&pa->thermodynamic_parameters, &o)) {
      if (errno == ENOMEM) {
        return P3_EXIT_OUT_OF_MEMORY;
      }
      pr_append_new_chunk(glob_err, o.msg);
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_MASK_KMERLIST_PATH")) {
    /* An empty value means the default directories: before the next
       masking they are searched again and the lists loaded again */
    if (datum_len == 0) {
      if (kmer_lists_path != NULL) {
        free(kmer_lists_path);
        kmer_lists_path = NULL;
        pa->masking_parameters_changed = 1;
      }
      return P3_EXIT_OK;
    }
    /* A changed path replaces the old one (or the default directory)
       and the lists are loaded again */
    if (kmer_lists_path == NULL || strcmp(kmer_lists_path, datum)) {
      free(kmer_lists_path);
      pa->masking_parameters_changed = 1;
      return copy_value(&kmer_lists_path, datum);
    }
    return P3_EXIT_OK;
  }
  /* added by A. Untergasser */
  COMPARE_INT_0_OR_1("PRIMER_SECONDARY_STRUCTURE_ALIGNMENT",
                     pa->show_secondary_structure_alignment);
  OVERWRITE_COMPARE_AND_MALLOC("PRIMER_MUST_MATCH_FIVE_PRIME", pa->p_args.must_match_five_prime);
  OVERWRITE_COMPARE_AND_MALLOC("PRIMER_MUST_MATCH_THREE_PRIME", pa->p_args.must_match_three_prime);
  OVERWRITE_COMPARE_AND_MALLOC("PRIMER_INTERNAL_MUST_MATCH_FIVE_PRIME", pa->o_args.must_match_five_prime);
  OVERWRITE_COMPARE_AND_MALLOC("PRIMER_INTERNAL_MUST_MATCH_THREE_PRIME", pa->o_args.must_match_three_prime);
  /* weights for objective functions  */
  COMPARE_FLOAT("PRIMER_WT_TM_GT", pa->p_args.weights.temp_gt);
  COMPARE_FLOAT("PRIMER_WT_TM_LT", pa->p_args.weights.temp_lt);
  COMPARE_FLOAT("PRIMER_WT_BOUND_GT", pa->p_args.weights.bound_gt);
  COMPARE_FLOAT("PRIMER_WT_BOUND_LT", pa->p_args.weights.bound_lt);
  COMPARE_FLOAT("PRIMER_WT_GC_PERCENT_GT", pa->p_args.weights.gc_content_gt);
  COMPARE_FLOAT("PRIMER_WT_GC_PERCENT_LT", pa->p_args.weights.gc_content_lt);
  COMPARE_FLOAT("PRIMER_WT_SIZE_LT", pa->p_args.weights.length_lt);
  COMPARE_FLOAT("PRIMER_WT_SIZE_GT", pa->p_args.weights.length_gt);
  COMPARE_FLOAT("PRIMER_WT_SELF_ANY", pa->p_args.weights.compl_any);
  COMPARE_FLOAT("PRIMER_WT_SELF_END", pa->p_args.weights.compl_end);
  COMPARE_FLOAT("PRIMER_WT_SELF_ANY_TH", pa->p_args.weights.compl_any_th);
  COMPARE_FLOAT("PRIMER_WT_SELF_END_TH", pa->p_args.weights.compl_end_th);
  COMPARE_FLOAT("PRIMER_WT_HAIRPIN_TH", pa->p_args.weights.hairpin_th);
  COMPARE_FLOAT("PRIMER_WT_NUM_NS", pa->p_args.weights.num_ns);
  COMPARE_FLOAT("PRIMER_WT_LIBRARY_MISPRIMING", pa->p_args.weights.repeat_sim);
  COMPARE_FLOAT("PRIMER_WT_SEQ_QUAL", pa->p_args.weights.seq_quality);
  COMPARE_FLOAT("PRIMER_WT_END_QUAL", pa->p_args.weights.end_quality);
  COMPARE_FLOAT("PRIMER_WT_POS_PENALTY", pa->p_args.weights.pos_penalty);
  COMPARE_FLOAT("PRIMER_WT_END_STABILITY",
                pa->p_args.weights.end_stability);
  COMPARE_FLOAT("PRIMER_WT_TEMPLATE_MISPRIMING",
                pa->p_args.weights.template_mispriming);
  COMPARE_FLOAT("PRIMER_WT_TEMPLATE_MISPRIMING_TH",
                                    pa->p_args.weights.template_mispriming_th);
  COMPARE_FLOAT("PRIMER_WT_MASK_FAILURE_RATE",
                                          pa->p_args.weights.failure_rate);                        
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_TM_GT", pa->o_args.weights.temp_gt);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_TM_LT", pa->o_args.weights.temp_lt);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_BOUND_GT", pa->o_args.weights.bound_gt);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_BOUND_LT", pa->o_args.weights.bound_lt);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_GC_PERCENT_GT", pa->o_args.weights.gc_content_gt);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_GC_PERCENT_LT", pa->o_args.weights.gc_content_lt);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_SIZE_LT", pa->o_args.weights.length_lt);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_SIZE_GT", pa->o_args.weights.length_gt);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_SELF_ANY", pa->o_args.weights.compl_any);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_SELF_END", pa->o_args.weights.compl_end);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_SELF_ANY_TH", pa->o_args.weights.compl_any_th);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_SELF_END_TH", pa->o_args.weights.compl_end_th);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_HAIRPIN_TH", pa->o_args.weights.hairpin_th);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_NUM_NS", pa->o_args.weights.num_ns);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_LIBRARY_MISHYB", pa->o_args.weights.repeat_sim);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_SEQ_QUAL", pa->o_args.weights.seq_quality);
  COMPARE_FLOAT("PRIMER_INTERNAL_WT_END_QUAL", pa->o_args.weights.end_quality);

  COMPARE_FLOAT("PRIMER_PAIR_WT_PR_PENALTY", 
                pa->pr_pair_weights.primer_quality);
  COMPARE_FLOAT("PRIMER_PAIR_WT_IO_PENALTY",
                pa->pr_pair_weights.io_quality);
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
                parse_int("PRIMER_MASK_TEMPLATE", datum, &pa->mask_template, parse_err);
                if (pa->mask_template != 0 && pa->mask_template != 1)
                  pr_append_new_chunk(glob_err, "Illegal value for PRIMER_MASK_TEMPLATE");
                /* Load the lists for each record with this tag, also if path
                   and prefix are unchanged */
                pa->masking_parameters_changed = pa->mask_template;
                return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_MASK_FAILURE_RATE")) {
    parse_double("PRIMER_MASK_FAILURE_RATE", datum, &pa->mp.failure_rate, parse_err);
    /* 0 would switch off the masking: the masker uses it to mark the
       absolute cutoff of primer3_masker -a. The negated test also
       rejects NaN. */
    if (!(pa->mp.failure_rate > 0.0 && pa->mp.failure_rate <= 1.0)) {
      pr_append_new_chunk(glob_err, "PRIMER_MASK_FAILURE_RATE must be > 0 and <= 1");
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_MASK_5P_DIRECTION")) {
    parse_int("PRIMER_MASK_5P_DIRECTION", datum, &pa->mp.nucl_masked_in_5p_direction, parse_err);
    if (pa->mp.nucl_masked_in_5p_direction < 0
        || pa->mp.nucl_masked_in_5p_direction > MAX_NUCL_MASKED_5P) {
      pr_append_new_chunk(glob_err, "PRIMER_MASK_5P_DIRECTION must be between 0 and 32");
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_MASK_3P_DIRECTION")) {
    parse_int("PRIMER_MASK_3P_DIRECTION", datum, &pa->mp.nucl_masked_in_3p_direction, parse_err);
    if (pa->mp.nucl_masked_in_3p_direction < 0
        || pa->mp.nucl_masked_in_3p_direction > MAX_NUCL_MASKED) {
      pr_append_new_chunk(glob_err, "PRIMER_MASK_3P_DIRECTION must be between 0 and 5000");
    }
    return P3_EXIT_OK;
  }
  if (COMPARE("PRIMER_MASK_KMERLIST_PREFIX")) {
    if (pa->mp.list_prefix == NULL
        || strcmp(pa->mp.list_prefix, datum)) {
      free(pa->mp.list_prefix);
      pa->masking_parameters_changed = 1;
      return copy_value(&pa->mp.list_prefix, datum);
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
  if (rec->task != NULL) {
    if (p3_set_gs_primer_task(pa, rec->task) != 0) {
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
    pa->saved_pick_intl = pa->pick_internal_oligo;
    pa->saved_pick_valid = 1;
    pa->pick_left_primer = (sa->left_input != NULL);
    pa->pick_right_primer = (sa->right_input != NULL);
    pa->pick_internal_oligo = (sa->internal_input != NULL);
  }

  /* Libraries given as sequences */
  if (complete_library(rec, "PRIMER_MISPRIMING_LIBRARY",
                       &rec->repeat_file_path,
                       &pa->p_args.repeat_lib) != P3_EXIT_OK
      || complete_library(rec, "PRIMER_INTERNAL_MISHYB_LIBRARY",
                          &rec->int_repeat_file_path,
                          &pa->o_args.repeat_lib) != P3_EXIT_OK) {
    return P3_EXIT_OUT_OF_MEMORY;
  }

  /* The library files are read only now, after the last line of the record:
     read_and_create_seq_lib() uses p3_read_line(), too, and would overwrite
     the line on which read_lines() is working. */

  /* Read in the repeat libraries; an empty path means no library */
  if (NULL != rec->repeat_file_path) {
    p3_set_gs_primer_mispriming_library(pa, rec->repeat_file_path);
    if (pa->p_args.repeat_lib_out_of_memory) {
      return P3_EXIT_OUT_OF_MEMORY;
    }
    if (NULL != pa->p_args.repeat_lib
        && pa->p_args.repeat_lib->error.data != NULL) {
      pr_append_new_chunk(glob_err, pa->p_args.repeat_lib->error.data);
    }
  }

  /* Read in the repeat libraries for internal oligo */
  if (NULL != rec->int_repeat_file_path) {
    p3_set_gs_primer_internal_oligo_mishyb_library(pa,
                                                   rec->int_repeat_file_path);
    if (pa->o_args.repeat_lib_out_of_memory) {
      return P3_EXIT_OUT_OF_MEMORY;
    }
    if (NULL != pa->o_args.repeat_lib
        && pa->o_args.repeat_lib->error.data != NULL) {
      pr_append_new_chunk(glob_err, pa->o_args.repeat_lib->error.data);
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
    return &rec->pa->p_args.repeat_lib;
  }
  if (NULL != tag && !strcmp(tag, "PRIMER_INTERNAL_MISHYB_LIBRARY")) {
    return &rec->pa->o_args.repeat_lib;
  }
  pr_append_new_chunk(rec->glob_err, "Unknown library \"");
  if (NULL != tag) {
    pr_append(rec->glob_err, tag);
  }
  pr_append(rec->glob_err, "\"");
  return NULL;
}

/* Add the reverse complements to a library from p3_init_library(). An
   empty library means no library. file_path is the value of the tag, NULL
   without it. Returns P3_EXIT_OK or P3_EXIT_OUT_OF_MEMORY. */
static int
complete_library(p3_record_state *rec, const char *tag,
                 char **file_path, seq_lib **lib)
{
  if (NULL == *lib || NULL != (*lib)->rev_compl_seqs) {
    return P3_EXIT_OK;  /* No library, or one that is complete */
  }
  if (NULL != *file_path && '\0' != **file_path) {
    pr_append_new_chunk(rec->glob_err, tag);
    pr_append(rec->glob_err, " is given both as a file and as sequences");
    return P3_EXIT_OK;
  }
  /* An empty tag would delete the new library */
  free(*file_path);
  *file_path = NULL;
  if (seq_lib_num_seq(*lib) == 0) {
    destroy_seq_lib(*lib);
    *lib = NULL;
    return P3_EXIT_OK;
  }
  return seq_lib_add_rev_compl(*lib);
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
  pa->mp.window_size = DEFAULT_WORD_LEN_2;
  if (pa->mp.fp != NULL
      && (!pa->kmer_lists_loaded || !pa->masking_parameters_changed)) {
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

  delete_formula_parameters(pa->mp.fp, pa->mp.nlists);
  pa->mp.fp = create_default_formula_parameters(pa->mp.list_prefix,
                                                kmer_lists_path,
                                                rec->glob_err);
  pa->kmer_lists_loaded = 1;
  pa->masking_parameters_changed = 0;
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
  struct stat st;

  if (kmer_lists_path != NULL) {
    return P3_EXIT_OK;
  }
  if ((stat("../kmer_lists", &st) == 0) && S_ISDIR(st.st_mode)) {
    return copy_value(&kmer_lists_path, "../kmer_lists/");
  }
  if ((stat("/opt/kmer_lists", &st) == 0) && S_ISDIR(st.st_mode)) {
    return copy_value(&kmer_lists_path, "/opt/kmer_lists/");
  }
  /* no default directory found */
  return P3_EXIT_OK;
}

/* The result of a record with an error in its tags. Returns NULL if
   memory runs out. */
static p3retval *
retval_with_error(const char *glob_err, const char *per_sequence_err)
{
  p3retval *retval = create_p3retval();

  if (NULL == retval) {
    return NULL;
  }
  retval->tag_error = 1;
  if (pr_append_new_chunk_external(&retval->glob_err, glob_err)
      || pr_append_new_chunk_external(&retval->per_sequence_err,
                                      per_sequence_err)) {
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
   of one record and store the tags in rec. res can be NULL. */
static int
read_lines(FILE *file_input,
           p3_record_state *rec,
           int strict_tags,
           int echo_output, /* should be echo_input */
           const p3_file_type file_type,
           read_boulder_record_results *res)
{
  p3_global_settings *pa = rec->pa;
  pr_append_str *glob_err = rec->glob_err;
  int tag_status;
  int read_status;
  int data_found = 0;
  int num_bad_lines = 0;  /* Lines without '=' or with an unknown tag */
  char summary[100];
  char *s, *datum;

  while (((s = p3_read_line(file_input)) != NULL) && (strcmp(s,"="))) {
    /* If we are reading from a settings file, then skip every 
       line except those beginning "PRIMER_" or "P3_FILE_ID".
       Hint: strncmp returns 0 if both strings are equal */
     if (file_type == settings 
         && strncmp(s, "PRIMER_", 7) /* "s does not begin with 'PRIMER_'" */
         && strncmp(s, "P3_FILE_ID", 10) /* "s does not begin with
                                            'P3_FILE_ID'" */
         ) {
      continue;
    }

    data_found = 1;
    /* Print out the input */
    if (echo_output) printf("%s\n", s);
    if ((datum = strchr(s,'=')) == NULL) {
      /* The input line is illegal because it has no
       * "=" in it, but we still will read to the end
       * of the record. */
      num_bad_lines++;
      if (num_bad_lines <= MAX_LISTED_LINES) {
        add_bad_line(glob_err, "Input line with no '=': ", s);
      }
      continue;
    } 
    /* Cut the line at the "=": s is now the tag, datum the value */
    *datum = '\0';
    datum++;

    if (file_type == settings && !strcmp(s, "P3_FILE_ID")) {
      continue;
    }

    tag_status = p3_set_tag(rec, s, datum);
    if (tag_status == P3_EXIT_OUT_OF_MEMORY) {
      return P3_EXIT_OUT_OF_MEMORY;
    }
    /*  Complain about unrecognized tags */
    if (tag_status == P3_UNKNOWN_TAG && strict_tags == 1) {
      num_bad_lines++;
      if (num_bad_lines <= MAX_LISTED_LINES) {
        *(datum - 1) = '=';  /* s is the whole line again */
        add_bad_line(glob_err, "Unrecognized tag: ", s);
      }
    }
    /* These two are also returned in res */
    if (NULL != res && !strcmp(s, "P3_FILE_FLAG")) {
      res->file_flag = pa->file_flag;
    } else if (NULL != res && !strcmp(s, "PRIMER_EXPLAIN_FLAG")) {
      res->explain_flag = pa->explain_flag;
    }
  }  /* End of the loop over the lines */

  /* Check if the record was terminated by "=" */
  if (NULL == s) { /* End of file or read error. */
    rec->ended = 1;  /* The tags of an incomplete record are not applied */
    read_status = read_line_error(glob_err, NULL);
    if (!read_status && data_found) {
      if (file_type == settings) {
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
    snprintf(summary, sizeof(summary),
             "only the first %d of %d bad lines are listed",
             MAX_LISTED_LINES, num_bad_lines);
    pr_append_new_chunk(glob_err, summary);
  }
  return check_memory(rec, read_status);
}

/*
 * See read_boulder.h for description.
 */
int
read_boulder_record(FILE *file_input,
                    const int *strict_tags,
                    int   echo_output, /* should be echo_input */
                    const p3_file_type file_type,
                    p3_global_settings *pa,
                    seq_args *sa,
                    pr_append_str *glob_err,  /* Really should be called fatal_parse_err */
                    pr_append_str *nonfatal_parse_err,
                    pr_append_str *warnings,
                    read_boulder_record_results *res)
{
  p3_record_state *rec = p3_begin_record(pa, sa, glob_err, nonfatal_parse_err);
  int read_status;

  if (NULL == rec) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  read_status = read_lines(file_input, rec, *strict_tags, echo_output,
                           file_type, res);
  p3_destroy_record(rec);
  return read_status;
}

/*
 * See read_boulder.h for description.
 */
int
p3_read_record(FILE *file_input,
               p3_record_state *rec,
               int strict_tags,
               int echo_input)
{
  if (NULL == rec || rec->out_of_memory) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  return read_lines(file_input, rec, strict_tags, echo_input,
                    all_parameters, NULL);
}

/* Add a message with the start of the line to err */
static void
add_bad_line(pr_append_str *err, const char *message, const char *line)
{
  char start[MAX_LISTED_LENGTH + 1];
  size_t length = strlen(line);

  pr_append_new_chunk(err, message);
  if (length <= MAX_LISTED_LENGTH) {
    pr_append(err, line);
    return;
  }
  length = MAX_LISTED_LENGTH;
  /* Do not cut inside a UTF-8 character */
  while (length > 0 && ((unsigned char) line[length] & 0xC0) == 0x80) {
    length--;
  }
  memcpy(start, line, length);
  start[length] = '\0';
  pr_append(err, start);
  pr_append(err, "...");
}

static void
pr_append2(pr_append_str *err,
           const char* s1, 
           const char* s2) {
    pr_append_new_chunk(err, s1);
    pr_append(err, s2);
}  

/* The work of read_p3_file(), after the file was opened */
static int 
read_open_p3_file(FILE *file,
                  const char *file_name,
                  const p3_file_type expected_file_type,
                  int echo_output,
                  int strict_tags,
                  p3_global_settings *pa, 
                  seq_args *sa,
                  pr_append_str *fatal_err,
                  pr_append_str *nonfatal_err,
                  pr_append_str *warnings,
                  read_boulder_record_results *read_boulder_record_res) 
{
  int ret_par = 0;
  char *line1;
  char *line2;
  char *line3;
  p3_file_type file_type = all_parameters;
    
  /* Parse and interpret the first 3 lines */

  /* Line 1 */
  line1 = p3_read_line(file);
  if (!line1 && read_line_error(fatal_err, file_name)) {
    return ret_par;
  }
  if (!line1) {
    pr_append2(fatal_err, 
               "Settings file is empty: ", 
               file_name);
    return ret_par;
  }
  if ((strcmp(line1,"Primer3 File - http://primer3.org") != 0) &&
      (strcmp(line1,"Primer3 File - http://primer3.sourceforge.net") != 0)) {
      pr_append2(fatal_err,
                 "First line must be \"Primer3 File - http://primer3.org\" in ",
                 file_name);
      return ret_par;
  }

  /* Line 2 */
  line2 = p3_read_line(file);
  if (!line2 && read_line_error(fatal_err, file_name)) {
    return ret_par;
  }
  if (!line2) {
    pr_append2(fatal_err, 
               "Incorrect file format (too few lines) in ", 
               file_name);
    return ret_par;
  }
  if (!strcmp(line2,"P3_FILE_TYPE=all_parameters")) {
    file_type = all_parameters;
  } else if (!strcmp(line2,"P3_FILE_TYPE=sequence")) {
    file_type = sequence;
  } else if (!strcmp(line2,"P3_FILE_TYPE=settings")) {
    file_type = settings;
  } else {
    pr_append2(fatal_err, 
               "Unknown file type at line 2 (line2='", line2);
    pr_append(fatal_err, "') in ");
    pr_append(fatal_err, file_name);
    return ret_par;
  }
  if (echo_output) {
    printf("P3_SETTINGS_FILE_USED=%s\n", file_name);
    printf("%s\n", line2);
  }

  /* Line 3 */
  line3 = p3_read_line(file);
  if (!line3 && read_line_error(fatal_err, file_name)) {
    return ret_par;
  }
  if (!line3) {
    pr_append2(fatal_err, 
               "Incorrect file format (too few lines) in ", 
               file_name);
      return ret_par;
  }
  if (strcmp(line3, "")) {
    pr_append2(fatal_err, "Line 3 must be empty in ",
               file_name);
    return ret_par;
  }

  /* Another type than the expected one gives only a warning. main() prints it
     with the first record, so that no extra output record is written. The
     lines are read as the expected type. */
  if (file_type != expected_file_type){
    pr_append2(warnings, "Unexpected P3_FILE_TYPE in ", file_name);
  }

  /* read the file */
  ret_par = read_boulder_record(file, &strict_tags,
                                echo_output, expected_file_type,
                                pa, sa, fatal_err, 
                                nonfatal_err, warnings, 
                                read_boulder_record_res);
  if (echo_output) printf("P3_SETTINGS_FILE_END=\n");
  /* The end of the file came before any setting and without "=" */
  if (ret_par == 0 && pr_is_empty(fatal_err)) {
    pr_append_new_chunk(fatal_err, "Settings file not terminated by '='");
  }
  /* A second record would be ignored */
  if (ret_par == 1 && expected_file_type == settings
      && pr_is_empty(fatal_err)) {
    const char *rest = p3_read_line(file);
    while (rest != NULL && strspn(rest, " \t") == strlen(rest)) {
      rest = p3_read_line(file);
    }
    if (rest != NULL) {
      pr_append_new_chunk(fatal_err, "Settings file has data after '='");
    } else {
      read_line_error(fatal_err, file_name);
    }
  }
  
  return ret_par;
}

/*
 * See read_boulder.h for description.
 */
int 
read_p3_file(const char *file_name,
             const p3_file_type expected_file_type,
             int echo_output,
             int strict_tags,
             p3_global_settings *pa, 
             seq_args *sa,
             pr_append_str *fatal_err,
             pr_append_str *nonfatal_err,
             pr_append_str *warnings,
             read_boulder_record_results *read_boulder_record_res) 
{
  FILE *file;
  int ret_par = 0;

  /* Open the file */
  if (NULL == file_name) {
    pr_append_new_chunk(fatal_err, "No file name given");
  } else if (!(file = fopen(file_name,"r"))) {
    if (errno == ENOMEM) {
      return P3_EXIT_OUT_OF_MEMORY;
    }
    pr_append2(fatal_err, "Cannot open ", file_name);
  } else {
    ret_par = read_open_p3_file(file, file_name, expected_file_type,
                                echo_output, strict_tags, pa, sa,
                                fatal_err, nonfatal_err, warnings,
                                read_boulder_record_res);
    fclose(file);
  }
  if (fatal_err->out_of_memory || nonfatal_err->out_of_memory
      || warnings->out_of_memory) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  return ret_par;
}

static void
tag_syntax_error(const char *tag_name, const char *datum,
                 pr_append_str *err)
{
    pr_append_new_chunk(err, "Illegal ");
    pr_append(err, tag_name);
    pr_append(err, " value: ");
    pr_append(err, datum);
}

/* Read the number in datum into *out; only spaces and tabs may follow it. An
   error is a message in err; *out is 0 then, or the number if something else
   follows it. */
static void
parse_double(const char *tag_name, const char *datum,
             double *out, pr_append_str *err)
{
    char *nptr;
    *out = strtod(datum, &nptr);
    if (nptr == datum || !isfinite(*out)) {
        /* Empty string, complete junk, nan or inf. */
        tag_syntax_error(tag_name, datum, err);
        *out = 0.0;
        return;
    }
    /* Look for trailing junk. */
    while (*nptr != '\n' && *nptr != '\0') {
        if (*nptr != ' ' && *nptr != '\t') {
            tag_syntax_error(tag_name, datum, err);
            break;
        }
        nptr++;
    }
}

/* The same for an int. A number that does not fit leaves *out unchanged. */
static void
parse_int(const char *tag_name, const char *datum,
          int *out, pr_append_str *err)
{
    char *nptr;
    long tlong;
    errno = 0;
    tlong = strtol(datum, &nptr, 10);
    if (errno == ERANGE || tlong > INT_MAX || tlong < INT_MIN) {
        tag_syntax_error(tag_name, datum, err);
        pr_append(err, " (value too large or too small)");
        return;
    }
    *out = tlong;
    if (nptr == datum) {
        /* Empty string or complete junk. */
        tag_syntax_error(tag_name, datum, err);
        return;
    }
    /* Look for trailing junk. */
    while (*nptr != '\n' && *nptr != '\0') {
        if (*nptr != ' ' && *nptr != '\t') {
            tag_syntax_error(tag_name, datum, err);
            break;
        }
        nptr++;
    }
}

/* 
 * For correct input, return a pointer to the first non-tab, non-space
 * character after the second integer, and place the integers in out1 and
 * out2.  On incorrect input, return NULL;
 */
static const char *
parse_int_pair(const char    *tag_name, const char *datum,
               char          sep,              /* The separator, e.g. ',' or '-'. */
               int           *out1, int *out2, /* The 2 integers. */
               pr_append_str *err)             /* Error messages. */
{
    char *nptr, *tmp;
    long tlong;
    errno = 0;
    tlong = strtol(datum, &nptr, 10);
    if (errno == ERANGE || tlong > INT_MAX || tlong < INT_MIN) {
        tag_syntax_error(tag_name, datum, err);
        pr_append(err, " (value too large or too small)");
        return NULL;
    }
    *out1 = tlong;
    if (nptr == datum) {
        tag_syntax_error(tag_name, datum, err);
        return NULL;
    }
    while (' ' == *nptr || '\t' == *nptr) nptr++;
    if (sep != *nptr) {
        tag_syntax_error(tag_name, datum, err);
        return NULL;
    }
    nptr++; /* Advance past separator. */
    while (' ' == *nptr || '\t' == *nptr) nptr++;
    tmp = nptr;
    errno = 0;
    tlong = strtol(tmp, &nptr, 10);
    if (errno == ERANGE || tlong > INT_MAX || tlong < INT_MIN) {
        tag_syntax_error(tag_name, datum, err);
        pr_append(err, " (value too large or too small)");
        return NULL;
    }
    *out2 = tlong;
    if (nptr == tmp) {
        tag_syntax_error(tag_name, datum, err);
        return NULL;
    }
    while (' ' == *nptr || '\t' == *nptr) nptr++;

    return nptr;
}

/* Add the intervals of a tag, "start,length" separated by spaces, to
   interval_arr; those of an earlier tag of the same name are kept. The
   positions stay as given. Errors are messages in err. */
static void
parse_interval_list(const char *tag_name,
                    const char *datum,
                    interval_array_t2 *interval_arr,
                    pr_append_str *err)
{
  const char *p = datum;
  int i1, i2;
  int ret = 0;
  while (' ' == *p || '\t' == *p) p++;
  while (*p != '\0' && *p != '\n') {
    p = parse_int_pair(tag_name, p, ',', &i1, &i2, err);
    if (NULL == p) return;
    ret = p3_add_to_interval_array(interval_arr, i1, i2);
    if (ret) {
      pr_append_new_chunk(err, "Too many elements for tag ");
      pr_append(err, tag_name); return;
    }
  }
}

/*
 * For correct input, return a pointer to the first non-tab, non-space
 * character after the fourth integer and after the separator sep2, and
 * place the integers in out1, out2, out3 and out4. On incorrect input,
 * return NULL; If any of the 4 integers is not specified, the
 * corresponding output value will be -1. A pair (start and length)
 * is given completely or left empty completely; with a negative
 * PRIMER_FIRST_BASE_INDEX, -1 is a valid start.
 */
static const char *
parse_2_int_pair(const char    *tag_name, const char *datum,
                 char          sep,              /* The separator between 2 numbers, e.g. ',' or '-'. */
                 char          sep2,             /* Separator between 2 intervals */
                 int           *out1, int *out2, 
                 int           *out3, int *out4, /* The 4 integers. */
                 pr_append_str *err)             /* Error messages. */
{
    char *nptr, *tmp;
    long tlong;
    int empty1 = 0, empty2 = 0, empty3 = 0, empty4 = 0;

    nptr = (char *) datum;  /* strtol() needs a char *; it changes nothing */

    if (*nptr == sep) {
      *out1 = -1;
      empty1 = 1;
    } else {
      errno = 0;
      tlong = strtol(datum, &nptr, 10);
      if (errno == ERANGE || tlong > INT_MAX || tlong < INT_MIN) {
        tag_syntax_error(tag_name, datum, err);
        pr_append(err, " (value too large or too small)");
        return NULL;
      }
      *out1 = tlong;
      if (nptr == datum) {
        tag_syntax_error(tag_name, datum, err);
        return NULL;
      }
    }
    while (' ' == *nptr || '\t' == *nptr) nptr++;
    if (sep != *nptr) {
        tag_syntax_error(tag_name, datum, err);
        return NULL;
    }
    nptr++; /* Advance past separator. */
    while (' ' == *nptr || '\t' == *nptr) nptr++;
    tmp = nptr;
    if (*nptr == sep) {
      *out2 = -1;
      empty2 = 1;
    } else {
      errno = 0;
      tlong = strtol(tmp, &nptr, 10);
      if (errno == ERANGE || tlong > INT_MAX || tlong < INT_MIN) {
        tag_syntax_error(tag_name, datum, err);
        pr_append(err, " (value too large or too small)");
        return NULL;
      }
      *out2 = tlong;
      if (nptr == tmp) {
        tag_syntax_error(tag_name, datum, err);
        return NULL;
      }
    }
    /* Only one value of the pair is empty */
    if (empty1 != empty2) {
      tag_syntax_error(tag_name, datum, err);
      return NULL;
    }
    while (' ' == *nptr || '\t' == *nptr) nptr++;
    if (sep != *nptr) {
        tag_syntax_error(tag_name, datum, err);
        return NULL;
    }
    nptr++; /* Advance past separator. */
    while (' ' == *nptr || '\t' == *nptr) nptr++;
    tmp = nptr;
    if (*nptr == sep) {
      *out3 = -1;
      empty3 = 1;
    } else {
      errno = 0;
      tlong = strtol(tmp, &nptr, 10);
      if (errno == ERANGE || tlong > INT_MAX || tlong < INT_MIN) {
        tag_syntax_error(tag_name, datum, err);
        pr_append(err, " (value too large or too small)");
        return NULL;
      }
      *out3 = tlong;
      if (nptr == tmp) {
        tag_syntax_error(tag_name, datum, err);
        return NULL;
      }
    }
    while (' ' == *nptr || '\t' == *nptr) nptr++;
    if (sep != *nptr) {
        tag_syntax_error(tag_name, datum, err);
        return NULL;
    }
    nptr++; /* Advance past separator. */
    while (' ' == *nptr || '\t' == *nptr) nptr++;
    tmp = nptr;
    if ((*nptr == '\n') || (*nptr == '\0') || (*nptr == sep2)) {
      *out4 = -1;
      empty4 = 1;
    } else {
      errno = 0;
      tlong = strtol(tmp, &nptr, 10);
      if (errno == ERANGE || tlong > INT_MAX || tlong < INT_MIN) {
        tag_syntax_error(tag_name, datum, err);
        pr_append(err, " (value too large or too small)");
        return NULL;
      }
      *out4 = tlong;
      if (nptr == tmp) {
        tag_syntax_error(tag_name, datum, err);
        return NULL;
      }
    }
    /* Only one value of the pair is empty */
    if (empty3 != empty4) {
      tag_syntax_error(tag_name, datum, err);
      return NULL;
    }
    while (' ' == *nptr || '\t' == *nptr) nptr++;
    /* Should have reached an interval separator or end of line/string */
    if ((*nptr != sep2) && (*nptr != '\0') && (*nptr != '\n')) {
      tag_syntax_error(tag_name, datum, err);
      return NULL;
    }
    if (*nptr == sep2) {
      /* Advance past the interval separator */
      nptr++;
    }
    while (' ' == *nptr || '\t' == *nptr) nptr++;

    return nptr;
}

/* Read "left_start,left_length,right_start,right_length;..." into
   interval_arr. Unlike in parse_interval_list() the new list replaces an
   earlier one. An empty pair, as in ",,300,50", is stored as -1, -1. Errors
   are messages in err. */
static void
parse_2_interval_list(const char *tag_name,
                      const char *datum,
                      interval_array_t4 *interval_arr,
                      pr_append_str *err)
{
  const char *p = datum;
  int i1, i2, i3, i4;
  int ret = 0;

  interval_arr->count = 0;
  interval_arr->any_pair = 0;
  interval_arr->any_left = interval_arr->any_right = 0;

  while (' ' == *p || '\t' == *p) p++;
  while (*p != '\0' && *p != '\n') {
    p = parse_2_int_pair(tag_name, p, ',', ';', &i1, &i2, &i3, &i4, err);
    if (NULL == p) return;
    ret = p3_add_to_2_interval_array(interval_arr, i1, i2, i3, i4);
    if (ret == 1) {
      pr_append_new_chunk(err, "Too many elements for tag ");
      pr_append(err, tag_name); return;
    } else if (ret == 2) {
      pr_append_new_chunk(err, "Invalid range at tag ");
      pr_append(err, tag_name); return;
    }
  }
}

/* Returns the number of values read, 0 on a syntax error and for an
   empty list, and -1 if the list has more than max_count values. */
static int
parse_intron_list(const char *s,
                  int *list,
                  int *count,
                  int max_count)
{
  long t;
  char *p, *q;

  *count = 0;

  p = q = (char *) s;  /* strtol() needs a char *; it changes nothing */

  while (*q != '\0' && *q != '\n') {
    errno = 0;
    t = strtol(p, &q, 10);
    if (q == p) {
      while (*q != '\0') {
        if (!isspace((unsigned char) *q)) {
          *count = 0;
          return 0; 
        }
        q++;
      }
      return *count;
    }
    if (errno == ERANGE || t > INT_MAX || t < INT_MIN) {
      return 0;
    }
    if (*count >= max_count) {
      return -1;
    }
    list[*count] = t;
    (*count)++;

    p = q;
  }
  return *count;
}

/* Store the value of PRIMER_PRODUCT_SIZE_RANGE, which may stand in double
   quotes */
static void
parse_product_size(const char *tag_name, const char *in,
                   p3_global_settings *pa,
                   pr_append_str *err)
{
    const char *q;
    char *copy;
    /* 
     * Handle possible double quotes around the value.
     * (This handling is needed for backward compatibility with v2.)
     */
    if ('"' != *in)  {
      parse_product_size_list(tag_name, in, pa, err);
      return;
    }
    in++;
    q = strchr(in, '"');
    if (NULL == q) {
      pr_append_new_chunk(err, tag_name);
      pr_append(err, " begins but does not end with a quote");
      return;
    }
    /* Ignore the " and everything after it. */
    if (copy_value(&copy, in) != P3_EXIT_OK) {
      err->out_of_memory = 1;
      return;
    }
    copy[q - in] = '\0';
    parse_product_size_list(tag_name, copy, pa, err);
    free(copy);
}

/* The work of parse_product_size(), without the quotes */
static void
parse_product_size_list(const char *tag_name, const char *in,
                        p3_global_settings *pa,
                        pr_append_str *err)
{
    const char *p;
    int i;

    p = in;
    while (' ' == *p || '\t' == *p) p++;
    i = 0;
    while (*p != '\0' && *p != '\n') {
        if (i >= PR_MAX_INTERVAL_ARRAY) {
            pr_append_new_chunk(err, "Too many values for ");
            pr_append(err, tag_name);
            return;
        }
        p = parse_int_pair(tag_name, p, '-',
                           &pa->pr_min[i], &pa->pr_max[i], err);
        if (NULL == p) return;
        if (pa->pr_min[i] > PR_MAX_PRODUCT_SIZE
            || pa->pr_max[i] > PR_MAX_PRODUCT_SIZE) {
            pr_append_new_chunk(err, "Value too large at tag ");
            pr_append(err, tag_name);
            pr_append(err, " (maximum " MACRO_VALUE_AS_STRING(PR_MAX_PRODUCT_SIZE) ")");
            return;
        }
        i++;
    }
    pa->num_intervals = i;
}

/* Read the quality values in s, separated by spaces, into sargs->quality;
   they replace earlier ones. Returns their number, -1 if memory runs out, and
   0 for an empty value and for a syntax error; the caller tells these two
   apart and writes the message. */
static int
parse_seq_quality(const char *s,
                  seq_args *sargs) 
{
  long t;
  char *p, *q;

  p3_set_sa_empty_quality(sargs);

  p = q = (char *) s;  /* strtol() needs a char *; it changes nothing */

  while (*q != '\0' && *q != '\n') {
    errno = 0;
    t = strtol(p, &q, 10);
    if (q == p) {
      while (*q != '\0') {
        if (!isspace((unsigned char) *q)) {
          p3_set_sa_empty_quality(sargs);
          return 0; 
        }
        q++;
      }
      return sargs->n_quality;
    }
    if (errno == ERANGE || t > INT_MAX || t < INT_MIN) {
      p3_set_sa_empty_quality(sargs);
      return 0;
    }
    if (p3_sa_add_to_quality_array(sargs, t)) {
      return -1;
    }

    p = q;
  }
  return sargs->n_quality;
}

/* =========================================================== */
/* Functions that can run out of memory                        */
/* =========================================================== */

/* Store a copy of value in *target (NULL if memory runs out). Returns
   P3_EXIT_OK or P3_EXIT_OUT_OF_MEMORY. */
static int
copy_value(char **target, const char *value)
{
  *target = (char *) malloc(strlen(value) + 1);
  if (NULL == *target) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  strcpy(*target, value);
  return P3_EXIT_OK;
}

/* The next two functions return nothing if memory runs out: x remembers
   it, and check_memory() finds it when the tag is done. */
static void
pr_append(pr_append_str *x,
          const char *s)
{
  pr_append_external(x, s);
}

static void
pr_append_new_chunk(pr_append_str *x,
                    const char *s)
{
  pr_append_new_chunk_external(x, s);
}

/* Return status, or P3_EXIT_OUT_OF_MEMORY if memory also ran out while a
   message was appended. After that the record cannot be used any more. */
static int
check_memory(p3_record_state *rec, int status)
{
  if (rec->glob_err->out_of_memory || rec->nonfatal_err->out_of_memory) {
    status = P3_EXIT_OUT_OF_MEMORY;
  }
  if (status == P3_EXIT_OUT_OF_MEMORY) {
    rec->out_of_memory = 1;
  }
  return status;
}

/* The number of characters in all messages: it grows with each error */
static size_t
length_of_messages(const p3_record_state *rec)
{
  size_t length = 0;

  if (!pr_is_empty(rec->glob_err)) {
    length += strlen(rec->glob_err->data);
  }
  if (!pr_is_empty(rec->nonfatal_err)) {
    length += strlen(rec->nonfatal_err->data);
  }
  return length;
}

/* Call after p3_read_line() returned NULL. Return 0 at the end of the
   file. On a read error, add a message to err (naming file_name if it
   is not NULL) and return 1. If memory ran out, mark it in err. */
static int
read_line_error(pr_append_str *err, const char *file_name)
{
  int e = errno;

  if (0 == e) {
    return 0;
  }
  if (ENOMEM == e) {
    err->out_of_memory = 1;
    return 1;
  }
  if (EOVERFLOW == e) {
    pr_append_new_chunk(err, "Input line too long");
  } else if (EILSEQ == e) {
    pr_append_new_chunk(err, "Input line contains a NUL byte");
  } else {
    pr_append_new_chunk(err, "Error reading input: ");
    pr_append(err, strerror(e));
  }
  if (NULL != file_name) {
    pr_append(err, " in ");
    pr_append(err, file_name);
  }
  return 1;
}
