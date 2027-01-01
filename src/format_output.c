/*
Copyright (c) 1996-2027
Whitehead Institute for Biomedical Research, Steve Rozen
(http://purl.com/STEVEROZEN), Andreas Untergasser and Helen Skaletsky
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

#include <errno.h>
#include <stdio.h>
#include <string.h>
#include "format_output.h"
#include "libprimer3.h"

#include "p3_exit_codes.h"
#define FORWARD 1
#define INTERNAL 0
#define REVERSE -1

static int format_pairs(FILE *report_file, 
                        const p3_global_settings *pa,
                        const seq_args *sa, 
                        const p3retval *retval, 
                        const pair_array_t *best_pairs,
                        const char *pr_release,
                        const pr_append_str *combined_retval_err,
                        int explain_flag);

static int format_oligos(FILE *, 
                         const p3_global_settings *, 
                         const seq_args *, 
                         const p3retval *retval, 
                         const char*,
                         const pr_append_str *combined_retval_err,
                         int explain_flag);

static int is_library_given(const p3_global_settings *);
static void print_explain(FILE *, const p3_global_settings *, const seq_args *,
                          const p3retval *retval, int, const char *);
static void print_pair_info(FILE *, const primer_pair *, const seq_args *,
                            const p3_global_settings *);
static void print_oligo(FILE *, const char *, const seq_args *,
                        const primer_rec *, int, const p3_global_settings *, 
                        const seq_lib*, int);
static void print_oligo_header(FILE *, const char *, const int, const int);
static void print_intervals(FILE *, const char*, int,
                             const interval_array_t, 
                             const p3_global_settings*, const seq_args*);
static void print_error(FILE *, const char *, const char *);
static void print_ok_regs(FILE *, const char*, int,
                               const interval_array_t, 
                               const interval_array_t, 
                               const p3_global_settings*, const seq_args*);
static void print_more_pairs(FILE *, const p3_global_settings *, 
                       const seq_args *,  const pair_array_t *);
static int  print_seq(FILE *, const p3_global_settings *, const seq_args *, 
                      const p3retval *retval, const primer_rec *left,
                      const primer_rec *intl, const primer_rec *right,
                      const pair_array_t *, int);
static void print_seq_lines(FILE *, const char *sequence, const char *marks, int, int,
                            int, int);
static void print_stat_line(FILE *, const char *, oligo_stats oligo_stats, int, int, int);
static void print_summary(FILE *, const p3_global_settings *, 
                          const seq_args *, const pair_array_t *, int);

/* Write everything out. fflush() reports only its own errors, ferror() also
   those of earlier writes. errno tells the reason of an error (EIO if it is
   not known any more), so nothing may be called between this function and
   the return to the caller. */
static int
flush_report(FILE *report_file)
{
  if (fflush(report_file) == EOF) {
    return P3_EXIT_OUTPUT_ERROR;
  }
  if (ferror(report_file)) {
    if (errno == 0) {
      errno = EIO;
    }
    return P3_EXIT_OUTPUT_ERROR;
  }
  return P3_EXIT_OK;
}

int
print_format_output(FILE *report_file,
                    const p3_global_settings *pa,
                    const seq_args *sa,
                    const p3retval *retval,
                    const char *pr_release,
                    int   explain_flag)
{  
  
  /* A place to put a string containing all error messages */
  pr_append_str *combined_retval_err = NULL;
  int error_code;

  if (NULL == report_file || NULL == pa || NULL == sa) {
    return P3_EXIT_INPUT_ERROR;
  }
  /* choose_primers() returns NULL if memory runs out */
  if (NULL == retval) {
    return P3_EXIT_OUT_OF_MEMORY;
  }

  combined_retval_err = create_pr_append_str();
  if (NULL == combined_retval_err) {
    return P3_EXIT_OUT_OF_MEMORY;
  }

  if (pr_append_new_chunk_external(combined_retval_err, 
                                   retval->glob_err.data)) {
    destroy_pr_append_str(combined_retval_err);
    return P3_EXIT_OUT_OF_MEMORY;
  }

  if (pr_append_new_chunk_external(combined_retval_err, 
                                   retval->per_sequence_err.data)) {
    destroy_pr_append_str(combined_retval_err);
    return P3_EXIT_OUT_OF_MEMORY;
  }

  /* Print as primer pairs */
  if (retval->output_type == primer_pairs) {
    error_code = format_pairs(report_file, pa, sa, retval, &retval->best_pairs, 
                          pr_release, combined_retval_err, explain_flag);
    
    /* Print as primer list */
  } else {
    error_code = format_oligos(report_file, pa, sa, retval, pr_release,
                           combined_retval_err, explain_flag);
  }

  destroy_pr_append_str(combined_retval_err);
  if (error_code != P3_EXIT_OK) {
    return error_code;
  }
  return flush_report(report_file);
}

/* Print the warnings of a record, with a heading if sequence_name is not NULL.
   Returns P3_EXIT_OK or P3_EXIT_OUT_OF_MEMORY. */
static int
print_warnings(FILE *report_file,
               const p3_global_settings *pa,
               const p3retval *retval,
               const char *sequence_name)
{
  char *warning_msg = p3_get_rv_and_gs_warnings(retval, pa);

  if (warning_msg != NULL) {
    format_warning(report_file, sequence_name, warning_msg);
    free(warning_msg);
  } else if (errno == ENOMEM) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  return P3_EXIT_OK;
}

/* Print the report for a result with pairs: the best pair, the picture of the
   sequence, the other pairs and the statistics; after an error only the
   warnings and the error. Returns P3_EXIT_OK or P3_EXIT_OUT_OF_MEMORY. Write
   errors are found later, by flush_report(). */
static int
format_pairs(FILE *report_file,
             const p3_global_settings *pa,
             const seq_args *sa,
             const p3retval *retval,
             const pair_array_t *best_pairs,
             const char *pr_release,
             const pr_append_str *combined_retval_err,
             int explain_flag)
{
  int print_repeat_sim = is_library_given(pa);

  /* If there are errors, print them and return. The warnings may explain
     them. */
  if (!pr_is_empty(combined_retval_err)) {
    if (print_warnings(report_file, pa, retval, sa->sequence_name) != P3_EXIT_OK) {
      return P3_EXIT_OUT_OF_MEMORY;
    }
    print_error(report_file, sa->sequence_name,
                pr_append_str_chars(combined_retval_err));
    return P3_EXIT_OK;
  }
  
  /* Print the sequence name if it is provided */
  if (NULL != sa->sequence_name)
    fprintf(report_file, "PRIMER PICKING RESULTS FOR %s\n\n", sa->sequence_name);
  
  /* Print if a mispriming library was used and which one */
  if (pa->primer_args.seq_lib != NULL)
    fprintf(report_file, "Using mispriming library %s\n",
            pa->primer_args.seq_lib->library_path);
  else
    fprintf(report_file, "No mispriming library specified\n");

  /* Print if a mispriming library for the internal oligo
   * was used and which one */
  if ( pa->pick_intl_oligo == 1 ) {
    if (pa->intl_args.seq_lib != NULL)
      fprintf(report_file, "Using internal oligo mishyb library %s\n",
              pa->intl_args.seq_lib->library_path);
    else
      fprintf(report_file, "No internal oligo mishyb library specified\n");
  }

  /* Print the index of the first base */
  fprintf(report_file, "Using %d-based sequence positions\n",
          p3_get_first_base_index(pa, sa));
  
  /* Complain if no primers are in the array */
  if (best_pairs->num_pairs == 0) fprintf(report_file, "NO PRIMERS FOUND\n\n");
  
  /* Print out the warnings */
  if (print_warnings(report_file, pa, retval, NULL) != P3_EXIT_OK) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  
  /* Print the results for the best pair */
  print_summary(report_file, pa, sa, best_pairs, 0);
  fprintf(report_file, "\n");

  /* Print nicely out the sequence with the best pair */
  if (print_seq(report_file, pa, sa, retval, NULL, NULL, NULL, best_pairs, 0)) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  
  /* Print out the alternative pairs */
  if (best_pairs->num_pairs > 1 ) print_more_pairs(report_file, pa, sa, best_pairs);
  
  /* Print the primer picking statistics */
  if (explain_flag)
    print_explain(report_file, pa, sa, retval, print_repeat_sim, pr_release);
  
  fprintf(report_file, "\n\n");
  return P3_EXIT_OK;
}

/* Prints out the results of a primer pair */
static void
print_summary(FILE *report_file, const p3_global_settings *pa,
              const seq_args *sa, const pair_array_t *best_pairs,
              int pair_index)
{
    int template_len = strlen(sa->sequence);
    int print_repeat_sim = is_library_given(pa);
    primer_pair *pair;
    pair = best_pairs->pairs + pair_index;
    if (best_pairs->num_pairs > 0) {
        print_oligo_header(report_file, "OLIGO", print_repeat_sim, pa->thermodynamic_oligo_alignment);
        print_oligo(report_file, "LEFT PRIMER", sa, pair->left, FORWARD, pa,
                    pa->primer_args.seq_lib,
                    print_repeat_sim);
        print_oligo(report_file, "RIGHT PRIMER", sa, pair->right, REVERSE, pa,
                    pa->primer_args.seq_lib,
                    print_repeat_sim);
        if ( pa->pick_intl_oligo == 1 )
            print_oligo(report_file, "INTERNAL OLIGO", sa, pair->intl, INTERNAL,
                        pa, pa->intl_args.seq_lib,
                        print_repeat_sim);
    }
    fprintf(report_file, "SEQUENCE SIZE: %d\n", template_len);
    fprintf(report_file, "INCLUDED REGION SIZE: %d\n\n", sa->incl_length);

    if (best_pairs->num_pairs > 0) print_pair_info(report_file, pair, sa, pa);
    print_intervals(report_file, "TARGETS", sa->targets.num_intervals, sa->targets.intervals, pa, sa);
    print_intervals(report_file, "EXCLUDED REGIONS", sa->excluded_regs.num_intervals, sa->excluded_regs.intervals, pa, sa);
    print_intervals(report_file, "INTERNAL OLIGO EXCLUDED REGIONS",
                     sa->intl_excluded_regs.num_intervals, sa->intl_excluded_regs.intervals, pa, sa);
    print_ok_regs(report_file, "PAIR_OK_REGIONS", sa->ok_regs_given.num_intervals,
                       sa->ok_regs_given.left_intervals,
                       sa->ok_regs_given.right_intervals, pa, sa);
}

/* Print the column headers for print_oligo(). The widths of the columns must
   match the formats there. */
static void
print_oligo_header(FILE *report_file, const char *title, const int print_repeat_sim,
                   const int thermodynamic_oligo_alignment)
{
   if(thermodynamic_oligo_alignment==0)
     fprintf(report_file,
             "%-16s start  len      tm     gc%%   any    3' %sseq\n",
             title, print_repeat_sim ? "  rep " : "");
   else 
     fprintf(report_file,
             "%-16s start  len      tm     gc%%  any_th  3'_th hairpin %sseq\n",
             title, print_repeat_sim ? "  rep " : "");
}

/* Print one oligo as a row below print_oligo_header(). title is the first
   column, oligo_type is FORWARD, REVERSE or INTERNAL, and seq_lib is the
   library for this kind of oligo or NULL. */
static void
print_oligo(FILE *report_file,
            const char *title,
            const seq_args *sa,
            const primer_rec *oligo,
            int oligo_type,
            const p3_global_settings *pa,
            const seq_lib *seq_lib,
            int print_repeat_sim)
{
    const char *line_format;
    const char *full_seq;
    /* The primers with their overhangs, as in the Boulder-IO output */
    if (oligo_type == FORWARD) {
      full_seq = pr_left_overhang_sequence(sa, oligo);
    } else if (oligo_type == REVERSE) {
      full_seq = pr_right_overhang_sequence(sa, oligo);
    } else if (oligo->is_revcomp > 0) {
      full_seq = pr_revcomp_intl_sequence(sa, oligo);
    } else {
      full_seq = pr_oligo_sequence(sa, oligo);
    }
    if (NULL == full_seq) {
      full_seq = "?"; /* The oligo does not lie in the sequence */
    }
    if(pa->thermodynamic_oligo_alignment==1) {
      line_format = "%-16s %5d %4d %7.2f %7.2f   %5.2f  %5.2f ";
      fprintf(report_file, line_format,
              title, oligo->start + sa->incl_start + p3_get_first_base_index(pa, sa),
              oligo->length, oligo->tm, oligo->gc_content, oligo->self_any,
              oligo->self_end);
      fprintf(report_file, "  %5.2f ",  oligo->hairpin_th);
    } else {
      line_format  = "%-16s %5d %4d %7.2f %7.2f %5.2f %5.2f ";
      fprintf(report_file, line_format,
              title, oligo->start + sa->incl_start + p3_get_first_base_index(pa, sa),
              oligo->length, oligo->tm, oligo->gc_content, oligo->self_any,
              oligo->self_end);
    }
    if (print_repeat_sim) {
        if (seq_lib != NULL && oligo->repeat_sim.scores != NULL)
            fprintf(report_file, "%5.2f ",  oligo->repeat_sim.scores[oligo->repeat_sim.max_index]);
        else 
            fprintf(report_file, "%5s ", "");
    }
    fprintf(report_file, "%s\n", full_seq);
    /* The same condition as in print_boulder.c */
    if (PR_DEFAULT_INSIDE_PENALTY != pa->inside_penalty
        || PR_DEFAULT_OUTSIDE_PENALTY != pa->outside_penalty
        || !PR_START_CODON_POS_IS_NULL(sa)) {
      fprintf(report_file, "POSITION PENALTY, QUALITY: %f, %f\n",
              oligo->position_penalty, oligo->penalty);
    }
}

/* Print the intervals of a tag, such as the targets, in one line; nothing if
   num_intervals is 0. The starts are 0-based in the included region and are
   printed as positions of the input. */
static void
print_intervals(FILE *report_file, const char* title, int num_intervals,
                 const interval_array_t intervals,
                 const p3_global_settings *pa,
                 const seq_args *sa)
{
    int j;
    if (num_intervals > 0) {
        fprintf(report_file, "%s (start, len)*:", title);
        for (j = 0; j < num_intervals; j++)
            fprintf(report_file, " %d,%d", 
                    intervals[j][0] + p3_get_first_base_index(pa, sa) + sa->incl_start,
                    intervals[j][1]);
        fprintf(report_file, "\n");
    }
}

/* The same for the regions of SEQUENCE_PRIMER_PAIR_OK_REGION_LIST, one for
   the left and one for the right primer. An empty region (-1, -1) is printed
   empty. */
static void
print_ok_regs(FILE *report_file, const char* title, int num_intervals,
                   const interval_array_t left_intervals,
                   const interval_array_t right_intervals,
                   const p3_global_settings *pa,
                   const seq_args *sa)
{
    int j;
    if (num_intervals > 0) {
        fprintf(report_file, "%s (left_start, left_len, right_start, right_len)*:", title);
        for (j = 0; j < num_intervals; j++) {
          if ((left_intervals[j][0] == -1) && (left_intervals[j][1] == -1))
            fprintf(report_file, " ,,");
          else fprintf(report_file, " %d,%d,", 
                       left_intervals[j][0] + p3_get_first_base_index(pa, sa) + sa->incl_start,
                       left_intervals[j][1]);
          if ((right_intervals[j][0] == -1) && (right_intervals[j][1] == -1))
            fprintf(report_file, ",");
          else fprintf(report_file, "%d,%d", 
                       right_intervals[j][0] + p3_get_first_base_index(pa, sa) + sa->incl_start,
                       right_intervals[j][1]);
        }
        fprintf(report_file, "\n");
    }
}

/* What lies on a base in the picture of the sequence; a base can have several
   of these flags. OUTSIDE_INCLUDED is everything outside of the included
   region. */
#define OUTSIDE_INCLUDED  (1<<0)
#define LEFT_OLIGO        (1<<1)
#define RIGHT_OLIGO       (1<<2)
#define INTL_OLIGO        (1<<3)
#define TARGET            (1<<4)
#define EXCLUDED_REG      (1<<5)
#define INTL_EXCLUDED_REG (1<<6)

/* Prints out the ASCII picture of the sequence */
/* Return 1 on ENOMEM. Otherwise return 0. retval must not be NULL. */
/* left, intl and right are the oligos to draw when there are no primer
   pairs and the task is not pick_sequencing_primers; each may be NULL. */
static int
print_seq(FILE *report_file,
    const p3_global_settings *pa,
    const seq_args *sa,
    const p3retval *retval,
    const primer_rec *left,
    const primer_rec *intl,
    const primer_rec *right,
    const pair_array_t *best_pairs,
    int pair_index)  /* The number of primer pair to print. */
{
    primer_rec *oligos = NULL;
    primer_rec *oligo = NULL;
    int template_len, i, j, interval_first;
    int any_mark = 0, outside_found = 0;
    int *base_flags;
    char *marks;
    primer_pair *pair;
    pair = NULL;
    if(retval->output_type == primer_pairs) {
      pair = best_pairs->pairs + pair_index;
    }
    template_len = strlen(sa->sequence);
    if (!(base_flags = (int*) malloc(sizeof(*base_flags) * template_len))) return 1;
    memset(base_flags, 0, sizeof(*base_flags) * template_len);
    if (!(marks = (char*) malloc(template_len + 1))) { free(base_flags); return 1; }
    memset(marks, ' ', template_len);
    marks[template_len] = '\0';

    /* i counts in the whole template, the oligos and regions count in the
       included region, so incl_start is added. The start of a right primer is
       its rightmost base. */
    for (i = 0; i < template_len; i++) {
        if (i < sa->incl_start || i >= sa->incl_start + sa->incl_length)
            base_flags[i] |= OUTSIDE_INCLUDED;

        if (retval->output_type == primer_pairs && 
            best_pairs->num_pairs > 0) {
            if (i >= pair->left->start + sa->incl_start
                && i < pair->left->start + pair->left->length + sa->incl_start)
                base_flags[i] |= LEFT_OLIGO;
            if (i >= pair->right->start - pair->right->length + 1 + sa->incl_start
                && i <= pair->right->start + sa->incl_start)
                base_flags[i] |= RIGHT_OLIGO;
            if ( pa->pick_intl_oligo == 1
                && i >= pair->intl->start + sa->incl_start 
                && i < pair->intl->start + pair->intl->length + sa->incl_start)
                base_flags[i] |= INTL_OLIGO;
        }
        else if (pa->primer_task != pick_sequencing_primers) {
            if (left != NULL
                && i >= left->start + sa->incl_start
                && i < left->start + left->length + sa->incl_start) {
                base_flags[i] |= LEFT_OLIGO;
            }
            if (right != NULL
                && i >= right->start - right->length + 1 + sa->incl_start
                && i <= right->start + sa->incl_start) {
                base_flags[i] |= RIGHT_OLIGO;
            }
            if (intl != NULL
                && i >= intl->start + sa->incl_start
                && i < intl->start + intl->length + sa->incl_start) {
                base_flags[i] |= INTL_OLIGO;
            }
        } else {
                if (pa->pick_right_primer && retval->right_list.num_oligos > 0){
                  oligos = retval->right_list.oligos;
              for (j = 0; j < pa->num_return; j++) {
                    if(j > retval->right_list.num_oligos -1) break;
                    oligo = oligos + j;
                if(i >= oligo->start - oligo->length + 1 + sa->incl_start
                        && i <= oligo->start + sa->incl_start)
                   base_flags[i] |= RIGHT_OLIGO;
                  }
            }           
                if (pa->pick_left_primer && retval->left_list.num_oligos > 0){
                  oligos = retval->left_list.oligos;
              for (j = 0; j < pa->num_return; j++) {
                    if(j > retval->left_list.num_oligos -1) break;
                    oligo = oligos + j;
                if(i < oligo->start + oligo->length + sa->incl_start &&
                   i >= oligo->start + sa->incl_start) {
                   base_flags[i] |= LEFT_OLIGO;
                }
                  }
            }               
        }

        for (j = 0; j < sa->targets.num_intervals; j++) {
            interval_first = sa->targets.intervals[j][0] + sa->incl_start;
            if (i >= interval_first && i < interval_first + sa->targets.intervals[j][1])
                base_flags[i] |= TARGET;
        }
        for (j = 0; j < sa->excluded_regs.num_intervals; j++) {
            interval_first = sa->excluded_regs.intervals[j][0] + sa->incl_start;
            if (i >= interval_first && i < interval_first + sa->excluded_regs.intervals[j][1])
                base_flags[i] |= EXCLUDED_REG;
        }
        /* Without internal oligo the region has no effect */
        if (pa->pick_intl_oligo == 1) {
          for (j = 0; j < sa->intl_excluded_regs.num_intervals; j++) {
            interval_first = sa->intl_excluded_regs.intervals[j][0] + sa->incl_start;
            if (i >= interval_first && i < interval_first + sa->intl_excluded_regs.intervals[j][1])
                base_flags[i] |= INTL_EXCLUDED_REG;
          }
        }
    }
    /* Each base gets one character: the first test that fits wins, in the
       order of the KEYS below. Only sequencing primers are drawn over the
       target. ')' and '(' are a left and a right primer on a target. */
    for (i = 0; i < template_len; i++) {
        if (base_flags[i] & OUTSIDE_INCLUDED) {
            outside_found = 1;
            marks[i] = '.';
        }
        else if (base_flags[i] & EXCLUDED_REG)
            marks[i] = 'X';
        else if (base_flags[i] & INTL_EXCLUDED_REG)
            marks[i] = 'x';
        else if ((pa->primer_task == pick_sequencing_primers)
                && (base_flags[i] & LEFT_OLIGO)
                && (base_flags[i] & RIGHT_OLIGO))
            marks[i] = '^';
        else if ((pa->primer_task == pick_sequencing_primers)
                && (base_flags[i] & LEFT_OLIGO))
            marks[i] = '>';
        else if ((pa->primer_task == pick_sequencing_primers)
                && (base_flags[i] & RIGHT_OLIGO))
            marks[i] = '<';
        else if ((base_flags[i] & TARGET) && (base_flags[i] & LEFT_OLIGO))
            marks[i] = ')';
        else if ((base_flags[i] & TARGET) && (base_flags[i] & RIGHT_OLIGO))
            marks[i] = '(';
        else if (base_flags[i] & TARGET)
            marks[i] = '*';
        else if (base_flags[i] & LEFT_OLIGO)
            marks[i] = '>';
        else if (base_flags[i] & RIGHT_OLIGO)
            marks[i] = '<';
        else if (base_flags[i] & INTL_OLIGO)
            marks[i] = '^';

        if (base_flags[i] != 0) any_mark = 1;
    }

    print_seq_lines(report_file, sa->sequence, marks, template_len, 60, any_mark,
                    p3_get_first_base_index(pa, sa));

    if (any_mark)
        fprintf(report_file, "KEYS (in order of precedence):\n");

    if (outside_found)
        fprintf(report_file, "...... vector sequence\n");

    if (sa->excluded_regs.num_intervals > 0)
        fprintf(report_file, "XXXXXX excluded region\n");

    if (pa->pick_intl_oligo ==1 && sa->intl_excluded_regs.num_intervals > 0)
        fprintf(report_file, "xxxxxx excluded region for internal oligo\n");

    if (sa->targets.num_intervals > 0)
        fprintf(report_file, "****** target\n");

    if (retval->output_type == primer_pairs &&
        best_pairs->num_pairs > 0) {
           fprintf(report_file, ">>>>>> left primer\n");
           fprintf(report_file, "<<<<<< right primer\n");
           if ( pa->pick_intl_oligo == 1 )
              fprintf(report_file, "^^^^^^ internal oligo\n");
    } else if (pa->primer_task == pick_sequencing_primers) {
        fprintf(report_file, ">>>>>> left primer\n");
        fprintf(report_file, "<<<<<< right primer\n");
        fprintf(report_file, "^^^^^^ left primer / right primer overlap\n");
            
    }
    else {
        if (left != NULL) {
            fprintf(report_file, ">>>>>> left primer\n");
        }
        if (right != NULL) {
            fprintf(report_file, "<<<<<< right primer\n");
        }
        if (intl != NULL) {
            fprintf(report_file, "^^^^^^ internal oligo\n");
        }
    }

    if (any_mark) fputc('\n', report_file);
    free(base_flags);
    free(marks);
    return 0;
}

/* Print sequence in lines of line_len bases, each with its position in
   front. If any_mark is 1, the characters of marks, one for each base, are
   printed below the bases. rest_len is the length of both. */
static void
print_seq_lines(FILE *report_file, const char *sequence, const char *marks, int rest_len, 
                int line_len, int any_mark,
                int first_base_index)
{
    int line_first = 0;
    /* Width of the positions: that of the first or the last line, at
       least 5. The notes get the same margin, so that they stand below
       their bases. */
    char pos_text[16];
    int pos_last = first_base_index
        + ((rest_len - 1) / line_len) * line_len;
    int pos_width_first = snprintf(pos_text, sizeof(pos_text), "%d", first_base_index);
    int pos_width_last = snprintf(pos_text, sizeof(pos_text), "%d", pos_last);
    int pos_width = 5;
    if (pos_width_first > pos_width) {
        pos_width = pos_width_first;
    }
    if (pos_width_last > pos_width) {
        pos_width = pos_width_last;
    }
    while (rest_len > line_len) {
        fprintf(report_file, "%*d ", pos_width, line_first + first_base_index);
        fwrite(sequence, sizeof(*sequence), line_len, report_file);
        fputc('\n', report_file);
        if (any_mark) {
            fprintf(report_file, "%*s ", pos_width, "");
            fwrite(marks, sizeof(*marks), line_len, report_file);
            fprintf(report_file, "\n\n");
        }
        rest_len -= line_len;
        sequence += line_len;
        marks += line_len;
        line_first += line_len;
    }
    if (any_mark) {
        fprintf(report_file, "%*d %s\n%*s %s\n\n", pos_width, line_first + first_base_index, sequence,
                pos_width, "", marks);
    } else {
        fprintf(report_file, "%*d %s\n\n", pos_width, line_first + first_base_index, sequence);
    }
}

static void
print_pair_info(FILE *report_file, const primer_pair *pair, const seq_args *sa,
                const p3_global_settings *pa)
{
  /* The product includes the overhangs, as in the Boulder-IO output */
  int printed_product_size = pair->product_size;
  if (NULL != sa->overhang_left) {
    printed_product_size += strlen(sa->overhang_left);
  }
  if (NULL != sa->overhang_right) {
    printed_product_size += strlen(sa->overhang_right);
  }
  fprintf(report_file, "PRODUCT SIZE: %d, ", printed_product_size);
   if(pa->thermodynamic_oligo_alignment==0)
     fprintf(report_file, "PAIR ANY COMPL: %.2f, PAIR 3' COMPL: %.2f\n",
             pair->compl_any, pair->compl_end);
   else 
     fprintf(report_file, "PAIR ANY_TH COMPL: %.2f, PAIR 3'_TH COMPL: %.2f\n",
             pair->compl_any, pair->compl_end);
  if (pa->product_max_tm < PR_DEFAULT_PRODUCT_MAX_TM
      || pa->product_min_tm > PR_DEFAULT_PRODUCT_MIN_TM) {
    fprintf(report_file, "PRODUCT Tm: %.4f, ", pair->product_tm);
    fprintf(report_file, "PRODUCT Tm - min(OLIGO Tm): %.4f\n",
            pair->product_tm_oligo_tm_diff);
  }
}

/* Print the pairs after the best one, which print_summary() has printed */
static void
print_more_pairs(FILE *report_file, const p3_global_settings *pa,
           const seq_args *sa,
           const pair_array_t *best_pairs)
{
    int i;
    int print_repeat_sim = is_library_given(pa);

    fprintf(report_file, "ADDITIONAL OLIGOS\n");
    fprintf(report_file, "   "); print_oligo_header(report_file, "", print_repeat_sim, pa->thermodynamic_oligo_alignment);
    for (i = 1; i < best_pairs->num_pairs; i++) {
        fprintf(report_file, "\n%2d ", i);
        print_oligo(report_file, "LEFT PRIMER", sa, best_pairs->pairs[i].left, FORWARD,
                    pa, pa->primer_args.seq_lib, print_repeat_sim);
        fprintf(report_file, "   ");
        print_oligo(report_file, "RIGHT PRIMER", sa, best_pairs->pairs[i].right, REVERSE,
                    pa, pa->primer_args.seq_lib, print_repeat_sim);
        if ( pa->pick_intl_oligo == 1) {
            fprintf(report_file, "   ");
            print_oligo(report_file, "INTERNAL OLIGO", sa, best_pairs->pairs[i].intl,
                        INTERNAL, pa, pa->intl_args.seq_lib, print_repeat_sim);
        }
        if (best_pairs->pairs[i].product_size > 0) {
            fprintf(report_file, "   ");
            print_pair_info(report_file, &best_pairs->pairs[i], sa, pa);
        }
    }
}

/* 1 if the lists hold only the given primers (PRIMER_PICK_ANYWAY=1).
   pick_primer_list and pick_sequencing_primers do not use given primers,
   their lists hold all candidates. print_boulder.c has the same function. */
static int
only_given_oligos(const p3_global_settings *pa)
{
  return pa->pick_anyway
    && pa->primer_task != pick_primer_list
    && pa->primer_task != pick_sequencing_primers;
}

/* Print the statistics, first as a table and then with all counters as in the
   PRIMER_..._EXPLAIN tags, and pr_release as the last line. An oligo that was
   given with PRIMER_PICK_ANYWAY=1 has no statistics. */
static void
print_explain(FILE *report_file,
              const p3_global_settings *pa,
              const seq_args *sa,
              const p3retval *retval,
              int print_repeat_sim,
              const char *pr_release)
{
   
   
  const char *line_format;  /* Format string for the table headers */
  /* Template masking uses the lowercase masking check */
  int print_masked_3_prime = pa->lowercase_masking || pa->mask_template;
  if(pa->thermodynamic_oligo_alignment==0)
    line_format    = "%6s%6s%6s%6s%6s%6s%6s%6s%6s%6s%6s%6s";
  else line_format = "%6s%6s%6s%6s%6s%6s%6s%6s%6s%6s%7s%6s";

  fprintf(report_file, "\nStatistics\n");
   
  if (!only_given_oligos(pa) || !(
                            (pa->pick_left_primer == 1 && pa->pick_intl_oligo == 0
                             && pa->pick_right_primer == 1
                             && sa->left_input && sa->right_input)
                            || (pa->pick_left_primer == 1 && pa->pick_intl_oligo == 1
                                && pa->pick_right_primer == 1
                                && sa->left_input && sa->right_input && sa->intl_input)
                            || (pa->pick_left_primer == 1 && pa->pick_intl_oligo == 0
                                && pa->pick_right_primer == 0
                                && sa->left_input)
                            || (pa->pick_left_primer == 0 && pa->pick_intl_oligo == 0
                                && pa->pick_right_primer == 1
                                && sa->right_input)
                            || (pa->pick_left_primer == 0 && pa->pick_intl_oligo == 1
                                && pa->pick_right_primer == 0
                                && sa->intl_input))) {
      /* print first row of header */
      if(pa->thermodynamic_oligo_alignment==0)
        fprintf(report_file, line_format, "", "con", "too",  "in",  "in",  "not", "",    "no",
                "tm",  "tm",  "  high", "high");
      else 
        fprintf(report_file, line_format, "", "con", "too",  "in",  "in",  "not", "",    "no",
                "tm",  "tm",  "   high", "high");
      if(pa->thermodynamic_oligo_alignment==1) 
        fprintf(report_file, "%6s", "high");
      if(print_repeat_sim) 
        fprintf(report_file, "%6s", "high");
      fprintf(report_file, "%6s%6s", "", "high");
      if(print_masked_3_prime) 
        fprintf(report_file, "%6s", "lower");
      fprintf(report_file, "%6s\n", "");
      
      /* print second row of header */
      if(pa->thermodynamic_oligo_alignment==0) {
        fprintf(report_file, line_format, "", "sid", "many", "tar", "excl", "ok", "bad","GC",
                "too", "too", "any",  "3'");
      } else {
        fprintf(report_file, line_format, "", "sid", "many", "tar", "excl", "ok", "bad","GC",
                "too", "too", " any_th",  "3'_th");
        fprintf(report_file, "%6s", "hair-");
      }
           
      if(print_repeat_sim) 
        fprintf(report_file, "%6s", "lib");
      fprintf(report_file, "%6s%6s", "poly", "end");
      if(print_masked_3_prime) 
        fprintf(report_file, "%6s", " case");
      fprintf(report_file, "%6s\n", "");
      
      /* print third row of header */
      if(pa->thermodynamic_oligo_alignment==0) 
        fprintf(report_file, line_format, "", "ered","Ns",   "get", "reg",  "reg", "GC%", "clamp",
                "low", "high"," compl", "compl");
      else
        fprintf(report_file, line_format, "", "ered","Ns",   "get", "reg",  "reg", "GC%", "clamp",
                "low", "high","  compl", "compl");
      if(pa->thermodynamic_oligo_alignment==1) 
        fprintf(report_file, "%6s", " pin");
      if(print_repeat_sim) 
        fprintf(report_file, "%6s", "sim");
      fprintf(report_file, "%6s%6s", "X", "stab");
      if(print_masked_3_prime) 
        fprintf(report_file, "%6s", " end");
      if(print_masked_3_prime)
        fprintf(report_file, "%6s\n", "ok  ");
      else
        fprintf(report_file, "%6s\n", "ok");
  }
  if (pa->pick_left_primer == 1
      && !(only_given_oligos(pa) && sa->left_input))
    print_stat_line(report_file, "Left", retval->left_list.oligo_stats, 
                    print_repeat_sim, print_masked_3_prime, pa->thermodynamic_oligo_alignment);
  
  if (pa->pick_right_primer == 1
      && !(only_given_oligos(pa) && sa->right_input))
    print_stat_line(report_file, "Right", retval->right_list.oligo_stats,
                    print_repeat_sim, print_masked_3_prime, pa->thermodynamic_oligo_alignment);
  
  if (pa->pick_intl_oligo == 1
      && !(only_given_oligos(pa) && sa->intl_input))
    print_stat_line(report_file, "Intl", retval->intl_list.oligo_stats, 
                    print_repeat_sim, print_masked_3_prime, pa->thermodynamic_oligo_alignment);

  /* The table above has no columns for some counters, so also print
     all counters as in PRIMER_LEFT/RIGHT/INTERNAL_EXPLAIN */
  if (pa->pick_left_primer == 1
      && !(only_given_oligos(pa) && sa->left_input)) {
    fprintf(report_file, "Left Stats:\n%s\n",
            p3_get_oligo_array_explain_string(p3_get_rv_left_list(retval)));
  }
  if (pa->pick_right_primer == 1
      && !(only_given_oligos(pa) && sa->right_input)) {
    fprintf(report_file, "Right Stats:\n%s\n",
            p3_get_oligo_array_explain_string(p3_get_rv_right_list(retval)));
  }
  if (pa->pick_intl_oligo == 1
      && !(only_given_oligos(pa) && sa->intl_input)) {
    fprintf(report_file, "Intl Stats:\n%s\n",
            p3_get_oligo_array_explain_string(p3_get_rv_intl_list(retval)));
  }

  if (pa->pick_left_primer == 1 && pa->pick_right_primer == 1) {
    fprintf(report_file, "Pair Stats:\n%s\n",
            p3_get_pair_array_explain_string(p3_get_rv_best_pairs(retval)));
  }
  fprintf(report_file, "%s\n", pr_release);
}

/* Print one row of the table in print_explain(). The order and the widths of
   the columns must match the header there. title is the first column; "Left"
   and "Right" also select the counter for the OK regions. */
static void
print_stat_line(FILE *report_file, const char *title, oligo_stats oligo_stats,
                int print_repeat_sim, int print_masked_3_prime,
                int thermodynamic_oligo_alignment)
{
   /* The space before %5d keeps counts of 6 and more digits apart */
   const char *line_format = "%-6s%6d %5d %5d %5d %5d %5d %5d %5d %5d";
   if (!strcmp(title, "Left"))
     fprintf(report_file,line_format, title, oligo_stats.considered, oligo_stats.num_ns, oligo_stats.overlaps_target, oligo_stats.excluded,
             oligo_stats.not_in_any_left_ok_reg, oligo_stats.gc_content, oligo_stats.gc_clamp, oligo_stats.low_tm, oligo_stats.high_tm);
   else if (!strcmp(title, "Right"))
          fprintf(report_file,line_format, title, oligo_stats.considered, oligo_stats.num_ns, oligo_stats.overlaps_target, oligo_stats.excluded,
                  oligo_stats.not_in_any_right_ok_reg, oligo_stats.gc_content, oligo_stats.gc_clamp, oligo_stats.low_tm, oligo_stats.high_tm);
   else fprintf(report_file,line_format, title, oligo_stats.considered, oligo_stats.num_ns, oligo_stats.overlaps_target, oligo_stats.excluded,
                0, oligo_stats.gc_content, oligo_stats.gc_clamp, oligo_stats.low_tm, oligo_stats.high_tm);
   if(thermodynamic_oligo_alignment) {
      fprintf(report_file, "  %5d %5d %5d", oligo_stats.self_any, oligo_stats.self_end, oligo_stats.hairpin_th);
   } else {
      fprintf(report_file, " %5d %5d", oligo_stats.self_any, oligo_stats.self_end);
   }
   if (print_repeat_sim) fprintf(report_file, " %5d",oligo_stats.repeat_sim);
   fprintf(report_file, " %5d %5d",oligo_stats.poly_x, oligo_stats.end_stability);
   if (print_masked_3_prime) fprintf(report_file, " %5d",oligo_stats.masked_3_prime);
   fprintf(report_file, " %5d\n", oligo_stats.ok);
}


/* 
 * Return true iff a check for library similarity has been specified for
 * either the primer pair or the internal oligo.
 */
static int
is_library_given(const p3_global_settings *pa) {
  return (pa->primer_args.seq_lib || pa->intl_args.seq_lib);
}

static void
print_error(FILE *report_file, const char* sequence_name, const char *error_msg)
{
  if (NULL != sequence_name)
    fprintf(report_file, "PRIMER PICKING RESULTS FOR %s\n\n", sequence_name);
  if (error_msg != NULL)
    fprintf(report_file, "INPUT PROBLEM: %s\n\n", error_msg);
}

int
format_error(FILE *report_file, const char* sequence_name, const char *error_msg)
{
  print_error(report_file, sequence_name, error_msg);
  return flush_report(report_file);
}

void
format_warning(FILE *report_file, const char* sequence_name, const char *warning_msg)
{
  if (NULL != sequence_name)
    fprintf(report_file, "WARNINGS FOR %s\n\n", sequence_name);
  if (warning_msg != NULL) 
    fprintf(report_file, "WARNING: %s\n\n", warning_msg);
}

/* Print the rows of oligos after the first num_printed ones of one
   oligo list, at most pa->num_return rows in all. Prints nothing if
   there is no such row. If num_printed is 1, the first table printed
   gets the heading "ADDITIONAL OLIGOS"; *additional_title_printed records
   that it was printed. If num_printed is 0 and newline_after is set,
   the table is followed by "\n ". */
static void
print_more_oligos(FILE *report_file,
                  const char *title,
                  const seq_args *sa,
                  const primer_rec *oligos,
                  int num_oligos,
                  int oligo_type,
                  const p3_global_settings *pa,
                  const seq_lib *seq_lib,
                  int print_repeat_sim,
                  int num_printed,
                  int *additional_title_printed,
                  int newline_after)
{
  int i;
  int num_returned = num_oligos;

  if (pa->num_return < num_returned) {
    num_returned = pa->num_return;
  }
  if (num_returned <= num_printed) {
    return;
  }
  if (num_printed == 1 && *additional_title_printed == 0) {
    fprintf(report_file, "ADDITIONAL OLIGOS\n");
    *additional_title_printed = 1;
  }
  fprintf(report_file, "   ");
  print_oligo_header(report_file, "", print_repeat_sim, pa->thermodynamic_oligo_alignment);
  for (i = num_printed; i < num_returned; i++) {
    fprintf(report_file, "%2d ", i + 1 - num_printed);
    print_oligo(report_file, title, sa, oligos + i, oligo_type, pa, seq_lib, print_repeat_sim);
  }
  if (num_printed == 0 && newline_after) {
    fprintf(report_file, "\n ");
  }
}

/* Print the report for a result without pairs (output_type primer_list): the
   best oligo of each list, the picture of the sequence, the other oligos and
   the statistics. For pick_primer_list and pick_sequencing_primers there is
   no best oligo, for pick_primer_list also no picture. Returns P3_EXIT_OK or
   P3_EXIT_OUT_OF_MEMORY. */
static int
format_oligos(FILE *report_file,
              const p3_global_settings *pa,
              const seq_args    *sa,
              const p3retval *retval,
              const char* pr_release,
              const pr_append_str *combined_retval_err,
              int explain_flag)
{
  int print_repeat_sim = is_library_given(pa);
  int any_oligo_found = 0;
  const primer_rec *left_best = NULL;
  const primer_rec *intl_best = NULL;
  const primer_rec *right_best = NULL;
  pair_array_t *best_pairs;
  int num_printed = 0;
  int additional_title_printed = 0;

  best_pairs = NULL;

  if (!pr_is_empty(combined_retval_err)) {
    if (print_warnings(report_file, pa, retval, sa->sequence_name) != P3_EXIT_OK) {
      return P3_EXIT_OUT_OF_MEMORY;
    }
    print_error(report_file, sa->sequence_name,
                pr_append_str_chars(combined_retval_err));
    return P3_EXIT_OK;
  }

  if (NULL != sa->sequence_name)
    fprintf(report_file, "PRIMER PICKING RESULTS FOR %s\n\n", sa->sequence_name);
  if (pa->pick_left_primer || pa->pick_right_primer) {
    if (pa->primer_args.seq_lib != NULL)
      fprintf(report_file, "Using mispriming library %s\n",
              pa->primer_args.seq_lib->library_path);
    else
      fprintf(report_file, "No mispriming library specified\n");
  } 
  if (pa->pick_intl_oligo) {
    if (pa->intl_args.seq_lib != NULL)
      fprintf(report_file, "Using internal oligo mishyb library %s\n",
              pa->intl_args.seq_lib->library_path);
    else
      fprintf(report_file, "No internal oligo mishyb library specified\n");
  }
  fprintf(report_file, "Using %d-based sequence positions\n",
          p3_get_first_base_index(pa, sa));

  if (pa->pick_left_primer) {
    if (retval->left_list.num_oligos == 0){
        fprintf(report_file, "NO LEFT PRIMER FOUND\n\n");
    } else {
        any_oligo_found = 1;
    }
  }
  if (pa->pick_intl_oligo) {
    if (retval->intl_list.num_oligos == 0){
      fprintf(report_file, "NO INTERNAL OLIGO FOUND\n\n");
    } else {
      any_oligo_found = 1;
    }
  }
  if (pa->pick_right_primer) {
    if (retval->right_list.num_oligos == 0){
      fprintf(report_file, "NO RIGHT PRIMER FOUND\n\n");
    } else {
      any_oligo_found = 1;
    }
  }
  if (print_warnings(report_file, pa, retval, NULL) != P3_EXIT_OK) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  if ((pa->primer_task != pick_primer_list )
         && (pa->primer_task != pick_sequencing_primers)) { 
    if (any_oligo_found == 1) { 
      print_oligo_header(report_file, "OLIGO", print_repeat_sim, pa->thermodynamic_oligo_alignment);
    }
    /* Print out the first line with the best primers */
    if ((pa->pick_left_primer) && (retval != NULL )
               && (retval->left_list.num_oligos > 0)){
      print_oligo(report_file, "LEFT_PRIMER", sa, retval->left_list.oligos, FORWARD, 
                  pa, pa->primer_args.seq_lib, print_repeat_sim);
      left_best = retval->left_list.oligos;
      num_printed = 1;
    }
    if ((pa->pick_intl_oligo) && (retval != NULL )
             && (retval->intl_list.num_oligos > 0)){
      print_oligo(report_file, "INTERNAL_OLIGO", sa, retval->intl_list.oligos, INTERNAL, 
                  pa, pa->intl_args.seq_lib, print_repeat_sim);
      intl_best = retval->intl_list.oligos;
      num_printed = 1;
    }
    if ((pa->pick_right_primer) && (retval != NULL )
             && (retval->right_list.num_oligos > 0)) {
      print_oligo(report_file, "RIGHT_PRIMER", sa, retval->right_list.oligos, REVERSE, 
                  pa, pa->primer_args.seq_lib, print_repeat_sim);
          right_best = retval->right_list.oligos;
          num_printed = 1;
    }
  }
  if(any_oligo_found == 1) { 
    fprintf(report_file, "SEQUENCE SIZE: %ld\n", (long int) strlen(sa->sequence));
    fprintf(report_file, "INCLUDED REGION SIZE: %d\n\n", sa->incl_length);
    print_intervals(report_file, "TARGETS", sa->targets.num_intervals, sa->targets.intervals, pa, sa);
    print_intervals(report_file, "EXCLUDED REGIONS", sa->excluded_regs.num_intervals, sa->excluded_regs.intervals, pa, sa);
    print_intervals(report_file, "INTERNAL OLIGO EXCLUDED REGIONS",
            sa->intl_excluded_regs.num_intervals, sa->intl_excluded_regs.intervals, pa, sa);
    print_ok_regs(report_file, "PAIR_OK_REGIONS", sa->ok_regs_given.num_intervals,
                       sa->ok_regs_given.left_intervals,
                       sa->ok_regs_given.right_intervals, pa, sa);
  }
  if (pa->primer_task != pick_primer_list ) {
    if (print_seq(report_file, pa, sa, retval, left_best, intl_best, right_best,
                  best_pairs, 0)) {
      return P3_EXIT_OUT_OF_MEMORY;
    }
  }
  fprintf(report_file, "\n");
  /* Print out the other primers */
  if ((pa->pick_left_primer) && (retval != NULL)) {
    print_more_oligos(report_file, "LEFT_PRIMER", sa, retval->left_list.oligos,
                      retval->left_list.num_oligos, FORWARD, pa,
                      pa->primer_args.seq_lib, print_repeat_sim, num_printed,
                      &additional_title_printed, 1);
  }
  if ((pa->pick_intl_oligo) && (retval != NULL)) {
    print_more_oligos(report_file, "INTERNAL_OLIGO", sa, retval->intl_list.oligos,
                      retval->intl_list.num_oligos, INTERNAL, pa,
                      pa->intl_args.seq_lib, print_repeat_sim, num_printed,
                      &additional_title_printed, 1);
  }
  if ((pa->pick_right_primer) && (retval != NULL)) {
    print_more_oligos(report_file, "RIGHT_PRIMER", sa, retval->right_list.oligos,
                      retval->right_list.num_oligos, REVERSE, pa,
                      pa->primer_args.seq_lib, print_repeat_sim, num_printed,
                      &additional_title_printed, 0);
  }
  if (explain_flag) 
    print_explain(report_file, pa, sa, retval, print_repeat_sim, pr_release);
  fprintf(report_file, "\n\n");
  return P3_EXIT_OK;
}

