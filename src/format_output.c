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

static int format_pairs(FILE *f, 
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

static int lib_sim_specified(const p3_global_settings *);
static void print_explain(FILE *, const p3_global_settings *, const seq_args *,
                          const p3retval *retval, int, const char *);
static void print_pair_info(FILE *, const primer_pair *, const seq_args *,
                            const p3_global_settings *);
static void print_oligo(FILE *, const char *, const seq_args *,
                        const primer_rec *, int, const p3_global_settings *, 
                        const seq_lib*, int);
static void print_oligo_header(FILE *, const char *, const int, const int);
static void print_pair_array(FILE *, const char*, int,
                             const interval_array_t, 
                             const p3_global_settings*, const seq_args*);
static void print_error(FILE *, const char *, const char *);
static void print_2_pair_array(FILE *, const char*, int,
                               const interval_array_t, 
                               const interval_array_t, 
                               const p3_global_settings*, const seq_args*);
static void print_rest(FILE *, const p3_global_settings *, 
                       const seq_args *,  const pair_array_t *);
static int  print_seq(FILE *, const p3_global_settings *, const seq_args *, 
                      const p3retval *retval, const primer_rec *left,
                      const primer_rec *intl, const primer_rec *right,
                      const pair_array_t *, int);
static void print_seq_lines(FILE *, const char *s, const char *n, int, int,
                            int, int);
static void print_stat_line(FILE *, const char *, oligo_stats s, int, int, int);
static void print_summary(FILE *, const p3_global_settings *, 
                          const seq_args *, const pair_array_t *, int);

/* Write everything out. fflush() reports only its own errors, ferror() also
   those of earlier writes. errno tells the reason of an error (EIO if it is
   not known any more), so nothing may be called between this function and
   the return to the caller. */
static int
flush_report(FILE *f)
{
  if (fflush(f) == EOF) {
    return P3_EXIT_OUTPUT_ERROR;
  }
  if (ferror(f)) {
    if (errno == 0) {
      errno = EIO;
    }
    return P3_EXIT_OUTPUT_ERROR;
  }
  return P3_EXIT_OK;
}

int
print_format_output(FILE *f,
                    const p3_global_settings *pa,
                    const seq_args *sa,
                    const p3retval *retval,
                    const char *pr_release,
                    int   explain_flag)
{  
  
  /* A place to put a string containing all error messages */
  pr_append_str *combined_retval_err = NULL;
  int status;

  if (NULL == f || NULL == pa || NULL == sa) {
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
    status = format_pairs(f, pa, sa, retval, &retval->best_pairs, 
                          pr_release, combined_retval_err, explain_flag);
    
    /* Print as primer list */
  } else {
    status = format_oligos(f, pa, sa, retval, pr_release,
                           combined_retval_err, explain_flag);
  }

  destroy_pr_append_str(combined_retval_err);
  if (status != P3_EXIT_OK) {
    return status;
  }
  return flush_report(f);
}

/* Print the warnings of a record, with a heading if seq_name is not NULL.
   Returns P3_EXIT_OK or P3_EXIT_OUT_OF_MEMORY. */
static int
print_warnings(FILE *f,
               const p3_global_settings *pa,
               const p3retval *retval,
               const char *seq_name)
{
  char *warning = p3_get_rv_and_gs_warnings(retval, pa);

  if (warning != NULL) {
    format_warning(f, seq_name, warning);
    free(warning);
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
format_pairs(FILE *f,
             const p3_global_settings *pa,
             const seq_args *sa,
             const p3retval *retval,
             const pair_array_t *best_pairs,
             const char *pr_release,
             const pr_append_str *combined_retval_err,
             int explain_flag)
{
  int print_lib_sim = lib_sim_specified(pa);

  /* If there are errors, print them and return. The warnings may explain
     them. */
  if (!pr_is_empty(combined_retval_err)) {
    if (print_warnings(f, pa, retval, sa->sequence_name) != P3_EXIT_OK) {
      return P3_EXIT_OUT_OF_MEMORY;
    }
    print_error(f, sa->sequence_name,
                pr_append_str_chars(combined_retval_err));
    return P3_EXIT_OK;
  }
  
  /* Print the sequence name if it is provided */
  if (NULL != sa->sequence_name)
    fprintf(f, "PRIMER PICKING RESULTS FOR %s\n\n", sa->sequence_name);
  
  /* Print if a mispriming library was used and which one */
  if (pa->p_args.repeat_lib != NULL)
    fprintf(f, "Using mispriming library %s\n",
            pa->p_args.repeat_lib->repeat_file);
  else
    fprintf(f, "No mispriming library specified\n");

  /* Print if a mispriming library for the internal oligo
   * was used and which one */
  if ( pa->pick_internal_oligo == 1 ) {
    if (pa->o_args.repeat_lib != NULL)
      fprintf(f, "Using internal oligo mishyb library %s\n",
              pa->o_args.repeat_lib->repeat_file);
    else
      fprintf(f, "No internal oligo mishyb library specified\n");
  }

  /* Print the index of the first base */
  fprintf(f, "Using %d-based sequence positions\n",
          p3_get_first_base_index(pa, sa));
  
  /* Complain if no primers are in the array */
  if (best_pairs->num_pairs == 0) fprintf(f, "NO PRIMERS FOUND\n\n");
  
  /* Print out the warnings */
  if (print_warnings(f, pa, retval, NULL) != P3_EXIT_OK) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  
  /* Print the results for the best pair */
  print_summary(f, pa, sa, best_pairs, 0);
  fprintf(f, "\n");

  /* Print nicely out the sequence with the best pair */
  if (print_seq(f, pa, sa, retval, NULL, NULL, NULL, best_pairs, 0)) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  
  /* Print out the alternative pairs */
  if (best_pairs->num_pairs > 1 ) print_rest(f, pa, sa, best_pairs);
  
  /* Print the primer picking statistics */
  if (explain_flag)
    print_explain(f, pa, sa, retval, print_lib_sim, pr_release);
  
  fprintf(f, "\n\n");
  return P3_EXIT_OK;
}

/* Prints out the results of a primer pair */
static void
print_summary(FILE *f, const p3_global_settings *pa,
              const seq_args *sa, const pair_array_t *best_pairs,
              int num)
{
    int seq_len = strlen(sa->sequence);
    int print_lib_sim = lib_sim_specified(pa);
    primer_pair *p;
    p = best_pairs->pairs + num;
    if (best_pairs->num_pairs > 0) {
        print_oligo_header(f, "OLIGO", print_lib_sim, pa->thermodynamic_oligo_alignment);
        print_oligo(f, "LEFT PRIMER", sa, p->left, FORWARD, pa,
                    pa->p_args.repeat_lib,
                    print_lib_sim);
        print_oligo(f, "RIGHT PRIMER", sa, p->right, REVERSE, pa,
                    pa->p_args.repeat_lib,
                    print_lib_sim);
        if ( pa->pick_internal_oligo == 1 )
            print_oligo(f, "INTERNAL OLIGO", sa, p->intl, INTERNAL,
                        pa, pa->o_args.repeat_lib,
                        print_lib_sim);
    }
    fprintf(f, "SEQUENCE SIZE: %d\n", seq_len);
    fprintf(f, "INCLUDED REGION SIZE: %d\n\n", sa->incl_l);

    if (best_pairs->num_pairs > 0) print_pair_info(f, p, sa, pa);
    print_pair_array(f, "TARGETS", sa->tar2.count, sa->tar2.pairs, pa, sa);
    print_pair_array(f, "EXCLUDED REGIONS", sa->excl2.count, sa->excl2.pairs, pa, sa);
    print_pair_array(f, "INTERNAL OLIGO EXCLUDED REGIONS",
                     sa->excl_internal2.count, sa->excl_internal2.pairs, pa, sa);
    print_2_pair_array(f, "PAIR_OK_REGIONS", sa->ok_regions_given.count,
                       sa->ok_regions_given.left_pairs,
                       sa->ok_regions_given.right_pairs, pa, sa);
}

/* Print the column headers for print_oligo(). The widths of the columns must
   match the formats there. */
static void
print_oligo_header(FILE *f, const char *s, const int print_lib_sim,
                   const int thermodynamic_oligo_alignment)
{
   if(thermodynamic_oligo_alignment==0)
     fprintf(f,
             "%-16s start  len      tm     gc%%   any    3' %sseq\n",
             s, print_lib_sim ? "  rep " : "");
   else 
     fprintf(f,
             "%-16s start  len      tm     gc%%  any_th  3'_th hairpin %sseq\n",
             s, print_lib_sim ? "  rep " : "");
}

/* Print one oligo as a row below print_oligo_header(). title is the first
   column, dir is FORWARD, REVERSE or INTERNAL, and seqlib is the library for
   this kind of oligo or NULL. */
static void
print_oligo(FILE *f,
            const char *title,
            const seq_args *sa,
            const primer_rec *o,
            int dir,
            const p3_global_settings *pa,
            const seq_lib *seqlib,
            int print_lib_sim)
{
    const char *format1;
    const char *seq;
    /* The primers with their overhangs, as in the Boulder-IO output */
    if (dir == FORWARD) {
      seq = pr_oligo_overhang_sequence(sa, o);
    } else if (dir == REVERSE) {
      seq = pr_oligo_rev_c_overhang_sequence(sa, o);
    } else if (o->rev_comp > 0) {
      seq = pr_internal_rev_c_sequence(sa, o);
    } else {
      seq = pr_oligo_sequence(sa, o);
    }
    if (NULL == seq) {
      seq = "?"; /* The oligo does not lie in the sequence */
    }
    if(pa->thermodynamic_oligo_alignment==1) {
      format1 = "%-16s %5d %4d %7.2f %7.2f   %5.2f  %5.2f ";
      fprintf(f, format1,
              title, o->start + sa->incl_s + p3_get_first_base_index(pa, sa),
              o->length, o->temp, o->gc_content, o->self_any,
              o->self_end);
      fprintf(f, "  %5.2f ",  o->hairpin_th);
    } else {
      format1  = "%-16s %5d %4d %7.2f %7.2f %5.2f %5.2f ";
      fprintf(f, format1,
              title, o->start + sa->incl_s + p3_get_first_base_index(pa, sa),
              o->length, o->temp, o->gc_content, o->self_any,
              o->self_end);
    }
    if (print_lib_sim) {
        if (seqlib != NULL && o->repeat_sim.score != NULL)
            fprintf(f, "%5.2f ",  o->repeat_sim.score[o->repeat_sim.max]);
        else 
            fprintf(f, "%5s ", "");
    }
    fprintf(f, "%s\n", seq);
    /* The same condition as in print_boulder.c */
    if (PR_DEFAULT_INSIDE_PENALTY != pa->inside_penalty
        || PR_DEFAULT_OUTSIDE_PENALTY != pa->outside_penalty
        || !PR_START_CODON_POS_IS_NULL(sa)) {
      fprintf(f, "POSITION PENALTY, QUALITY: %f, %f\n",
              o->position_penalty, o->quality);
    }
}

/* Print the intervals of a tag, such as the targets, in one line; nothing if
   num is 0. The starts are 0-based in the included region and are printed as
   positions of the input. */
static void
print_pair_array(FILE *f, const char* title, int num,
                 const interval_array_t array,
                 const p3_global_settings *pa,
                 const seq_args *sa)
{
    int j;
    if (num > 0) {
        fprintf(f, "%s (start, len)*:", title);
        for (j = 0; j < num; j++)
            fprintf(f, " %d,%d", 
                    array[j][0] + p3_get_first_base_index(pa, sa) + sa->incl_s,
                    array[j][1]);
        fprintf(f, "\n");
    }
}

/* The same for the regions of SEQUENCE_PRIMER_PAIR_OK_REGION_LIST, one for
   the left and one for the right primer. An empty region (-1, -1) is printed
   empty. */
static void
print_2_pair_array(FILE *f, const char* title, int num,
                   const interval_array_t left_array,
                   const interval_array_t right_array,
                   const p3_global_settings *pa,
                   const seq_args *sa)
{
    int j;
    if (num > 0) {
        fprintf(f, "%s (left_start, left_len, right_start, right_len)*:", title);
        for (j = 0; j < num; j++) {
          if ((left_array[j][0] == -1) && (left_array[j][1] == -1))
            fprintf(f, " ,,");
          else fprintf(f, " %d,%d,", 
                       left_array[j][0] + p3_get_first_base_index(pa, sa) + sa->incl_s,
                       left_array[j][1]);
          if ((right_array[j][0] == -1) && (right_array[j][1] == -1))
            fprintf(f, ",");
          else fprintf(f, "%d,%d", 
                       right_array[j][0] + p3_get_first_base_index(pa, sa) + sa->incl_s,
                       right_array[j][1]);
        }
        fprintf(f, "\n");
    }
}

/* What lies on a base in the picture of the sequence; a base can have several
   of these flags. VECTOR is everything outside of the included region. */
#define VECTOR           (1<<0)
#define LEFT_OLIGO       (1<<1)
#define RIGHT_OLIGO      (1<<2)
#define INTL_OLIGO       (1<<3)
#define TARGET           (1<<4)
#define EXCL_REGION      (1<<5)
#define INTL_EXCL_REGION (1<<6)

/* Prints out the ASCII picture of the sequence */
/* Return 1 on ENOMEM. Otherwise return 0. retval must not be NULL. */
/* left, intl and right are the oligos to draw when there are no primer
   pairs and the task is not pick_sequencing_primers; each may be NULL. */
static int
print_seq(FILE *f,
    const p3_global_settings *pa,
    const seq_args *sa,
    const p3retval *retval,
    const primer_rec *left,
    const primer_rec *intl,
    const primer_rec *right,
    const pair_array_t *best_pairs,
    int num)  /* The number of primer pair to print. */
{
    primer_rec *h2 = NULL;
    primer_rec *h3 = NULL;
    int len, i, j, start;
    int something_found = 0, vector_found = 0;
    int *notes;
    char *notestr;
    primer_pair *p;
    p = NULL;
    if(retval->output_type == primer_pairs) {
      p = best_pairs->pairs + num;
    }
    len = strlen(sa->sequence);
    if (!(notes = (int*) malloc(sizeof(*notes) * len))) return 1;
    memset(notes, 0, sizeof(*notes) * len);
    if (!(notestr = (char*) malloc(len + 1))) { free(notes); return 1; }
    memset(notestr, ' ', len);
    notestr[len] = '\0';

    /* i counts in the whole template, the oligos and regions count in the
       included region, so incl_s is added. The start of a right primer is its
       rightmost base. */
    for (i = 0; i < len; i++) {
        if (i < sa->incl_s || i >= sa->incl_s + sa->incl_l)
            notes[i] |= VECTOR;

        if (retval->output_type == primer_pairs && 
            best_pairs->num_pairs > 0) {
            if (i >= p->left->start + sa->incl_s
                && i < p->left->start + p->left->length + sa->incl_s)
                notes[i] |= LEFT_OLIGO;
            if (i >= p->right->start - p->right->length + 1 + sa->incl_s
                && i <= p->right->start + sa->incl_s)
                notes[i] |= RIGHT_OLIGO;
            if ( pa->pick_internal_oligo == 1
                && i >= p->intl->start + sa->incl_s 
                && i < p->intl->start + p->intl->length + sa->incl_s)
                notes[i] |= INTL_OLIGO;
        }
        else if (pa->primer_task != pick_sequencing_primers) {
            if (left != NULL
                && i >= left->start + sa->incl_s
                && i < left->start + left->length + sa->incl_s) {
                notes[i] |= LEFT_OLIGO;
            }
            if (right != NULL
                && i >= right->start - right->length + 1 + sa->incl_s
                && i <= right->start + sa->incl_s) {
                notes[i] |= RIGHT_OLIGO;
            }
            if (intl != NULL
                && i >= intl->start + sa->incl_s
                && i < intl->start + intl->length + sa->incl_s) {
                notes[i] |= INTL_OLIGO;
            }
        } else {
                if (pa->pick_right_primer && retval->rev.num_elem > 0){
                  h2 = retval->rev.oligo;
              for (j = 0; j < pa->num_return; j++) {
                    if(j > retval->rev.num_elem -1) break;
                    h3 = h2 + j;
                if(i >= h3->start - h3->length + 1 + sa->incl_s
                        && i <= h3->start + sa->incl_s)
                   notes[i] |= RIGHT_OLIGO;
                  }
            }           
                if (pa->pick_left_primer && retval->fwd.num_elem > 0){
                  h2 = retval->fwd.oligo;
              for (j = 0; j < pa->num_return; j++) {
                    if(j > retval->fwd.num_elem -1) break;
                    h3 = h2 + j;
                if(i < h3->start + h3->length + sa->incl_s &&
                   i >= h3->start + sa->incl_s) {
                   notes[i] |= LEFT_OLIGO;
                }
                  }
            }               
        }

        for (j = 0; j < sa->tar2.count; j++) {
            start = sa->tar2.pairs[j][0] + sa->incl_s;
            if (i >= start && i < start + sa->tar2.pairs[j][1])
                notes[i] |= TARGET;
        }
        for (j = 0; j < sa->excl2.count; j++) {
            start = sa->excl2.pairs[j][0] + sa->incl_s;
            if (i >= start && i < start + sa->excl2.pairs[j][1])
                notes[i] |= EXCL_REGION;
        }
        /* Without internal oligo the region has no effect */
        if (pa->pick_internal_oligo == 1) {
          for (j = 0; j < sa->excl_internal2.count; j++) {
            start = sa->excl_internal2.pairs[j][0] + sa->incl_s;
            if (i >= start && i < start + sa->excl_internal2.pairs[j][1])
                notes[i] |= INTL_EXCL_REGION;
          }
        }
    }
    /* Each base gets one character: the first test that fits wins, in the
       order of the KEYS below. Only sequencing primers are drawn over the
       target. ')' and '(' are a left and a right primer on a target. */
    for (i = 0; i < len; i++) {
        if (notes[i] & VECTOR) {
            vector_found = 1;
            notestr[i] = '.';
        }
        else if (notes[i] & EXCL_REGION)
            notestr[i] = 'X';
        else if (notes[i] & INTL_EXCL_REGION)
            notestr[i] = 'x';
        else if ((pa->primer_task == pick_sequencing_primers)
                && (notes[i] & LEFT_OLIGO)
                && (notes[i] & RIGHT_OLIGO))
            notestr[i] = '^';
        else if ((pa->primer_task == pick_sequencing_primers)
                && (notes[i] & LEFT_OLIGO))
            notestr[i] = '>';
        else if ((pa->primer_task == pick_sequencing_primers)
                && (notes[i] & RIGHT_OLIGO))
            notestr[i] = '<';
        else if ((notes[i] & TARGET) && (notes[i] & LEFT_OLIGO))
            notestr[i] = ')';
        else if ((notes[i] & TARGET) && (notes[i] & RIGHT_OLIGO))
            notestr[i] = '(';
        else if (notes[i] & TARGET)
            notestr[i] = '*';
        else if (notes[i] & LEFT_OLIGO)
            notestr[i] = '>';
        else if (notes[i] & RIGHT_OLIGO)
            notestr[i] = '<';
        else if (notes[i] & INTL_OLIGO)
            notestr[i] = '^';

        if (notes[i] != 0) something_found = 1;
    }

    print_seq_lines(f, sa->sequence, notestr, len, 60, something_found,
                    p3_get_first_base_index(pa, sa));

    if (something_found)
        fprintf(f, "KEYS (in order of precedence):\n");

    if (vector_found)
        fprintf(f, "...... vector sequence\n");

    if (sa->excl2.count > 0)
        fprintf(f, "XXXXXX excluded region\n");

    if (pa->pick_internal_oligo ==1 && sa->excl_internal2.count > 0)
        fprintf(f, "xxxxxx excluded region for internal oligo\n");

    if (sa->tar2.count > 0)
        fprintf(f, "****** target\n");

    if (retval->output_type == primer_pairs &&
        best_pairs->num_pairs > 0) {
           fprintf(f, ">>>>>> left primer\n");
           fprintf(f, "<<<<<< right primer\n");
           if ( pa->pick_internal_oligo == 1 )
              fprintf(f, "^^^^^^ internal oligo\n");
    } else if (pa->primer_task == pick_sequencing_primers) {
        fprintf(f, ">>>>>> left primer\n");
        fprintf(f, "<<<<<< right primer\n");
        fprintf(f, "^^^^^^ left primer / right primer overlap\n");
            
    }
    else {
        if (left != NULL) {
            fprintf(f, ">>>>>> left primer\n");
        }
        if (right != NULL) {
            fprintf(f, "<<<<<< right primer\n");
        }
        if (intl != NULL) {
            fprintf(f, "^^^^^^ internal oligo\n");
        }
    }

    if (something_found) fputc('\n', f);
    free(notes);
    free(notestr);
    return 0;
}

/* Print the sequence s in lines of line_size bases, each with its position in
   front. If something_found is 1, the characters of n, one for each base, are
   printed below the bases. seq_size is the length of both. */
static void
print_seq_lines(FILE *f, const char *s, const char *n, int seq_size, 
                int line_size, int something_found,
                int first_base_index)
{
    int i = 0;
    /* Width of the positions: that of the first or the last line, at
       least 5. The notes get the same margin, so that they stand below
       their bases. */
    char pos[16];
    int last_index = first_base_index
        + ((seq_size - 1) / line_size) * line_size;
    int first_width = snprintf(pos, sizeof(pos), "%d", first_base_index);
    int last_width = snprintf(pos, sizeof(pos), "%d", last_index);
    int width = 5;
    if (first_width > width) {
        width = first_width;
    }
    if (last_width > width) {
        width = last_width;
    }
    while (seq_size > line_size) {
        fprintf(f, "%*d ", width, i + first_base_index);
        fwrite(s, sizeof(*s), line_size, f);
        fputc('\n', f);
        if (something_found) {
            fprintf(f, "%*s ", width, "");
            fwrite(n, sizeof(*n), line_size, f);
            fprintf(f, "\n\n");
        }
        seq_size -= line_size;
        s += line_size;
        n += line_size;
        i += line_size;
    }
    if (something_found) {
        fprintf(f, "%*d %s\n%*s %s\n\n", width, i + first_base_index, s,
                width, "", n);
    } else {
        fprintf(f, "%*d %s\n\n", width, i + first_base_index, s);
    }
}

static void
print_pair_info(FILE *f, const primer_pair *p, const seq_args *sa,
                const p3_global_settings *pa)
{
  /* The product includes the overhangs, as in the Boulder-IO output */
  int product_size = p->product_size;
  if (NULL != sa->overhang_left) {
    product_size += strlen(sa->overhang_left);
  }
  if (NULL != sa->overhang_right) {
    product_size += strlen(sa->overhang_right);
  }
  fprintf(f, "PRODUCT SIZE: %d, ", product_size);
   if(pa->thermodynamic_oligo_alignment==0)
     fprintf(f, "PAIR ANY COMPL: %.2f, PAIR 3' COMPL: %.2f\n",
             p->compl_any, p->compl_end);
   else 
     fprintf(f, "PAIR ANY_TH COMPL: %.2f, PAIR 3'_TH COMPL: %.2f\n",
             p->compl_any, p->compl_end);
  if (pa->product_max_tm < PR_DEFAULT_PRODUCT_MAX_TM
      || pa->product_min_tm > PR_DEFAULT_PRODUCT_MIN_TM) {
    fprintf(f, "PRODUCT Tm: %.4f, ", p->product_tm);
    fprintf(f, "PRODUCT Tm - min(OLIGO Tm): %.4f\n",
            p->product_tm_oligo_tm_diff);
  }
}

/* Print the pairs after the best one, which print_summary() has printed */
static void
print_rest(FILE *f, const p3_global_settings *pa,
           const seq_args *sa,
           const pair_array_t *best_pairs)
{
    int i;
    int print_lib_sim = lib_sim_specified(pa);

    fprintf(f, "ADDITIONAL OLIGOS\n");
    fprintf(f, "   "); print_oligo_header(f, "", print_lib_sim, pa->thermodynamic_oligo_alignment);
    for (i = 1; i < best_pairs->num_pairs; i++) {
        fprintf(f, "\n%2d ", i);
        print_oligo(f, "LEFT PRIMER", sa, best_pairs->pairs[i].left, FORWARD,
                    pa, pa->p_args.repeat_lib, print_lib_sim);
        fprintf(f, "   ");
        print_oligo(f, "RIGHT PRIMER", sa, best_pairs->pairs[i].right, REVERSE,
                    pa, pa->p_args.repeat_lib, print_lib_sim);
        if ( pa->pick_internal_oligo == 1) {
            fprintf(f, "   ");
            print_oligo(f, "INTERNAL OLIGO", sa, best_pairs->pairs[i].intl,
                        INTERNAL, pa, pa->o_args.repeat_lib, print_lib_sim);
        }
        if (best_pairs->pairs[i].product_size > 0) {
            fprintf(f, "   ");
            print_pair_info(f, &best_pairs->pairs[i], sa, pa);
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
print_explain(FILE *f,
              const p3_global_settings *pa,
              const seq_args *sa,
              const p3retval *retval,
              int print_lib_sim,
              const char *pr_release)
{
   
   
  const char *format;  /* Format string for the table headers */
  /* Template masking uses the lowercase masking check */
  int lowercase_masking = pa->lowercase_masking || pa->mask_template;
  if(pa->thermodynamic_oligo_alignment==0)
    format    = "%6s%6s%6s%6s%6s%6s%6s%6s%6s%6s%6s%6s";
  else format = "%6s%6s%6s%6s%6s%6s%6s%6s%6s%6s%7s%6s";

  fprintf(f, "\nStatistics\n");
   
  if (!only_given_oligos(pa) || !(
                            (pa->pick_left_primer == 1 && pa->pick_internal_oligo == 0
                             && pa->pick_right_primer == 1
                             && sa->left_input && sa->right_input)
                            || (pa->pick_left_primer == 1 && pa->pick_internal_oligo == 1
                                && pa->pick_right_primer == 1
                                && sa->left_input && sa->right_input && sa->internal_input)
                            || (pa->pick_left_primer == 1 && pa->pick_internal_oligo == 0
                                && pa->pick_right_primer == 0
                                && sa->left_input)
                            || (pa->pick_left_primer == 0 && pa->pick_internal_oligo == 0
                                && pa->pick_right_primer == 1
                                && sa->right_input)
                            || (pa->pick_left_primer == 0 && pa->pick_internal_oligo == 1
                                && pa->pick_right_primer == 0
                                && sa->internal_input))) {
      /* print first row of header */
      if(pa->thermodynamic_oligo_alignment==0)
        fprintf(f, format, "", "con", "too",  "in",  "in",  "not", "",    "no",
                "tm",  "tm",  "  high", "high");
      else 
        fprintf(f, format, "", "con", "too",  "in",  "in",  "not", "",    "no",
                "tm",  "tm",  "   high", "high");
      if(pa->thermodynamic_oligo_alignment==1) 
        fprintf(f, "%6s", "high");
      if(print_lib_sim) 
        fprintf(f, "%6s", "high");
      fprintf(f, "%6s%6s", "", "high");
      if(lowercase_masking) 
        fprintf(f, "%6s", "lower");
      fprintf(f, "%6s\n", "");
      
      /* print second row of header */
      if(pa->thermodynamic_oligo_alignment==0) {
        fprintf(f, format, "", "sid", "many", "tar", "excl", "ok", "bad","GC",
                "too", "too", "any",  "3'");
      } else {
        fprintf(f, format, "", "sid", "many", "tar", "excl", "ok", "bad","GC",
                "too", "too", " any_th",  "3'_th");
        fprintf(f, "%6s", "hair-");
      }
           
      if(print_lib_sim) 
        fprintf(f, "%6s", "lib");
      fprintf(f, "%6s%6s", "poly", "end");
      if(lowercase_masking) 
        fprintf(f, "%6s", " case");
      fprintf(f, "%6s\n", "");
      
      /* print third row of header */
      if(pa->thermodynamic_oligo_alignment==0) 
        fprintf(f, format, "", "ered","Ns",   "get", "reg",  "reg", "GC%", "clamp",
                "low", "high"," compl", "compl");
      else
        fprintf(f, format, "", "ered","Ns",   "get", "reg",  "reg", "GC%", "clamp",
                "low", "high","  compl", "compl");
      if(pa->thermodynamic_oligo_alignment==1) 
        fprintf(f, "%6s", " pin");
      if(print_lib_sim) 
        fprintf(f, "%6s", "sim");
      fprintf(f, "%6s%6s", "X", "stab");
      if(lowercase_masking) 
        fprintf(f, "%6s", " end");
      if(lowercase_masking)
        fprintf(f, "%6s\n", "ok  ");
      else
        fprintf(f, "%6s\n", "ok");
  }
  if (pa->pick_left_primer == 1
      && !(only_given_oligos(pa) && sa->left_input))
    print_stat_line(f, "Left", retval->fwd.expl, 
                    print_lib_sim, lowercase_masking, pa->thermodynamic_oligo_alignment);
  
  if (pa->pick_right_primer == 1
      && !(only_given_oligos(pa) && sa->right_input))
    print_stat_line(f, "Right", retval->rev.expl,
                    print_lib_sim, lowercase_masking, pa->thermodynamic_oligo_alignment);
  
  if (pa->pick_internal_oligo == 1
      && !(only_given_oligos(pa) && sa->internal_input))
    print_stat_line(f, "Intl", retval->intl.expl, 
                    print_lib_sim, lowercase_masking, pa->thermodynamic_oligo_alignment);

  /* The table above has no columns for some counters, so also print
     all counters as in PRIMER_LEFT/RIGHT/INTERNAL_EXPLAIN */
  if (pa->pick_left_primer == 1
      && !(only_given_oligos(pa) && sa->left_input)) {
    fprintf(f, "Left Stats:\n%s\n",
            p3_get_oligo_array_explain_string(p3_get_rv_fwd(retval)));
  }
  if (pa->pick_right_primer == 1
      && !(only_given_oligos(pa) && sa->right_input)) {
    fprintf(f, "Right Stats:\n%s\n",
            p3_get_oligo_array_explain_string(p3_get_rv_rev(retval)));
  }
  if (pa->pick_internal_oligo == 1
      && !(only_given_oligos(pa) && sa->internal_input)) {
    fprintf(f, "Intl Stats:\n%s\n",
            p3_get_oligo_array_explain_string(p3_get_rv_intl(retval)));
  }

  if (pa->pick_left_primer == 1 && pa->pick_right_primer == 1) {
    fprintf(f, "Pair Stats:\n%s\n",
            p3_get_pair_array_explain_string(p3_get_rv_best_pairs(retval)));
  }
  fprintf(f, "%s\n", pr_release);
}

/* Print one row of the table in print_explain(). The order and the widths of
   the columns must match the header there. t is the first column; "Left" and
   "Right" also select the counter for the OK regions. */
static void
print_stat_line(FILE *f, const char *t, oligo_stats s,
                int print_lib_sim, int lowercase_masking,
                int thermodynamic_oligo_alignment)
{
   /* The space before %5d keeps counts of 6 and more digits apart */
   const char *format = "%-6s%6d %5d %5d %5d %5d %5d %5d %5d %5d";
   if (!strcmp(t, "Left"))
     fprintf(f,format, t, s.considered, s.ns, s.target, s.excluded,
             s.not_in_any_left_ok_region, s.gc, s.gc_clamp, s.temp_min, s.temp_max);
   else if (!strcmp(t, "Right"))
          fprintf(f,format, t, s.considered, s.ns, s.target, s.excluded,
                  s.not_in_any_right_ok_region, s.gc, s.gc_clamp, s.temp_min, s.temp_max);
   else fprintf(f,format, t, s.considered, s.ns, s.target, s.excluded,
                0, s.gc, s.gc_clamp, s.temp_min, s.temp_max);
   if(thermodynamic_oligo_alignment) {
      fprintf(f, "  %5d %5d %5d", s.compl_any, s.compl_end, s.hairpin_th);
   } else {
      fprintf(f, " %5d %5d", s.compl_any, s.compl_end);
   }
   if (print_lib_sim) fprintf(f, " %5d",s.repeat_score);
   fprintf(f, " %5d %5d",s.poly_x, s.stability);
   if (lowercase_masking) fprintf(f, " %5d",s.gmasked);
   fprintf(f, " %5d\n", s.ok);
}


/* 
 * Return true iff a check for library similarity has been specified for
 * either the primer pair or the internal oligo.
 */
static int
lib_sim_specified(const p3_global_settings *pa) {
  return (pa->p_args.repeat_lib || pa->o_args.repeat_lib);
}

static void
print_error(FILE *f, const char* seq_name, const char *err)
{
  if (NULL != seq_name)
    fprintf(f, "PRIMER PICKING RESULTS FOR %s\n\n", seq_name);
  if (err != NULL)
    fprintf(f, "INPUT PROBLEM: %s\n\n", err);
}

int
format_error(FILE *f, const char* seq_name, const char *err)
{
  print_error(f, seq_name, err);
  return flush_report(f);
}

void
format_warning(FILE *f, const char* seq_name, const char *err)
{
  if (NULL != seq_name)
    fprintf(f, "WARNINGS FOR %s\n\n", seq_name);
  if (err != NULL) 
    fprintf(f, "WARNING: %s\n\n", err);
}

/* Print the rows of oligos after the first rest_count ones of one
   oligo list, at most pa->num_return rows in all. Prints nothing if
   there is no such row. If rest_count is 1, the first table printed
   gets the heading "ADDITIONAL OLIGOS"; *additional_printed records
   that it was printed. If rest_count is 0 and newline_after is set,
   the table is followed by "\n ". */
static void
print_more_oligos(FILE *f,
                  const char *title,
                  const seq_args *sa,
                  const primer_rec *oligos,
                  int num_elem,
                  int type,
                  const p3_global_settings *pa,
                  const seq_lib *lib,
                  int print_lib_sim,
                  int rest_count,
                  int *additional_printed,
                  int newline_after)
{
  int i;
  int last = num_elem;

  if (pa->num_return < last) {
    last = pa->num_return;
  }
  if (last <= rest_count) {
    return;
  }
  if (rest_count == 1 && *additional_printed == 0) {
    fprintf(f, "ADDITIONAL OLIGOS\n");
    *additional_printed = 1;
  }
  fprintf(f, "   ");
  print_oligo_header(f, "", print_lib_sim, pa->thermodynamic_oligo_alignment);
  for (i = rest_count; i < last; i++) {
    fprintf(f, "%2d ", i + 1 - rest_count);
    print_oligo(f, title, sa, oligos + i, type, pa, lib, print_lib_sim);
  }
  if (rest_count == 0 && newline_after) {
    fprintf(f, "\n ");
  }
}

/* Print the report for a result without pairs (output_type primer_list): the
   best oligo of each list, the picture of the sequence, the other oligos and
   the statistics. For pick_primer_list and pick_sequencing_primers there is
   no best oligo, for pick_primer_list also no picture. Returns P3_EXIT_OK or
   P3_EXIT_OUT_OF_MEMORY. */
static int
format_oligos(FILE *f,
              const p3_global_settings *pa,
              const seq_args    *sa,
              const p3retval *retval,
              const char* pr_release,
              const pr_append_str *combined_retval_err,
              int explain_flag)
{
  int print_lib_sim = lib_sim_specified(pa);
  int print_primers = 0;
  const primer_rec *best_left = NULL;
  const primer_rec *best_intl = NULL;
  const primer_rec *best_right = NULL;
  pair_array_t *best_pairs;
  int rest_count = 0;
  int additional_printed = 0;

  best_pairs = NULL;

  if (!pr_is_empty(combined_retval_err)) {
    if (print_warnings(f, pa, retval, sa->sequence_name) != P3_EXIT_OK) {
      return P3_EXIT_OUT_OF_MEMORY;
    }
    print_error(f, sa->sequence_name,
                pr_append_str_chars(combined_retval_err));
    return P3_EXIT_OK;
  }

  if (NULL != sa->sequence_name)
    fprintf(f, "PRIMER PICKING RESULTS FOR %s\n\n", sa->sequence_name);
  if (pa->pick_left_primer || pa->pick_right_primer) {
    if (pa->p_args.repeat_lib != NULL)
      fprintf(f, "Using mispriming library %s\n",
              pa->p_args.repeat_lib->repeat_file);
    else
      fprintf(f, "No mispriming library specified\n");
  } 
  if (pa->pick_internal_oligo) {
    if (pa->o_args.repeat_lib != NULL)
      fprintf(f, "Using internal oligo mishyb library %s\n",
              pa->o_args.repeat_lib->repeat_file);
    else
      fprintf(f, "No internal oligo mishyb library specified\n");
  }
  fprintf(f, "Using %d-based sequence positions\n",
          p3_get_first_base_index(pa, sa));

  if (pa->pick_left_primer) {
    if (retval->fwd.num_elem == 0){
        fprintf(f, "NO LEFT PRIMER FOUND\n\n");
    } else {
        print_primers = 1;
    }
  }
  if (pa->pick_internal_oligo) {
    if (retval->intl.num_elem == 0){
      fprintf(f, "NO INTERNAL OLIGO FOUND\n\n");
    } else {
      print_primers = 1;
    }
  }
  if (pa->pick_right_primer) {
    if (retval->rev.num_elem == 0){
      fprintf(f, "NO RIGHT PRIMER FOUND\n\n");
    } else {
      print_primers = 1;
    }
  }
  if (print_warnings(f, pa, retval, NULL) != P3_EXIT_OK) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  if ((pa->primer_task != pick_primer_list )
         && (pa->primer_task != pick_sequencing_primers)) { 
    if (print_primers == 1) { 
      print_oligo_header(f, "OLIGO", print_lib_sim, pa->thermodynamic_oligo_alignment);
    }
    /* Print out the first line with the best primers */
    if ((pa->pick_left_primer) && (retval != NULL )
               && (retval->fwd.num_elem > 0)){
      print_oligo(f, "LEFT_PRIMER", sa, retval->fwd.oligo, FORWARD, 
                  pa, pa->p_args.repeat_lib, print_lib_sim);
      best_left = retval->fwd.oligo;
      rest_count = 1;
    }
    if ((pa->pick_internal_oligo) && (retval != NULL )
             && (retval->intl.num_elem > 0)){
      print_oligo(f, "INTERNAL_OLIGO", sa, retval->intl.oligo, INTERNAL, 
                  pa, pa->o_args.repeat_lib, print_lib_sim);
      best_intl = retval->intl.oligo;
      rest_count = 1;
    }
    if ((pa->pick_right_primer) && (retval != NULL )
             && (retval->rev.num_elem > 0)) {
      print_oligo(f, "RIGHT_PRIMER", sa, retval->rev.oligo, REVERSE, 
                  pa, pa->p_args.repeat_lib, print_lib_sim);
          best_right = retval->rev.oligo;
          rest_count = 1;
    }
  }
  if(print_primers == 1) { 
    fprintf(f, "SEQUENCE SIZE: %ld\n", (long int) strlen(sa->sequence));
    fprintf(f, "INCLUDED REGION SIZE: %d\n\n", sa->incl_l);
    print_pair_array(f, "TARGETS", sa->tar2.count, sa->tar2.pairs, pa, sa);
    print_pair_array(f, "EXCLUDED REGIONS", sa->excl2.count, sa->excl2.pairs, pa, sa);
    print_pair_array(f, "INTERNAL OLIGO EXCLUDED REGIONS",
            sa->excl_internal2.count, sa->excl_internal2.pairs, pa, sa);
    print_2_pair_array(f, "PAIR_OK_REGIONS", sa->ok_regions_given.count,
                       sa->ok_regions_given.left_pairs,
                       sa->ok_regions_given.right_pairs, pa, sa);
  }
  if (pa->primer_task != pick_primer_list ) {
    if (print_seq(f, pa, sa, retval, best_left, best_intl, best_right,
                  best_pairs, 0)) {
      return P3_EXIT_OUT_OF_MEMORY;
    }
  }
  fprintf(f, "\n");
  /* Print out the other primers */
  if ((pa->pick_left_primer) && (retval != NULL)) {
    print_more_oligos(f, "LEFT_PRIMER", sa, retval->fwd.oligo,
                      retval->fwd.num_elem, FORWARD, pa,
                      pa->p_args.repeat_lib, print_lib_sim, rest_count,
                      &additional_printed, 1);
  }
  if ((pa->pick_internal_oligo) && (retval != NULL)) {
    print_more_oligos(f, "INTERNAL_OLIGO", sa, retval->intl.oligo,
                      retval->intl.num_elem, INTERNAL, pa,
                      pa->o_args.repeat_lib, print_lib_sim, rest_count,
                      &additional_printed, 1);
  }
  if ((pa->pick_right_primer) && (retval != NULL)) {
    print_more_oligos(f, "RIGHT_PRIMER", sa, retval->rev.oligo,
                      retval->rev.num_elem, REVERSE, pa,
                      pa->p_args.repeat_lib, print_lib_sim, rest_count,
                      &additional_printed, 0);
  }
  if (explain_flag) 
    print_explain(f, pa, sa, retval, print_lib_sim, pr_release);
  fprintf(f, "\n\n");
  return P3_EXIT_OK;
}

