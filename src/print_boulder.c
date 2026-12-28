/*
Copyright (c) 1996,1997,1998,1999,2000,2001,2004,2006,2007,2008
Whitehead Institute for Biomedical Research, Steve Rozen
(http://purl.com/STEVEROZEN/), Andreas Untergasser and Helen Skaletsky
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
    along with this file (file gpl-2.0.txt in the source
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

#include <string.h> /* strcpy */
#include "print_boulder.h"

#include "p3_exit_codes.h"
static const char *pr_program_name = "Program name is probably primer3_core";

/* For a tag without a number, such as PRIMER_WARNING */
#define NO_NUMBER (-1)

static void   print_all_explain(FILE *out,
                                const p3_global_settings *,
                                const seq_args *, 
                                const p3retval *);

/* The functions output_...() print one tag with its value to out, one
   function for each type of value. The tag consists of group, number and
   field, joined by '_': "PRIMER_LEFT", 0 and "TM" give PRIMER_LEFT_0_TM.
   number is the number of the pair or oligo, field can be empty. */

static void
output_tag(FILE *out, const char *group, int number, const char *field)
{
  fprintf(out, "%s", group);
  if (number != NO_NUMBER) {
    fprintf(out, "_%d", number);
  }
  if (field[0] != '\0') {
    fprintf(out, "_%s", field);
  }
  fprintf(out, "=");
}

static void
output_text(FILE *out, const char *group, int number, const char *field,
            const char *text)
{
  output_tag(out, group, number, field);
  fprintf(out, "%s\n", text);
}

static void
output_integer(FILE *out, const char *group, int number, const char *field,
               int value)
{
  output_tag(out, group, number, field);
  fprintf(out, "%d\n", value);
}

/* decimals is the number of digits after the decimal point */
static void
output_number(FILE *out, const char *group, int number, const char *field,
              int decimals, double value)
{
  output_tag(out, group, number, field);
  fprintf(out, "%.*f\n", decimals, value);
}

/* Start and length of an oligo */
static void
output_position(FILE *out, const char *group, int number, const char *field,
                int start, int length)
{
  output_tag(out, group, number, field);
  fprintf(out, "%d,%d\n", start, length);
}

/* The best match in a mispriming library */
static void
output_library_hit(FILE *out, const char *group, int number,
                   const char *field, double score, const char *name)
{
  output_tag(out, group, number, field);
  fprintf(out, "%.2f, %s\n", score, name);
}

/* Print the data for chosen primer pairs to stdout in "boulderio" format. */
void
print_boulder(const p3_global_settings *pa,
              const seq_args *sa,
              const p3retval *retval,
              int   explain_flag) {
  FILE *out = stdout;

  /* The pointers to warning tag */
  char *warning;

  /* A place to put a string containing all error messages */
  pr_append_str *combined_retval_err = NULL;

  /* Pointers for the primer set just printing */
  primer_rec *fwd, *rev, *intl;
 
  /* Variables only used for Primer Lists */
  int num_fwd, num_rev, num_int, num_pair, num_print;
  int print_fwd = 0;
  int print_rev = 0;
  int print_int = 0;
    
  /* Switches for printing this primer */
  int go_fwd = 0;
  int go_rev = 0;
  int go_int = 0;
    
  /* The number of loop cycles */
  int loop_max;
    
  /* That links to the included region */
  int i, incl_s = sa->incl_s;
  /* SEQUENCE_FIRST_BASE_INDEX or PRIMER_FIRST_BASE_INDEX */
  int first_base_index = p3_get_first_base_index(pa, sa);

  /* Check: are all pointers linked to something*/
  PR_ASSERT(NULL != pa);
  PR_ASSERT(NULL != sa);
        
  /* Check if there are warnings and print them */
  if ((warning = p3_get_rv_and_gs_warnings(retval, pa)) != NULL) { 
    output_text(out, "PRIMER_WARNING", NO_NUMBER, "", warning);
    free(warning);
  }

  combined_retval_err = create_pr_append_str();
  if (NULL == combined_retval_err) {
    fprintf(stderr, "primer3: out of memory\n");
    exit(P3_EXIT_OUT_OF_MEMORY); /* Out of memory */
  }

  if (pr_append_new_chunk_external(combined_retval_err, 
                                   retval->glob_err.data)) {
    fprintf(stderr, "primer3: out of memory\n");
    exit(P3_EXIT_OUT_OF_MEMORY);
  }

  if (pr_append_new_chunk_external(combined_retval_err, 
                                   retval->per_sequence_err.data)) {
    fprintf(stderr, "primer3: out of memory\n");
    exit(P3_EXIT_OUT_OF_MEMORY);
  }

  /* Check if there are errors, print and return */
  if (!pr_is_empty(combined_retval_err)) {
    print_boulder_error(pr_append_str_chars(combined_retval_err));
    destroy_pr_append_str(combined_retval_err);
    return;
  }
  destroy_pr_append_str(combined_retval_err);

  /* Get how many primers are in the array */
  num_fwd = retval->fwd.num_elem;
  num_rev = retval->rev.num_elem;
  num_int = retval->intl.num_elem;
  num_pair = retval->best_pairs.num_pairs;

  /* Prints out statistics about the primers */
  if (explain_flag) {
    print_all_explain(out, pa, sa, retval);
  }
    
  /* Print out the stop codon if a reading frame was specified */
  if (!PR_START_CODON_POS_IS_NULL(sa)) {
    int stop = retval->stop_codon_pos;
    if (stop != -1) {
      stop += first_base_index;
    } else if (first_base_index < 0) {
      stop = PR_NULL_START_CODON_POS;   /* -1000000: below every position */
    }
    output_integer(out, "PRIMER_STOP_CODON_POSITION", NO_NUMBER, "", stop);
  }
    
  /* How often has the loop to be done? */
  if (retval->output_type == primer_list) {
    /* For Primer Lists: Figure out how many primers are in
     * the array that can be printed. If more than needed,
     * set it to the number requested. */

    /* Get how may primers should be printed */
    num_print = pa->num_return;
    /* Set how many primers will be printed */
    print_fwd = (num_print < num_fwd) ? num_print : num_fwd;
    print_rev = (num_print < num_rev) ? num_print : num_rev;
    print_int = (num_print < num_int) ? num_print : num_int;
    /* Get which list has to print most primers */
    loop_max = 0;
    if (loop_max < print_fwd) {
      loop_max = print_fwd;
    }
    if (loop_max < print_rev) {
      loop_max = print_rev;
    }
    if (loop_max < print_int) {
      loop_max = print_int;
    }
    /* Now the vars are there how often we have to go
     * through the loop and how many of each primer can
     * be printed. */
    num_pair = 0;
  } else {
    loop_max = num_pair;
    /* Set how many primers will be printed */
    print_fwd = num_pair;
    print_rev = num_pair;
    if (num_int != 0) {
      print_int = num_pair;
    }
  }

  output_integer(out, "PRIMER_LEFT_NUM_RETURNED", NO_NUMBER, "", print_fwd);
  output_integer(out, "PRIMER_RIGHT_NUM_RETURNED", NO_NUMBER, "", print_rev);
  output_integer(out, "PRIMER_INTERNAL_NUM_RETURNED", NO_NUMBER, "",
                 print_int);
  output_integer(out, "PRIMER_PAIR_NUM_RETURNED", NO_NUMBER, "", num_pair);
  
  /* --------------------------------------- */
  /* Start of the loop printing all pairs or primers or oligos */
  for(i=0; i<loop_max; i++) {
    /* What needs to be printed */
    /* The conditions for primer lists */

    if (retval->output_type == primer_list) {
      /* Attach the selected primers to the pointers */
      fwd = &retval->fwd.oligo[i];
      rev = &retval->rev.oligo[i];
      intl = &retval->intl.oligo[i];
      /* Do fwd oligos have to be printed? */
      if ((pa->pick_left_primer) && (i < print_fwd)) {
        go_fwd = 1;
      } else {
        go_fwd = 0;
      }
      /* Do rev oligos have to be printed? */
      if ((pa->pick_right_primer) && (i < print_rev)) {
        go_rev = 1;
      } else {
        go_rev = 0;
      }
      /* Do int oligos have to be printed? */
      if ((pa->pick_internal_oligo) && (i < print_int)) {
        go_int = 1;
      } else {
        go_int = 0;
      }
    }  else {
      /* We will print primer pairs or pairs plus internal oligos */
      /* Get pointers to the primer_rec's that we will print */
      fwd  = retval->best_pairs.pairs[i].left;
      rev  = retval->best_pairs.pairs[i].right;
      intl = retval->best_pairs.pairs[i].intl;
      /* Pairs must have fwd and rev primers */
      go_fwd = 1;
      go_rev = 1;
      /* Do hyb oligos have to be printed? */
      if (pa->pick_internal_oligo == 1) {
        go_int = 1;
      } else {
        go_int = 0;
      }
    }
      
    /* Print out the Pair Penalties */
    if (retval->output_type == primer_pairs) {
      output_number(out, "PRIMER_PAIR", i, "PENALTY", 6,
                    retval->best_pairs.pairs[i].pair_quality);
    }

    /* Print single primer penalty */
    if (go_fwd == 1) {
      output_number(out, "PRIMER_LEFT", i, "PENALTY", 6, fwd->quality);
    }
    if (go_rev == 1) {
      output_number(out, "PRIMER_RIGHT", i, "PENALTY", 6, rev->quality);
    }
    if (go_int == 1) {
      output_number(out, "PRIMER_INTERNAL", i, "PENALTY", 6, intl->quality);
    }

    /* Print the oligo_problems */
    if (go_fwd == 1 && p3_ol_has_any_problem(fwd)) {
      output_text(out, "PRIMER_LEFT", i, "PROBLEMS",
                  p3_get_ol_problem_string(fwd));
    }
    if (go_rev == 1 && p3_ol_has_any_problem(rev)) {
      output_text(out, "PRIMER_RIGHT", i, "PROBLEMS",
                  p3_get_ol_problem_string(rev));
    }
    if (go_int == 1 && p3_ol_has_any_problem(intl)) {
      output_text(out, "PRIMER_INTERNAL", i, "PROBLEMS",
                  p3_get_ol_problem_string(intl));
    }

    /* Print primer sequences. */
    if (go_fwd == 1) {
      output_text(out, "PRIMER_LEFT", i, "SEQUENCE",
                  pr_oligo_overhang_sequence(sa, fwd));
    }
    if (go_rev == 1) {
      output_text(out, "PRIMER_RIGHT", i, "SEQUENCE",
                  pr_oligo_rev_c_overhang_sequence(sa, rev));
    }
    if(go_int == 1) {
      if (intl->rev_comp > 0) {
        output_text(out, "PRIMER_INTERNAL", i, "SEQUENCE",
                    pr_internal_rev_c_sequence(sa,intl));
        output_integer(out, "PRIMER_INTERNAL", i, "REVERSE_COMPLEMENTED",
                       intl->rev_comp);
      } else {
        output_text(out, "PRIMER_INTERNAL", i, "SEQUENCE",
                    pr_oligo_sequence(sa,intl));
      }
    }
    /* Print primer start and length */
    if (go_fwd == 1) {
      output_position(out, "PRIMER_LEFT", i, "",
                      fwd->start + incl_s + first_base_index, fwd->length);
    }
    if (go_rev == 1) {
      output_position(out, "PRIMER_RIGHT", i, "",
                      rev->start + incl_s + first_base_index, rev->length);
    }
    if (go_int == 1) {
      output_position(out, "PRIMER_INTERNAL", i, "",
                      intl->start + incl_s + first_base_index, intl->length);
    }

    /* Print primer Tm */
    if (go_fwd == 1) {
      output_number(out, "PRIMER_LEFT", i, "TM", 3, fwd->temp);
    }
    if (go_rev == 1) {
      output_number(out, "PRIMER_RIGHT", i, "TM", 3, rev->temp);
    }
    if (go_int == 1) {
      output_number(out, "PRIMER_INTERNAL", i, "TM", 3, intl->temp);
    }

    /* Print fraction bound at the annealing temperature */
    if ((pa->annealing_temp > 0.0) && (pa->salt_corrections != 2)) {
      if ((go_fwd == 1) && (fwd->bound > 0.0)) {
        output_number(out, "PRIMER_LEFT", i, "BOUND", 3, fwd->bound);
      }
      if ((go_rev == 1) && (rev->bound > 0.0)) {
        output_number(out, "PRIMER_RIGHT", i, "BOUND", 3, rev->bound);
      }
      if ((go_int == 1) && (intl->bound > 0.0)) {
        output_number(out, "PRIMER_INTERNAL", i, "BOUND", 3, intl->bound);
      }
    }

    /* Print primer GC content */
    if (go_fwd == 1) {
      output_number(out, "PRIMER_LEFT", i, "GC_PERCENT", 3, fwd->gc_content);
    }
    if (go_rev == 1) {
      output_number(out, "PRIMER_RIGHT", i, "GC_PERCENT", 3, rev->gc_content);
    }
    if (go_int == 1) {
      output_number(out, "PRIMER_INTERNAL", i, "GC_PERCENT", 3,
                    intl->gc_content);
    }

    /* Print primer self_any*/
    if (go_fwd == 1 && pa->thermodynamic_oligo_alignment==0) {
      output_number(out, "PRIMER_LEFT", i, "SELF_ANY", 2, fwd->self_any);
    }
    if (go_rev == 1 && pa->thermodynamic_oligo_alignment==0) {
      output_number(out, "PRIMER_RIGHT", i, "SELF_ANY", 2, rev->self_any);
    }
    if (go_int == 1 && pa->thermodynamic_oligo_alignment==0) {
      output_number(out, "PRIMER_INTERNAL", i, "SELF_ANY", 2, intl->self_any);
    }
    /* Print primer self_any thermodynamical approach */
    if (go_int == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_number(out, "PRIMER_INTERNAL", i, "SELF_ANY_TH", 2,
                    intl->self_any);
    }
    if (go_fwd == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_number(out, "PRIMER_LEFT", i, "SELF_ANY_TH", 2, fwd->self_any);
    }
    if (go_rev == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_number(out, "PRIMER_RIGHT", i, "SELF_ANY_TH", 2, rev->self_any);
    }
    /* Print primer secondary structures*/
    if (go_fwd == 1 && pa->show_secondary_structure_alignment==1 && fwd->self_any_struct != NULL) {
      output_text(out, "PRIMER_LEFT", i, "SELF_ANY_STRUCT",
                  fwd->self_any_struct);
    }
    if (go_rev == 1 && pa->show_secondary_structure_alignment==1 && rev->self_any_struct != NULL) {
      output_text(out, "PRIMER_RIGHT", i, "SELF_ANY_STRUCT",
                  rev->self_any_struct);
    }
    if (go_int == 1 && pa->show_secondary_structure_alignment==1 && intl->self_any_struct != NULL) {
      output_text(out, "PRIMER_INTERNAL", i, "SELF_ANY_STRUCT",
                  intl->self_any_struct);
    }

    /* Print primer self_end and secondary structures*/
    if (go_fwd == 1 && pa->thermodynamic_oligo_alignment==0) {
      output_number(out, "PRIMER_LEFT", i, "SELF_END", 2, fwd->self_end);
    }
    if (go_rev == 1 && pa->thermodynamic_oligo_alignment==0) {
      output_number(out, "PRIMER_RIGHT", i, "SELF_END", 2, rev->self_end);
    }
    if (go_int == 1 && pa->thermodynamic_oligo_alignment==0) {
      output_number(out, "PRIMER_INTERNAL", i, "SELF_END", 2, intl->self_end);
    }
    /* Print primer self_end thermodynamical approach */
    if (go_int == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_number(out, "PRIMER_INTERNAL", i, "SELF_END_TH", 2,
                    intl->self_end);
    }
    if (go_fwd == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_number(out, "PRIMER_LEFT", i, "SELF_END_TH", 2, fwd->self_end);
    }
    if (go_rev == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_number(out, "PRIMER_RIGHT", i, "SELF_END_TH", 2, rev->self_end);
    }
    /* Print primer secondary structures*/
    if (go_fwd == 1 && pa->show_secondary_structure_alignment==1 && fwd->self_end_struct != NULL) {
      output_text(out, "PRIMER_LEFT", i, "SELF_END_STRUCT",
                  fwd->self_end_struct);
    }
    if (go_rev == 1 && pa->show_secondary_structure_alignment==1 && rev->self_end_struct != NULL) {
      output_text(out, "PRIMER_RIGHT", i, "SELF_END_STRUCT",
                  rev->self_end_struct);
    }
    if (go_int == 1 && pa->show_secondary_structure_alignment==1 && intl->self_end_struct != NULL) {
      output_text(out, "PRIMER_INTERNAL", i, "SELF_END_STRUCT",
                  intl->self_end_struct);
    }

    /* Print primer hairpin */
    if (go_fwd == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_number(out, "PRIMER_LEFT", i, "HAIRPIN_TH", 2, fwd->hairpin_th);
    }
    if (go_rev == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_number(out, "PRIMER_RIGHT", i, "HAIRPIN_TH", 2, rev->hairpin_th);
    }
    if (go_int == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_number(out, "PRIMER_INTERNAL", i, "HAIRPIN_TH", 2,
                    intl->hairpin_th);
    }
    /* Print primer secondary structures*/
    if (go_fwd == 1 && pa->show_secondary_structure_alignment==1 && fwd->hairpin_struct != NULL) {
      output_text(out, "PRIMER_LEFT", i, "HAIRPIN_STRUCT",
                  fwd->hairpin_struct);
    }
    if (go_rev == 1 && pa->show_secondary_structure_alignment==1 && rev->hairpin_struct != NULL) {
      output_text(out, "PRIMER_RIGHT", i, "HAIRPIN_STRUCT",
                  rev->hairpin_struct);
    }
    if (go_int == 1 && pa->show_secondary_structure_alignment==1 && intl->hairpin_struct != NULL) {
      output_text(out, "PRIMER_INTERNAL", i, "HAIRPIN_STRUCT",
                  intl->hairpin_struct);
    }

    /*Print out primer mispriming scores */
     if (seq_lib_num_seq(pa->p_args.repeat_lib) > 0) {
       if (go_fwd == 1) {
         output_library_hit(out, "PRIMER_LEFT", i, "LIBRARY_MISPRIMING",
                            fwd->repeat_sim.score[fwd->repeat_sim.max],
                            fwd->repeat_sim.name);
       }
       if (go_rev == 1) {
         output_library_hit(out, "PRIMER_RIGHT", i, "LIBRARY_MISPRIMING",
                            rev->repeat_sim.score[rev->repeat_sim.max],
                            rev->repeat_sim.name);
       }
       if (retval->output_type == primer_pairs) {
         output_library_hit(out, "PRIMER_PAIR", i, "LIBRARY_MISPRIMING",
                            retval->best_pairs.pairs[i].repeat_sim,
                            retval->best_pairs.pairs[i].rep_name);
       }
     }
                
     /* Print out internal oligo mispriming scores */
     if (go_int == 1 && seq_lib_num_seq(pa->o_args.repeat_lib) > 0) {
       output_library_hit(out, "PRIMER_INTERNAL", i, "LIBRARY_MISHYB",
                          intl->repeat_sim.score[intl->repeat_sim.max],
                          intl->repeat_sim.name);
     }

    /* If a sequence quality was provided, print it*/
    if (NULL != sa->quality){
      if (go_fwd == 1) {
        output_integer(out, "PRIMER_LEFT", i, "MIN_SEQ_QUALITY",
                       fwd->seq_quality);
        output_integer(out, "PRIMER_LEFT", i, "MIN_END_SEQ_QUALITY",
                       fwd->seq_end_quality);
      }
      if (go_rev == 1) {
        output_integer(out, "PRIMER_RIGHT", i, "MIN_SEQ_QUALITY",
                       rev->seq_quality);
        output_integer(out, "PRIMER_RIGHT", i, "MIN_END_SEQ_QUALITY",
                       rev->seq_end_quality);
      }
      if (go_int == 1 && (retval->output_type == primer_list)) {
        output_integer(out, "PRIMER_INTERNAL", i, "MIN_SEQ_QUALITY",
                       intl->seq_quality);
      }
      /* Has to be here and in primer pairs for backward compatibility */
    }
        
    /* Print position penalty, this is for backward compatibility */
    if (!_PR_DEFAULT_POSITION_PENALTIES(pa)
        || !PR_START_CODON_POS_IS_NULL(sa)){
      if (go_fwd == 1) {
        output_number(out, "PRIMER_LEFT", i, "POSITION_PENALTY", 6,
                      fwd->position_penalty);
      }
      if (go_rev == 1) {
        output_number(out, "PRIMER_RIGHT", i, "POSITION_PENALTY", 6,
                      rev->position_penalty);
      }
    }
        
    /* Print primer end stability */
    if (go_fwd == 1) {
      output_number(out, "PRIMER_LEFT", i, "END_STABILITY", 4,
                    fwd->end_stability);
    }
    if (go_rev == 1) {
      output_number(out, "PRIMER_RIGHT", i, "END_STABILITY", 4,
                    rev->end_stability);
    }

    /* Print primer template mispriming */
    if ( (pa->thermodynamic_template_alignment == 0) && (go_fwd == 1) && 
         (oligo_max_template_mispriming(fwd) != ALIGN_SCORE_UNDEF)) {
      output_number(out, "PRIMER_LEFT", i, "TEMPLATE_MISPRIMING", 4,
                    oligo_max_template_mispriming(fwd));
    }
    if ( (pa->thermodynamic_template_alignment == 0) && (go_rev == 1) && 
         (oligo_max_template_mispriming(rev) != ALIGN_SCORE_UNDEF)) {
      output_number(out, "PRIMER_RIGHT", i, "TEMPLATE_MISPRIMING", 4,
                    oligo_max_template_mispriming(rev));
    }

    /* Print primer template mispriming, thermodynamical approach*/
    if ( (pa->thermodynamic_template_alignment == 1) && (go_fwd == 1) &&
         (oligo_max_template_mispriming_thermod(fwd) != ALIGN_SCORE_UNDEF)) {
      output_number(out, "PRIMER_LEFT", i, "TEMPLATE_MISPRIMING_TH", 4,
                    oligo_max_template_mispriming_thermod(fwd));
    }
    if ( (pa->thermodynamic_template_alignment == 1) && (go_rev == 1) &&
         (oligo_max_template_mispriming_thermod(rev) != ALIGN_SCORE_UNDEF)) {
      output_number(out, "PRIMER_RIGHT", i, "TEMPLATE_MISPRIMING_TH", 4,
                    oligo_max_template_mispriming_thermod(rev));
    }
    /* Print primer secondary structures*/
    if ((go_fwd == 1) && (pa->show_secondary_structure_alignment==1) && 
        (oligo_max_template_mispriming_struct(fwd) != NULL)) {
      output_text(out, "PRIMER_LEFT", i, "TEMPLATE_MISPRIMING_STRUCT",
                  oligo_max_template_mispriming_struct(fwd));
    }
    if ((go_rev == 1) && (pa->show_secondary_structure_alignment==1) &&
        (oligo_max_template_mispriming_struct(rev) != NULL)) {
      output_text(out, "PRIMER_RIGHT", i, "TEMPLATE_MISPRIMING_STRUCT",
                  oligo_max_template_mispriming_struct(rev));
    }

     /************************************************************************************/
     /* Print the pair parameters*/
    if (retval->output_type == primer_pairs) {
      if (go_int == 1 && NULL != sa->quality) { /* FIX ME - Update the tests */
        output_integer(out, "PRIMER_INTERNAL", i, "MIN_SEQ_QUALITY",
                       intl->seq_quality);
      }
      /* Print pair comp_any */
       if(pa->thermodynamic_oligo_alignment==0) {
         output_number(out, "PRIMER_PAIR", i, "COMPL_ANY", 2,
                       retval->best_pairs.pairs[i].compl_any);
       }
       if(pa->thermodynamic_oligo_alignment==1) {
         output_number(out, "PRIMER_PAIR", i, "COMPL_ANY_TH", 2,
                       retval->best_pairs.pairs[i].compl_any);
       }
       /* Print primer secondary structures*/
       if (pa->show_secondary_structure_alignment==1 && 
           retval->best_pairs.pairs[i].compl_any_struct != NULL) {
         output_text(out, "PRIMER_PAIR", i, "COMPL_ANY_STRUCT",
                     retval->best_pairs.pairs[i].compl_any_struct);
       }
       /* Print pair comp_end */
       if(pa->thermodynamic_oligo_alignment==0) {
         output_number(out, "PRIMER_PAIR", i, "COMPL_END", 2,
                       retval->best_pairs.pairs[i].compl_end);
       }
       if(pa->thermodynamic_oligo_alignment==1) {
         output_number(out, "PRIMER_PAIR", i, "COMPL_END_TH", 2,
                       retval->best_pairs.pairs[i].compl_end);
       }
       /* Print primer secondary structures*/
       if (pa->show_secondary_structure_alignment==1 && 
           retval->best_pairs.pairs[i].compl_end_struct != NULL) {
         output_text(out, "PRIMER_PAIR", i, "COMPL_END_STRUCT",
                     retval->best_pairs.pairs[i].compl_end_struct);
       }
       /* Print product size */
       int product_size = retval->best_pairs.pairs[i].product_size;
       if (NULL != sa->overhang_left) {
         product_size += strlen(sa->overhang_left);
       }
       if (NULL != sa->overhang_right) {
         product_size += strlen(sa->overhang_right);
       }
       output_integer(out, "PRIMER_PAIR", i, "PRODUCT_SIZE", product_size);
       /* Print the product Tm if a Tm range is defined */
       if (pa->product_max_tm < PR_DEFAULT_PRODUCT_MAX_TM ||
           pa->product_min_tm > PR_DEFAULT_PRODUCT_MIN_TM) {
         output_number(out, "PRIMER_PAIR", i, "PRODUCT_TM", 4,
                       retval->best_pairs.pairs[i].product_tm);
         
         output_number(out, "PRIMER_PAIR", i, "PRODUCT_TM_OLIGO_TM_DIFF", 4,
                       retval->best_pairs.pairs[i].product_tm_oligo_tm_diff);
         
         output_number(out, "PRIMER_PAIR", i, "T_OPT_A", 4,
                       retval->best_pairs.pairs[i].t_opt_a);
       } else {
         output_number(out, "PRIMER_PAIR", i, "PRODUCT_TM", 1,
                       retval->best_pairs.pairs[i].product_tm);
       }
      
      /* Print the primer pair template mispriming */
      if ((pa->thermodynamic_template_alignment == 0) && (retval->best_pairs.pairs[i].template_mispriming != ALIGN_SCORE_UNDEF)) {
        output_number(out, "PRIMER_PAIR", i, "TEMPLATE_MISPRIMING", 2,
                      retval->best_pairs.pairs[i].template_mispriming);
      }
       /* Print the primer pair template mispriming. Thermodynamic approach.  */
       if ((pa->thermodynamic_template_alignment == 1) && (retval->best_pairs.pairs[i].template_mispriming != ALIGN_SCORE_UNDEF)) {
         output_number(out, "PRIMER_PAIR", i, "TEMPLATE_MISPRIMING_TH", 2,
                       retval->best_pairs.pairs[i].template_mispriming);
       }

    } /* End of print parameters of primer pairs */
        
  } /* End of the big loop printing all data */
    
    /* End the print with newline and flush all buffers */
  printf("=\n");
  if (fflush(stdout) == EOF) {
    perror("fflush(stdout) failed");
    exit(P3_EXIT_OUTPUT_ERROR);
  }
}

void
print_boulder_error(const char *err) 
{
  output_text(stdout, "PRIMER_ERROR", NO_NUMBER, "", err);
  printf("=\n");
  if (fflush(stdout) == EOF) {
    perror("fflush(stdout) failed");
    exit(P3_EXIT_OUTPUT_ERROR);
  }
}

void
print_boulder_warning(const char *err) 
{
  output_text(stdout, "PRIMER_WARNING", NO_NUMBER, "", err);
  if (fflush(stdout) == EOF) {
    perror("fflush(stdout) failed");
    exit(P3_EXIT_OUTPUT_ERROR);
  }
}

static void
print_all_explain(FILE *out,
                  const p3_global_settings *pa,
                  const seq_args *sa, 
                  const p3retval *retval)
{
  if (pa->pick_left_primer == 1
      && !(pa->pick_anyway && sa->left_input)) {
    output_text(out, "PRIMER_LEFT_EXPLAIN", NO_NUMBER, "",
                p3_get_oligo_array_explain_string(p3_get_rv_fwd(retval)));
  }

  if (pa->pick_right_primer == 1
      && !(pa->pick_anyway && sa->right_input)) {
    output_text(out, "PRIMER_RIGHT_EXPLAIN", NO_NUMBER, "",
                p3_get_oligo_array_explain_string(p3_get_rv_rev(retval)));
  }

  if ( pa->pick_internal_oligo == 1
      && !(pa->pick_anyway && sa->internal_input)) {
    output_text(out, "PRIMER_INTERNAL_EXPLAIN", NO_NUMBER, "",
                p3_get_oligo_array_explain_string(p3_get_rv_intl(retval)));
  }

  if (pa->pick_right_primer == 1 
      && pa->pick_left_primer == 1) {
    output_text(out, "PRIMER_PAIR_EXPLAIN", NO_NUMBER, "",
                p3_get_pair_array_explain_string(p3_get_rv_best_pairs(retval)));
  }
}
