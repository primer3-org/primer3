/*
Copyright (c) 1996-2027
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
#include <string.h> /* strlen */
#include "print_boulder.h"

#include "p3_exit_codes.h"

/* Enough for every tag */
#define TAG_NAME_SIZE 100
/* Enough for the largest double, which has 309 digits before the point */
#define NUMBER_TEXT_SIZE 400

/* The functions that get the output, and why it ended early */
typedef struct output_target {
  const p3_output_functions *output_functions;
  void *callback_data;
  int error_code;  /* P3_EXIT_OK or the error that p3_output_tags() returns */
} output_target;

static void   output_explain_tags(output_target *output_target,
                                  const p3_global_settings *,
                                  const seq_args *, 
                                  const p3retval *);

/* stop_output is what one of the functions of output_target returned */
static void
check_stop_output(output_target *output_target, int stop_output)
{
  if (stop_output != 0) {
    output_target->error_code = P3_OUTPUT_STOPPED;
  }
}

/* The functions output_...() give one tag with its value to the functions
   of output_target. There is one for each type of value. tag_group, tag_number
   and tag_field are the parts of the tag, see print_boulder.h. Once
   output_target->error_code is set, they do nothing. */

static void
output_text(output_target *output_target, const char *tag_group, int tag_number,
            const char *tag_field, const char *tag_val)
{
  int stop_output;

  if (output_target->error_code != P3_EXIT_OK) {
    return;
  }
  if (NULL == tag_val) {
    output_target->error_code = P3_EXIT_PROGRAM_ERROR; /* An oligo outside of the sequence */
    return;
  }
  stop_output = output_target->output_functions->text(output_target->callback_data, tag_group, tag_number, tag_field, tag_val);
  check_stop_output(output_target, stop_output);
}

static void
output_integer(output_target *output_target, const char *tag_group, int tag_number,
               const char *tag_field, int int_val)
{
  char tag_val[NUMBER_TEXT_SIZE];
  int stop_output;

  if (output_target->error_code != P3_EXIT_OK) {
    return;
  }
  if (NULL == output_target->output_functions->integer) {
    snprintf(tag_val, sizeof(tag_val), "%d", int_val);
    output_text(output_target, tag_group, tag_number, tag_field, tag_val);
    return;
  }
  stop_output = output_target->output_functions->integer(output_target->callback_data, tag_group, tag_number, tag_field, int_val);
  check_stop_output(output_target, stop_output);
}

/* The text of double_val has this number of decimals */
static void
output_number(output_target *output_target, const char *tag_group, int tag_number,
              const char *tag_field, int num_decimals, double double_val)
{
  char tag_val[NUMBER_TEXT_SIZE];
  int stop_output;

  if (output_target->error_code != P3_EXIT_OK) {
    return;
  }
  if (NULL == output_target->output_functions->number) {
    snprintf(tag_val, sizeof(tag_val), "%.*f", num_decimals, double_val);
    output_text(output_target, tag_group, tag_number, tag_field, tag_val);
    return;
  }
  stop_output = output_target->output_functions->number(output_target->callback_data, tag_group, tag_number, tag_field, double_val);
  check_stop_output(output_target, stop_output);
}

/* Start and length of an oligo */
static void
output_position(output_target *output_target, const char *tag_group, int tag_number,
                const char *tag_field, int printed_start, int length)
{
  char tag_val[NUMBER_TEXT_SIZE];
  int stop_output;

  if (output_target->error_code != P3_EXIT_OK) {
    return;
  }
  if (NULL == output_target->output_functions->position) {
    snprintf(tag_val, sizeof(tag_val), "%d,%d", printed_start, length);
    output_text(output_target, tag_group, tag_number, tag_field, tag_val);
    return;
  }
  stop_output = output_target->output_functions->position(output_target->callback_data, tag_group, tag_number, tag_field,
                                    printed_start, length);
  check_stop_output(output_target, stop_output);
}

/* The best match in a mispriming library */
static void
output_library_hit(output_target *output_target, const char *tag_group, int tag_number,
                   const char *tag_field, double repeat_sim, const char *library_seq_name)
{
  char score_text[NUMBER_TEXT_SIZE];
  pr_append_str library_hit_text;
  int stop_output;

  if (output_target->error_code != P3_EXIT_OK) {
    return;
  }
  if (NULL == output_target->output_functions->library_hit) {
    snprintf(score_text, sizeof(score_text), "%.2f, ", repeat_sim);
    init_pr_append_str(&library_hit_text);
    if (pr_append_external(&library_hit_text, score_text)
        || pr_append_external(&library_hit_text, library_seq_name)) {
      output_target->error_code = P3_EXIT_OUT_OF_MEMORY;
    } else {
      output_text(output_target, tag_group, tag_number, tag_field, pr_append_str_chars(&library_hit_text));
    }
    destroy_pr_append_str_data(&library_hit_text);
    return;
  }
  stop_output = output_target->output_functions->library_hit(output_target->callback_data, tag_group, tag_number, tag_field,
                                       repeat_sim, library_seq_name);
  check_stop_output(output_target, stop_output);
}

/* Give all tags of a record to output_target. Every tag must go through one of
   the functions output_...(): programs that call p3_output_tags() do not get
   what is printed directly. Returns P3_EXIT_OK or the error that
   p3_output_tags() returns. */
static int
output_all_tags(output_target *output_target,
                const p3_global_settings *pa,
                const seq_args *sa,
                const p3retval *retval,
                int   explain_flag) {
  /* The pointers to warning tag */
  char *warning_msg;

  /* A place to put a string containing all error messages */
  pr_append_str *combined_retval_err = NULL;

  /* Pointers for the primer set just printing */
  primer_rec *left, *right, *intl;
 
  /* How many oligos and pairs there are (num_...) and how many oligos of each
     kind are printed (print_...) */
  int num_left, num_right, num_intl, num_pairs, num_return;
  int num_returned_left = 0;
  int num_returned_right = 0;
  int num_returned_intl = 0;
    
  /* Switches for printing this primer */
  int print_left = 0;
  int print_right = 0;
  int print_intl = 0;
    
  /* The number of loop cycles */
  int num_returned_max;
    
  /* incl_start: start of the included region, 0-based. The positions of the
     oligos count from there, so the output adds it and first_base_index. */
  int i, incl_start;
  /* SEQUENCE_FIRST_BASE_INDEX or PRIMER_FIRST_BASE_INDEX */
  int first_base_index;

  /* Check: are all pointers linked to something*/
  if (NULL == pa || NULL == sa) {
    return P3_EXIT_INPUT_ERROR;
  }
  /* choose_primers() returns NULL if memory runs out */
  if (NULL == retval) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  incl_start = sa->incl_start;
  first_base_index = p3_get_first_base_index(pa, sa);

  /* Check if there are warnings and print them */
  if ((warning_msg = p3_get_rv_and_gs_warnings(retval, pa)) != NULL) { 
    output_text(output_target, "PRIMER_WARNING", P3_NO_NUMBER, "", warning_msg);
    free(warning_msg);
  } else if (errno == ENOMEM) {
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

  /* Check if there are errors, print and return */
  if (!pr_is_empty(combined_retval_err)) {
    output_text(output_target, "PRIMER_ERROR", P3_NO_NUMBER, "",
                pr_append_str_chars(combined_retval_err));
    destroy_pr_append_str(combined_retval_err);
    return output_target->error_code;
  }
  destroy_pr_append_str(combined_retval_err);

  /* Get how many primers are in the array */
  num_left = retval->left_list.num_oligos;
  num_right = retval->right_list.num_oligos;
  num_intl = retval->intl_list.num_oligos;
  num_pairs = retval->best_pairs.num_pairs;

  /* Prints out statistics about the primers */
  if (explain_flag) {
    output_explain_tags(output_target, pa, sa, retval);
  }
    
  /* Print out the stop codon if a reading frame was specified. Its position
     counts in the whole template, so incl_start is not added. -1 means that
     there is none; if -1 could be a position, -1000000 is printed. */
  if (!PR_START_CODON_POS_IS_NULL(sa)) {
    int printed_stop_codon_pos = retval->stop_codon_pos;
    if (printed_stop_codon_pos != -1) {
      printed_stop_codon_pos += first_base_index;
    } else if (first_base_index < 0) {
      printed_stop_codon_pos = PR_NULL_START_CODON_POS;  /* -1000000: below every position */
    }
    output_integer(output_target, "PRIMER_STOP_CODON_POSITION", P3_NO_NUMBER, "", printed_stop_codon_pos);
  }
    
  /* How often has the loop to be done? */
  if (retval->output_type == primer_list) {
    /* For Primer Lists: Figure out how many primers are in
     * the array that can be printed. If more than needed,
     * set it to the number requested. */

    /* Get how many primers should be printed */
    num_return = pa->num_return;
    /* Set how many primers will be printed */
    num_returned_left = (num_return < num_left) ? num_return : num_left;
    num_returned_right = (num_return < num_right) ? num_return : num_right;
    num_returned_intl = (num_return < num_intl) ? num_return : num_intl;
    /* Get which list has to print most primers */
    num_returned_max = 0;
    if (num_returned_max < num_returned_left) {
      num_returned_max = num_returned_left;
    }
    if (num_returned_max < num_returned_right) {
      num_returned_max = num_returned_right;
    }
    if (num_returned_max < num_returned_intl) {
      num_returned_max = num_returned_intl;
    }
    /* Now the vars are there how often we have to go
     * through the loop and how many of each primer can
     * be printed. */
    num_pairs = 0;
  } else {
    num_returned_max = num_pairs;
    /* Set how many primers will be printed */
    num_returned_left = num_pairs;
    num_returned_right = num_pairs;
    if (num_intl != 0) {
      num_returned_intl = num_pairs;
    }
  }

  output_integer(output_target, "PRIMER_LEFT_NUM_RETURNED", P3_NO_NUMBER, "", num_returned_left);
  output_integer(output_target, "PRIMER_RIGHT_NUM_RETURNED", P3_NO_NUMBER, "", num_returned_right);
  output_integer(output_target, "PRIMER_INTERNAL_NUM_RETURNED", P3_NO_NUMBER, "",
                 num_returned_intl);
  output_integer(output_target, "PRIMER_PAIR_NUM_RETURNED", P3_NO_NUMBER, "", num_pairs);
  
  /* --------------------------------------- */
  /* Start of the loop printing all pairs or primers or oligos */
  for(i=0; i<num_returned_max && output_target->error_code == P3_EXIT_OK; i++) {
    /* What needs to be printed */
    /* The conditions for primer lists */

    if (retval->output_type == primer_list) {
      /* In a shorter list the pointer is behind the last oligo: use left, right
         and intl only if print_left, print_right and print_intl are 1 */
      left = &retval->left_list.oligos[i];
      right = &retval->right_list.oligos[i];
      intl = &retval->intl_list.oligos[i];
      /* Do left oligos have to be printed? */
      if ((pa->pick_left_primer) && (i < num_returned_left)) {
        print_left = 1;
      } else {
        print_left = 0;
      }
      /* Do right oligos have to be printed? */
      if ((pa->pick_right_primer) && (i < num_returned_right)) {
        print_right = 1;
      } else {
        print_right = 0;
      }
      /* Do int oligos have to be printed? */
      if ((pa->pick_intl_oligo) && (i < num_returned_intl)) {
        print_intl = 1;
      } else {
        print_intl = 0;
      }
    }  else {
      /* We will print primer pairs or pairs plus internal oligos */
      /* Get pointers to the primer_rec's that we will print */
      left  = retval->best_pairs.pairs[i].left;
      right  = retval->best_pairs.pairs[i].right;
      intl = retval->best_pairs.pairs[i].intl;
      /* Pairs must have left and right primers */
      print_left = 1;
      print_right = 1;
      /* Do hyb oligos have to be printed? */
      if (pa->pick_intl_oligo == 1) {
        print_intl = 1;
      } else {
        print_intl = 0;
      }
    }
      
    /* Print out the Pair Penalties */
    if (retval->output_type == primer_pairs) {
      output_number(output_target, "PRIMER_PAIR", i, "PENALTY", 6,
                    retval->best_pairs.pairs[i].penalty);
    }

    /* Print single primer penalty */
    if (print_left == 1) {
      output_number(output_target, "PRIMER_LEFT", i, "PENALTY", 6, left->penalty);
    }
    if (print_right == 1) {
      output_number(output_target, "PRIMER_RIGHT", i, "PENALTY", 6, right->penalty);
    }
    if (print_intl == 1) {
      output_number(output_target, "PRIMER_INTERNAL", i, "PENALTY", 6, intl->penalty);
    }

    /* Print the oligo_problems */
    if (print_left == 1 && p3_ol_has_any_problem(left)) {
      output_text(output_target, "PRIMER_LEFT", i, "PROBLEMS",
                  p3_get_ol_problem_string(left));
    }
    if (print_right == 1 && p3_ol_has_any_problem(right)) {
      output_text(output_target, "PRIMER_RIGHT", i, "PROBLEMS",
                  p3_get_ol_problem_string(right));
    }
    if (print_intl == 1 && p3_ol_has_any_problem(intl)) {
      output_text(output_target, "PRIMER_INTERNAL", i, "PROBLEMS",
                  p3_get_ol_problem_string(intl));
    }

    /* Print primer sequences. */
    if (print_left == 1) {
      output_text(output_target, "PRIMER_LEFT", i, "SEQUENCE",
                  pr_left_overhang_sequence(sa, left));
    }
    if (print_right == 1) {
      output_text(output_target, "PRIMER_RIGHT", i, "SEQUENCE",
                  pr_right_overhang_sequence(sa, right));
    }
    if(print_intl == 1) {
      if (intl->is_revcomp > 0) {
        output_text(output_target, "PRIMER_INTERNAL", i, "SEQUENCE",
                    pr_revcomp_intl_sequence(sa,intl));
        output_integer(output_target, "PRIMER_INTERNAL", i, "REVERSE_COMPLEMENTED",
                       intl->is_revcomp);
      } else {
        output_text(output_target, "PRIMER_INTERNAL", i, "SEQUENCE",
                    pr_oligo_sequence(sa,intl));
      }
    }
    /* Print primer start and length */
    if (print_left == 1) {
      output_position(output_target, "PRIMER_LEFT", i, "",
                      left->start + incl_start + first_base_index, left->length);
    }
    if (print_right == 1) {
      output_position(output_target, "PRIMER_RIGHT", i, "",
                      right->start + incl_start + first_base_index, right->length);
    }
    if (print_intl == 1) {
      output_position(output_target, "PRIMER_INTERNAL", i, "",
                      intl->start + incl_start + first_base_index, intl->length);
    }

    /* Print primer Tm */
    if (print_left == 1) {
      output_number(output_target, "PRIMER_LEFT", i, "TM", 3, left->tm);
    }
    if (print_right == 1) {
      output_number(output_target, "PRIMER_RIGHT", i, "TM", 3, right->tm);
    }
    if (print_intl == 1) {
      output_number(output_target, "PRIMER_INTERNAL", i, "TM", 3, intl->tm);
    }

    /* Print fraction bound at the annealing temperature */
    if ((pa->annealing_temp > 0.0) && (pa->salt_corrections != 2)) {
      if ((print_left == 1) && (left->bound > 0.0)) {
        output_number(output_target, "PRIMER_LEFT", i, "BOUND", 3, left->bound);
      }
      if ((print_right == 1) && (right->bound > 0.0)) {
        output_number(output_target, "PRIMER_RIGHT", i, "BOUND", 3, right->bound);
      }
      if ((print_intl == 1) && (intl->bound > 0.0)) {
        output_number(output_target, "PRIMER_INTERNAL", i, "BOUND", 3, intl->bound);
      }
    }

    /* Print primer GC content */
    if (print_left == 1) {
      output_number(output_target, "PRIMER_LEFT", i, "GC_PERCENT", 3, left->gc_content);
    }
    if (print_right == 1) {
      output_number(output_target, "PRIMER_RIGHT", i, "GC_PERCENT", 3, right->gc_content);
    }
    if (print_intl == 1) {
      output_number(output_target, "PRIMER_INTERNAL", i, "GC_PERCENT", 3,
                    intl->gc_content);
    }

    /* Print primer self_any*/
    if (print_left == 1 && pa->thermodynamic_oligo_alignment==0) {
      output_number(output_target, "PRIMER_LEFT", i, "SELF_ANY", 2, left->self_any);
    }
    if (print_right == 1 && pa->thermodynamic_oligo_alignment==0) {
      output_number(output_target, "PRIMER_RIGHT", i, "SELF_ANY", 2, right->self_any);
    }
    if (print_intl == 1 && pa->thermodynamic_oligo_alignment==0) {
      output_number(output_target, "PRIMER_INTERNAL", i, "SELF_ANY", 2, intl->self_any);
    }
    /* Print primer self_any thermodynamical approach */
    if (print_intl == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_number(output_target, "PRIMER_INTERNAL", i, "SELF_ANY_TH", 2,
                    intl->self_any);
    }
    if (print_left == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_number(output_target, "PRIMER_LEFT", i, "SELF_ANY_TH", 2, left->self_any);
    }
    if (print_right == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_number(output_target, "PRIMER_RIGHT", i, "SELF_ANY_TH", 2, right->self_any);
    }
    /* Print primer secondary structures*/
    if (print_left == 1 && pa->show_secondary_structure_alignment==1 && left->self_any_struct != NULL) {
      output_text(output_target, "PRIMER_LEFT", i, "SELF_ANY_STRUCT",
                  left->self_any_struct);
    }
    if (print_right == 1 && pa->show_secondary_structure_alignment==1 && right->self_any_struct != NULL) {
      output_text(output_target, "PRIMER_RIGHT", i, "SELF_ANY_STRUCT",
                  right->self_any_struct);
    }
    if (print_intl == 1 && pa->show_secondary_structure_alignment==1 && intl->self_any_struct != NULL) {
      output_text(output_target, "PRIMER_INTERNAL", i, "SELF_ANY_STRUCT",
                  intl->self_any_struct);
    }

    /* Print primer self_end and secondary structures*/
    if (print_left == 1 && pa->thermodynamic_oligo_alignment==0) {
      output_number(output_target, "PRIMER_LEFT", i, "SELF_END", 2, left->self_end);
    }
    if (print_right == 1 && pa->thermodynamic_oligo_alignment==0) {
      output_number(output_target, "PRIMER_RIGHT", i, "SELF_END", 2, right->self_end);
    }
    if (print_intl == 1 && pa->thermodynamic_oligo_alignment==0) {
      output_number(output_target, "PRIMER_INTERNAL", i, "SELF_END", 2, intl->self_end);
    }
    /* Print primer self_end thermodynamical approach */
    if (print_intl == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_number(output_target, "PRIMER_INTERNAL", i, "SELF_END_TH", 2,
                    intl->self_end);
    }
    if (print_left == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_number(output_target, "PRIMER_LEFT", i, "SELF_END_TH", 2, left->self_end);
    }
    if (print_right == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_number(output_target, "PRIMER_RIGHT", i, "SELF_END_TH", 2, right->self_end);
    }
    /* Print primer secondary structures*/
    if (print_left == 1 && pa->show_secondary_structure_alignment==1 && left->self_end_struct != NULL) {
      output_text(output_target, "PRIMER_LEFT", i, "SELF_END_STRUCT",
                  left->self_end_struct);
    }
    if (print_right == 1 && pa->show_secondary_structure_alignment==1 && right->self_end_struct != NULL) {
      output_text(output_target, "PRIMER_RIGHT", i, "SELF_END_STRUCT",
                  right->self_end_struct);
    }
    if (print_intl == 1 && pa->show_secondary_structure_alignment==1 && intl->self_end_struct != NULL) {
      output_text(output_target, "PRIMER_INTERNAL", i, "SELF_END_STRUCT",
                  intl->self_end_struct);
    }

    /* Print primer hairpin */
    if (print_left == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_number(output_target, "PRIMER_LEFT", i, "HAIRPIN_TH", 2, left->hairpin_th);
    }
    if (print_right == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_number(output_target, "PRIMER_RIGHT", i, "HAIRPIN_TH", 2, right->hairpin_th);
    }
    if (print_intl == 1 && pa->thermodynamic_oligo_alignment==1) {
      output_number(output_target, "PRIMER_INTERNAL", i, "HAIRPIN_TH", 2,
                    intl->hairpin_th);
    }
    /* Print primer secondary structures*/
    if (print_left == 1 && pa->show_secondary_structure_alignment==1 && left->hairpin_struct != NULL) {
      output_text(output_target, "PRIMER_LEFT", i, "HAIRPIN_STRUCT",
                  left->hairpin_struct);
    }
    if (print_right == 1 && pa->show_secondary_structure_alignment==1 && right->hairpin_struct != NULL) {
      output_text(output_target, "PRIMER_RIGHT", i, "HAIRPIN_STRUCT",
                  right->hairpin_struct);
    }
    if (print_intl == 1 && pa->show_secondary_structure_alignment==1 && intl->hairpin_struct != NULL) {
      output_text(output_target, "PRIMER_INTERNAL", i, "HAIRPIN_STRUCT",
                  intl->hairpin_struct);
    }

    /*Print out primer mispriming scores */
     if (seq_lib_num_seqs(pa->primer_args.seq_lib) > 0) {
       if (print_left == 1) {
         output_library_hit(output_target, "PRIMER_LEFT", i, "LIBRARY_MISPRIMING",
                            left->repeat_sim.scores[left->repeat_sim.max_index],
                            left->repeat_sim.library_seq_name);
       }
       if (print_right == 1) {
         output_library_hit(output_target, "PRIMER_RIGHT", i, "LIBRARY_MISPRIMING",
                            right->repeat_sim.scores[right->repeat_sim.max_index],
                            right->repeat_sim.library_seq_name);
       }
       if (retval->output_type == primer_pairs) {
         output_library_hit(output_target, "PRIMER_PAIR", i, "LIBRARY_MISPRIMING",
                            retval->best_pairs.pairs[i].repeat_sim,
                            retval->best_pairs.pairs[i].library_seq_name);
       }
     }
                
     /* Print out internal oligo mispriming scores */
     if (print_intl == 1 && seq_lib_num_seqs(pa->intl_args.seq_lib) > 0) {
       output_library_hit(output_target, "PRIMER_INTERNAL", i, "LIBRARY_MISHYB",
                          intl->repeat_sim.scores[intl->repeat_sim.max_index],
                          intl->repeat_sim.library_seq_name);
     }

    /* If a sequence quality was provided, print it*/
    if (NULL != sa->quality){
      if (print_left == 1) {
        output_integer(output_target, "PRIMER_LEFT", i, "MIN_SEQ_QUALITY",
                       left->seq_quality);
        output_integer(output_target, "PRIMER_LEFT", i, "MIN_END_SEQ_QUALITY",
                       left->seq_end_quality);
      }
      if (print_right == 1) {
        output_integer(output_target, "PRIMER_RIGHT", i, "MIN_SEQ_QUALITY",
                       right->seq_quality);
        output_integer(output_target, "PRIMER_RIGHT", i, "MIN_END_SEQ_QUALITY",
                       right->seq_end_quality);
      }
      if (print_intl == 1 && (retval->output_type == primer_list)) {
        output_integer(output_target, "PRIMER_INTERNAL", i, "MIN_SEQ_QUALITY",
                       intl->seq_quality);
      }
      /* For pairs this tag follows below, with the pair parameters: the order
         of the tags must not change */
    }
        
    /* Print position penalty, this is for backward compatibility */
    if (!_PR_DEFAULT_POSITION_PENALTIES(pa)
        || !PR_START_CODON_POS_IS_NULL(sa)){
      if (print_left == 1) {
        output_number(output_target, "PRIMER_LEFT", i, "POSITION_PENALTY", 6,
                      left->position_penalty);
      }
      if (print_right == 1) {
        output_number(output_target, "PRIMER_RIGHT", i, "POSITION_PENALTY", 6,
                      right->position_penalty);
      }
    }
        
    /* Print primer end stability */
    if (print_left == 1) {
      output_number(output_target, "PRIMER_LEFT", i, "END_STABILITY", 4,
                    left->end_stability);
    }
    if (print_right == 1) {
      output_number(output_target, "PRIMER_RIGHT", i, "END_STABILITY", 4,
                    right->end_stability);
    }

    /* Print primer template mispriming */
    if ( (pa->thermodynamic_template_alignment == 0) && (print_left == 1) && 
         (oligo_max_template_mispriming(left) != ALIGN_SCORE_UNDEF)) {
      output_number(output_target, "PRIMER_LEFT", i, "TEMPLATE_MISPRIMING", 4,
                    oligo_max_template_mispriming(left));
    }
    if ( (pa->thermodynamic_template_alignment == 0) && (print_right == 1) && 
         (oligo_max_template_mispriming(right) != ALIGN_SCORE_UNDEF)) {
      output_number(output_target, "PRIMER_RIGHT", i, "TEMPLATE_MISPRIMING", 4,
                    oligo_max_template_mispriming(right));
    }

    /* Print primer template mispriming, thermodynamical approach*/
    if ( (pa->thermodynamic_template_alignment == 1) && (print_left == 1) &&
         (oligo_max_template_mispriming_thermod(left) != ALIGN_SCORE_UNDEF)) {
      output_number(output_target, "PRIMER_LEFT", i, "TEMPLATE_MISPRIMING_TH", 4,
                    oligo_max_template_mispriming_thermod(left));
    }
    if ( (pa->thermodynamic_template_alignment == 1) && (print_right == 1) &&
         (oligo_max_template_mispriming_thermod(right) != ALIGN_SCORE_UNDEF)) {
      output_number(output_target, "PRIMER_RIGHT", i, "TEMPLATE_MISPRIMING_TH", 4,
                    oligo_max_template_mispriming_thermod(right));
    }
    /* Print primer secondary structures*/
    if ((print_left == 1) && (pa->show_secondary_structure_alignment==1) && 
        (oligo_max_template_mispriming_struct(left) != NULL)) {
      output_text(output_target, "PRIMER_LEFT", i, "TEMPLATE_MISPRIMING_STRUCT",
                  oligo_max_template_mispriming_struct(left));
    }
    if ((print_right == 1) && (pa->show_secondary_structure_alignment==1) &&
        (oligo_max_template_mispriming_struct(right) != NULL)) {
      output_text(output_target, "PRIMER_RIGHT", i, "TEMPLATE_MISPRIMING_STRUCT",
                  oligo_max_template_mispriming_struct(right));
    }

     /************************************************************************************/
     /* Print the pair parameters*/
    if (retval->output_type == primer_pairs) {
      /* For lists this tag was printed above */
      if (print_intl == 1 && NULL != sa->quality) {
        output_integer(output_target, "PRIMER_INTERNAL", i, "MIN_SEQ_QUALITY",
                       intl->seq_quality);
      }
      /* Print pair comp_any */
       if(pa->thermodynamic_oligo_alignment==0) {
         output_number(output_target, "PRIMER_PAIR", i, "COMPL_ANY", 2,
                       retval->best_pairs.pairs[i].compl_any);
       }
       if(pa->thermodynamic_oligo_alignment==1) {
         output_number(output_target, "PRIMER_PAIR", i, "COMPL_ANY_TH", 2,
                       retval->best_pairs.pairs[i].compl_any);
       }
       /* Print primer secondary structures*/
       if (pa->show_secondary_structure_alignment==1 && 
           retval->best_pairs.pairs[i].compl_any_struct != NULL) {
         output_text(output_target, "PRIMER_PAIR", i, "COMPL_ANY_STRUCT",
                     retval->best_pairs.pairs[i].compl_any_struct);
       }
       /* Print pair comp_end */
       if(pa->thermodynamic_oligo_alignment==0) {
         output_number(output_target, "PRIMER_PAIR", i, "COMPL_END", 2,
                       retval->best_pairs.pairs[i].compl_end);
       }
       if(pa->thermodynamic_oligo_alignment==1) {
         output_number(output_target, "PRIMER_PAIR", i, "COMPL_END_TH", 2,
                       retval->best_pairs.pairs[i].compl_end);
       }
       /* Print primer secondary structures*/
       if (pa->show_secondary_structure_alignment==1 && 
           retval->best_pairs.pairs[i].compl_end_struct != NULL) {
         output_text(output_target, "PRIMER_PAIR", i, "COMPL_END_STRUCT",
                     retval->best_pairs.pairs[i].compl_end_struct);
       }
       /* The printed size includes the overhangs, as in print_pair_info() in
          format_output.c; printed_product_size and the size ranges do not */
       int printed_product_size = retval->best_pairs.pairs[i].product_size;
       if (NULL != sa->overhang_left) {
         printed_product_size += strlen(sa->overhang_left);
       }
       if (NULL != sa->overhang_right) {
         printed_product_size += strlen(sa->overhang_right);
       }
       output_integer(output_target, "PRIMER_PAIR", i, "PRODUCT_SIZE", printed_product_size);
       /* Print the product Tm, with a limit for it with more decimals and two
          more tags */
       if (pa->product_max_tm < PR_DEFAULT_PRODUCT_MAX_TM ||
           pa->product_min_tm > PR_DEFAULT_PRODUCT_MIN_TM) {
         output_number(output_target, "PRIMER_PAIR", i, "PRODUCT_TM", 4,
                       retval->best_pairs.pairs[i].product_tm);
         
         output_number(output_target, "PRIMER_PAIR", i, "PRODUCT_TM_OLIGO_TM_DIFF", 4,
                       retval->best_pairs.pairs[i].product_tm_oligo_tm_diff);
         
         output_number(output_target, "PRIMER_PAIR", i, "T_OPT_A", 4,
                       retval->best_pairs.pairs[i].t_opt_a);
       } else {
         output_number(output_target, "PRIMER_PAIR", i, "PRODUCT_TM", 1,
                       retval->best_pairs.pairs[i].product_tm);
       }
      
      /* Print the primer pair template mispriming */
      if ((pa->thermodynamic_template_alignment == 0) && (retval->best_pairs.pairs[i].template_mispriming != ALIGN_SCORE_UNDEF)) {
        output_number(output_target, "PRIMER_PAIR", i, "TEMPLATE_MISPRIMING", 2,
                      retval->best_pairs.pairs[i].template_mispriming);
      }
       /* Print the primer pair template mispriming. Thermodynamic approach.  */
       if ((pa->thermodynamic_template_alignment == 1) && (retval->best_pairs.pairs[i].template_mispriming != ALIGN_SCORE_UNDEF)) {
         output_number(output_target, "PRIMER_PAIR", i, "TEMPLATE_MISPRIMING_TH", 2,
                       retval->best_pairs.pairs[i].template_mispriming);
       }

    } /* End of print parameters of primer pairs */
        
  } /* End of the big loop printing all data */
    
  return output_target->error_code;
}

int
p3_output_tags(const p3_global_settings *pa,
               const seq_args *sa,
               const p3retval *retval,
               const p3_output_functions *output_functions,
               void *callback_data)
{
  output_target output_target;

  if (NULL == pa || NULL == output_functions || NULL == output_functions->text) {
    return P3_EXIT_INPUT_ERROR;
  }
  output_target.output_functions = output_functions;
  output_target.callback_data = callback_data;
  output_target.error_code = P3_EXIT_OK;
  return output_all_tags(&output_target, pa, sa, retval, pa->explain_flag);
}

/* "PRIMER_LEFT", 0 and "TM" give PRIMER_LEFT_0_TM. tag has TAG_NAME_SIZE
   characters. */
static void
join_tag(char *tag, const char *tag_group, int tag_number, const char *tag_field)
{
  size_t tag_len;

  snprintf(tag, TAG_NAME_SIZE, "%s", tag_group);
  if (tag_number != P3_NO_NUMBER) {
    tag_len = strlen(tag);
    snprintf(tag + tag_len, TAG_NAME_SIZE - tag_len, "_%d", tag_number);
  }
  if (tag_field[0] != '\0') {
    tag_len = strlen(tag);
    snprintf(tag + tag_len, TAG_NAME_SIZE - tag_len, "_%s", tag_field);
  }
}

/* ============================================================ */
/* Printing                                                     */
/* ============================================================ */

/* Print one line. Write errors are found later, by flush_stdout(). */
static int
print_tag(void *callback_data, const char *tag_group, int tag_number, const char *tag_field,
          const char *tag_val)
{
  char tag[TAG_NAME_SIZE];

  join_tag(tag, tag_group, tag_number, tag_field);
  printf("%s=%s\n", tag, tag_val);
  return 0;
}

static const p3_output_functions print_functions = {
  print_tag, NULL, NULL, NULL, NULL
};

/* Write everything out. fflush() reports only its own errors, ferror() also
   those of earlier writes. errno tells the reason of an error (EIO if it is
   not known any more), so nothing may be called between this function and
   the return to the caller. */
static int
flush_stdout(void)
{
  if (fflush(stdout) == EOF) {
    return P3_EXIT_OUTPUT_ERROR;
  }
  if (ferror(stdout)) {
    if (errno == 0) {
      errno = EIO;
    }
    return P3_EXIT_OUTPUT_ERROR;
  }
  return P3_EXIT_OK;
}

/* Print the last line of a record */
static int
print_end_of_record(void)
{
  printf("=\n");
  return flush_stdout();
}

int
print_boulder(const p3_global_settings *pa,
              const seq_args *sa,
              const p3retval *retval,
              int   explain_flag)
{
  output_target output_target;
  int error_code;

  output_target.output_functions = &print_functions;
  output_target.callback_data = NULL;
  output_target.error_code = P3_EXIT_OK;
  error_code = output_all_tags(&output_target, pa, sa, retval, explain_flag);
  if (error_code != P3_EXIT_OK) {
    return error_code;
  }
  return print_end_of_record();
}

int
print_boulder_error(const char *error_msg) 
{
  print_tag(NULL, "PRIMER_ERROR", P3_NO_NUMBER, "", error_msg);
  return print_end_of_record();
}

int
print_boulder_warning(const char *warning_msg) 
{
  print_tag(NULL, "PRIMER_WARNING", P3_NO_NUMBER, "", warning_msg);
  return flush_stdout();
}

/* ============================================================ */
/* The output as one string                                     */
/* ============================================================ */

/* pr_append_str would measure the whole string for every line */
typedef struct text_buffer {
  char *data;
  size_t text_len;
  size_t storage_size;
} text_buffer;

/* Returns 1 if memory runs out, otherwise 0 */
static int
append_string(text_buffer *text_buffer, const char *new_text)
{
  size_t new_text_len = strlen(new_text);
  size_t needed_size = text_buffer->text_len + new_text_len + 1;
  char *new_data;

  if (needed_size > text_buffer->storage_size) {
    new_data = (char *) realloc(text_buffer->data, 2 * needed_size);
    if (NULL == new_data) {
      return 1;
    }
    text_buffer->data = new_data;
    text_buffer->storage_size = 2 * needed_size;
  }
  memcpy(text_buffer->data + text_buffer->text_len, new_text, new_text_len + 1);
  text_buffer->text_len += new_text_len;
  return 0;
}

/* Append one line. callback_data is a text_buffer. Returning 1 stops the
   output. */
static int
append_tag(void *callback_data, const char *tag_group, int tag_number, const char *tag_field,
           const char *tag_val)
{
  text_buffer *text_buffer = (struct text_buffer *) callback_data;
  char tag[TAG_NAME_SIZE];

  join_tag(tag, tag_group, tag_number, tag_field);
  if (append_string(text_buffer, tag)
      || append_string(text_buffer, "=")
      || append_string(text_buffer, tag_val)
      || append_string(text_buffer, "\n")) {
    return 1;
  }
  return 0;
}

static const p3_output_functions append_functions = {
  append_tag, NULL, NULL, NULL, NULL
};

char *
p3_get_boulder_text(const p3_global_settings *pa,
                    const seq_args *sa,
                    const p3retval *retval)
{
  text_buffer text_buffer = {NULL, 0, 0};
  int error_code = p3_output_tags(pa, sa, retval, &append_functions, &text_buffer);

  if (error_code != P3_EXIT_OK || append_string(&text_buffer, "=\n")) {
    free(text_buffer.data);
    return NULL;
  }
  return text_buffer.data;
}

/* 1 if the lists hold only the given primers (PRIMER_PICK_ANYWAY=1).
   pick_primer_list and pick_sequencing_primers do not use given primers,
   their lists hold all candidates. format_output.c has the same function. */
static int
only_given_oligos(const p3_global_settings *pa)
{
  return pa->pick_anyway
    && pa->primer_task != pick_primer_list
    && pa->primer_task != pick_sequencing_primers;
}

/* Output the statistics of each kind of oligo that was picked and of the
   pairs. An oligo that was given with PRIMER_PICK_ANYWAY=1 has none. */
static void
output_explain_tags(output_target *output_target,
                    const p3_global_settings *pa,
                    const seq_args *sa, 
                    const p3retval *retval)
{
  if (pa->pick_left_primer == 1
      && !(only_given_oligos(pa) && sa->left_input)) {
    output_text(output_target, "PRIMER_LEFT_EXPLAIN", P3_NO_NUMBER, "",
                p3_get_oligo_array_explain_string(p3_get_rv_left_list(retval)));
  }

  if (pa->pick_right_primer == 1
      && !(only_given_oligos(pa) && sa->right_input)) {
    output_text(output_target, "PRIMER_RIGHT_EXPLAIN", P3_NO_NUMBER, "",
                p3_get_oligo_array_explain_string(p3_get_rv_right_list(retval)));
  }

  if ( pa->pick_intl_oligo == 1
      && !(only_given_oligos(pa) && sa->intl_input)) {
    output_text(output_target, "PRIMER_INTERNAL_EXPLAIN", P3_NO_NUMBER, "",
                p3_get_oligo_array_explain_string(p3_get_rv_intl_list(retval)));
  }

  if (pa->pick_right_primer == 1 
      && pa->pick_left_primer == 1) {
    output_text(output_target, "PRIMER_PAIR_EXPLAIN", P3_NO_NUMBER, "",
                p3_get_pair_array_explain_string(p3_get_rv_best_pairs(retval)));
  }
}
