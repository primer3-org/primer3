/*
Copyright (c) 1996-2027
Whitehead Institute for Biomedical Research, Steve Rozen
(http://purl.com/STEVEROZEN/), Andreas Untergasser and Helen Skaletsky.
All rights reserved.

    This file is part of the primer3 suite and libraries.

    The primer3 suite and libraries are free software;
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
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <limits.h>
#include <signal.h>
#include <float.h>
#include <string.h>
#include <ctype.h> /* toupper */
#include <unordered_map>
#include <new> /* std::bad_alloc */

#include "libprimer3.h"
#include "p3_threads.h"
#include "p3_version.h"

/* #define's */

/*
 * OPTIMIZE_OK_REGS 1 allows _optimize_ok_reg_list() to use the
 * max/min product size info and the max/min oligo length to reduce
 * the sizes of the ok regions (while still generating the same primer
 * pairs in the same order).  Set OPTIMIZE_OK_REGS to 0 to confirm
 * that the results do not change.  (The output tags
 * PRIMER_{LEFT,RIGHT,PAIR}_EXPLAIN _will_ likely change.)
 */
#define OPTIMIZE_OK_REGS 1

#ifndef MAX_PRIMER_LENGTH
#define MAX_PRIMER_LENGTH 36
#endif
#if (MAX_PRIMER_LENGTH > DPAL_MAX_ALIGN)
#error "MAX_PRIMER_LENGTH must be <= DPAL_MAX_ALIGN"
#endif
#if (MAX_PRIMER_LENGTH > THAL_MAX_ALIGN)
# error "MAX_PRIMER_LENGTH must be <= THAL_MAX_ALIGN"
#endif

/* Shortest oligo accepted: the limit for PRIMER_MIN_SIZE and
   PRIMER_INTERNAL_MIN_SIZE and for specified and forced oligos, checked
   in _pr_data_control(). fails_must_match() and the PRIMER_MAX_END_GC
   check read 5 bases at the ends of every oligo. */
#define MIN_PRIMER_LENGTH 6
#if (MIN_PRIMER_LENGTH < 5)
# error "MIN_PRIMER_LENGTH must be >= 5"
#endif
#define MAX_NN_TM_LENGTH 36 /* The maximum length for which to use the
                               nearest neighbor model when calculating
                               oligo Tms. */
#define MAX_PENALTY_WEIGHT 1000000 /* Highest penalty weight and position
                                      penalty accepted. Much larger values
                                      can make a penalty overflow. */

#define PR_POSITION_PENALTY_IS_NULL(PA) \
(PR_DEFAULT_INSIDE_PENALTY == (PA)->inside_penalty \
 && PR_DEFAULT_OUTSIDE_PENALTY == (PA)->outside_penalty)

#define INITIAL_LIST_LEN     2000 /* Initial size of oligo lists. */
#define INITIAL_NUM_RETURN   5    /* Initial space to allocate for pairs to
                                     return. */

#define PAIR_OK 1
#define PAIR_FAILED 0

/* 1 if an oligo can be used: no check has failed so far (postponed ones can
   still fail in the pair search), or the user wants it anyway (must_use) */
#define OK_OR_MUST_USE(H) (!p3_ol_has_any_problem(H) || (H)->must_use)

/* Undefined value for alignment score (meaning do not check) used for
   maximum template mispriming or mishyb. */
#define PR_UNDEFINED_ALIGN_OPT        -100.0

#define TRIMMED_SEQ_LEN(X) ((X)->incl_length)

typedef struct dpal_arg_holder {
  dpal_args *local;
  dpal_args *end;
  dpal_args *local_end;
  dpal_args *local_ambig;
  dpal_args *local_end_ambig;
} dpal_arg_holder;
typedef struct thal_arg_holder {
  thal_args *any;
  thal_args *end1;
  thal_args *end2;
  thal_args *hairpin;
} thal_arg_holder;

/* The working state of choose_primers() is in static variables, here and
   in the functions below. */
static P3_THREAD_LOCAL jmp_buf _jmp_buf;

static P3_THREAD_LOCAL int thal_error = 0;
static P3_THREAD_LOCAL char *thal_error_msg = NULL;

/* The program check that failed, otherwise NULL */
static P3_THREAD_LOCAL const char *program_error_msg = NULL;

/* Leave choose_primers() because of a bug in Primer3; it returns error_msg as
   a fatal error. As for every longjmp() in this file, only functions that
   are called by choose_primers() may use this and the two macros. */
[[noreturn]] static void
program_error(const char *error_msg)
{
  program_error_msg = error_msg;
  longjmp(_jmp_buf, 1);
}

/* In place of assert() and abort(), which would end the whole program */
#define PROGRAM_ERROR(TEXT)                                                  \
  program_error("libprimer3.cc:" MACRO_VAL_AS_STRING(__LINE__) ", " TEXT)
#define PROGRAM_CHECK(COND)                                                  \
  do {                                                                       \
    if (!(COND)) {                                                           \
      PROGRAM_ERROR(#COND);                                                  \
    }                                                                        \
  } while (0)

/* Working memory of choose_pair_or_triple(), here so that
   free_pair_memory() can free it after a longjmp(). Both arrays have one
   element per right primer, in the order of retval->right_list.
   left_max_index_seen: the largest index in retval->left_list that was
     examined with this right primer in the current product size range, -1 if
     none
   pair_maps: a hash map from the index in retval->left_list to the scored
     pair, or to NULL if the pair was chosen or has no internal oligo left. A
     rejected pair has no entry. */
static P3_THREAD_LOCAL int *left_max_index_seen;
static P3_THREAD_LOCAL std::unordered_map<int, primer_pair*> **pair_maps;

/* Function declarations. */

static void  pr_set_default_global_args(p3_global_settings *);
static void _adjust_seq_args(const p3_global_settings *pa,
                             seq_args *sa,
                             pr_append_str *per_sequence_err,
                             pr_append_str *warnings);
static int  shift_force_position(int *force_pos, int first_base_index,
                                 int incl_start, int incl_length);
static int  clamp_to_int(long long long_val);

static void _optimize_ok_reg_list(const p3_global_settings *pa,
                                      seq_args *sa,
                                      pr_append_str *warnings);

static int any_5_prime_ol_extension_has_problem(const primer_rec *,
                                                const p3_global_settings *,
                                                const seq_args *, oligo_type);

static int op_has_no_problem_yet(const primer_rec *);

static int fake_a_sequence(seq_args *sa, const p3_global_settings *pa);

static int    check_weights(const p3_global_settings *, pr_append_str *);

static int    _pr_data_control(const p3_global_settings *,
                               const seq_args *,
                               pr_append_str *glob_err,
                               pr_append_str *per_sequence_err,
                               pr_append_str *warnings);

static void   end_stability_range(int tm_method,
                                  double *lowest_end_stability,
                                  double *highest_end_stability);

static int    dpal_need_pair_template_mispriming(const p3_global_settings *pa);
static int    thal_need_pair_template_mispriming(const p3_global_settings *pa);

static int    dpal_need_template_mispriming(const p3_global_settings *);
static int    thal_need_template_mispriming(const p3_global_settings *);

static void   _pr_substr(const char *, int, int, char *);
static void   _pr_shift_substr(const char *, int, int, int, char *);

static int    _pr_violates_poly_x(const char *oligo_seq, int max_poly_x);

static int    _check_and_adjust_intervals(seq_args *sa,
                                          int template_len,
                                          int first_base_index,
                                          pr_append_str * per_sequence_err,
                                          pr_append_str *warnings);

static int    _check_and_adjust_junction_list(seq_args *sa,
                                            int *junctions,
                                            int *num_junctions,
                                            const char *tag,
                                            int template_len,
                                            int first_base_index,
                                            pr_append_str * per_sequence_err,
                                            pr_append_str *warnings);

static int    _check_and_adjust_interval_list(const char *,
                                           int num_intervals,
                                           interval_array_t,
                                           int,
                                           int first_base_index,
                                           pr_append_str *per_sequence_err,
                                           seq_args *,
                                           pr_append_str
                                           *warnings, int, int *, int *);

static void   sort_oligo_list(oligo_array *);

static void   add_pair(const primer_pair *, pair_array_t *);

static double dpal_align(const char *, const char*, const dpal_args *dpal_args);

static double thal_align(const char *, const char *, const thal_args *thal_args);

static void handle_thal_error(const thal_results *thal_res);

static void destroy_oligo_sec_struct(primer_rec *oligo);

static void destroy_pair_sec_struct(primer_pair *pair);

static void replace_sec_struct(char **sec_struct, char *new_sec_struct);

static void recalc_secondary_structures(const p3_global_settings *pa,
                                        const seq_args *sa,
                                        const dpal_arg_holder *dpal_holder,
                                        const thal_arg_holder *thal_holder_primer,
                                        const thal_arg_holder *thal_holder_intl,
                                        p3retval *retval);

static void recalc_oligo_sec_struct(primer_rec *oligo,
                                     const int oligo_type,
                                     const p3_global_settings *pa,
                                     const seq_args *sa,
                                     const dpal_arg_holder *dpal_holder,
                                     const thal_arg_holder *thal_holder);
static void recalc_pair_sec_struct(primer_pair *pair,
                                   const p3_global_settings *pa,
                                   const seq_args *sa,
                                   const dpal_arg_holder *dpal_holder,
                                   const thal_arg_holder *thal_holder_primer);

static int    check_pair_position_and_tm(p3retval *,
                                         const p3_global_settings *,
                                         const seq_args *,
                                         int, int,
                                         primer_pair *,
                                         int first_visit);

static int    characterize_pair(p3retval *retval,
                                const p3_global_settings *,
                                const seq_args *,
                                int, int, int,
                                primer_pair *,
                                const dpal_arg_holder*,
                                const thal_arg_holder*,
                                int first_visit);

/* Pair penalties closer than this count as equal in
   compare_pairs(); the order is then decided by position. */
#define PAIR_PENALTY_EPSILON 1e-6

/* Pure formamide (1.13 g/cm3, 45.04 g/mol) is about 25.1 mol/l */
#define PR_MAX_FORMAMIDE_CONC 25.1
/* Published DMSO factors are 0.5 to 0.75; a limit keeps the Tm finite */
#define PR_MAX_DMSO_FACTOR 10.0

static void    choose_pair_or_triple(p3retval *,
                                    const p3_global_settings *,
                                    const seq_args *,
                                    const dpal_arg_holder *,
                                    const thal_arg_holder *,
                                    const thal_arg_holder *,
                                    pair_array_t *);

static int    sequence_quality_is_ok(const p3_global_settings *, primer_rec *,
                                     oligo_type,
                                     const seq_args *, int, int,
                                     oligo_stats *oligo_stats,
                                     const args_for_one_oligo_or_primer *);

static double intl_penalty_lower_bound(const p3retval *,
                                       const p3_global_settings *);

static int    choose_intl_oligo(p3retval *,
                                    const primer_rec *, const primer_rec *,
                                    int *,
                                    int *,
                                    const seq_args *,
                                    const p3_global_settings *,
                                    const dpal_arg_holder *,
                                    const thal_arg_holder *);

static void   compute_position_penalty(const p3_global_settings *,
                                       const seq_args *,
                                       primer_rec *, oligo_type);

static char   dna_to_upper(char *, int);

static int    find_stop_codon(const char *, int, int);

static void   gc_and_n_content(int, int, const char *, primer_rec *);
static int    has_more_g_than_c(int first, int length, const char *seq);

static int    make_primer_lists(p3retval *,
                                const p3_global_settings *,
                                const seq_args *,
                                const dpal_arg_holder *,
                                const thal_arg_holder *);

static int    make_complete_oligo_lists(p3retval *retval,
                                const p3_global_settings *pa,
                                const seq_args *sa,
                                const dpal_arg_holder *dpal_holder,
                                const thal_arg_holder *thal_holder_primer,
                                const thal_arg_holder *thal_holder_intl);

static int    add_oligos_to_check(p3retval *retval,
                                const p3_global_settings *pa,
                                const seq_args *sa,
                                const dpal_arg_holder *dpal_holder,
                                const thal_arg_holder *thal_holder_primer,
                                const thal_arg_holder *thal_holder_intl);

static int    pick_sequencing_primer_list(p3retval *retval,
                                const p3_global_settings *pa,
                                const seq_args *sa,
                                const dpal_arg_holder *dpal_holder,
                                const thal_arg_holder *thal_holder_primer);

static int    make_intl_list(p3retval *,
                                       const p3_global_settings *,
                                       const seq_args *,
                                       const dpal_arg_holder *,
                                       const thal_arg_holder *);

static int    pick_only_best_primer(const int, const int,
                                    oligo_array *,
                                    const p3_global_settings *,
                                    const seq_args *,
                                    const dpal_arg_holder *,
                                    const thal_arg_holder *,
                                    p3retval *);

static int    pick_oligos_in_range(const int, const int, int *,
                                oligo_array *,
                                const p3_global_settings *,
                                const seq_args *,
                                const dpal_arg_holder *,
                                const thal_arg_holder *,
                                p3retval *retval);

static int    add_given_oligo(const char *, int *, oligo_array *,
                             const p3_global_settings *,
                             const seq_args *,
                             const dpal_arg_holder *,
                             const thal_arg_holder *,
                             p3retval *);

static int   add_oligo_at_position(int, int, int *,
                                        oligo_array *,
                                        const p3_global_settings *,
                                        const seq_args *,
                                        const dpal_arg_holder *,
                                        const thal_arg_holder *,
                                        p3retval *);

static int   pick_primers_by_position(const int, const int,
                                      int *,
                                      oligo_array *,
                                      const p3_global_settings *,
                                      const seq_args *,
                                      const dpal_arg_holder *,
                                      const thal_arg_holder *,
                                      p3retval *);

static double calc_pair_penalty(const p3_global_settings *, primer_pair *);

static int    left_primer_too_close(const primer_rec *left,
                                                     const primer_pair *pair_best,
                                                     int min_three_prime_distance);

static int    intl_oligo_too_close(const primer_rec *intl,
                                                     const primer_pair *pair_best,
                                                     int min_three_prime_distance);

static int    right_primer_too_close(const primer_rec *right,
                                                      const primer_pair *pair_best,
                                                      int min_three_prime_distance);

static int    oligo_overlaps_interval(int, int,
                                      const interval_array_t, int);

static void   calc_and_check_oligo_features(const p3_global_settings *pa,
                                       primer_rec *,
                                       oligo_type,
                                       const dpal_arg_holder*,
                                       const thal_arg_holder*,
                                       const seq_args *, oligo_stats *,
                                       p3retval *,
                                       const char *);

static void   pr_append(pr_append_str *, const char *);

static void   pr_append_new_chunk(pr_append_str *append_str, const char *new_text);

static int    pair_spans_target(const primer_pair *, const seq_args *);
static void   pr_append_w_sep(pr_append_str *, const char *, const char *);
static void*  pr_safe_malloc(size_t num_bytes);
static void*  pr_safe_realloc(void *old_memory_block, size_t num_bytes);

static int    compare_pairs(const void *, const void*);

static int    compare_oligos(const void *, const void *);
static int    print_oligo_list_header(FILE *, oligo_type, int, int, int);
static int    print_oligo_list_line(FILE *, const seq_args *, int, const primer_rec *,
                          oligo_type, int, int,int);
static int    oligo_in_sequence(const char *, const char *);

static double calc_oligo_penalty(const p3_global_settings *, primer_rec *, int );

static void   complete_oligo_checks(primer_rec *, oligo_type, oligo_stats *,
                                    const p3_global_settings *, const seq_args *,
                                    const dpal_arg_holder *,
                                    const thal_arg_holder *);

static void   complete_oligo_stats(p3retval *, const p3_global_settings *,
                                   const seq_args *, const dpal_arg_holder *,
                                   const thal_arg_holder *,
                                   const thal_arg_holder *);

static void   dpal_oligo_compl(primer_rec *,
                          const args_for_one_oligo_or_primer *oligo_args,
                          oligo_stats *,
                          const dpal_arg_holder *,
                          const char *full_seq,
                          const char *full_seq_revcomp
                          );
static void   thal_oligo_compl(primer_rec *,    /* TO DO 2012-06-01 -- update by removing last argument. */
                          const args_for_one_oligo_or_primer *oligo_args,
                          oligo_stats *,
                          const thal_arg_holder *,
                          const char *full_seq,
                          const char *revc_oligo_seq
                          );
static void   thal_oligo_hairpin(primer_rec *,
                            const args_for_one_oligo_or_primer *oligo_args,
                            oligo_stats *,
                            const thal_arg_holder *,
                            const char *full_seq
                            );

static void   get_site_seq(primer_rec *,
                                                 const seq_args *,
                                                 oligo_type,  
                                                 int*, int*,
                                                 char*, char*);

static void   oligo_repeat_library_mispriming(primer_rec *,
                                              const p3_global_settings *,
                                              const seq_args *,
                                              oligo_type,
                                              oligo_stats *,
                                              const dpal_arg_holder *,
                                              pr_append_str *);

static void   oligo_template_mispriming(primer_rec *,
                                        const p3_global_settings *,
                                        const seq_args *,
                                        oligo_type,
                                        oligo_stats *,
                                        const dpal_args *,
                                        const thal_args *);

static double pair_repeat_sim(primer_pair *, const p3_global_settings *);

static void   free_repeat_sim_score(p3retval *);
static void   free_oligo_repeat_sim_scores(primer_rec *); 

/* edited by T. Koressaar for lowercase masking:  */
static int    is_lowercase_masked(int three_prime_pos,
                                   const char *masked_seq,
                                   primer_rec *oligo,
                                   oligo_stats *);

static int    fails_must_match(const p3_global_settings *pa,
                                primer_rec *oligo,
                                oligo_stats *oligo_stats,
                                const char *oligo_seq,
                                char *must_match_three_prime,
                                char *must_match_five_prime);
static int    base_matches_code(const char base, const char iupac_code);
static int    must_match_is_invalid(char *pattern_ptr);

static void set_retval_both_stop_codons(const seq_args *sa, p3retval *retval);

/* Functions to set bitfield parameters for oligos (or primers) */
static void note_set_overlaps_target(primer_rec *, int);
static int note_get_overlaps_target(const primer_rec *);
static void note_set_overlaps_excluded_reg(primer_rec *, int);
static int note_get_overlaps_excluded_reg(const primer_rec *);
static void note_set_infinite_position_penalty(primer_rec *, int);
static int note_get_infinite_position_penalty(const primer_rec *);

/* Functions to record problems with oligos (or primers) */
static void initialize_op(primer_rec *);
static void op_set_completely_checked(primer_rec *);
static void op_set_must_match_fail(primer_rec *);
static void op_set_too_many_ns(primer_rec *);
static void op_set_overlaps_target(primer_rec *);
static void op_set_high_gc_content(primer_rec *);
static void op_set_low_gc_content(primer_rec *);
static void op_set_high_tm(primer_rec *);
static void op_set_low_tm(primer_rec *);
static void op_set_high_bound(primer_rec *);
static void op_set_low_bound(primer_rec *);
static void op_set_overlaps_excluded_reg(primer_rec *);
static void op_set_not_in_any_ok_reg(primer_rec *);
static void op_set_high_self_any(primer_rec *oligo);
static void op_set_high_self_end(primer_rec *oligo);
static void op_set_high_hairpin_th(primer_rec *oligo);
static void op_set_no_gc_clamp(primer_rec *);
static void op_set_too_many_gc_at_end(primer_rec *);
static void op_set_high_end_stability(primer_rec *);
static void op_set_high_poly_x(primer_rec *);
static void op_set_low_seq_quality(primer_rec *);
static void op_set_low_seq_end_quality(primer_rec *oligo);
static void op_set_high_repeat_sim(primer_rec *);
static void op_set_high_template_mispriming(primer_rec *);
static void op_set_masked_3_prime(primer_rec *);
static void op_set_too_long(primer_rec *);
static void op_set_too_short(primer_rec *);
static void op_set_does_not_amplify_orf(primer_rec *);
static void op_set_spans_no_junction(primer_rec *);
/* End functions to set problems in oligos */

/* Global static variables. */
static const char *copyright = "\n"
"Copyright (c) 1996-2027\n"
"Whitehead Institute for Biomedical Research, Steve Rozen\n"
"(http://purl.com/STEVEROZEN/), Andreas Untergasser and Helen Skaletsky\n"
"All rights reserved.\n"
"\n"
"    This file is part of the primer3 suite and libraries.\n"
"\n"
"    The primer3 suite and libraries are free software;\n"
"    you can redistribute them and/or modify them under the terms\n"
"    of the GNU General Public License as published by the Free\n"
"    Software Foundation; either version 2 of the License, or (at\n"
"    your option) any later version.\n"
"\n"
"    This software is distributed in the hope that it will be useful,\n"
"    but WITHOUT ANY WARRANTY; without even the implied warranty of\n"
"    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the\n"
"    GNU General Public License for more details.\n"
"\n"
"    You should have received a copy of the GNU General Public License\n"
"    along with this software (file LICENSE in the source\n"
"    distribution); if not, write to the Free Software\n"
"    Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA\n"
"\n"
"THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS\n"
"\"AS IS\" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT\n"
"LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR\n"
"A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT\n"
"OWNERS OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,\n"
"SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT\n"
"LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,\n"
"DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY\n"
"THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT\n"
"(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE\n"
"OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.\n"
"\n";

/* Template mispriming with thal(): 1 counts only structures in which the 3'
   end of the primer is paired (thal_end1), because only these can be
   extended; 0 counts any structure (thal_any). */
static const int thal_use_end_for_template_mispriming = 1;

/* See libprimer3.h: without effect */
void
p3_set_program_name(const char *program_name) 
{
  (void) program_name;
}

/* ============================================================ */
/* BEGIN functions for global settings                          */
/* ============================================================ */

/* Allocate space for global settings and fill in defaults */
p3_global_settings *
p3_create_global_settings() 
{
  p3_global_settings *pa;

  if (!(pa = (p3_global_settings *) malloc(sizeof(*pa)))) {
    return NULL;
  }

  pr_set_default_global_args(pa);
  if (NULL == pa->mp.list_prefix) {
    free(pa);
    return NULL;
  }

  return pa;
}

/* Free the space of global settings */
void
p3_destroy_global_settings(p3_global_settings *pa) 
{
  if (NULL != pa) {
    if (NULL != pa->primer_args.must_match_five_prime) {
      free(pa->primer_args.must_match_five_prime);
    }
    if (NULL != pa->primer_args.must_match_three_prime) {
      free(pa->primer_args.must_match_three_prime);
    }
    if (NULL != pa->intl_args.must_match_five_prime) {
      free(pa->intl_args.must_match_five_prime);
    }
    if (NULL != pa->intl_args.must_match_three_prime) {
      free(pa->intl_args.must_match_three_prime);
    }
    thal_free_parameters(&pa->thal_parameters);
    if (NULL != pa->mp.list_prefix) {
      free(pa->mp.list_prefix);
    }
    if (pa->kmer_lists_loaded) {
      delete_kmer_lists(pa->mp.kmer_lists, pa->mp.num_lists);
    }
    destroy_seq_lib(pa->primer_args.seq_lib);
    destroy_seq_lib(pa->intl_args.seq_lib);
    free(pa);
  }
}

/* Write the default values into the p3_global_settings struct */
static void
pr_set_default_global_args(p3_global_settings *pa)
{
  memset(pa, 0, sizeof(*pa));

  /* Arguments for primers ================================= */
  pa->primer_args.opt_size          = 20;
  pa->primer_args.min_size          = 18;
  pa->primer_args.max_size          = 27;

  pa->primer_args.opt_tm            = 60.0;
  pa->primer_args.min_tm            = 57.0;
  pa->primer_args.max_tm            = 63.0;

  pa->primer_args.opt_bound         = 97.0;
  pa->primer_args.min_bound         = -10.0;
  pa->primer_args.max_bound         = 110.0;

  pa->primer_args.min_gc_content            = 20.0;
  pa->primer_args.opt_gc_content    = PR_OPT_NOT_SET;
  pa->primer_args.max_gc_content            = 80.0;
  pa->primer_args.salt_conc         = 50.0;
  pa->primer_args.divalent_conc     = 1.5;
  pa->primer_args.dntp_conc         = 0.6;

  pa->primer_args.dna_conc          = 50.0;
  pa->primer_args.dmso_conc         = 0.0;
  pa->primer_args.dmso_fact         = 0.6;
  pa->primer_args.formamide_conc     = 0.0;
  pa->primer_args.max_num_ns   = 0;
  pa->primer_args.max_self_any      = 8.0;
  pa->primer_args.max_self_end      = 3.0;
  pa->primer_args.max_self_any_th   = 47.0;
  pa->primer_args.max_self_end_th   = 47.0;
  pa->primer_args.max_hairpin_th    = 47.0;
  pa->primer_args.max_poly_x        = 5;
  pa->primer_args.max_repeat_sim  = 12.0;
  pa->primer_args.min_seq_quality       = 0;
  pa->primer_args.min_seq_end_quality   = 0;
  pa->primer_args.max_template_mispriming = 12.0;
  pa->primer_args.max_template_mispriming_th = PR_UNDEFINED_ALIGN_OPT;
  /* The following apply only to primers (and not to internal
     oligos). */
  pa->gc_clamp                 = 0;
  pa->max_end_gc               = 5;

/* Weights for the objective function of primers. */
  pa->primer_args.weights.self_any     = 0;
  pa->primer_args.weights.self_any_th  = 0;
  pa->primer_args.weights.self_end     = 0;
  pa->primer_args.weights.self_end_th  = 0;
  pa->primer_args.weights.seq_end_quality   = 0;
  pa->primer_args.weights.end_stability = 0;
  pa->primer_args.weights.gc_content_gt = 0;
  pa->primer_args.weights.gc_content_lt = 0;
  pa->primer_args.weights.hairpin_th    = 0;
  pa->primer_args.weights.length_gt     = 1;
  pa->primer_args.weights.length_lt     = 1;
  pa->primer_args.weights.num_ns        = 0;
  pa->primer_args.weights.position_penalty   = 1;
  pa->primer_args.weights.repeat_sim    = 0;
  pa->primer_args.weights.seq_quality   = 0;
  pa->primer_args.weights.tm_cutoff   = 5;
  pa->primer_args.weights.tm_gt       = 1;
  pa->primer_args.weights.tm_lt       = 1;
  pa->primer_args.weights.bound_gt      = 0;
  pa->primer_args.weights.bound_lt      = 0;
  pa->primer_args.weights.template_mispriming = 0.0;
  pa->primer_args.weights.template_mispriming_th = 0.0;
  pa->primer_args.must_match_five_prime  = NULL;
  pa->primer_args.must_match_three_prime = NULL;
  /* End of weights for the objective function of primers. */

  /* End of arguments for primers =========================== */

  pa->pair_max_diff_tm         = 100.0;
  pa->tm_method       = santalucia_1998;
  pa->salt_corrections    = santalucia;
  pa->annealing_temp      = -10.0;
  pa->pair_max_compl_any      = 8.0;
  pa->pair_max_compl_end      = 3.0;
  pa->pair_max_compl_any_th   = 47.0;
  pa->pair_max_compl_end_th   = 47.0;
  pa->thermodynamic_oligo_alignment = 1;
  pa->thermodynamic_template_alignment = 0;
  thal_set_null_parameters(&pa->thal_parameters);
  pa->show_secondary_structure_alignment = 0;
  pa->liberal_base        = 1;
  pa->explain_flag        = 1;
  pa->primer_task         = generic;
  pa->pick_left_primer    = 1;
  pa->pick_right_primer   = 1;
  pa->pick_intl_oligo = 0;
  pa->revcomp_intl_g_rich = 0;
  pa->no_intl_5_prime_g = 0;
  pa->first_base_index    = 0;
  pa->num_return          = 5;
  pa->product_min_sizes[0]           = 100;
  pa->product_max_sizes[0]           = 300;
  pa->num_product_size_ranges       = 1;
  pa->pair_max_repeat_sim   = 24.0;
  pa->quality_range_min   = 0;
  pa->quality_range_max   = 100;
  pa->outside_penalty     = PR_DEFAULT_OUTSIDE_PENALTY;
  pa->inside_penalty      = PR_DEFAULT_INSIDE_PENALTY;
  /* Rejects every 3' end with 4 or 5 G/C and none with 2 or fewer
     (SantaLucia table); see the warnings in _pr_data_control(). */
  pa->max_end_stability   = 4.2;
  pa->lowercase_masking   = 0;
  pa->product_max_tm      = PR_DEFAULT_PRODUCT_MAX_TM;
  pa->product_min_tm      = PR_DEFAULT_PRODUCT_MIN_TM;
  pa->product_opt_tm      = PR_OPT_NOT_SET;
  pa->product_opt_size    = PR_OPT_NOT_SET;
  pa->pair_max_template_mispriming = 24.0;
  pa->pair_max_template_mispriming_th = PR_UNDEFINED_ALIGN_OPT;
  pa->intl_args.opt_size        = 20;
  pa->intl_args.min_size        = 18;
  pa->intl_args.max_size        = 27;
  /* Probes should melt above the primers. 63/66/69 at 1.5 mM Mg
     picks about the same oligos as 57/60/63 did at 0 mM Mg. */
  pa->intl_args.opt_tm          = 66.0;
  pa->intl_args.min_tm          = 63.0;
  pa->intl_args.max_tm          = 69.0;
  pa->intl_args.opt_bound       = 97.0;
  pa->intl_args.min_bound       = -10.0;
  pa->intl_args.max_bound       = 110.0;
  pa->intl_args.min_gc_content          = 20.0;
  pa->intl_args.max_gc_content          = 80.0;
  pa->intl_args.opt_gc_content  = PR_OPT_NOT_SET;
  pa->intl_args.max_poly_x      = 5;
  pa->intl_args.salt_conc       = 50.0;
  /* Internal oligos are in the same reaction as the primers */
  pa->intl_args.divalent_conc   = 1.5;
  pa->intl_args.dntp_conc       = 0.6;
  pa->intl_args.dna_conc        = 50.0;
  pa->intl_args.dmso_conc       = 0.0;
  pa->intl_args.dmso_fact       = 0.6;
  pa->intl_args.formamide_conc   = 0.0;
  pa->intl_args.max_num_ns = 0;
  pa->intl_args.max_self_any    = 12.0;
  pa->intl_args.max_self_end    = 12.0;
  pa->intl_args.max_self_any_th = 47.0;
  pa->intl_args.max_self_end_th = 47.0;
  pa->intl_args.max_hairpin_th  = 47.0;
  pa->intl_args.max_repeat_sim= 12.0;

  pa->intl_args.min_seq_quality           = 0;
  pa->intl_args.min_seq_end_quality       = 0;
  pa->intl_args.max_template_mispriming = PR_UNDEFINED_ALIGN_OPT;
  pa->intl_args.max_template_mispriming_th = PR_UNDEFINED_ALIGN_OPT;
  pa->intl_args.weights.tm_cutoff   = 5;
  pa->intl_args.weights.tm_gt       = 1;
  pa->intl_args.weights.tm_lt       = 1;
  pa->intl_args.weights.bound_gt      = 0;
  pa->intl_args.weights.bound_lt      = 0;
  pa->intl_args.weights.length_gt     = 1;
  pa->intl_args.weights.length_lt     = 1;
  pa->intl_args.weights.gc_content_gt = 0;
  pa->intl_args.weights.gc_content_lt = 0;
  pa->intl_args.weights.self_any     = 0;
  pa->intl_args.weights.self_end     = 0;
  pa->intl_args.weights.self_any_th  = 0;
  pa->intl_args.weights.self_end_th  = 0;
  pa->intl_args.weights.hairpin_th    = 0;
  pa->intl_args.weights.num_ns        = 0;
  pa->intl_args.weights.repeat_sim    = 0;
  pa->intl_args.weights.seq_quality   = 0;
  pa->intl_args.weights.seq_end_quality   = 0;
  pa->intl_args.must_match_five_prime  = NULL;
  pa->intl_args.must_match_three_prime = NULL;

  pa->pr_pair_weights.primer_penalty  = 1;
  pa->pr_pair_weights.intl_penalty      = 0;
  pa->pr_pair_weights.diff_tm         = 0;
  pa->pr_pair_weights.compl_any       = 0;
  pa->pr_pair_weights.compl_end       = 0;
  pa->pr_pair_weights.compl_any_th    = 0;
  pa->pr_pair_weights.compl_end_th    = 0;
  pa->pr_pair_weights.tm_cutoff     = 5;
  pa->pr_pair_weights.repeat_sim      = 0;

  pa->pr_pair_weights.product_tm_lt   = 0;
  pa->pr_pair_weights.product_tm_gt   = 0;
  pa->pr_pair_weights.product_size_lt = 0;
  pa->pr_pair_weights.product_size_gt = 0;

  pa->lib_ambiguity_codes_consensus   = 0;
  /*  1 is _NOT_ what one normally wants, since many libraries
      contain strings of N, which then match every oligo (very bad).
  */

  pa->min_left_three_prime_distance     = 3;
  pa->min_intl_three_prime_distance = -1;
  pa->min_right_three_prime_distance    = 3;

  pa->sequencing.lead                 = 50;
  pa->sequencing.spacing              = 500;
  pa->sequencing.interval             = 250;
  pa->sequencing.accuracy             = 20;
  
  pa->primer_args.min_5_prime_overlap_of_junction = 7;
  pa->primer_args.min_3_prime_overlap_of_junction = 4;
  pa->intl_args.min_5_prime_overlap_of_junction = 3;
  pa->intl_args.min_3_prime_overlap_of_junction = 3;

  pa->mask_template                   = 0;
  pa->reload_kmer_lists      = 0;
  pa->mp.masking_direction                         = both_separately;
  pa->mp.failure_rate_cutoff                 = 0.1;
  pa->mp.num_masked_5p  = 1;
  pa->mp.num_masked_3p  = 0;
  pa->mp.print_sequence               = 0;
  pa->mp.do_soft_masking              = 1;
  pa->mp.num_lists                       = DEFAULT_NUM_LISTS;
  /* Called outside of the setjmp() in choose_primers(), so no
     pr_safe_malloc(). The callers check for NULL. */
  pa->mp.list_prefix                  = (char *) malloc (strlen (DEFAULT_LIST_PREFIX) + 1);
  if (NULL != pa->mp.list_prefix) {
    strcpy (pa->mp.list_prefix, DEFAULT_LIST_PREFIX);
  }
  pa->mp.kmer_lists                           = NULL;
  pa->mp.formula_intercept            = DEFAULT_FORMULA_INTERCEPT;  
}

/* Add a pair of integers to an  array of intervals */
int
p3_add_to_interval_array(interval_array_t2 *interval_list, int interval_start, int interval_length)
{
  int num_intervals = interval_list->num_intervals;
  if (num_intervals >= PR_MAX_INTERVAL_ARRAY) return 1;
  interval_list->intervals[num_intervals][0] = interval_start;
  interval_list->intervals[num_intervals][1] = interval_length;
  interval_list->num_intervals++;
  return  0;
}

/* Add 2 pairs of integers to an array of 2 intervals */
int
p3_add_to_2_interval_array(interval_array_t4 *ok_regs, int left_reg_start, int left_reg_length, int right_reg_start, int right_reg_length)
{
  int num_intervals = ok_regs->num_intervals;
  if (num_intervals >= PR_MAX_INTERVAL_ARRAY) return 1;
  /* A region is empty if its length is -1. The start may be -1 with
     a negative PRIMER_FIRST_BASE_INDEX. */
  if ((left_reg_start != -1) && (left_reg_length == -1)) {
    return 2;
  }
  if ((right_reg_start != -1) && (right_reg_length == -1)) {
    return 2;
  }
  ok_regs->left_intervals[num_intervals][0] = left_reg_start;
  ok_regs->left_intervals[num_intervals][1] = left_reg_length;
  ok_regs->right_intervals[num_intervals][0] = right_reg_start;
  ok_regs->right_intervals[num_intervals][1] = right_reg_length;
  if ((left_reg_start == -1) && (left_reg_length == -1))
    ok_regs->any_left = 1;
  if ((right_reg_start == -1) && (right_reg_length == -1))
    ok_regs->any_right = 1;
  if ((left_reg_start == -1) && (left_reg_length == -1) && (right_reg_start == -1) && (right_reg_length == -1))
    ok_regs->any_pair = 1;
  ok_regs->num_intervals++;
  return  0;
}

/* ============================================================ */
/* END functions for global settings                            */
/* ============================================================ */

int
  interval_array_t2_count(const interval_array_t2 *array)
{
  return array->num_intervals;
}
  
const int *
  interval_array_t2_get_interval(const interval_array_t2 *array, int i)
{
  if (i < 0 || i >= array->num_intervals) {
    return NULL;
  }
  return array->intervals[i];
}                

/* ============================================================ */
/* BEGIN functions for p3retval                                 */
/* ============================================================ */

/* Allocate a new primer3 state. Return NULL if out of memory. Assuming
   malloc sets errno to ENOMEM according to Unix98, set errno to ENOMEM
   on out-of-memory error. */
p3retval *
create_p3retval(void) 
{
  p3retval *retval = (p3retval *)malloc(sizeof(*retval));
  if (!retval)
    return NULL;

  retval->left_list.oligos
    = (primer_rec *) malloc(sizeof(*retval->left_list.oligos)  * INITIAL_LIST_LEN);

  retval->right_list.oligos
    = (primer_rec *) malloc(sizeof(*retval->right_list.oligos)  * INITIAL_LIST_LEN);

  retval->intl_list.oligos
    = (primer_rec *) malloc(sizeof(*retval->intl_list.oligos) * INITIAL_LIST_LEN);

  if (retval->left_list.oligos == NULL
      || retval->right_list.oligos == NULL
      || retval->intl_list.oligos == NULL) {
    free(retval->left_list.oligos);
    free(retval->right_list.oligos);
    free(retval->intl_list.oligos);
    free(retval);
    return NULL;
  }

  retval->left_list.storage_size  = INITIAL_LIST_LEN;
  retval->right_list.storage_size  = INITIAL_LIST_LEN;
  retval->intl_list.storage_size = INITIAL_LIST_LEN;

  retval->left_list.num_oligos  = 0;
  retval->right_list.num_oligos  = 0;
  retval->intl_list.num_oligos = 0;

  retval->left_list.oligo_type  = OT_LEFT;
  retval->intl_list.oligo_type = OT_INTL;
  retval->right_list.oligo_type  = OT_RIGHT;

  retval->best_pairs.storage_size = 0;
  retval->best_pairs.pairs = NULL;
  retval->best_pairs.num_pairs = 0;

  init_pr_append_str(&retval->glob_err);
  init_pr_append_str(&retval->per_sequence_err);
  init_pr_append_str(&retval->warnings);

  memset(&retval->left_list.oligo_stats,  0, sizeof(retval->left_list.oligo_stats));
  memset(&retval->right_list.oligo_stats,  0, sizeof(retval->right_list.oligo_stats));
  memset(&retval->intl_list.oligo_stats, 0, sizeof(retval->intl_list.oligo_stats));

  memset(&retval->best_pairs.pair_stats, 0, sizeof(retval->best_pairs.pair_stats));

  /* No stop codon; after an error choose_primers() does not set them */
  retval->stop_codon_pos = -1;
  retval->upstream_stop_codon_pos = -1;

  retval->output_type = primer_pairs;
  retval->program_error = 0;
  retval->tag_error = 0;

  memset(&retval->checked_oligo, 0, sizeof(retval->checked_oligo));
  memset(&retval->best_checked_oligo, 0, sizeof(retval->best_checked_oligo));

  return retval;
}
/* ============================================================ */
/* BEGIN functions for dpal_arg_holder                          */
/* ============================================================ */

/* The holder and what it points to, in one block: if memory runs out,
   nothing is left over */
typedef struct dpal_arg_block {
  dpal_arg_holder dpal_holder;
  dpal_args args[5];
} dpal_arg_block;

/* Create the dpal arg holder */
static dpal_arg_holder *
create_dpal_arg_holder () 
{
  dpal_arg_block *dpal_block
    = (dpal_arg_block *) pr_safe_malloc(sizeof(dpal_arg_block));
  dpal_arg_holder *dpal_holder = &dpal_block->dpal_holder;

  /* Library sequences and the template (upcased_seq) keep their
     ambiguity codes.  Without PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS
     such a code is an unknown base, so score it like N; set_dpal_primer_args()
     alone leaves INT_MIN there, which no alignment can pass. */
  dpal_holder->local = &dpal_block->args[0];
  set_dpal_primer_args(dpal_holder->local);
  dpal_set_ambiguity_codes_like_n(dpal_holder->local);
  dpal_holder->local->align_type = DPAL_LOCAL;

  dpal_holder->end = &dpal_block->args[1];
  set_dpal_primer_args(dpal_holder->end);
  dpal_set_ambiguity_codes_like_n(dpal_holder->end);
  dpal_holder->end->align_type = DPAL_GLOBAL_END;

  dpal_holder->local_end = &dpal_block->args[2];
  set_dpal_primer_args(dpal_holder->local_end);
  dpal_set_ambiguity_codes_like_n(dpal_holder->local_end);
  dpal_holder->local_end->align_type = DPAL_LOCAL_END;

  dpal_holder->local_ambig = &dpal_block->args[3];
  *dpal_holder->local_ambig = *dpal_holder->local;
  PROGRAM_CHECK(dpal_set_ambiguity_code_matrix(dpal_holder->local_ambig));

  dpal_holder->local_end_ambig = &dpal_block->args[4];
  *dpal_holder->local_end_ambig = *dpal_holder->local_end;
  PROGRAM_CHECK(dpal_set_ambiguity_code_matrix(dpal_holder->local_end_ambig));

  return dpal_holder;
}

/* Free the dpal arg holder */
static void
destroy_dpal_arg_holder(dpal_arg_holder *dpal_holder) 
{
  free(dpal_holder);  /* The holder is at the start of its dpal_arg_block */
}

/* This is a static variable that is initialized once
   in choose_primers().  We make this variable have
   'file' scope, we do not have to remember to free the associated
   storage after each call to choose_primers(). */
static P3_THREAD_LOCAL dpal_arg_holder *dpal_holder = NULL;

/* ============================================================ */
/* END functions for dpal_arg_holder                            */
/* ============================================================ */

/* ============================================================ */
/* BEGIN functions for thal_arg_holder                           */
/* ============================================================ */
/* One block, as for dpal */
typedef struct thal_arg_block {
  thal_arg_holder thal_holder;
  thal_args args[4];
} thal_arg_block;

/* Create the thal arg holder */
static thal_arg_holder *
create_thal_arg_holder (const args_for_one_oligo_or_primer *oligo_args)
{
   thal_arg_block *thal_block
     = (thal_arg_block *) pr_safe_malloc(sizeof(thal_arg_block));
   thal_arg_holder *thal_holder = &thal_block->thal_holder;
   /* thal() corrects the Tm of the structures for DMSO and formamide
      as oligotm() corrects the Tm of the oligos, which the structure
      values are compared with. */
   
   thal_holder->any = &thal_block->args[0];
   set_thal_default_args(thal_holder->any);
   thal_holder->any->align_type = thal_any;
   thal_holder->any->salt_conc = oligo_args->salt_conc;
   thal_holder->any->divalent_conc = oligo_args->divalent_conc;
   thal_holder->any->dntp_conc = oligo_args->dntp_conc;
   thal_holder->any->dna_conc = oligo_args->dna_conc;
   thal_holder->any->dmso_conc = oligo_args->dmso_conc;
   thal_holder->any->dmso_fact = oligo_args->dmso_fact;
   thal_holder->any->formamide_conc = oligo_args->formamide_conc;
   
   thal_holder->end1 = &thal_block->args[1];
   set_thal_default_args(thal_holder->end1);
   thal_holder->end1->align_type = thal_end1;
   thal_holder->end1->salt_conc = oligo_args->salt_conc;
   thal_holder->end1->divalent_conc = oligo_args->divalent_conc;
   thal_holder->end1->dntp_conc = oligo_args->dntp_conc;
   thal_holder->end1->dna_conc = oligo_args->dna_conc;
   thal_holder->end1->dmso_conc = oligo_args->dmso_conc;
   thal_holder->end1->dmso_fact = oligo_args->dmso_fact;
   thal_holder->end1->formamide_conc = oligo_args->formamide_conc;
   
   thal_holder->end2 = &thal_block->args[2];
   set_thal_default_args(thal_holder->end2);
   thal_holder->end2->align_type = thal_end2;
   thal_holder->end2->salt_conc = oligo_args->salt_conc;
   thal_holder->end2->divalent_conc = oligo_args->divalent_conc;
   thal_holder->end2->dntp_conc = oligo_args->dntp_conc;
   thal_holder->end2->dna_conc = oligo_args->dna_conc;
   thal_holder->end2->dmso_conc = oligo_args->dmso_conc;
   thal_holder->end2->dmso_fact = oligo_args->dmso_fact;
   thal_holder->end2->formamide_conc = oligo_args->formamide_conc;
   
   thal_holder->hairpin = &thal_block->args[3];
   set_thal_default_args(thal_holder->hairpin); 
   thal_holder->hairpin->align_type = thal_hairpin;
   thal_holder->hairpin->salt_conc = oligo_args->salt_conc;
   thal_holder->hairpin->divalent_conc = oligo_args->divalent_conc;
   thal_holder->hairpin->dntp_conc = oligo_args->dntp_conc;
   thal_holder->hairpin->dna_conc = oligo_args->dna_conc;
   thal_holder->hairpin->dimer = 0;
   thal_holder->hairpin->dmso_conc = oligo_args->dmso_conc;
   thal_holder->hairpin->dmso_fact = oligo_args->dmso_fact;
   thal_holder->hairpin->formamide_conc = oligo_args->formamide_conc;
   
   return thal_holder;
}

/* Free the thal arg holder */
static void
destroy_thal_arg_holder(thal_arg_holder *thal_holder) 
{  
  free(thal_holder);  /* The holder is at the start of its thal_arg_block */
}

/* The arguments for thal(): thal_holder_primer with the concentrations for
   primers, thal_holder_intl with those for internal oligos. Most functions
   get the one that fits the oligo as their parameter thal_holder. */
static P3_THREAD_LOCAL thal_arg_holder *thal_holder_primer = NULL;
static P3_THREAD_LOCAL thal_arg_holder *thal_holder_intl = NULL;
/* ============================================================ */
/* END functions for thal_arg_holder                            */
/* ============================================================ */

/* Deallocate a primer3 state */
void
destroy_p3retval(p3retval *retval)
{
  int i;

  if (!retval)
    return;

  free_repeat_sim_score(retval);

  /* The structure texts that destroy_secondary_structures() has not
     freed already */
  for (i = 0; i < retval->left_list.num_oligos; i++) {
    destroy_oligo_sec_struct(&retval->left_list.oligos[i]);
  }
  for (i = 0; i < retval->right_list.num_oligos; i++) {
    destroy_oligo_sec_struct(&retval->right_list.oligos[i]);
  }
  for (i = 0; i < retval->intl_list.num_oligos; i++) {
    destroy_oligo_sec_struct(&retval->intl_list.oligos[i]);
  }
  for (i = 0; i < retval->best_pairs.num_pairs; i++) {
    destroy_pair_sec_struct(&retval->best_pairs.pairs[i]);
  }

  free(retval->left_list.oligos);
  free(retval->right_list.oligos);
  free(retval->intl_list.oligos);
  if (retval->best_pairs.storage_size != 0 && retval->best_pairs.pairs)
    free(retval->best_pairs.pairs);

  destroy_pr_append_str_data(&retval->glob_err);
  destroy_pr_append_str_data(&retval->per_sequence_err);
  destroy_pr_append_str_data(&retval->warnings);

  free(retval);
}

void 
destroy_dpal_thal_arg_holder() {
   /* Reset the pointers, so that the next call of choose_primers()
      creates new holders and a second call of this function does
      nothing. */
   if (dpal_holder) {
     destroy_dpal_arg_holder(dpal_holder);
     dpal_holder = NULL;
   }
   if (thal_holder_primer) {
     destroy_thal_arg_holder(thal_holder_primer);
     thal_holder_primer = NULL;
   }
   if (thal_holder_intl) {
     destroy_thal_arg_holder(thal_holder_intl);
     thal_holder_intl = NULL;
   }
}

const oligo_array *
p3_get_rv_left_list(const p3retval *r) {
  return &r->left_list;
}

const oligo_array *
p3_get_rv_intl_list(const p3retval *r) {
  return &r->intl_list;
}

const oligo_array *
p3_get_rv_right_list(const p3retval *r) {
  return &r->right_list;
}

int
p3_get_rv_error_code(const p3retval *r)
{
  if (NULL == r) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  if (r->program_error) {
    return P3_EXIT_PROGRAM_ERROR;
  }
  if (!pr_is_empty(&r->glob_err) || !pr_is_empty(&r->per_sequence_err)) {
    return P3_EXIT_INPUT_ERROR;
  }
  return P3_EXIT_OK;
}

const pair_array_t *
p3_get_rv_best_pairs(const p3retval *r) {
  return &r->best_pairs;
}

/* ============================================================ */
/* END functions for p3retval                                   */
/* ============================================================ */

/* ============================================================ */
/* BEGIN functions for seq_args                                 */
/* ============================================================ */

/* Create and initialize a seq_args data structure */
seq_args *
create_seq_arg() 
{
  seq_args *sa = (seq_args *) malloc(sizeof(*sa));
  if (NULL == sa) return NULL; /* Out of memory */
  memset(sa, 0, sizeof(*sa));
  sa->start_codon_pos = PR_DEFAULT_START_CODON_POS;
  sa->start_codon_seq[0] = 'A';
  sa->start_codon_seq[1] = 'T';
  sa->start_codon_seq[2] = 'G';
  sa->start_codon_seq[3] = '\0';
  sa->incl_length = -1; /* Indicates logical NULL. */
  sa->first_base_index = PR_FIRST_BASE_INDEX_NOT_SET;

  sa->force_left_start = PR_NULL_FORCE_POSITION; /* Indicates logical NULL. */
  sa->force_left_end = PR_NULL_FORCE_POSITION; /* Indicates logical NULL. */
  sa->force_right_start = PR_NULL_FORCE_POSITION; /* Indicates logical NULL. */
  sa->force_right_end = PR_NULL_FORCE_POSITION; /* Indicates logical NULL. */
  sa->num_primer_overlap_junctions = 0;
  sa->num_intl_overlap_junctions = 0;

  sa->num_quality_vals = 0;
  sa->quality = NULL;

  sa->overhang_left = NULL;
  sa->overhang_right = NULL;
  sa->overhang_right_revcomp = NULL;

  return sa;
}

/* Free a seq_args data structure */
void
destroy_seq_args(seq_args *sa)
{
  if (NULL == sa) return;

  free(sa->quality);
  free(sa->sequence);
  free(sa->sequence_name);
  free(sa->trimmed_seq);

  /* edited by T. Koressaar for lowercase masking */
  free(sa->trimmed_orig_seq);

  free(sa->trimmed_masked_seq_left);
  free(sa->trimmed_masked_seq_right);

  free(sa->upcased_seq);
  free(sa->upcased_seq_revcomp);

  free(sa->left_input);
  free(sa->right_input);
  free(sa->intl_input);

  free(sa->overhang_left);
  free(sa->overhang_right);
  free(sa->overhang_right_revcomp);

  free(sa);
}

/* ============================================================ */
/* END functions for seq_args                                   */
/* ============================================================ */


/* Frees the memory of choose_pair_or_triple(), see left_max_index_seen and
   pair_maps; does nothing if there is none. num_right is the number of right
   primers. */
static void free_pair_memory(int num_right)
{
  std::unordered_map<int, primer_pair*> *pair_map;
  std::unordered_map<int, primer_pair*>::iterator map_entry;
  primer_pair *pair_stored;
  int i;

  free(left_max_index_seen);
  left_max_index_seen = NULL;
  /* NULL if an error ended the record outside of the pair search */
  if (pair_maps == NULL) {
    return;
  }
  for (i=0; i<num_right; i++) {
    pair_map = pair_maps[i];
    if (pair_map) {
      for (map_entry=pair_map->begin(); map_entry!=pair_map->end(); map_entry++) {
        pair_stored = map_entry->second;
        if (pair_stored != NULL)
          delete pair_stored;
      }
      delete pair_map;
    }
  }
  free(pair_maps);
  pair_maps = NULL;
}


/* ============================================================ */
/* BEGIN choose_primers()                                       */
/* The main primer3 interface                                   */
/* See libprimer3.h for documentation.                          */
/* ============================================================ */
p3retval *
choose_primers(const p3_global_settings *pa,
               seq_args *sa)
{
  /* Create retval and set where to find the results */
  p3retval *retval = create_p3retval();
  if (retval == NULL)  return NULL;

  if (NULL == pa || NULL == sa) {
    if (pr_append_new_chunk_external(&retval->glob_err,
                                     "choose_primers() was called with NULL")) {
      destroy_p3retval(retval);
      return NULL;
    }
    return retval;
  }

  if (pa->dump_args) {
    printf("Start of choose_primers:\n");
    p3_print_args(pa, sa) ;
  }

  /* Set the general output type */
  if (pa->pick_left_primer && pa->pick_right_primer) {
    retval->output_type = primer_pairs;
  } else {
    retval->output_type = primer_list;
  }
  if (pa->primer_task == pick_primer_list ||
      pa->primer_task == pick_sequencing_primers) {
    retval->output_type = primer_list;
  }

  /*
   * longjmp() comes back here if memory runs out, thal() reports an error or
   * a program check fails.  WARNING: only functions that are called by
   * choose_primers() may use it.  Before you give another function external
   * linkage, check that neither it nor the functions that it calls do so
   * (pr_safe_malloc(), pr_append(), dpal_align() ...).
   */
  if (setjmp(_jmp_buf) != 0) {
    /* Check if a program check failed. Reset the message first: if
       memory runs out here, the code comes back to setjmp(). */
    if (program_error_msg != NULL) {
      const char *error_msg = program_error_msg;
      program_error_msg = NULL;
      free_pair_memory(retval->right_list.num_oligos);
      retval->program_error = 1;
      pr_append_new_chunk(&retval->glob_err, "Program error (");
      pr_append(&retval->glob_err, error_msg);
      pr_append(&retval->glob_err, ")");
      return retval;
    }
    /* Check if thal() reported an error, for example because the template is
       too long */
    if (thal_error == 1) {
      thal_error = 0;
      /* Set per sequence error */
      pr_append_new_chunk(&retval->per_sequence_err, 
                          thal_error_msg);
      free(thal_error_msg);
      thal_error_msg = NULL;
      /* Other necessary cleanup. */
      free_pair_memory(retval->right_list.num_oligos);
      return retval;
    }
    /* This was a memory error. */
    free_pair_memory(retval->right_list.num_oligos);
    destroy_p3retval(retval);
    return NULL;  /* If we get here, that means errno should be ENOMEM. */
  }

  /* _adjust_seq_args() changes the positions in sa, so a second call
     with the same sa would convert them again */
  if (sa->used_by_choose_primers) {
    pr_append_new_chunk(&retval->per_sequence_err,
                        "seq_args was already used by choose_primers(); "
                        "create a new seq_args for each call");
    return retval;
  }
  sa->used_by_choose_primers = 1;

  /* Convert the positions in sa to 0-based ones in trimmed_seq, set those
     that the task fixes, and copy and mask the sequence. The values are not
     checked yet: _pr_data_control() needs the converted ones. */
  _adjust_seq_args(pa, sa, &retval->per_sequence_err,&retval->warnings);

  if (pa->dump_args) {
    printf("After _adjust_seq_args\n");
    p3_print_args(pa, sa) ;
  }

  if (!pr_is_empty(&retval->per_sequence_err)) return retval;

  /* Check if the input in sa and pa makes sense */
  if (_pr_data_control(pa, sa,
                       &retval->glob_err,  /* Fatal errors */
                       &retval->per_sequence_err, /* Non-fatal errors */
                       &retval->warnings
                       ) !=0 ) {
    return retval;
  }


  /* The stop codons are only used with a start codon */
  if (!PR_START_CODON_POS_IS_NULL(sa)) {
    set_retval_both_stop_codons(sa, retval);
  } else {
    retval->upstream_stop_codon_pos = -1;
    retval->stop_codon_pos = -1;
  }

  /* The arguments for dpal() are always the same and are created once. Those
     for thal() hold the concentrations of pa, so they are created for each
     call. */
  if (dpal_holder == NULL)
    dpal_holder = create_dpal_arg_holder();
  /* Reset the pointers first: if create_thal_arg_holder() runs out of
     memory, it leaves with longjmp and assigns nothing. */
  if(thal_holder_primer == NULL) {
    thal_holder_primer = create_thal_arg_holder(&pa->primer_args);
  } else {
    destroy_thal_arg_holder(thal_holder_primer);
    thal_holder_primer = NULL;
    thal_holder_primer = create_thal_arg_holder(&pa->primer_args);
  }
  if(thal_holder_intl == NULL) {
    thal_holder_intl = create_thal_arg_holder(&pa->intl_args);
  } else {
    destroy_thal_arg_holder(thal_holder_intl);
    thal_holder_intl = NULL;
    thal_holder_intl = create_thal_arg_holder(&pa->intl_args);
  }
  /* 0 if the pair search cannot find a pair, for example without any
     left primer. The oligo lists are finished nevertheless. */
  int pair_possible = 1;
  if (pa->primer_task == pick_primer_list) {
    make_complete_oligo_lists(retval, pa, sa,
                               dpal_holder,thal_holder_primer,thal_holder_intl);
  } else if (pa->primer_task == pick_sequencing_primers) {
    pick_sequencing_primer_list(retval, pa, sa,
                                dpal_holder,thal_holder_primer);
  } else if (pa->primer_task == check_primers) {
    add_oligos_to_check(retval, pa, sa,
                         dpal_holder, thal_holder_primer, thal_holder_intl);
  } else { /* The general way to pick primers */
    /* Populate the forward and reverse primer lists */
    if (make_primer_lists(retval, pa, sa,
                                    dpal_holder,thal_holder_primer) != 0) {
      pair_possible = 0;
    }
    /* Populate the internal oligo lists. Without a pair they are only
       needed for the list files and the complete statistics. */
    if (pa->pick_intl_oligo
        && (pair_possible || pa->file_flag || pa->explain_flag == 2)) {
      if (make_intl_list(retval, pa, sa,
                                   dpal_holder,thal_holder_intl) != 0
          && retval->output_type == primer_pairs) {
        /* Without internal oligo there is no pair */
        pair_possible = 0;
      }
    }
  }

  if (pa->pick_right_primer &&
      (pa->primer_task != pick_sequencing_primers))
    sort_oligo_list(&retval->right_list);

  if (pa->pick_left_primer &&
      (pa->primer_task != pick_sequencing_primers))
    sort_oligo_list(&retval->left_list);

  /* If we are returning a list of internal oligos, sort them by their
     'goodness'. We do not care if these are sorted if we end up in
     choose_pair_or_triple(), since this calls
     choose_intl_oligo(), which selects the best internal oligo
     for a given primer pair. */
  if (retval->output_type == primer_list && pa->pick_intl_oligo == 1)
    sort_oligo_list(&retval->intl_list);

  /* Select primer pairs if needed */
  if (retval->output_type == primer_pairs) {
    if (pair_possible) {
      choose_pair_or_triple(retval, pa, sa, dpal_holder, thal_holder_primer,
         thal_holder_intl, &retval->best_pairs);
    }

    /* PRIMER_EXPLAIN_FLAG=2: also run the postponed checks that the pair
       search did not need, so that the counters are complete */
    if (pa->explain_flag == 2)
      complete_oligo_stats(retval, pa, sa, dpal_holder,
                           thal_holder_primer, thal_holder_intl);
  }

  /* Calculate secondary structures only for the selected primers */
  if (pa->show_secondary_structure_alignment == 1) {
    recalc_secondary_structures(pa, sa, dpal_holder, thal_holder_primer,
                                thal_holder_intl, retval);
  }

  if (pa->dump_args) {
    printf("End of choose_primers:\n");
    p3_print_args(pa, sa) ;
  }

  return retval;
}
/* ============================================================ */
/* END choose_primers()                                         */
/* ============================================================ */

/* ============================================================ */
/* BEGIN complete_oligo_stats()                                 */
/* ============================================================ */

/* Runs the postponed checks of self complementarity and hairpin for an oligo
   that the pair search did not reach, only to complete the counters in
   oligo_stats (PRIMER_EXPLAIN_FLAG=2). Must run after the pair search, because
   it marks oligos as bad. */
static void
complete_oligo_checks(primer_rec *oligo, oligo_type oligo_type, oligo_stats *oligo_stats,
                      const p3_global_settings *pa, const seq_args *sa,
                      const dpal_arg_holder *dpal_holder,
                      const thal_arg_holder *thal_holder)
{
  char full_site_seq[THAL_MAX_ALIGN+1], full_site_seq_revcomp[THAL_MAX_ALIGN+1];
  const char *full_seq, *full_seq_revcomp;  /* 5'->3' oligo and its reverse complement */
  const args_for_one_oligo_or_primer *oligo_args;
  int overhang_len;

  if (OT_INTL == oligo_type) {
    oligo_args = &pa->intl_args;
  } else {
    oligo_args = &pa->primer_args;
  }

  if (p3_ol_has_any_problem(oligo) || oligo->must_use) {
    return;
  }

  /* Build the sequences the same way as characterize_pair() does. */
  if (OT_LEFT == oligo_type) {
    if (NULL != sa->overhang_left) {
      overhang_len = strlen(sa->overhang_left);
      strcpy(full_site_seq, sa->overhang_left);
      _pr_shift_substr(sa->trimmed_seq, oligo->start, oligo->length, overhang_len, full_site_seq);
    } else {
      _pr_substr(sa->trimmed_seq, oligo->start, oligo->length, full_site_seq);
    }
    p3_reverse_complement(full_site_seq, full_site_seq_revcomp);
    full_seq = full_site_seq;
    full_seq_revcomp = full_site_seq_revcomp;
  } else if (OT_RIGHT == oligo_type) {
    _pr_substr(sa->trimmed_seq, oligo->start - oligo->length + 1, oligo->length, full_site_seq);
    if (NULL != sa->overhang_right) {
      overhang_len = strlen(sa->overhang_right);
      _pr_shift_substr(sa->overhang_right_revcomp, 0, overhang_len, oligo->length, full_site_seq);
    }
    p3_reverse_complement(full_site_seq, full_site_seq_revcomp);
    full_seq = full_site_seq_revcomp;
    full_seq_revcomp = full_site_seq;
  } else {
    _pr_substr(sa->trimmed_seq, oligo->start, oligo->length, full_site_seq);
    p3_reverse_complement(full_site_seq, full_site_seq_revcomp);
    /* PRIMER_INTERNAL_REV_COMP_G_RICH prints the reverse complement */
    if (oligo->is_revcomp) {
      full_seq = full_site_seq_revcomp;
      full_seq_revcomp = full_site_seq;
    } else {
      full_seq = full_site_seq;
      full_seq_revcomp = full_site_seq_revcomp;
    }
  }

  if (pa->thermodynamic_oligo_alignment == 0) {
    if (oligo->self_any == ALIGN_SCORE_UNDEF)
      dpal_oligo_compl(oligo, oligo_args, oligo_stats, dpal_holder, full_seq, full_seq_revcomp);
  } else {
    if (oligo->self_any == ALIGN_SCORE_UNDEF)
      thal_oligo_compl(oligo, oligo_args, oligo_stats, thal_holder, full_seq, full_seq);
    if (!p3_ol_has_any_problem(oligo) && oligo->hairpin_th == ALIGN_SCORE_UNDEF)
      thal_oligo_hairpin(oligo, oligo_args, oligo_stats, thal_holder, full_seq);
  }
}

/* Runs complete_oligo_checks() for all oligos in the three lists */
static void
complete_oligo_stats(p3retval *retval, const p3_global_settings *pa,
                     const seq_args *sa,
                     const dpal_arg_holder *dpal_holder,
                     const thal_arg_holder *thal_holder_primer,
                     const thal_arg_holder *thal_holder_intl)
{
  int i;

  for (i = 0; i < retval->left_list.num_oligos; i++)
    complete_oligo_checks(&retval->left_list.oligos[i], OT_LEFT, &retval->left_list.oligo_stats,
                          pa, sa, dpal_holder, thal_holder_primer);
  for (i = 0; i < retval->right_list.num_oligos; i++)
    complete_oligo_checks(&retval->right_list.oligos[i], OT_RIGHT, &retval->right_list.oligo_stats,
                          pa, sa, dpal_holder, thal_holder_primer);
  for (i = 0; i < retval->intl_list.num_oligos; i++)
    complete_oligo_checks(&retval->intl_list.oligos[i], OT_INTL, &retval->intl_list.oligo_stats,
                          pa, sa, dpal_holder, thal_holder_intl);
}
/* ============================================================ */
/* END complete_oligo_stats()                                   */
/* ============================================================ */

/* For choose_pair_or_triple(): return 1 if product_size lies in a product
   size range before product_size_range_index, otherwise 0 */
static int
is_in_earlier_range(const p3_global_settings *pa, double product_size,
                    int product_size_range_index)
{
  int k;

  for (k = 0; k < product_size_range_index; k++) {
    if (product_size >= pa->product_min_sizes[k] && product_size <= pa->product_max_sizes[k]) {
      return 1;
    }
  }
  return 0;
}

/* ============================================================ */
/* BEGIN choose_pair_or_triple                                  */
/* ============================================================ */

/* Finds up to pa->num_return pairs, or triples with an internal oligo, and
   appends them to best_pairs, the best first within each product size range.
   retval->left_list and retval->right_list must be sorted by penalty, because
   the search stops at the first primer that is too bad. It runs the postponed
   checks, so it can still reject oligos, and sets overlaps for oligos too close
   to a chosen one. The pairs point into the three oligo lists, so do not sort
   or enlarge these afterwards. The counters are in
   retval->best_pairs.pair_stats. */
static void
choose_pair_or_triple(p3retval *retval,
                      const p3_global_settings *pa,
                      const seq_args *sa,
                      const dpal_arg_holder *dpal_holder,
                      const thal_arg_holder *thal_holder_primer,
                      const thal_arg_holder *thal_holder_intl,
                      pair_array_t *best_pairs) {
  int right_index,left_index;  /* Loop index. */
  int intl_index; /* Index of the internal oligo */
  int intl_more_oligos = 1;
  int intl_is_usable;
  double intl_penalty_bound; /* lower bound of the internal oligo part of the
                                pair penalty, see intl_penalty_lower_bound() */
  int first_visit = 1;   /* Flag to indicate whether pair_stats
                            should be updated. */
  primer_pair pair;          /* The current pair which is being evaluated. */
  primer_pair pair_best;     /* The best pair is being "remembered". */
  pair_stats *pair_stats = &retval->best_pairs.pair_stats; /* For statistics */

  int product_size_range_index = 0;
  int trace_search = 0;
  int pair_best_right_index, pair_best_left_index;

  /* The elements of pair_maps for the current right primer and for the one
     of the best pair */
  std::unordered_map<int, primer_pair*> *pair_map, *pair_best_map = NULL;

  std::unordered_map<int, primer_pair*>::iterator map_entry;
  primer_pair *pair_stored, *pair_best_stored = NULL;
  int is_stored = 0;

  /* The smallest distance between the 3' ends of two left primers and of
     two right primers. It is off (-1) on a side whose 3' end the user has
     fixed: every pair has this end, so a distance would allow only one
     pair. */
  int min_left_three_prime_distance = pa->min_left_three_prime_distance;
  int min_right_three_prime_distance = pa->min_right_three_prime_distance;
  if (sa->left_input != NULL
      || sa->force_left_end != PR_NULL_FORCE_POSITION) {
    min_left_three_prime_distance = -1;
  }
  if (sa->right_input != NULL
      || sa->force_right_end != PR_NULL_FORCE_POSITION) {
    min_right_three_prime_distance = -1;
  }

  /* One element more than needed: with an empty list of right primers
     the size would be 0, and calloc() and malloc() may return NULL for
     size 0, which would be taken for out of memory. */
  pair_maps =
    (std::unordered_map<int, primer_pair*>**) 
    calloc (retval->right_list.num_oligos + 1,
            sizeof(std::unordered_map<int, primer_pair*>*));
  if (!pair_maps) longjmp(_jmp_buf, 1);
  
  memset(&pair_best, 0, sizeof(pair_best));
  /* One element more, as for pair_maps */
  left_max_index_seen = (int *) malloc(sizeof(int) * (retval->right_list.num_oligos + 1));
  if (!left_max_index_seen) longjmp(_jmp_buf, 1);
  for (right_index = 0; right_index < retval->right_list.num_oligos; right_index++) left_max_index_seen[right_index] = -1;

  /* Without left or right primers there is no pair. The loop below
     reads left_list.oligos[0], which is not initialized if the list of left
     primers is empty (check_primers with a rejected left primer). */
  if (retval->left_list.num_oligos == 0 || retval->right_list.num_oligos == 0) {
    free_pair_memory(retval->right_list.num_oligos);
    return;
  }

  /* A failed new, or a failed insertion into a hash map, throws
     std::bad_alloc. Leave the try block first and only then jump to the
     out-of-memory exit of choose_primers(); the loop holds no local
     objects with destructors that the jump would skip. The loop is not
     indented for the try block. */
  int out_of_memory = 0;
  try {
  /* Pick pairs till we have enough. */
  while(1) {

    memset(&pair_best, 0, sizeof(pair_best));

    /* pair_best_right_index < 0: no pair found yet in this pass */
    pair_best_right_index = -1;
    pair_best_left_index = -1;
    /* To start put penalty to the maximum */
    pair_best.penalty = DBL_MAX;

    intl_penalty_bound = intl_penalty_lower_bound(retval, pa);

    /* Iterate over the reverse primers. */
    for (right_index = 0; right_index < retval->right_list.num_oligos; right_index++) {

      pair_map = pair_maps[right_index];  
      /* pair_maps[right_index] is NULL if there has never been an assignment
         to it, because pair_maps was allocated by calloc, which sets the
         allocated memory to 0. */

      /* Only use a primer that *might be* legal or that the caller
         has provided and specified as "must use".  Primers are *NOT*
         FULLY ASSESSED until the call to characterize_pair(), in
         order to avoid expensive computations (mostly alignments)
         unless necessary. */
      if (!OK_OR_MUST_USE(&retval->right_list.oligos[right_index])) {
        /* Can free the memory used by the pair_map associated to this
           reverse primer */
        if (pair_map) {
          for (map_entry=pair_map->begin(); map_entry!=pair_map->end(); map_entry++) {
            /* map_entry->second is the second element (i.e. the 'value', as
               opposed to the 'key'). */
            pair_stored = map_entry->second;
            delete pair_stored;
          }
          if (pair_map == pair_best_map) pair_best_map = NULL;
          delete pair_map;
          pair_map = NULL;
          pair_maps[right_index] = NULL;
        }
        continue;
      }

      /* The lists are sorted and no term of calc_pair_penalty() is negative, so
         the part of the two primers is a lower bound of the pair penalty. If it
         is worse than the best pair of this pass, so are all pairs with this
         and the following right primers. */
      if (pa->pr_pair_weights.primer_penalty *
           (retval->right_list.oligos[right_index].penalty + retval->left_list.oligos[0].penalty)
              > pair_best.penalty + PAIR_PENALTY_EPSILON) {
        break;
      }
      /* The same with the smallest possible internal oligo part, in
         the order in which calc_pair_penalty() adds it. Within
         PAIR_PENALTY_EPSILON the position decides, so the pair might
         still win there. */
      if (intl_penalty_bound > 0.0
          && pa->pr_pair_weights.primer_penalty *
             (retval->right_list.oligos[right_index].penalty + retval->left_list.oligos[0].penalty)
             + intl_penalty_bound
             > pair_best.penalty + PAIR_PENALTY_EPSILON) {
        break;
      }

      if (!intl_more_oligos) {
        break;
      }

      if (retval->right_list.oligos[right_index].too_close) {
        /* Count a right primer only once in each product size range, not
           in every pass: after that all its pairs count as seen. */
        if (left_max_index_seen[right_index] < retval->left_list.num_oligos) {
          if (trace_search)
            fprintf(stderr,
                    "i=%d, j=%d, overlaps_oligo_in_better_pair++\n",
                    right_index, left_index);
          pair_stats->too_close++;
          left_max_index_seen[right_index] = retval->left_list.num_oligos;
        }
        /* Can free the memory used by the pair_map associated to this
           reverse primer */
        if (pair_map) {
          for (map_entry=pair_map->begin(); map_entry!=pair_map->end(); map_entry++) {
            /* map_entry->second is the second element (i.e. the 'value', as
               opposed to the 'key'). */
            pair_stored = map_entry->second;
            delete pair_stored;
          }
          if (pair_map == pair_best_map) pair_best_map = NULL;
          delete pair_map;
          pair_map = NULL;
          pair_maps[right_index] = NULL;
        }
        continue;
      }

      /* Loop over forward primers */
      for (left_index=0; left_index<retval->left_list.num_oligos; left_index++) {

        /* We check the reverse oligo again, because we may
           have determined that it is "not ok", even though
           (as a far as we knew), it was ok above. */
        if (!OK_OR_MUST_USE(&retval->right_list.oligos[right_index])) {
          /* Can free the memory used by the pair_map associated to this
             reverse primer */
          if (pair_map) {
            for (map_entry=pair_map->begin(); map_entry!=pair_map->end(); map_entry++) {
              /* map_entry->second is the second element (i.e. the 'value', as
                 opposed to the 'key'). */
              pair_stored = map_entry->second;
              delete pair_stored;
            }
            if (pair_map == pair_best_map) pair_best_map = NULL;
            delete pair_map;
            pair_map = NULL;
            pair_maps[right_index] = NULL;
          }
          break;
        }

        /* Only use a primer that is legal, or that the caller
           has provided and specified as "must use". */
        if (!OK_OR_MUST_USE(&retval->left_list.oligos[left_index])) continue;

        /* The same bound for this left primer and the following ones */
        if (pa->pr_pair_weights.primer_penalty *
            (retval->left_list.oligos[left_index].penalty + retval->right_list.oligos[right_index].penalty) 
            > pair_best.penalty + PAIR_PENALTY_EPSILON) {
          break;
        }
        if (intl_penalty_bound > 0.0
            && pa->pr_pair_weights.primer_penalty *
               (retval->left_list.oligos[left_index].penalty + retval->right_list.oligos[right_index].penalty)
               + intl_penalty_bound
               > pair_best.penalty + PAIR_PENALTY_EPSILON) {
          break;
        }

        if (!intl_more_oligos) {
          break;
        }

        /* Need to have this here because if we break just above, then,
           at a later iteration, we may need to examine the oligo
           pair with reverse oligo at right_index and forward oligo at
           left_index. */
        first_visit = 0;
        if (left_index > left_max_index_seen[right_index]) {
          if (trace_search)
            fprintf(stderr, 
                    "updates ON: i=%d, j=%d, max_j_seen[%d]=%d\n", 
                    right_index, left_index, right_index, left_max_index_seen[right_index]);
          left_max_index_seen[right_index] = left_index;
          if (trace_search)
            fprintf(stderr, "max_j_seen[%d] --> %d\n", right_index, left_max_index_seen[right_index]);
          if (trace_search) fprintf(stderr, "updates on\n");
          first_visit = 1;
        }

        if (retval->left_list.oligos[left_index].too_close) {
          /* The stats will not keep track of the pair correctly
             after the first pass, because an oligo might
             have been legal on one pass but become illegal on
             a subsequent pass. */
          if (first_visit) {
            if (trace_search)
              fprintf(stderr,
                      "i=%d, j=%d, overlaps_oligo_in_better_pair++\n",
                      right_index, left_index);
            pair_stats->too_close++;
          }
          continue;
        }

        /* 1 if the pair is kept although it breaks a limit for pairs: the
           user wants both primers (PRIMER_PICK_ANYWAY=1), or the task is
           check_primers. check_pair_position_and_tm() tests the same; keep
           both in step. */
        int must_use = 0;
        if ((pa->primer_task == check_primers) || 
            ((retval->left_list.oligos[left_index].must_use != 0) &&
             (retval->right_list.oligos[right_index].must_use != 0))) {
          must_use = 1;
        }
        
        /* Determine if overlap with an overlap point is required, and
           if so, whether one of the primers in the pairs overlaps
           that point. */
        if ((sa->num_primer_overlap_junctions > 0)
            && !(retval->right_list.oligos[right_index].spans_junction
                 || retval->left_list.oligos[left_index].spans_junction)
            ) {
          if (first_visit) {
            /* check_pair_position_and_tm() counts a pair that must be used */
            if (!must_use) {
              pair_stats->considered++;
            }
            pair_stats->spans_no_junction++;
          }
          if (!must_use) continue;
        }

        /* Check product size now */
        double product_size 
          = retval->right_list.oligos[right_index].start - retval->left_list.oligos[left_index].start+1;

        if (product_size < pa->product_min_sizes[product_size_range_index] ||
            product_size > pa->product_max_sizes[product_size_range_index]) {
          if (first_visit) {
            /* As above */
            if (!must_use)
              pair_stats->considered++;
            pair_stats->product_size++; 
          }
          if (!must_use) continue;
        }

        /* Check if pair was already computed */
        is_stored = 0;
        if (pair_map) {
          map_entry = pair_map->find(left_index);
          if (map_entry != pair_map->end()) {
            is_stored = 1;

            /* map_entry->second is the second element (i.e. the 'value', as
               opposed to the 'key'). */
            pair_stored = map_entry->second; 
            if (pair_stored && pa->pick_intl_oligo
                && (NULL == pair_stored->intl || pair_stored->intl->too_close)) {
              /* The stored internal oligo was used by a selected triple:
                 choose another one. The other values of the pair do not
                 depend on it. */
              if (choose_intl_oligo(retval, pair_stored->left, pair_stored->right,
                                        &intl_index, &intl_more_oligos, sa, pa,
                                        dpal_holder, thal_holder_intl)!=0) {
                if (first_visit) {
                  pair_stats->considered++;
                  pair_stats->no_intl++;
                }
                delete pair_stored;
                map_entry->second = NULL;
                pair_stored = NULL;
              } else {
                pair_stored->intl = &retval->intl_list.oligos[intl_index];
                pair_stored->penalty = calc_pair_penalty(pa, pair_stored);
              }
            }
            if (pair_stored) { 
              /* The pair was computed, it isn't illegal and it wasn't
                 selected yet */
              if (first_visit) {
                pair_stats->considered++;
                if (trace_search)
                  fprintf(stderr, "ok++\n");
                pair_stats->ok++;
              }
              /* Check if this is a better pair */
              if (pair_best_right_index < 0
                  || compare_pairs(pair_stored, &pair_best) < 0) {
                pair_best = *pair_stored;
                pair_best_right_index = right_index;
                pair_best_left_index = left_index;
                pair_best_map = pair_map;
                pair_best_stored = pair_stored;
              }
              
              /* There cannot be a better pair */
              if (pair_best.penalty == 0) {
                break;
              } 
            } /* else - pair_stored is NULL - it has no internal oligo left or
                 is already selected */
          }
        } else {
          /* Create this hashmap */
          pair_map = new std::unordered_map<int, primer_pair*>;
          pair_maps[right_index] = pair_map;
        }

        if (!is_stored) {
          /* Rejected pairs are not stored, because there can be millions
             of them. A pair without an entry was rejected if it was
             examined before: in this range (first_visit is 0) or in an
             earlier one, which is left only after all its pairs were
             examined. The first range also examines all pairs that must
             be used, whatever their size. */
          if (!first_visit
              || (must_use && product_size_range_index > 0)
              || is_in_earlier_range(pa, product_size,
                                     product_size_range_index)) {
            continue;
          }
          int pick_intl = pa->pick_right_primer && pa->pick_left_primer
            && pa->pick_intl_oligo;
          /* The order saves time: first the checks that cost almost
             nothing, then the internal oligo, for which the whole list
             is searched, and last the expensive alignments. Pairs given
             by the user get the internal oligo last, so that they are
             assessed completely. The first call initializes pair. */
          int pick_intl_first = pick_intl && !must_use;
          int pair_status =
            check_pair_position_and_tm(retval, pa, sa, left_index, right_index, &pair,
                                       first_visit);
          if (pair_status == PAIR_OK && pick_intl_first) {
            if (choose_intl_oligo(retval, pair.left, pair.right,
                                      &intl_index, &intl_more_oligos, sa, pa,
                                      dpal_holder, thal_holder_intl)!=0) {
              if (first_visit) {
                pair_stats->no_intl++;
              }
              continue;
            }
          }
          if (pair_status == PAIR_OK) {
            pair_status =
              characterize_pair(retval, pa, sa, left_index, right_index,
                                product_size_range_index,
                                &pair, dpal_holder,
                                thal_holder_primer,
                                first_visit);
          }
          if (pair_status == PAIR_OK) {

            /* Choose internal oligo if needed */
            if (pick_intl && !pick_intl_first) {
              if (choose_intl_oligo(retval, pair.left, pair.right,
                                        &intl_index, &intl_more_oligos, sa, pa,
                                        dpal_holder, thal_holder_intl)!=0) {

                /* We were UNable to choose an internal oligo. */
                if (first_visit) { 
                  pair_stats->no_intl++;
                }
                continue;
              }
            }
            if (pick_intl) {
              /* We DID choose an internal oligo, and we
                 set pair.intl to point to it. */
              pair.intl = &retval->intl_list.oligos[intl_index];
            }

            if (first_visit) { 
              if (trace_search)
                fprintf(stderr, "ok++\n");
              pair_stats->ok++;
            }

            /* Calculate the pair penalty */
            pair.penalty = calc_pair_penalty(pa, &pair);
 
            /* Save the pair. The entry in the hash map comes first: if
               there is no memory for it, no pair is lost. */
            (*pair_map)[left_index] = NULL;
            pair_stored = new primer_pair;
            *pair_stored = pair;
            (*pair_map)[left_index] = pair_stored;
              
            /* The current pair is the new best pair if it is better than
               the best pair so far. */
            if (pair_best_right_index < 0
                || compare_pairs(&pair, &pair_best) < 0) {
              pair_best = pair;
              pair_best_right_index = right_index;
              pair_best_left_index = left_index;
              pair_best_map = pair_map;
              pair_best_stored = pair_stored;
            }

            /* There cannot be a better pair */
            if (pair_best.penalty == 0) {
              break;
            }
          }
        }
      }  /* inner loop over left_index */

      /* Check if there cannot be a better pair than best found */
      if (pair_best.penalty == 0) {
        break;
      }

    } /* outer loop over right_index */

    if (!intl_more_oligos) {
      /* No internal oligo can be used any more. No pair gets lost: if this
         pass had found one, its internal oligo would still be usable. */
      break;
    }

    if (pair_best_right_index < 0) {
      /* No pair was found. Try another product-size-range,
       if one exists. */

      product_size_range_index++;
      /* Re-set the high-water marks for the indices
         for reverse and forward primers:  */
      for (right_index = 0; right_index < retval->right_list.num_oligos; right_index++) left_max_index_seen[right_index] = -1;

      if (!(product_size_range_index < pa->num_product_size_ranges)) {
        /* We ran out of product-size-ranges. Exit the while loop. */
        break;
      }

    } else {
      /* Store the best pair for output */

      if (trace_search)
        fprintf(stderr, "ADD pair i=%d, j=%d\n", pair_best_right_index, pair_best_left_index);

      if (!pa->pick_intl_oligo || !(sa->num_intl_overlap_junctions > 0)) {
        add_pair(&pair_best, best_pairs);
      } else {
        intl_is_usable = 1;
        for (left_index = 0; left_index < best_pairs->num_pairs; left_index++) {
          if (intl_oligo_too_close(best_pairs->pairs[left_index].intl,
                                                     &pair_best,
                                                     pa->min_intl_three_prime_distance)) {
            intl_is_usable = 0;
          }
        }
        if (intl_is_usable) {
          add_pair(&pair_best, best_pairs);
        } else {
          /* The stored internal oligo is used by a selected triple;
             the next pass chooses another one for this pair */
          pair_best_stored->intl = NULL;
          continue;
        }
      }

      /* Mark the pair as already selected */
      delete pair_best_stored;
      (*pair_best_map)[pair_best_left_index] = NULL;

      /* Update the overlaps flags */
      for (right_index = 0; right_index < retval->right_list.num_oligos; right_index++) {
        if (right_primer_too_close(&retval->right_list.oligos[right_index],
                                                    &pair_best,
                                                    min_right_three_prime_distance)) {
          retval->right_list.oligos[right_index].too_close = 1;
        }
      }
      for (left_index = 0; left_index < retval->left_list.num_oligos; left_index++) {
        if (left_primer_too_close(&retval->left_list.oligos[left_index],
                                                   &pair_best,
                                                   min_left_three_prime_distance)) {
          retval->left_list.oligos[left_index].too_close = 1;
        }
      }
      /* Only exclude oligos if an overlap position is given */
      if ((pa->pick_intl_oligo) && (sa->num_intl_overlap_junctions > 0)) {
        for (left_index = 0; left_index < retval->intl_list.num_oligos; left_index++) {
          if (intl_oligo_too_close(&retval->intl_list.oligos[left_index],
                                                     &pair_best,
                                                     pa->min_intl_three_prime_distance)) {
            retval->intl_list.oligos[left_index].too_close = 1;
          }
        }
      }

      /* If we have enough then stop the while loop */
      if (pa->num_return == best_pairs->num_pairs) {
        break;
      }
    }
  } /* end of while (1) */
  } catch (const std::bad_alloc &) {
    out_of_memory = 1;
  }
  if (out_of_memory) {
    longjmp(_jmp_buf, 1);
  }

  /* Final cleanup of dynamically allocated storage for this
     function. */
  free_pair_memory(retval->right_list.num_oligos);
}
/* ============================================================ */
/* END choose_pair_or_triple                                    */
/* ============================================================ */

/* Lower bound of the internal oligo part of the pair penalty
   (PRIMER_PAIR_WT_IO_PENALTY times the penalty of the internal
   oligo): the smallest penalty of an internal oligo that
   choose_intl_oligo() can still use. Internal oligos only become
   worse or unusable during the pair search, so the value stays a
   lower bound until it is computed again. */
static double
intl_penalty_lower_bound(const p3retval *retval,
                         const p3_global_settings *pa)
{
  const primer_rec *intl;
  double intl_min_penalty = DBL_MAX;
  int k;

  if (!(pa->pick_left_primer && pa->pick_right_primer
        && pa->pick_intl_oligo)
      || pa->pr_pair_weights.intl_penalty <= 0.0) {
    return 0.0;
  }
  for (k = 0; k < retval->intl_list.num_oligos; k++) {
    intl = &retval->intl_list.oligos[k];
    if (intl->too_close) {
      continue;
    }
    if (OK_OR_MUST_USE(intl) && intl->penalty < intl_min_penalty) {
      intl_min_penalty = intl->penalty;
    }
  }
  if (intl_min_penalty == DBL_MAX) {
    return 0.0;
  }
  return pa->pr_pair_weights.intl_penalty * intl_min_penalty;
}

/* ============================================================ */
/* BEGIN choose_intl_oligo */
/* ============================================================ */

/* Finds the internal oligo with the smallest penalty that lies completely
   between the primers left and right. Returns 0 and its index in
   retval->intl_list in *intl_index, or 1 if there is none. *intl_more_oligos
   becomes 0 if no oligo of the list can be used any more, whatever the pair.
   Runs the postponed checks of the oligos it looks at, so it can still reject
   some. */
static int
choose_intl_oligo(p3retval *retval,
                      const primer_rec *left,
                      const primer_rec *right,
                      int *intl_index,
                      int *intl_more_oligos,
                      const seq_args *sa,
                      const p3_global_settings *pa,
                      const dpal_arg_holder *dpal_holder,
                      const thal_arg_holder *thal_holder_intl
                      )
{
  int intl_best_index,k;
  double intl_min_penalty;
  char site_seq[MAX_PRIMER_LENGTH+1], site_seq_revcomp[MAX_PRIMER_LENGTH+1];
  const char *oligo_seq, *oligo_seq_revcomp;
  primer_rec *intl;
  intl_min_penalty = DBL_MAX;  /* a large penalty must not hide every oligo */
  intl_best_index = -1;
  *intl_more_oligos = 0;

  for (k=0; k < retval->intl_list.num_oligos; k++) {
    /* intl is the record for the oligo currently under consideration */
    intl = &retval->intl_list.oligos[k];
    /* Only oligos that may still be usable count. Oligos that have
       not been fully checked yet are OK until a check fails, so the
       search does not stop too early. Oligos too close to one of a
       selected triple are not usable, given ones (must_use) included:
       choose_pair_or_triple() would reject the triple without end. */
    if (intl->too_close) {
      continue;
    }
    if (OK_OR_MUST_USE(intl)) {
      *intl_more_oligos = 1;
    }

    if ((intl->start > (left->start + (left->length-1)))
        && ((intl->start + (intl->length-1))
            < (right->start-right->length+1))
        && (intl->penalty < intl_min_penalty)
        && (OK_OR_MUST_USE(intl))) {

      /* oligo_seq is the printed oligo, oligo_seq_revcomp its reverse
         complement; PRIMER_INTERNAL_REV_COMP_G_RICH may print the reverse
         complement of the template. */
      _pr_substr(sa->trimmed_seq, intl->start, intl->length, site_seq);
      p3_reverse_complement(site_seq, site_seq_revcomp);
      if (intl->is_revcomp) {
        oligo_seq = site_seq_revcomp;
        oligo_seq_revcomp = site_seq;
      } else {
        oligo_seq = site_seq;
        oligo_seq_revcomp = site_seq_revcomp;
      }

      if (intl->self_any == ALIGN_SCORE_UNDEF && pa->thermodynamic_oligo_alignment==0) {
        dpal_oligo_compl(intl, &pa->intl_args, &retval->intl_list.oligo_stats,
                    dpal_holder, oligo_seq, oligo_seq_revcomp);
        if (!OK_OR_MUST_USE(intl)) continue;
      }
       
      if (intl->self_any == ALIGN_SCORE_UNDEF && pa->thermodynamic_oligo_alignment==1) {
        thal_oligo_compl(intl, &pa->intl_args, &retval->intl_list.oligo_stats,
                            thal_holder_intl, oligo_seq, oligo_seq);
        if (!OK_OR_MUST_USE(intl)) continue;
      }
      if(intl->hairpin_th == ALIGN_SCORE_UNDEF && pa->thermodynamic_oligo_alignment==1) {
        thal_oligo_hairpin(intl, &pa->intl_args,
                      &retval->intl_list.oligo_stats, thal_holder_intl,
                      oligo_seq);
        if (!OK_OR_MUST_USE(intl)) continue;
      }
       
      if (intl->repeat_sim.scores == NULL) {
        oligo_repeat_library_mispriming(intl, pa, sa, OT_INTL, &retval->intl_list.oligo_stats,
                                        dpal_holder, &retval->glob_err);
        if (!OK_OR_MUST_USE(intl)) continue;
      }

      intl_min_penalty = intl->penalty;
      intl_best_index=k;

    } /* if ((intl->start.... */

  }  /* for (k=0;..... */

  *intl_index = intl_best_index;
  if(*intl_index < 0) return 1;
  return 0;
}
/* ============================================================ */
/* END choose_intl_oligo */
/* ============================================================ */



/* 
   Translate the values in the oligo_stats struct into a warning string.
   Call this function only if oligo_stats contains the _errors_
   associated with a given primer i.e. that primer was supplied by the
   caller and pick_anyway is set.
*/
int
add_must_use_warnings(pr_append_str *warnings,
                      const char* oligo_name,
                      const oligo_stats *oligo_stats)
{
  /* Called from main(), outside of the setjmp() in choose_primers(),
     so only the _external append functions are used here. */
  const char *separator_text = "/";
  const struct { int num_failed; const char *reason; } reasons[] = {
    { oligo_stats->too_short, "Too short" },
    { oligo_stats->too_long, "Too long" },
    { oligo_stats->num_ns, "Too many Ns" },
    { oligo_stats->overlaps_target, "Overlaps Target" },
    { oligo_stats->excluded, "Overlaps Excluded Region" },
    { oligo_stats->gc_content, "Unacceptable GC content" },
    { oligo_stats->gc_clamp, "No GC clamp" },
    { oligo_stats->high_end_gc, "Too many GCs at 3' end" },
    { oligo_stats->low_tm, "Tm too low" },
    { oligo_stats->high_tm, "Tm too high" },
    { oligo_stats->low_bound, "Fraction bound too low" },
    { oligo_stats->high_bound, "Fraction bound too high" },
    { oligo_stats->self_any, "High self complementarity" },
    { oligo_stats->self_end, "High end self complementarity" },
    { oligo_stats->hairpin_th, "High hairpin stability (thermod. approach)" },
    { oligo_stats->repeat_sim, "High similarity to mispriming or mishyb library" },
    { oligo_stats->poly_x, "Long poly-X" },
    { oligo_stats->seq_quality, "Low sequence quality" },
    { oligo_stats->end_stability, "High 3' stability" },
    { oligo_stats->template_mispriming, "High template mispriming score" },
    { oligo_stats->no_orf, "Would not amplify any ORF" },
    { oligo_stats->not_in_any_left_ok_reg, "Not in any ok left region" },
    { oligo_stats->not_in_any_right_ok_reg, "Not in any ok right region" },
    { oligo_stats->spans_no_junction,
      "Does not overlap a required point" },
    /* edited by T. Koressaar for lowercase masking: */
    { oligo_stats->masked_3_prime, "Masked with lowercase letter" },
    { oligo_stats->must_match_fail, "Failed must_match requirements" }
  };
  pr_append_str joined_reasons;
  size_t i;
  int out_of_memory = 0;

  init_pr_append_str(&joined_reasons);

  for (i = 0; i < sizeof(reasons) / sizeof(reasons[0]); i++) {
    if (reasons[i].num_failed) {
      if (pr_append_w_sep_external(&joined_reasons, separator_text, reasons[i].reason)) {
        free(joined_reasons.data);
        return 1;
      }
    }
  }

  if (joined_reasons.data) {
    out_of_memory = pr_append_new_chunk_external(warnings, oligo_name)
      || pr_append_external(warnings, " is unacceptable: ")
      || pr_append_external(warnings, joined_reasons.data);
    free(joined_reasons.data);
  }
  return out_of_memory;
}

/* The next three functions return 1 if an oligo is too close to the one of
   the same kind in pair_best, so that only one of them can be returned,
   otherwise 0:
     min_three_prime_distance == -1: never too close
     min_three_prime_distance ==  0: too close if both have the same start and
                                     length
     min_three_prime_distance  >  0: too close if their 3' ends are less than
                                     min_three_prime_distance apart
   For an internal oligo the rightmost base counts as the 3' end, also if it
   is printed as its reverse complement. */
static int
right_primer_too_close(const primer_rec *right,
                                        const primer_pair *pair_best,
                                        int min_three_prime_distance)
{
  int best_three_prime_pos, three_prime_pos;

  if (min_three_prime_distance == -1)
    return 0;

  best_three_prime_pos = pair_best->right->start - pair_best->right->length + 1;

  three_prime_pos = right->start - right->length + 1;

  if ((abs(best_three_prime_pos - three_prime_pos) < min_three_prime_distance)
      && (min_three_prime_distance != 0)) { return 1; }
  
  if ((pair_best->right->length == right->length)
      && (pair_best->right->start == right->start)
      && (min_three_prime_distance == 0)) {
    return 1;
  }

  return 0;
}

static int
left_primer_too_close(const primer_rec *left,
                                       const primer_pair *pair_best,
                                       int min_three_prime_distance)
{
  int best_three_prime_pos, three_prime_pos;

  if (min_three_prime_distance == -1)
    return 0;

  best_three_prime_pos =  pair_best->left->start + pair_best->left->length - 1;

  three_prime_pos = left->start + left->length -  1;

  if ((abs(best_three_prime_pos - three_prime_pos) < min_three_prime_distance)
      && (min_three_prime_distance != 0)) { return 1; }
  
  if ((pair_best->left->length == left->length)
      && (pair_best->left->start == left->start)
      && (min_three_prime_distance == 0)) {
    return 1;
  }

  return 0;
}

static int
intl_oligo_too_close(const primer_rec *intl,
                                       const primer_pair *pair_best,
                                       int min_three_prime_distance)
{
  int best_intl_last, intl_last;

  if (min_three_prime_distance == -1)
    return 0;

  best_intl_last =  pair_best->intl->start + pair_best->intl->length - 1;

  intl_last = intl->start + intl->length -  1;

  if ((abs(best_intl_last - intl_last) < min_three_prime_distance)
      && (min_three_prime_distance != 0)) { return 1; }

  if ((pair_best->intl->length == intl->length)
      && (pair_best->intl->start == intl->start)
      && (min_three_prime_distance == 0)) {
    return 1;
  }

  return 0;
}

/* Add 'pair' to 'best_pairs'; always appends. */
static void
add_pair(const primer_pair *pair,
         pair_array_t *best_pairs)
{
  /* If array is not initialised, start with room for INITIAL_NUM_RETURN
     pairs */
  if (0 == best_pairs->storage_size) {
    best_pairs->storage_size = INITIAL_NUM_RETURN;
    best_pairs->pairs
      = (primer_pair *)
      pr_safe_malloc(best_pairs->storage_size * sizeof(*best_pairs->pairs));
  } else {
    if (best_pairs->storage_size == best_pairs->num_pairs) {
      /* We need more space, so realloc double the space*/
      best_pairs->storage_size *= 2;
      best_pairs->pairs
        = (primer_pair *)
        pr_safe_realloc(best_pairs->pairs,
                        best_pairs->storage_size * sizeof(*best_pairs->pairs));
    }
  }
  /* Copy the pair into the storage place */
  best_pairs->pairs[best_pairs->num_pairs] = *pair;
  best_pairs->num_pairs++;
}

/*
 * Make lists of acceptable left and right primers.  After return, the
 * lists are stored in retval->left_list.oligos and retval->right_list.oligos
 * and the corresponding list sizes are stored in retval->left_list.num_oligos
 * and retval->right_list.num_oligos.  If primer pairs are picked, return 1 if
 * one of lists is empty or if leftmost left primer and rightmost right primer
 * do not provide sufficient product size.
 */
static int
make_primer_lists(p3retval *retval,
                            const p3_global_settings *pa,
                            const seq_args *sa,
                            const dpal_arg_holder *dpal_holder,
                            const thal_arg_holder *thal_holder_primer)
{
  int leftmost_start, rightmost_start;
  int range_span, range_start;
  int i,incl_length, /*k,*/ product_min_size;
  int target_min_last, target_max_first, left_end_max, right_end_min;
  pair_stats *pair_stats = &retval->best_pairs.pair_stats; /* To store the statistics for pairs */

  /* Var to save the very left and very right primer */
  leftmost_start = rightmost_start = 0;

  /* Set product_min_size to the very smallest
     allowable product size. */
  product_min_size = INT_MAX;
  for (i=0; i < pa->num_product_size_ranges; i++)
    if(pa->product_min_sizes[i] < product_min_size)
      product_min_size = pa->product_min_sizes[i];

  /* Get the length of the sequence */
  incl_length = strlen(sa->trimmed_seq);

  target_max_first = 0; /* Rightmost target start */
  target_min_last = incl_length; /* Leftmost target end */

  /* Iterate over target array */
  for (i=0; i < sa->targets.num_intervals; i++) {

    /* Select the rightmost target start */
    if (sa->targets.intervals[i][0] > target_max_first)
      target_max_first = sa->targets.intervals[i][0];

    /* Select the leftmost target end */
    if (sa->targets.intervals[i][0] + sa->targets.intervals[i][1] - 1 < target_min_last)
      target_min_last = sa->targets.intervals[i][0] + sa->targets.intervals[i][1] - 1;
  }

  /* Without a target, or if primers may overlap it, the target does not
     limit the primers. A target can start at 0, so test the count. */
  if (sa->targets.num_intervals == 0 || !_PR_DEFAULT_POSITION_PENALTIES(pa)) {
    target_max_first = incl_length;
    target_min_last = -1;
  }

  /* Where the 3' ends can lie: left_end_max is the rightmost place for a left
     primer, right_end_min the leftmost place for a right primer. The smallest
     product must fit in, and a pair must include at least one target: the left
     primer ends before the rightmost target start (target_max_first), the right
     primer after the leftmost target end (target_min_last).
     pick_oligos_in_range() does not check left_end_max again; it lies in the
     sequence, because _pr_data_control() rejects a PRIMER_MAX_SIZE above the
     smallest product size. */
  if (retval->output_type == primer_list && pa->pick_left_primer == 1)
    left_end_max = incl_length - 1;
  else if (target_max_first - 1 < incl_length - product_min_size + pa->primer_args.max_size - 1
           && !(pa->pick_anyway && sa->left_input))
    left_end_max=target_max_first - 1;
  else
    left_end_max = incl_length - product_min_size + pa->primer_args.max_size-1;

  if (pa->pick_left_primer) {
    /* We will need a left primer. */
    leftmost_start=incl_length; rightmost_start=0;
    range_span = left_end_max - pa->primer_args.min_size + 1;
    range_start = pa->primer_args.min_size - 1;

    /* Use the primer provided */
     if (sa->left_input) {
      add_given_oligo(sa->left_input, &leftmost_start, &retval->left_list,
                     pa, sa, dpal_holder, thal_holder_primer, retval);
         
    }
    /* Pick primers at one position */
    else if(sa->force_left_start != PR_NULL_FORCE_POSITION ||
                sa->force_left_end != PR_NULL_FORCE_POSITION) {
      pick_primers_by_position(sa->force_left_start, sa->force_left_end,
                               &leftmost_start, &retval->left_list, pa, sa,
                               dpal_holder, thal_holder_primer, retval);
    }
    /* Or pick all good in the given range */
    else {
       pick_oligos_in_range(range_start, range_span, &leftmost_start, &retval->left_list,
                        pa, sa, dpal_holder, thal_holder_primer, retval);
    }

  }  /* if (pa->pick_left_primer) */
   if (retval->output_type == primer_list && pa->pick_right_primer == 1)
    right_end_min = 0;
  else if (target_min_last+1>product_min_size - pa->primer_args.max_size
           && !(pa->pick_anyway && sa->right_input))
    right_end_min = target_min_last+1;
  else
    right_end_min = product_min_size - pa->primer_args.max_size;

  if ( pa->pick_right_primer ) {

    /* We will need a right primer */
    range_span = incl_length-pa->primer_args.min_size - right_end_min + 1;
    range_start = right_end_min;

    /* Use the primer provided */
    if (sa->right_input) {
      add_given_oligo(sa->right_input, &rightmost_start, &retval->right_list,
                     pa, sa, dpal_holder, thal_holder_primer, retval);
    }
    /* Pick primers at one position */
    else if(sa->force_right_start != PR_NULL_FORCE_POSITION ||
                sa->force_right_end != PR_NULL_FORCE_POSITION) {
      pick_primers_by_position(sa->force_right_start, sa->force_right_end,
                               &rightmost_start, &retval->right_list, pa, sa,
                               dpal_holder, thal_holder_primer, retval);
    }
    /* Or pick all good in the given range */
    else {
      pick_oligos_in_range(range_start, range_span, &rightmost_start, &retval->right_list,
                        pa, sa, dpal_holder, thal_holder_primer, retval);
    }
  }

  /*
   * For primer pairs return 1 if either the left primer list or the
   * right primer list is empty or if leftmost left primer and
   * rightmost right primer do not provide sufficient product size.
   * Without pairs the list of internal oligos is still needed.
   */

  if (retval->output_type == primer_pairs
      && ((pa->pick_left_primer && 0 == retval->left_list.num_oligos)
          || (pa->pick_right_primer && 0 == retval->right_list.num_oligos))) {
    return 1;
  } else if (!((sa->right_input)
                && (sa->left_input))
             /* With PRIMER_PICK_ANYWAY=1, primers at forced positions
                form a pair whatever the product size. They are the
                only ones in their list. */
             && !(retval->left_list.num_oligos > 0 && retval->right_list.num_oligos > 0
                  && retval->left_list.oligos[0].must_use
                  && retval->right_list.oligos[0].must_use)
             && pa->pick_left_primer
             && pa->pick_right_primer
             && (rightmost_start - leftmost_start) < (product_min_size - 1)) {
    pair_stats->product_size    = 1;
    pair_stats->considered = 1;
    return 1;
  } else return 0;
} /* make_primer_lists */

/*
 * Make complete list of acceptable internal oligos in retval->intl_list.oligos
 * and place the number of valid elements in retval->intl_list.num_oligos.
 * Return 1 if there are no acceptable internal oligos; otherwise return 0.
 */
static int
make_intl_list(p3retval *retval,
                         const p3_global_settings *pa,
                         const seq_args *sa,
                         const dpal_arg_holder *dpal_holder,
                         const thal_arg_holder *thal_holder_intl)
{
  int list_is_empty;
  int extreme_start = 0;

  /* Use the primer provided */
  if (sa->intl_input) {
          list_is_empty = add_given_oligo(sa->intl_input, &extreme_start, &retval->intl_list,
                               pa, sa, dpal_holder, thal_holder_intl, retval);
  }
  else {
    /* Pick all good in the given range */

    /* Use the settings to select a proper range */
    int range_span = strlen(sa->trimmed_seq) - pa->intl_args.min_size;
    int range_start = pa->intl_args.min_size - 1;
    int extreme_start = 0;

    list_is_empty = pick_oligos_in_range(range_start, range_span, &extreme_start, &retval->intl_list,
                            pa, sa, dpal_holder, thal_holder_intl,
                            retval);
  }
  return list_is_empty;
} /* make_intl_list */

/*
 * For PRIMER_TASK=pick_primer_list: fills retval->left_list, retval->right_list
 * and retval->intl_list with all acceptable oligos, as far as the pick flags
 * ask for them. Always returns 0; an empty list is no error.
 */
static int
make_complete_oligo_lists(p3retval *retval,
                  const p3_global_settings *pa,
                  const seq_args *sa,
                  const dpal_arg_holder *dpal_holder,
                  const thal_arg_holder *thal_holder_primer,
                  const thal_arg_holder *thal_holder_intl)
{
  int extreme_start;
  int range_span, range_start;
  int incl_length;

  /* Get the length of the sequence */
   incl_length = strlen(sa->trimmed_seq);
   if (pa->pick_left_primer) {
    /* We will need a left primer. */
    extreme_start = 0;
    range_span = incl_length - pa->primer_args.min_size;
    range_start = pa->primer_args.min_size - 1;

    /* Pick all good in the given range */
    pick_oligos_in_range(range_start, range_span, &extreme_start, &retval->left_list,
                      pa, sa, dpal_holder, thal_holder_primer, retval);

  }  /* if (pa->pick_left_primer) */
  if ( pa->pick_right_primer ) {
    /* We will need a right primer */
    extreme_start = incl_length;
    range_span = incl_length - pa->primer_args.min_size + 1;
    range_start = 0;

    /* Pick all good in the given range */
    pick_oligos_in_range(range_start, range_span, &extreme_start, &retval->right_list,
                      pa, sa, dpal_holder, thal_holder_primer, retval);
  }

  if ( pa->pick_intl_oligo ) {
    /* We will need an internal oligo */
    range_span = incl_length - pa->intl_args.min_size;
    range_start = pa->intl_args.min_size - 1;
    extreme_start = 0;

    /* Pick all good in the given range */
    pick_oligos_in_range(range_start, range_span, &extreme_start, &retval->intl_list,
                      pa, sa, dpal_holder, thal_holder_intl, retval);
  }

  return 0;
} /* make_complete_oligo_lists */

/*
 * For PRIMER_TASK=check_primers: adds the given primers and the given
 * internal oligo to retval->left_list, retval->right_list and
 * retval->intl_list, once for every place where they bind. One that fails a
 * check is only added with PRIMER_PICK_ANYWAY=1. Always returns 0.
 */
static int
add_oligos_to_check(p3retval *retval,
                     const p3_global_settings *pa,
                     const seq_args *sa,
                     const dpal_arg_holder *dpal_holder,
                     const thal_arg_holder *thal_holder_primer,
                     const thal_arg_holder *thal_holder_intl)
{
  int extreme_start = 0; /* Required when calling add_given_oligo
                            but not used in the current function. */

  if (sa->left_input) {
    add_given_oligo(sa->left_input, &extreme_start, &retval->left_list,
                   pa, sa, dpal_holder, thal_holder_primer, retval);
  }

  if (sa->right_input) {
    add_given_oligo(sa->right_input, &extreme_start, &retval->right_list,
                   pa, sa, dpal_holder, thal_holder_primer, retval);
  }

  if (sa->intl_input) {
    add_given_oligo(sa->intl_input, &extreme_start, &retval->intl_list,
                   pa, sa, dpal_holder, thal_holder_intl, retval);
  }

  return 0;
} /* add_oligos_to_check */

/*
 * For PRIMER_TASK=pick_sequencing_primers: calculates the places along each
 * target where primers are needed and adds the best primer of each place to
 * retval->left_list and retval->right_list. The lists stay in this order and
 * are not sorted by penalty. A place without an acceptable primer gives a
 * warning. Always returns 0.
 */
static int
pick_sequencing_primer_list(p3retval *retval,
                            const p3_global_settings *pa,
                            const seq_args *sa,
                            const dpal_arg_holder *dpal_holder,
                            const thal_arg_holder *thal_holder_primer)
{
  int range_length, range_start, range_last;
  int incl_length;
  int num_steps; /* number of primers we need to pick */
  int target_index; /* counter for the targets */
  int step_index; /* counter to step through the targets */
  int sequenced_len; /* bp sequenced in good quality */
  int extra_len; /* bp sequenced additionally on both sides */

  /* best location for the 3' end of the fwd primer: */
  int left_end;

  /* best location for the 3' end of the rev primer: */
  int right_end;

  /* Give the warnings about moved positions only once */
  int left_warned = 0;
  int right_warned = 0;

  /* Get the length of the sequence */
  incl_length = strlen(sa->trimmed_seq);

  /* For each target needed loop*/
  for (target_index=0; target_index < sa->targets.num_intervals; target_index++) {

    /* Calculate the amount of primers needed */
    num_steps = 1;
    if ((pa->pick_left_primer) && (pa->pick_right_primer)){
      sequenced_len = pa->sequencing.interval;
      while(sequenced_len < sa->targets.intervals[target_index][1]) {
        num_steps++;
        sequenced_len = pa->sequencing.spacing * (num_steps - 1)
          + pa->sequencing.interval;
      }
    } else {
      sequenced_len = pa->sequencing.spacing;
      while(sequenced_len < sa->targets.intervals[target_index][1]) {
        num_steps++;
        sequenced_len = pa->sequencing.spacing * num_steps;
      }
    }
    /* Calculate the overlap on the sides */
    extra_len = (sequenced_len - sa->targets.intervals[target_index][1]) / 2;

    /* Pick primers for each position. Step k reads from
       A = target start - extra_len + spacing * k on. The forward primer ends
       lead bases before A, the reverse primer lead bases after A + interval,
       so that both strands read A to A + interval. If only one strand is
       picked, each read covers spacing bases instead. */
    for ( step_index = 0 ; step_index < num_steps ; step_index++ ) {
      left_end = sa->targets.intervals[target_index][0] - extra_len
        + ( pa->sequencing.spacing * step_index )
        - pa->sequencing.lead;
      if ((pa->pick_left_primer) && (pa->pick_right_primer)) {
        right_end = sa->targets.intervals[target_index][0] - extra_len
          + ( pa->sequencing.spacing * step_index )
          + pa->sequencing.interval
          + pa->sequencing.lead;
      } else {
          right_end = sa->targets.intervals[target_index][0] - extra_len
            + ( pa->sequencing.spacing * (step_index+1))
            + pa->sequencing.lead;        
      }
      /* Check if calculated positions make sense */
      /* left_end cannot be outside included region */
      if (left_end < (pa->primer_args.min_size -1)) {
        left_end = pa->primer_args.min_size - 1;
      }
      if (left_end > (incl_length - pa->primer_args.min_size - 1)) {
        left_end = incl_length - pa->primer_args.min_size - 1;
        /* Happens e.g. with a target at the end of the sequence */
        if (pa->pick_left_primer && !left_warned) {
          left_warned = 1;
          pr_append_new_chunk(&retval->warnings,
                              "Forward sequencing primer position beyond "
                              "end of sequence, moved to the end");
        }
      }
      /* right_end cannot be outside included region */
      if (right_end < (pa->primer_args.min_size - 1)) {
        right_end = pa->primer_args.min_size - 1;
        /* Happens e.g. with a small interval and a target at the start */
        if (pa->pick_right_primer && !right_warned) {
          right_warned = 1;
          pr_append_new_chunk(&retval->warnings,
                              "Reverse sequencing primer position before "
                              "start of sequence, moved to the start");
        }
      }
      if (right_end > (incl_length - pa->primer_args.min_size - 1)) {
        right_end = incl_length - pa->primer_args.min_size - 1;
      }
      /* Now both positions are within the sequence */
      if (pa->pick_left_primer) {
        /* Set the start and length for the regions */
        /* Search the 3' end up to accuracy bases to both sides of the
           position, cut at the ends of the sequence */
        range_start = left_end - pa->sequencing.accuracy;
        if (range_start < 0) {
          range_start = 0;
        }
        range_last = left_end + pa->sequencing.accuracy;
        if (range_last > incl_length - 1) {
          range_last = incl_length - 1;
        }
        range_length = range_last - range_start + 1;
        /* Pick the best one in the given range */
        retval->left_list.oligo_stats.sequencing_location++;
        pick_only_best_primer(range_start, range_length, &retval->left_list,
                              pa, sa, dpal_holder, thal_holder_primer, retval);
      }
      if (pa->pick_right_primer) {
        /* Search the 3' end up to accuracy bases to both sides of the
           position, cut at the ends of the sequence */
        range_start = right_end - pa->sequencing.accuracy;
        if (range_start < 0) {
          range_start = 0;
        }
        range_last = right_end + pa->sequencing.accuracy;
        if (range_last > incl_length - 1) {
          range_last = incl_length - 1;
        }
        range_length = range_last - range_start + 1;
        /* Pick the best one in the given range */
        retval->right_list.oligo_stats.sequencing_location++;
        pick_only_best_primer(range_start, range_length, &retval->right_list,
                              pa, sa, dpal_holder, thal_holder_primer, retval);
      }
    }

  } /* End of Target Loop */

  /* Set ok only now, see pick_oligos_in_range() */
  retval->left_list.oligo_stats.ok = retval->left_list.num_oligos;
  retval->right_list.oligo_stats.ok = retval->right_list.num_oligos;
  /* Add a warning if not all primers will be printed */
  if (retval->left_list.num_oligos > pa->num_return 
                  || retval->right_list.num_oligos > pa->num_return) {
    pr_append_new_chunk( &retval->warnings,
     "Increase PRIMER_NUM_RETURN to obtain all sequencing primers");
  }
    
  return 0;
} /* pick_sequencing_primer_list */

/* Add *oligo to the list, which owns its scores against the library then */
static void
add_oligo_to_list(oligo_array *oligo_list, primer_rec *oligo) {
  /* Allocate some space for primers if needed */
  if (NULL == oligo_list->oligos) {
    oligo_list->storage_size = INITIAL_LIST_LEN;
    oligo_list->oligos
      = (primer_rec *)
      pr_safe_malloc(sizeof(*oligo_list->oligos) * oligo_list->storage_size);
  }
  /* If there is no space on the array, allocate new space */
  if ((oligo_list->num_oligos + 1) >= oligo_list->storage_size) { /* TO DO, is +1 really needed? */
    oligo_list->storage_size += (oligo_list->storage_size >> 1);
    oligo_list->oligos
      = (primer_rec *)
      pr_safe_realloc(oligo_list->oligos,
                      oligo_list->storage_size * sizeof(*oligo_list->oligos));
  }
  oligo_list->oligos[oligo_list->num_oligos] = *oligo;
  oligo_list->num_oligos++;
  oligo->repeat_sim.scores = NULL;
}

/* Return 1 if chunk is already in append_str as a chunk of
   pr_append_new_chunk(). The end is checked, because "1 - 118" is also the
   start of "1 - 1186". */
static int
_has_chunk(const pr_append_str *append_str, const char *chunk)
{
  size_t chunk_len = strlen(chunk);
  const char *found_chunk;

  if (append_str->data == NULL) {
    return 0;
  }
  for (found_chunk = strstr(append_str->data, chunk); found_chunk != NULL; found_chunk = strstr(found_chunk + 1, chunk)) {
    if (found_chunk[chunk_len] == '\0' || found_chunk[chunk_len] == ';') {
      return 1;
    }
  }
  return 0;
}

/* Finds the best oligo whose 3' end lies at range_start to
   range_start + range_length - 1, 0-based in trimmed_seq
   (pick_oligos_in_range() also includes range_start + range_length), and
   appends it to the list. If there is none, it adds a warning. Returns 1 if the
   list is empty, otherwise 0. */
static int
pick_only_best_primer(const int range_start,
                      const int range_length,
                      oligo_array *oligo_list,
                      const p3_global_settings *pa,
                      const seq_args *sa,
                      const dpal_arg_holder *dpal_holder,
                      const thal_arg_holder *thal_holder,
                      p3retval *retval)
{
  /* Variables for the loop */
  int i, j, min_size, max_size;
  int incl_length, any_oligo_found;
  char warning_msg[80];
  const char *warning_start;
  int range_printed_start;

  /* Array to store one primer sequences in */
  char site_seq[MAX_PRIMER_LENGTH+1];

  /* Struct to store the primer parameters in */
  primer_rec &oligo = retval->checked_oligo;
  primer_rec &best_checked_oligo = retval->best_checked_oligo;
  memset(&oligo, 0, sizeof(primer_rec));
  memset(&best_checked_oligo, 0, sizeof(primer_rec));
  best_checked_oligo.penalty = DBL_MAX;  /* a large penalty must not hide every primer */
  any_oligo_found = 0;

  /* Set incl_length to the length of the included region */
  incl_length = strlen(sa->trimmed_seq);

  /* Conditions for primer length */
  if (oligo_list->oligo_type == OT_INTL) {
    min_size=pa->intl_args.min_size;
    max_size=pa->intl_args.max_size;
  }
  else {
    min_size=pa->primer_args.min_size;
    max_size=pa->primer_args.max_size;
  }

  /* Loop over locations in the sequence */
  for(i = range_start + range_length - 1; i >= range_start; i--) {
    site_seq[0] = '\0';

    /* Loop over possible primer lengths, from min to max */
    for (j = min_size; j <= max_size; j++) {
      /* Set the length of the primer */
      oligo.length = j;

      /* Set repeat_sim to NULL as indicator that the repeat_sim
         struct is not initialized. */
      oligo.repeat_sim.scores = NULL;

      /* Figure out positions for left primers and internal oligos */
      if (oligo_list->oligo_type != OT_RIGHT) {
        /* Skip the primer if it is bigger than the sequence left */
        if(i-j < -1) continue;

        /* Set the start of the primer */
        oligo.start = i - j + 1;
        oligo.is_revcomp = 0;

        /* Put the real primer sequence in site_seq */
        _pr_substr(sa->trimmed_seq, oligo.start, j, site_seq);
      } else {
        /* Figure out positions for reverse primers */
        /* Skip the primer if it is bigger than the sequence left */
        if(i+j > incl_length) continue;

        /* Set the start of the primer */
        oligo.start = i+j-1;
        oligo.is_revcomp = 1;

        /* The template strand; the primer is its reverse complement */
        _pr_substr(sa->trimmed_seq,  i, j, site_seq);

      }

      /* Do not force primer3 to use this oligo */
      oligo.must_use = 0;

      oligo.too_close = 0;

      /* Add it to the considered statistics */
      oligo_list->oligo_stats.considered++;
      /* Calculate all the primer parameters */
      calc_and_check_oligo_features(pa, &oligo, oligo_list->oligo_type, dpal_holder, thal_holder,
                                    sa, &oligo_list->oligo_stats, retval, site_seq);

      /* If primer has to be used or is OK */
      if (OK_OR_MUST_USE(&oligo)) {
        /* Calculate the penalty */
        oligo.penalty = calc_oligo_penalty(pa, &oligo, oligo_list->oligo_type);
        /* Keep the primer if it is the best one so far */
        if (oligo.penalty < best_checked_oligo.penalty) {
          /* Free memory used by previous best primer. */
          free_oligo_repeat_sim_scores(&best_checked_oligo);
          best_checked_oligo = oligo;
          oligo.repeat_sim.scores = NULL;
          any_oligo_found = 1;
        } else {
          /* Free memory used by this primer. */
          free_oligo_repeat_sim_scores(&oligo);
        }
      }
      else {
        /* Free memory used by this primer. */
        free_oligo_repeat_sim_scores(&oligo);
        if (any_5_prime_ol_extension_has_problem(&oligo, pa, sa, oligo_list->oligo_type)) {
          /* Break from the inner for loop, because there is no
             legal longer oligo with the same 3' sequence. */
          break;
        }
      }
    } /* j: Loop over possible primer length from min to max */
  } /* i: Loop over the sequence */

  if (any_oligo_found == 1) {
    /* Add the best to the array */
    add_oligo_to_list(oligo_list, &best_checked_oligo);
    /* The caller sets the final value, see pick_oligos_in_range() */
    oligo_list->oligo_stats.ok = oligo_list->oligo_stats.ok + 1;
  } else {
    if (oligo_list->oligo_type == OT_RIGHT) {
      warning_start = "No right primer found in range";
    } else {
      warning_start = "No left primer found in range";
    }
    /* No incl_start: pick_sequencing_primers, the only task that comes here,
       does not allow an included region */
    range_printed_start = range_start + p3_get_first_base_index(pa, sa);
    snprintf(warning_msg, sizeof(warning_msg), "%s %d - %d", warning_start,
             range_printed_start, range_printed_start + range_length - 1);
    /* Positions moved to the same end of the sequence have the same range */
    if (!_has_chunk(&retval->warnings, warning_msg)) {
      pr_append_new_chunk(&retval->warnings, warning_msg);
    }
  }
  if (oligo_list->num_oligos == 0) return 1;
  else return 0;
} /* pick_only_best_primer */

/* Appends to the list all oligos of an allowed length that pass the checks
   and whose 3' base (internal oligo: rightmost base) lies at range_start to
   range_start + range_span, both included, 0-based in trimmed_seq.
   *extreme_start, set by the caller, is moved to the leftmost start of a left
   primer or to the rightmost start of a right primer. Returns 1 if the list is
   empty, otherwise 0. */
static int
pick_oligos_in_range(const int range_start, const int range_span, int *extreme_start,
                  oligo_array *oligo_list, const p3_global_settings *pa,
                  const seq_args *sa,
                  const dpal_arg_holder *dpal_holder,
                  const thal_arg_holder *thal_holder,
                  p3retval *retval)
{
  /* Variables for the loop */
  int i, j;
  int min_size, max_size;
  int product_min_size, incl_length;
  char five_prime_base;

  /* Array to store one primer sequences in */
  char site_seq[MAX_PRIMER_LENGTH+1];

  /* Struct to store the primer parameters in */
  primer_rec &oligo = retval->checked_oligo;
  memset(&oligo, 0, sizeof(primer_rec));

  /* Set product_min_size to the very smallest
     allowable product size. */
  product_min_size = INT_MAX;
  for (i=0; i < pa->num_product_size_ranges; i++)
    if(pa->product_min_sizes[i] < product_min_size)
      product_min_size = pa->product_min_sizes[i];

  /* Set incl_length to the length of the included region */
  incl_length = strlen(sa->trimmed_seq);

  if (oligo_list->oligo_type == OT_INTL) {
    min_size=pa->intl_args.min_size; 
    max_size=pa->intl_args.max_size;
  }
  else {
    min_size=pa->primer_args.min_size;
    max_size=pa->primer_args.max_size;
  }

  /* Loop over locations in the sequence */
  for(i = range_start + range_span; i >= range_start; i--) {
    site_seq[0] = '\0';

    /* Loop over possible primer lengths, from min to max */
    for (j = min_size; j <= max_size; j++) {

      /* Set the length of the primer */
      oligo.length = j;

      /* Figure out positions for left primers and internal oligos */
      if (oligo_list->oligo_type != OT_RIGHT) {
        /* Check if the product is of sufficient size */
        if (i-j > incl_length-product_min_size-1 && retval->output_type == primer_pairs
            && oligo_list->oligo_type == OT_LEFT) continue;

        /* Break if the primer is bigger than the sequence left */
        if (i-j < -1) break;

        /* Set the start of the primer */
        oligo.start = i - j + 1;
        oligo.is_revcomp = 0;

        /* Put the real primer sequence in site_seq */
        _pr_substr(sa->trimmed_seq, oligo.start, j, site_seq);
      } else {
        /* Figure out positions for reverse primers */
        /* Check if the product is of sufficient size */
        if (i+j < product_min_size && retval->output_type == primer_pairs) continue;

        /* Break if the primer is bigger than the sequence left*/
        if (i+j > incl_length) break;

        /* Set the start of the primer */
        oligo.start = i+j-1;
        oligo.is_revcomp = 1;

        /* The template strand; the primer is its reverse complement */
        _pr_substr(sa->trimmed_seq,  i, j, site_seq);

      }

      /* Check that no G is 5' on probes and if reverse needed */
      if (oligo_list->oligo_type == OT_INTL) {
        five_prime_base = site_seq[0];
        if (pa->revcomp_intl_g_rich > 0) {
          oligo.is_revcomp = has_more_g_than_c(0, j, site_seq);
          if (oligo.is_revcomp > 0) {
            five_prime_base = site_seq[j-1];
            if (site_seq[j-1] == 'C') {
              five_prime_base = 'G';
            } else {
              five_prime_base = 'A';
            }
          }
        }
        if ((pa->no_intl_5_prime_g > 0) && (five_prime_base == 'G')) {
          continue;
        }
      }

      /* Do not force primer3 to use this oligo */
      oligo.must_use = 0;
 
      oligo.too_close = 0;

      /* Add it to the considered statistics */
      oligo_list->oligo_stats.considered++;
      /* Calculate all the primer parameters */
      calc_and_check_oligo_features(pa, &oligo, oligo_list->oligo_type, dpal_holder, thal_holder,
                                    sa, &oligo_list->oligo_stats, retval, site_seq);
       /* If primer has to be used or is OK */
      if (OK_OR_MUST_USE(&oligo)) {
        /* Calculate the penalty */
        oligo.penalty = calc_oligo_penalty(pa, &oligo, oligo_list->oligo_type);
        /* Save the primer in the array */
        add_oligo_to_list(oligo_list, &oligo);
        /* Update the most extreme primer variable */
        if (( oligo.start < *extreme_start) && (oligo_list->oligo_type != OT_RIGHT))
          *extreme_start = oligo.start;
        /* Update the most extreme primer variable */
        if ((oligo.start > *extreme_start) && (oligo_list->oligo_type == OT_RIGHT))
          *extreme_start = oligo.start;
      } else {
        /* Free memory used by this primer. */
        free_oligo_repeat_sim_scores(&oligo);
        if (any_5_prime_ol_extension_has_problem(&oligo, pa, sa, oligo_list->oligo_type)) {
          /* Break from the inner for loop, because there is no
             legal longer oligo with the same 3' sequence. */
          break;
        }
      }
    } /* j: Loop over possible primer length from min to max */
  } /* i: Loop over the sequence */

  /* Set ok only now: the alignment checks lower it for every oligo that they
     reject, because they can also run later, in the pair search. */
  oligo_list->oligo_stats.ok = oligo_list->num_oligos;

  if (oligo_list->num_oligos == 0) return 1;
  else return 0;
} /* pick_oligos_in_range */

/* Returns 0 if SEQUENCE_FORCE_* or PRIMER_TASK fixes another position
   for this primer, otherwise 1 */
static int
is_at_forced_position(const primer_rec *oligo, oligo_type oligo_type,
                      const seq_args *sa)
{
  int force_start = PR_NULL_FORCE_POSITION;
  int force_end = PR_NULL_FORCE_POSITION;
  int three_prime_pos = oligo->start + oligo->length - 1;

  if (oligo_type == OT_LEFT) {
    force_start = sa->force_left_start;
    force_end = sa->force_left_end;
  } else if (oligo_type == OT_RIGHT) {
    force_start = sa->force_right_start;
    force_end = sa->force_right_end;
    three_prime_pos = oligo->start - oligo->length + 1;
  }
  if (force_start != PR_NULL_FORCE_POSITION && force_start != oligo->start) {
    return 0;
  }
  if (force_end != PR_NULL_FORCE_POSITION && force_end != three_prime_pos) {
    return 0;
  }
  return 1;
}

/* Searches trimmed_seq for a given oligo and adds it to the list once for
   every place where it binds, if it passes the checks there or must be used
   (PRIMER_PICK_ANYWAY=1). given_seq is written from 5' to 3', also for a right
   primer. *extreme_start as in pick_oligos_in_range(). Returns 1 if the list is
   empty, otherwise 0. */
static int
add_given_oligo(const char *given_seq, int *extreme_start, oligo_array *oligo_list,
               const p3_global_settings *pa,
               const seq_args *sa,
               const dpal_arg_holder *dpal_holder,
               const thal_arg_holder *thal_holder,
               p3retval *retval) {
  /* Variables for the loop */
  int i, length;
  int incl_length;
  int is_revcomp;
  int binds_elsewhere = 0; /* 1 if not only at the forced position */

  /* Array to store one primer sequences in */
  char site_seq[MAX_PRIMER_LENGTH+1] , given_site_seq[MAX_PRIMER_LENGTH+1];

  /* Struct to store the primer parameters in */
  primer_rec &oligo = retval->checked_oligo;
  memset(&oligo, 0, sizeof(primer_rec));

  /* Copy *given_seq into given_site_seq */
  given_site_seq[0] = '\0';
  if (oligo_list->oligo_type != OT_RIGHT) {
    strncat(given_site_seq, given_seq, MAX_PRIMER_LENGTH);
  } else {
    p3_reverse_complement(given_seq, given_site_seq);
  }

  /* With PRIMER_INTERNAL_REV_COMP_G_RICH an internal oligo may be given
     as the reverse complement of the template, as Primer3 prints it.
     It is then printed reversed again, so the output shows the oligo
     as it was given. */
  is_revcomp = 0;
  if (oligo_list->oligo_type == OT_INTL && pa->revcomp_intl_g_rich > 0
      && !oligo_in_sequence(sa->trimmed_seq, given_site_seq)) {
    p3_reverse_complement(given_seq, given_site_seq);
    is_revcomp = 1;
  }
  /* Unrecognized bases count as N, as in trimmed_seq */
  dna_to_upper(given_site_seq, 0);

  incl_length = strlen(sa->trimmed_seq);

  /* This time we already know the size of the primer */
  length = strlen(given_seq);

  /* Loop over the whole sequence */
  for(i = strlen(sa->trimmed_seq); i >= 0; i--) {
    site_seq[0] = '\0';

    /* Set the length of the primer */
    oligo.length = length;

    /* Figure out positions for forward primers */
    if (oligo_list->oligo_type != OT_RIGHT) {
      /* Skip the primer if it is bigger than the sequence left */
      if(i-length < -1) continue;

      /* Set the start of the primer */
      oligo.start = i - length +1;
      oligo.is_revcomp = is_revcomp;

      /* Put the real primer sequence in site_seq */
      _pr_substr(sa->trimmed_seq, oligo.start, length, site_seq);
    }
    /* Figure out positions for reverse primers */
    else {
      /* Skip the primer if it is bigger than the sequence left */
      if(i+length>incl_length) continue;

      /* Set the start of the primer */
      oligo.start=i+length-1;
      oligo.is_revcomp = 1;

      /* The template strand; the primer is its reverse complement */
      _pr_substr(sa->trimmed_seq,  i, length, site_seq);
    }

    /* Compare the primer with the sequence */
    if (strcmp_nocase(given_site_seq, site_seq))
      continue;

    /* With PRIMER_PICK_ANYWAY=1 use this oligo even if it fails a check */
    oligo.must_use = (1 && pa->pick_anyway);

    oligo.too_close = 0;

    /* Add it to the considered statistics */
    oligo_list->oligo_stats.considered++;

    /* Calculate all the primer parameters */
    calc_and_check_oligo_features(pa, &oligo, oligo_list->oligo_type, dpal_holder, thal_holder,
                                  sa, &oligo_list->oligo_stats, retval, site_seq);

    /* If primer has to be used or is OK */
    if (OK_OR_MUST_USE(&oligo)) {
      /* Calculate the penalty */
      oligo.penalty = calc_oligo_penalty(pa, &oligo, oligo_list->oligo_type);
      /* Save the primer in the array */
      add_oligo_to_list(oligo_list, &oligo);
      if (!is_at_forced_position(&oligo, oligo_list->oligo_type, sa)) {
        binds_elsewhere = 1;
      }
      /* Update the most extreme primer variable */
      if ((oligo.start < *extreme_start) && (oligo_list->oligo_type != OT_RIGHT))
        *extreme_start = oligo.start;
      /* Update the most extreme primer variable */
      if ((oligo.start > *extreme_start) && (oligo_list->oligo_type == OT_RIGHT))
        *extreme_start = oligo.start;
    } else {
      /* Free memory used by this primer. */
      free_oligo_repeat_sim_scores(&oligo);
    }
  } /* i: Loop over the sequence */

  /* Set ok only now, see pick_oligos_in_range() */
  oligo_list->oligo_stats.ok = oligo_list->num_oligos;

  if (oligo_list->num_oligos == 0) return 1;
  else {
    if (oligo_list->num_oligos > 1) {
      pr_append_new_chunk(&retval->warnings, 
                          "More than one position in template for input oligo ");
      pr_append(&retval->warnings, given_seq);
    }
    if (binds_elsewhere && oligo_list->oligo_type == OT_LEFT) {
      pr_append_new_chunk(&retval->warnings,
                          "Forced position of the left primer has no effect: SEQUENCE_PRIMER binds elsewhere");
    } else if (binds_elsewhere) {
      pr_append_new_chunk(&retval->warnings,
                          "Forced position of the right primer has no effect: SEQUENCE_PRIMER_REVCOMP binds elsewhere");
    }
    return 0; /* Success */
  }
}

/* Adds the oligo with the 5' end at five_prime_pos and the given length to the
   list, if it passes the checks or must be used (PRIMER_PICK_ANYWAY=1).
   five_prime_pos is 0-based in trimmed_seq, for a right primer it is the
   rightmost base. *extreme_start as in pick_oligos_in_range(). Returns 0 if the
   oligo was added, otherwise 1, also if it does not fit into the sequence. */
static int
add_oligo_at_position(int five_prime_pos, int length, int *extreme_start, oligo_array *oligo_list,
                           const p3_global_settings *pa,
                           const seq_args *sa,
                           const dpal_arg_holder *dpal_holder,
                           const thal_arg_holder *thal_holder,
                           p3retval *retval) {
  /* Variables for the loop */
  int first;
  int incl_length, none_added;

  /* Array to store one primer sequences in */
  char site_seq[MAX_PRIMER_LENGTH+1];

  /* Struct to store the primer parameters in */
  primer_rec &oligo = retval->checked_oligo;
  memset(&oligo, 0, sizeof(primer_rec));

  /* Return 1 for no primer found */
  none_added = 1;

  incl_length = strlen(sa->trimmed_seq);

  /* Just to be sure */
  if (length < 1 || length > MAX_PRIMER_LENGTH) {
    return 1;
  }
  if (oligo_list->oligo_type == OT_LEFT && sa->overhang_left
      && length + strlen(sa->overhang_left) > THAL_MAX_ALIGN) {
    return 1;
  }
  if (oligo_list->oligo_type == OT_RIGHT && sa->overhang_right
      && length + strlen(sa->overhang_right) > THAL_MAX_ALIGN) {
    return 1;
  }
  if (five_prime_pos < 0) {
    return 1;
  }
  if (five_prime_pos >= incl_length) {
    return 1;
  }
  if (oligo_list->oligo_type != OT_RIGHT) {
    if ((five_prime_pos + length) > incl_length) {
      return 1;
    }
  } else {
    if ((five_prime_pos - length + 1) < 0) {
      return 1;
    }
  }

  site_seq[0] = '\0';

  /* Set the length of the primer */
  oligo.length = length;

  /* Figure out positions for forward primers */
  if (oligo_list->oligo_type != OT_RIGHT) {
    /* Set the start of the primer */
    oligo.start = five_prime_pos;
    oligo.is_revcomp = 0;

    /* Put the real primer sequence in site_seq */
    _pr_substr(sa->trimmed_seq, oligo.start, length, site_seq);
  }
  /* Figure out positions for reverse primers */
  else {
    first = five_prime_pos - length + 1;
    /* Set the start of the primer */
    oligo.start = five_prime_pos;
    oligo.is_revcomp = 1;

    /* The template strand; the primer is its reverse complement */
    _pr_substr(sa->trimmed_seq, first, length, site_seq);
  }

  /* With PRIMER_PICK_ANYWAY=1 use this oligo even if it fails a check */
  oligo.must_use = (1 && pa->pick_anyway);

  oligo.too_close = 0;

  /* Add it to the considered statistics */
  oligo_list->oligo_stats.considered++;

  /* Calculate all the primer parameters */
  calc_and_check_oligo_features(pa, &oligo, oligo_list->oligo_type, dpal_holder, thal_holder,
                                sa, &oligo_list->oligo_stats, retval, site_seq);

  /* If primer has to be used or is OK */
  if (OK_OR_MUST_USE(&oligo)) {
    /* Calculate the penalty */
      oligo.penalty = calc_oligo_penalty(pa, &oligo, oligo_list->oligo_type);
      /* Save the primer in the array */
      add_oligo_to_list(oligo_list, &oligo);
      none_added = 0;
      /* Update the most extreme primer variable */
      if (( oligo.start < *extreme_start) &&
          (oligo_list->oligo_type != OT_RIGHT))
        *extreme_start =  oligo.start;
      /* Update the most extreme primer variable */
      if (( oligo.start > *extreme_start) &&
          (oligo_list->oligo_type == OT_RIGHT))
        *extreme_start =  oligo.start;
  } else {
    /* Free memory used by this primer. */
    free_oligo_repeat_sim_scores(&oligo);
  }
  /* Set ok only now, see pick_oligos_in_range() */
  oligo_list->oligo_stats.ok = oligo_list->num_oligos;

  /* return 0 for success */
  return none_added;
}

/* Adds the primers whose 5' end lies at force_start and whose 3' end lies at
   force_end, if they pass the checks. One of the two can be
   PR_NULL_FORCE_POSITION: then all lengths from PRIMER_MIN_SIZE to
   PRIMER_MAX_SIZE are tried. The positions are 0-based in trimmed_seq; for a
   right primer force_start is the larger one. Returns 0 if a primer was added,
   otherwise 1. */
static int
pick_primers_by_position(const int force_start, const int force_end, int *extreme_start,
                         oligo_array *oligo_list, const p3_global_settings *pa,
                         const seq_args *sa,
                         const dpal_arg_holder *dpal_holder,
                         const thal_arg_holder *thal_holder,
                         p3retval *retval)
{
  int none_added, length, tried_length, five_prime_pos;
  none_added = 1;

  if(force_start != PR_NULL_FORCE_POSITION && force_end != PR_NULL_FORCE_POSITION) {
    if (oligo_list->oligo_type != OT_RIGHT) {
      length = force_end - force_start + 1;
    } else {
      length = force_start - force_end + 1;
    }

    none_added = add_oligo_at_position(force_start, length, extreme_start, oligo_list,
                                              pa, sa, dpal_holder, thal_holder, retval);
    return none_added;
  } else if (force_start != PR_NULL_FORCE_POSITION) {
    /* Loop over possible primer lengths, from min to max */
    none_added = 1;
    for (tried_length = pa->primer_args.min_size; tried_length <= pa->primer_args.max_size; tried_length++) {
      if (add_oligo_at_position(force_start, tried_length, extreme_start, oligo_list, pa, sa,
                                     dpal_holder, thal_holder,
                                     retval) == 0) {
        none_added = 0;
      }
    }
    return none_added;
  } else if (force_end != PR_NULL_FORCE_POSITION) {
    /* Loop over possible primer lengths, from min to max */
    none_added = 1;
    for (tried_length = pa->primer_args.min_size; tried_length <= pa->primer_args.max_size; tried_length++) {
      if (oligo_list->oligo_type != OT_RIGHT) {
        five_prime_pos = force_end - tried_length + 1;
      } else {
        five_prime_pos = force_end + tried_length - 1;
      }
      if (add_oligo_at_position(five_prime_pos, tried_length, extreme_start, oligo_list, pa, sa,
                                     dpal_holder, thal_holder,
                                     retval) == 0) {
        none_added = 0;
      }
    }
    return none_added;
  } else {
    /* Actually this should never happen */
    pr_append_new_chunk(&retval->warnings,
           "Calculation error in forced primer position calculation");
    return 1;
  }
}

/* With SEQUENCE_START_CODON_POSITION: position penalty per base between the
   5' end of the left primer and the start codon, and between the 5' end of
   the right primer and the last base of the stop codon. OUTSIDE: the product
   reaches beyond the codon; INSIDE: it lacks a part of the reading frame. */
#define OUTSIDE_START_WT  20.0
#define INSIDE_START_WT   30.0
#define INSIDE_STOP_WT   100.0
#define OUTSIDE_STOP_WT    0.5

/* Calculates the properties of one oligo and compares each with its limit,
   cheap checks first. The caller sets start, length, is_revcomp and must_use of
   the oligo. site_seq is the piece of trimmed_seq that it covers, so
   for a right primer the reverse complement of the primer.

   A violated limit sets a bit in problems, raises a counter in oligo_stats and
   ends the function: the values that come later are not valid then, and the
   order of the checks decides what the statistics show. The function only goes
   on after template mispriming and, with must_use (PRIMER_PICK_ANYWAY=1), after
   every violation.

   Alignments run here only if every oligo needs their value: if lists are
   returned or written, with must_use or if calc_oligo_penalty() has a weight
   for it. Otherwise the value stays ALIGN_SCORE_UNDEF (repeat_sim.scores:
   NULL), and the pair search does the check. The caller frees repeat_sim.scores
   if it does not keep the oligo. */
static void
calc_and_check_oligo_features(const p3_global_settings *pa,
                              primer_rec *oligo,
                              oligo_type oligo_type,
                              const dpal_arg_holder *dpal_holder,
                              const thal_arg_holder *thal_holder,
                              const seq_args *sa,
                              oligo_stats *oligo_stats,
                              p3retval *retval,

                              /* This is 5'->3' on the template sequence: */
                              const char *site_seq
                              )
{
  int i, first, last, junction_index, num_end_gc, overhang_len;
  tm_ret tm_res;   /* structure with Tm and bound (primer fraction) */
  int three_prime_pos; /* position of 3' base of oligo */
  int must_use = oligo->must_use;
  int need_all_vals 
    = (must_use || pa->file_flag || retval->output_type == primer_list);
  const thal_args *thal_args_template 
    = thal_use_end_for_template_mispriming 
    ? thal_holder->end1
    : thal_holder->any;

  char site_seq_revcomp[MAX_PRIMER_LENGTH+1];
  const char *oligo_seq;
  const char *oligo_seq_revcomp;
  char full_seq_buffer[THAL_MAX_ALIGN+1];
  char full_seq_revcomp_buffer[THAL_MAX_ALIGN+1];
  const char *full_seq;
  const char *full_seq_revcomp;

  const args_for_one_oligo_or_primer *oligo_args;
  kmer_pair kmer_pair = {0};

  /* Initialize slots in oligo */
  initialize_op(oligo);
  oligo->too_close = 0;

  /* Set repeat_sim to NULL as indicator that the repeat_sim
     struct is not initialized. */
  oligo->repeat_sim.scores = NULL;

  /* Set all struct to NULL, will be calculated later */
  oligo->self_any_struct = NULL;
  oligo->self_end_struct = NULL;
  oligo->hairpin_struct = NULL;
  oligo->template_mispriming_own_struct = NULL;
  oligo->template_mispriming_other_struct = NULL;

  oligo->gc_content = oligo->num_ns = 0;
  oligo->spans_junction = 0;
  oligo->template_mispriming_own = oligo->template_mispriming_other = ALIGN_SCORE_UNDEF;
  oligo->template_mispriming_ok = 0;
   
  PROGRAM_CHECK(OT_LEFT == oligo_type || OT_RIGHT == oligo_type || OT_INTL == oligo_type);
   
  p3_reverse_complement(site_seq, site_seq_revcomp);
  /* Check the sequence that is printed: right primers and internal
     oligos reversed by PRIMER_INTERNAL_REV_COMP_G_RICH are the reverse
     complement of the template. */
  if (OT_RIGHT == oligo_type || (OT_INTL == oligo_type && oligo->is_revcomp)) {
    oligo_seq = site_seq_revcomp;
    oligo_seq_revcomp = site_seq;
  } else {
    oligo_seq = site_seq;
    oligo_seq_revcomp = site_seq_revcomp;
  }

  if (OT_INTL == oligo_type) {
    oligo_args = &pa->intl_args;
  } else {
    oligo_args = &pa->primer_args;
  }

  /* Set first and last, and sanity check */
  if (OT_LEFT == oligo_type || OT_INTL == oligo_type) {
    first = oligo->start;
    three_prime_pos = last = first+oligo->length-1;
  }  else {
    three_prime_pos = first = oligo->start-oligo->length+1;
    last = oligo->start;
  }
  /* The 3' end of a reversed internal oligo is its leftmost base */
  if (OT_INTL == oligo_type && oligo->is_revcomp) {
    three_prime_pos = first;
  }
  PROGRAM_CHECK(last >= 0);
  PROGRAM_CHECK(last < TRIMMED_SEQ_LEN(sa));

  /* oligo->start and start_codon_pos are relative to the included region,
     the stop codon positions are positions in the full sequence. */
  if ((oligo_type == OT_LEFT) && !PR_START_CODON_POS_IS_NULL(sa)
      /* Make sure the primer would amplify at least part of
         the ORF. */
      && (0 != (oligo->start - sa->start_codon_pos) % 3
          || oligo->start + sa->incl_start <= retval->upstream_stop_codon_pos
          || (retval->stop_codon_pos != -1
              && oligo->start + sa->incl_start >= retval->stop_codon_pos))) {
    oligo_stats->no_orf++;
    op_set_does_not_amplify_orf(oligo);
    if (!must_use) {
      return;
    }
  }

  /* edited by T. Koressaar and M. Lepamets for lowercase masking */
  /* Template masking marks masked bases by lowercase, so it uses the
     lowercase check without changing the user setting. It masks only
     for the primers: internal oligos are checked only with
     PRIMER_LOWERCASE_MASKING=1 */
  if (pa->lowercase_masking == 1
      || (pa->mask_template == 1 && oligo_type != OT_INTL)) {
    char *masked_seq = sa->trimmed_orig_seq;
    if (pa->mask_template == 1) {
       if (oligo_type == OT_LEFT) masked_seq = sa->trimmed_masked_seq_left;
       else if (oligo_type == OT_RIGHT) masked_seq = sa->trimmed_masked_seq_right;
    }                          
    if (is_lowercase_masked(three_prime_pos,
                            masked_seq,
                            oligo, oligo_stats)) {
      if (!must_use) return;
    }
  }
  /* end T. Koressaar's changes */

  /* edited by A. Untergasser for forcing sequence use */
  if ((oligo_args->must_match_five_prime != NULL) ||
      (oligo_args->must_match_three_prime != NULL)) {
    if (fails_must_match(pa, oligo, oligo_stats, oligo_seq,
                          oligo_args->must_match_three_prime,
                          oligo_args->must_match_five_prime)) {
      op_set_must_match_fail(oligo);
      if (!must_use) {
        return;
      }
    }
  }
  /* end A. Untergasser's changes */

  gc_and_n_content(first, last-first+1, sa->trimmed_seq, oligo);

  if (oligo->num_ns > oligo_args->max_num_ns) {
    op_set_too_many_ns(oligo);
    oligo_stats->num_ns++;
    if (!must_use) return;
  }

  /* Upstream error checking has ensured that we use non-default position
     penalties only when there is 0 or 1 target. */
  PROGRAM_CHECK(sa->targets.num_intervals <= 1 || _PR_DEFAULT_POSITION_PENALTIES(pa));

  /* Position penalty. Sequencing primers have none, they may lie in the
     target. By default a primer must not touch a target. With
     PRIMER_INSIDE_PENALTY or PRIMER_OUTSIDE_PENALTY the distance to the only
     target counts. An infinite penalty means that the primer overlaps a
     target without permission or lies on its wrong side; both are counted as
     "overlap target". */
  if (pa->primer_task == pick_sequencing_primers) {
    oligo->position_penalty = 0.0;
  } else if (oligo_type != OT_INTL
             && _PR_DEFAULT_POSITION_PENALTIES(pa)
             && oligo_overlaps_interval(first, last-first+1, sa->targets.intervals, sa->targets.num_intervals)) {
    oligo->position_penalty = 0.0;
    note_set_infinite_position_penalty(oligo,1);
    note_set_overlaps_target(oligo,1);
  } else if (oligo_type != OT_INTL && !_PR_DEFAULT_POSITION_PENALTIES(pa)
             && 1 == sa->targets.num_intervals) {
    compute_position_penalty(pa, sa, oligo, oligo_type);
    if (note_get_infinite_position_penalty(oligo)) {
        note_set_overlaps_target(oligo,1);
    }
  } else {
    oligo->position_penalty = 0.0;
    note_set_infinite_position_penalty(oligo,0);
  }

  if (!PR_START_CODON_POS_IS_NULL(sa)) {
    /* The distances below replace an infinite penalty */
    note_set_infinite_position_penalty(oligo,0);
    if (OT_LEFT == oligo_type) {
      if (sa->start_codon_pos > oligo->start)
        oligo->position_penalty
          = (sa->start_codon_pos - oligo->start) * OUTSIDE_START_WT;
      else
        oligo->position_penalty
          = (oligo->start - sa->start_codon_pos) * INSIDE_START_WT;
    } else if (OT_RIGHT == oligo_type) {

      /* stop_codon_pos is a position in the full sequence and points
         to the first base of the stop codon. The penalty is 0 when the
         5' end of the right primer is on the last base of the stop
         codon, so that the product includes the whole stop codon. */
      int stop_codon_last = retval->stop_codon_pos - sa->incl_start + 2;
      if (-1 == retval->stop_codon_pos) {
        oligo->position_penalty = (TRIMMED_SEQ_LEN(sa) - oligo->start - 1) * INSIDE_STOP_WT;
      } else if (stop_codon_last < oligo->start) {
        oligo->position_penalty
          = (oligo->start - stop_codon_last) * OUTSIDE_STOP_WT;
      } else {
        oligo->position_penalty
          = (stop_codon_last - oligo->start) * INSIDE_STOP_WT;
      }
    }
  }

  /* TO DO Simplify logic here */
  if (oligo_type != OT_INTL
      && oligo_overlaps_interval(first, last-first+1, sa->excluded_regs.intervals, sa->excluded_regs.num_intervals))
    note_set_overlaps_excluded_reg(oligo,1);

  if (oligo_type == OT_INTL
      && oligo_overlaps_interval(first, last-first+1, sa->intl_excluded_regs.intervals,
                                              sa->intl_excluded_regs.num_intervals))
    note_set_overlaps_excluded_reg(oligo,1);

  if(oligo_type != OT_INTL && note_get_overlaps_target(oligo)) {
    op_set_overlaps_target(oligo);
    oligo_stats->overlaps_target++;
    if (!must_use) return;
  }

  if(note_get_overlaps_excluded_reg(oligo)){
    op_set_overlaps_excluded_reg(oligo);
    oligo_stats->excluded++;
    if (!must_use) return;
  }

  /* Check if the oligo is included in any ok region */
  if ((oligo_type == OT_LEFT) && (sa->ok_regs.num_intervals > 0) && (!sa->ok_regs.any_left)) {
    int is_in_ok_reg = 0;
    for (i=0; i<sa->ok_regs.num_intervals; i++) {
      if ((first >= sa->ok_regs.left_intervals[i][0]) && 
          (last <= sa->ok_regs.left_intervals[i][0] + sa->ok_regs.left_intervals[i][1] - 1)) {
        is_in_ok_reg = 1;
        break;
      }
    }
    if (!is_in_ok_reg) {
      op_set_not_in_any_ok_reg(oligo);
      oligo_stats->not_in_any_left_ok_reg++;
      if (!must_use) return;
    }
  }
  if ((oligo_type == OT_RIGHT) && (sa->ok_regs.num_intervals > 0) && (!sa->ok_regs.any_right)) {
    int is_in_ok_reg = 0;
    for (i=0; i<sa->ok_regs.num_intervals; i++) {
      if ((first >= sa->ok_regs.right_intervals[i][0]) && 
          (last <= sa->ok_regs.right_intervals[i][0] + sa->ok_regs.right_intervals[i][1] - 1)) {
        is_in_ok_reg = 1;
        break;
      }
    }
    if (!is_in_ok_reg) {
      op_set_not_in_any_ok_reg(oligo);
      oligo_stats->not_in_any_right_ok_reg++;
      if (!must_use) return;
    }
  }

  if (oligo->gc_content < oligo_args->min_gc_content) {
    op_set_low_gc_content(oligo);
    oligo_stats->gc_content++;
    if (!must_use) return;
  } else if (oligo->gc_content > oligo_args->max_gc_content) {
    op_set_high_gc_content(oligo);
    oligo_stats->gc_content++;
    if (!must_use) return;
  }

  if (OT_LEFT == oligo_type || OT_RIGHT == oligo_type) {
    /* gc_clamp is applicable only to primers (as opposed
       to primers and hybridization oligos). */
    for (i = 0; i < pa->gc_clamp; i++) {
      /* We want to look at the 3' end of the oligo being
         assessed, so we look in the 5' end of its reverse-complement */
      if (oligo_seq_revcomp[i] != 'G' && oligo_seq_revcomp[i] != 'C') {
        op_set_no_gc_clamp(oligo);
        oligo_stats->gc_clamp++;
        if (!must_use) return; else break;
      }
    }
  }

  if (pa->max_end_gc < 5 
      && (OT_LEFT == oligo_type || OT_RIGHT == oligo_type)) {
    /* The CGs are only counted in the END of primers (as opposed
       to primers and hybridization oligos). */
    num_end_gc=0;
    for (i = 0; i < 5; i++) {
      /* We want to look at the 3' end of the oligo being
         assessed, so we look in the 5' end of its reverse-complement */
      if (oligo_seq_revcomp[i] == 'G' || oligo_seq_revcomp[i] == 'C') {
        num_end_gc++;
      }
    }
    if (num_end_gc > pa->max_end_gc) {
      op_set_too_many_gc_at_end(oligo);
      oligo_stats->high_end_gc++;
      if (!must_use) return;
    }
  }

  if (!sequence_quality_is_ok(pa, oligo, oligo_type, sa, first, last,
                              oligo_stats, oligo_args)
      && !must_use) return;

  if(_pr_violates_poly_x(oligo_seq, oligo_args->max_poly_x)) {
    op_set_high_poly_x(oligo);
    oligo_stats->poly_x++;
    if (!must_use) return;
  }

  tm_res   /* Oligo/primer melting temperature */
    = seqtm(oligo_seq,
            oligo_args->dna_conc,
            oligo_args->salt_conc,
            oligo_args->divalent_conc,
            oligo_args->dntp_conc,
            oligo_args->dmso_conc,
            oligo_args->dmso_fact,
            oligo_args->formamide_conc,
            MAX_NN_TM_LENGTH,
            pa->tm_method,
            pa->salt_corrections,
            pa->annealing_temp);
  oligo->tm = tm_res.tm;
  oligo->bound = tm_res.bound;

  if (oligo->tm < oligo_args->min_tm) {
    op_set_low_tm(oligo);
    oligo_stats->low_tm++;
    if (!must_use) return;
  }

  if (oligo->tm > oligo_args->max_tm) {
    op_set_high_tm(oligo);
    oligo_stats->high_tm++;
    if (!must_use) return;
  }

  if (pa->annealing_temp > 0.0) {
    if (oligo->bound < oligo_args->min_bound) {
      op_set_low_bound(oligo);
      oligo_stats->low_bound++;
      if (!must_use) return;
    }

    if (oligo->bound > oligo_args->max_bound) {
      op_set_high_bound(oligo);
      oligo_stats->high_bound++;
      if (!must_use) return;
    }
  }

  /* End stability is applicable only to primers
     (not to oligos) */
  if (OT_LEFT == oligo_type || OT_RIGHT == oligo_type) {
    if ((oligo->end_stability = end_oligodg(oligo_seq, 5,
                                        pa->tm_method))
        > pa->max_end_stability) {
      /* Must not be called on a hybridization probe / internal oligo: */
      op_set_high_end_stability(oligo);
      oligo_stats->end_stability++;
      if (!must_use) return;
    }
  }
  /* Only the structures are calculated with the overhang of the user, all
     other checks use the part that binds to the template. characterize_pair()
     and complete_oligo_checks() build the same sequences. */
  full_seq = oligo_seq;
  full_seq_revcomp = oligo_seq_revcomp;
  if (OT_LEFT == oligo_type) {
    if (NULL != sa->overhang_left) {
      overhang_len = strlen(sa->overhang_left);
      strcpy(full_seq_buffer, sa->overhang_left);
      strcpy(full_seq_buffer + overhang_len, oligo_seq);
      p3_reverse_complement(full_seq_buffer, full_seq_revcomp_buffer);
      full_seq = full_seq_buffer;
      full_seq_revcomp = full_seq_revcomp_buffer;
    }
  }
  if (OT_RIGHT == oligo_type) {
    if (NULL != sa->overhang_right) {
      overhang_len = strlen(sa->overhang_right);
      strcpy(full_seq_buffer, sa->overhang_right);
      strcpy(full_seq_buffer + overhang_len, oligo_seq);
      p3_reverse_complement(full_seq_buffer, full_seq_revcomp_buffer);
      full_seq = full_seq_buffer;
      full_seq_revcomp = full_seq_revcomp_buffer;
    }
  }

  if ((must_use
      || pa->file_flag
      || retval->output_type == primer_list
      || oligo_args->weights.self_any
      || oligo_args->weights.self_end)
      && pa->thermodynamic_oligo_alignment==0) {

    dpal_oligo_compl(oligo, oligo_args,
                oligo_stats, dpal_holder,
                full_seq, full_seq_revcomp);

    if ((!(op_has_no_problem_yet(oligo))) && !must_use) {
      return;
    }
  } else {
    /* Thermodynamic approach, for primers and internal oligos */
    if ((must_use
       || pa->file_flag
       || retval->output_type == primer_list
       || oligo_args->weights.self_any_th
       || oligo_args->weights.self_end_th)
       && pa->thermodynamic_oligo_alignment==1) {
      thal_oligo_compl(oligo, oligo_args,
                          oligo_stats, thal_holder,
                          full_seq, full_seq);
      if ((!(op_has_no_problem_yet(oligo))) && !must_use) {
        return;
      }
    } else  {
      oligo->self_any = oligo->self_end  = ALIGN_SCORE_UNDEF;
    }
  }

  if ((need_all_vals
       || oligo_args->weights.hairpin_th)
       && pa->thermodynamic_oligo_alignment==1) {
    thal_oligo_hairpin(oligo, oligo_args,
                  oligo_stats, thal_holder,
                  full_seq);
    if ((!(op_has_no_problem_yet(oligo))) && !must_use) {
      return;
    }
  } else   {
    /* This will get calculated later if necessary, in characterize_pair() or
       choose_intl_oligo(). */
    oligo->hairpin_th = ALIGN_SCORE_UNDEF;
  }
   /* end of thermod. approach */

  if (need_all_vals || oligo_args->weights.repeat_sim) {
    oligo_repeat_library_mispriming(oligo, pa, sa, oligo_type, oligo_stats,
                                    dpal_holder, &retval->glob_err);
  }


  if (!OK_OR_MUST_USE(oligo)) return;

  if (need_all_vals
      || 
      ( /* Do we need template mispriming for the penalty function? */
       (OT_RIGHT == oligo_type || OT_LEFT == oligo_type)
       && 
       (
        (pa->primer_args.weights.template_mispriming && !pa->thermodynamic_template_alignment)
        ||
        (pa->primer_args.weights.template_mispriming_th && pa->thermodynamic_template_alignment)
        )
       )
      ) {
    if (OK_OR_MUST_USE(oligo)) {
      oligo_template_mispriming(oligo, pa, sa, oligo_type, oligo_stats,
                                dpal_holder->local_end,
                                thal_args_template);
    }
  }

  /* The length is checked late: only a given oligo, or one with both ends
     forced, can have a wrong one. */
  if (oligo->length > oligo_args->max_size ) {
    op_set_too_long(oligo);
    oligo_stats->too_long ++;
    if (!must_use) return;
  }

  if (oligo->length < oligo_args->min_size ) {
    op_set_too_short(oligo);
    oligo_stats->too_short ++;
    if (!must_use) return;
  }
  
  /* A junction lies between base J and base J + 1 of trimmed_seq, J being the
     value in the list. An oligo overlaps it if at least
     min_5_prime_overlap_of_junction of its bases lie on the 5' side and
     min_3_prime_overlap_of_junction on the 3' side. A primer without an
     overlap is not rejected here, because one primer of the pair is enough,
     see choose_pair_or_triple(); an internal oligo is. */
  for (junction_index=0; junction_index < sa->num_primer_overlap_junctions; junction_index++) {
    if (OT_LEFT == oligo_type 
        && ((oligo->start + pa->primer_args.min_5_prime_overlap_of_junction - 1)
            <= sa->primer_overlap_junctions[junction_index])
        && ((oligo->start + oligo->length - pa->primer_args.min_3_prime_overlap_of_junction))
        > sa->primer_overlap_junctions[junction_index]) {
      oligo->spans_junction = 1;
      /* no need to continue checking for more overlaps */
      break;
    }
    if (OT_RIGHT == oligo_type
        && ((oligo->start - oligo->length + pa->primer_args.min_3_prime_overlap_of_junction)
            <= sa->primer_overlap_junctions[junction_index])
        && ((oligo->start - pa->primer_args.min_5_prime_overlap_of_junction + 1))
        > sa->primer_overlap_junctions[junction_index]) {
      oligo->spans_junction = 1;
      /* no need to continue checking for more overlaps */
      break;
    }
  }
  if ((OT_INTL == oligo_type) && (sa->num_intl_overlap_junctions > 0)) {
    int min_left_overlap = pa->intl_args.min_5_prime_overlap_of_junction;
    int min_right_overlap = pa->intl_args.min_3_prime_overlap_of_junction;
    /* An oligo printed as reverse complement has its 5' end on the right */
    if (oligo->is_revcomp) {
      min_left_overlap = pa->intl_args.min_3_prime_overlap_of_junction;
      min_right_overlap = pa->intl_args.min_5_prime_overlap_of_junction;
    }
    for (junction_index=0; junction_index < sa->num_intl_overlap_junctions; junction_index++) {
      if (((oligo->start + min_left_overlap - 1)
                 <= sa->intl_overlap_junctions[junction_index])
          && ((oligo->start + oligo->length - min_right_overlap))
          > sa->intl_overlap_junctions[junction_index]) {
        oligo->spans_junction = 1;
        /* no need to continue checking for more overlaps */
        break;
      }
    }
    if (!oligo->spans_junction) {
      oligo_stats->spans_no_junction ++;
      op_set_spans_no_junction(oligo);
      if (!must_use) {
        return;
      }
    }
  }
  /* Calculate failure rate */
  /* Added by M. Lepamets */
  /* It stays 0 with an N in the window: like the masker, count no k-mer
     across an N (string_to_word() would read it as a G) */
   oligo->failure_rate = 0.0;
   if (pa->mask_template && oligo->length >= pa->mp.window_size
       && strspn(oligo_seq + oligo->length - pa->mp.window_size, "ACGT")
          == (size_t) pa->mp.window_size) {
     kmer_pair.kmer_word_fwd = string_to_word (oligo_seq, oligo->length, pa->mp.window_size);
     kmer_pair.kmer_word_rev = kmer_pair.kmer_word_fwd; /* not used in this calculation */
     calculate_failure_rates (&kmer_pair, &pa->mp, pa->mp.window_size);
     oligo->failure_rate = kmer_pair.failure_rate_fwd;
   }
  /* Mark oligo as checked to the end: p3_ol_is_completely_checked() and the
     PRIMER_..._PROBLEMS output read this bit */
  op_set_completely_checked(oligo);

} /* calc_and_check_oligo_features */
#undef OUTSIDE_START_WT
#undef INSIDE_START_WT
#undef INSIDE_STOP_WT
#undef OUTSIDE_STOP_WT

/* Calculate the minimum sequence quality and the minimum sequence
   quality of the 3' end of a primer or oligo.  Set oligo->seq_quality
   and oligo->seq_end_quality with these values.  Return 1 (== ok)
   if sa->quality is undefined.  Otherwise, return 1 (ok)
   if oligo->seq_quality and oligo->seq_end_quality are within
   range, or else return 0.
*/
static int
sequence_quality_is_ok(const p3_global_settings *pa,
                       primer_rec *oligo,
                       oligo_type oligo_type,
                       const seq_args *sa,
                       int first, int last,
                       oligo_stats *oligo_stats,
                       const args_for_one_oligo_or_primer *oligo_args) {
  int i, seq_quality, seq_end_quality, base_quality, lowest_quality;
  int  is_ok = 1;

  if (NULL == sa->quality) {
    oligo->seq_end_quality = oligo->seq_quality = pa->quality_range_max;
    return 1;
  }

  lowest_quality = pa->quality_range_max;

  /* The 3' end of an internal oligo that is printed as its reverse
     complement is its leftmost base, as for a right primer */
  if (OT_LEFT == oligo_type || (OT_INTL == oligo_type && !oligo->is_revcomp)) {

    for(i = last-4; i <= last; i++) {
      if(i < first) continue;
      base_quality = sa->quality[i + sa->incl_start];
      if (base_quality < lowest_quality) lowest_quality = base_quality;
    }
    seq_end_quality = lowest_quality;

    for(i = first; i<=last-5; i++) {
      base_quality = sa->quality[i + sa->incl_start];
      if (base_quality < lowest_quality) lowest_quality = base_quality;
    }
    seq_quality = lowest_quality;

  } else if (OT_RIGHT == oligo_type || OT_INTL == oligo_type) {
    for(i = first; i < first+5; i++) {
      if(i > last) break;
      base_quality = sa->quality[i + sa->incl_start];
      if (base_quality < lowest_quality) lowest_quality = base_quality;
    }
    seq_end_quality = lowest_quality;

    for(i = first+5; i <= last; i++) {
      base_quality = sa->quality[i + sa->incl_start];
      if (base_quality < lowest_quality) lowest_quality = base_quality;
    }
    seq_quality = lowest_quality;
  } else {
    PROGRAM_ERROR("unknown oligo type");
  }

  oligo->seq_quality = seq_quality;
  oligo->seq_end_quality = seq_end_quality;

  if (oligo->seq_quality < oligo_args->min_seq_quality) {
    op_set_low_seq_quality(oligo);
    oligo_stats->seq_quality++;
    is_ok = 0;
    if (!oligo->must_use) {
      return is_ok;
    }
  }

  if (OT_LEFT == oligo_type || OT_RIGHT == oligo_type) {
    if (oligo->seq_end_quality < oligo_args->min_seq_end_quality) {
      op_set_low_seq_end_quality(oligo);
      /* Both limits share one count */
      if (is_ok != 0) {
        oligo_stats->seq_quality++;
      }
      is_ok = 0;
    }
  }
  return is_ok;
}

/*
 * Set oligo->gc_content to the GC % of the 'length' bases starting at 'first'
 * in 'seq' (excluding 'N's).  Set oligo->num_ns to the number of 'N's in that
 * subsequence.
 */
static void
gc_and_n_content(int first, int length,
                 const char *seq,
                 primer_rec *oligo)
{
  const char* base_ptr = &seq[first];
  const char* seq_end = base_ptr + length;
  int num_gc = 0, num_gcat = 0, num_ns = 0;
  while (base_ptr < seq_end) {
    if ('N' == *base_ptr)
      num_ns++;
    else {
      num_gcat++;
      if ('C' == *base_ptr || 'G' == *base_ptr) num_gc++;
    }
    base_ptr++;
  }
  oligo->num_ns = num_ns;
  if (0 == num_gcat) oligo->gc_content= 0.0;
  else oligo->gc_content = 100.0 * ((double)num_gc)/num_gcat;
}

/*
 * Return 1 if more G than C are in sequence.
 */
static int
has_more_g_than_c(int first, int length,
                 const char *seq)
{
  const char* base_ptr = &seq[first];
  const char* seq_end = base_ptr + length;
  int num_g = 0, num_c = 0;
  while (base_ptr < seq_end) {
    if ('C' == *base_ptr) num_c++;
    if ('G' == *base_ptr) num_g++;
    base_ptr++;
  }
  if (num_g > num_c) return 1;
  else return 0;
}

/* Returns 1 if the oligo shares a base with one of the intervals, each given
   as start and length, otherwise 0. start is the leftmost base of the oligo,
   also for a right primer. */
static int
oligo_overlaps_interval(int first,
                        int length,
                        const interval_array_t intervals,
                        int num_intervals)
{
    int i;
    int last = first + length - 1;
    for (i = 0; i < num_intervals; i++)
        if (!(last < intervals[i][0]
              || first > (intervals[i][0] + intervals[i][1] - 1)))
            return 1;
    return 0;
}

/* Returns the penalty of one oligo, the weighted sum of its deviations from
   the optimum; 0 is ideal. Every value with a weight must be calculated
   before: calc_and_check_oligo_features() tests the same weights to decide
   which alignments it runs, so keep both in step. */
static double
calc_oligo_penalty(const p3_global_settings *pa,
         primer_rec *oligo,
         int  oligo_type) {
  double penalty;

  penalty = 0;
  if (oligo_type == OT_LEFT || oligo_type == OT_RIGHT) {
      if(pa->primer_args.weights.tm_gt && oligo->tm > pa->primer_args.opt_tm)
           penalty += pa->primer_args.weights.tm_gt * (oligo->tm - pa->primer_args.opt_tm);
      if (pa->primer_args.weights.tm_lt && oligo->tm < pa->primer_args.opt_tm)
           penalty += pa->primer_args.weights.tm_lt * (pa->primer_args.opt_tm - oligo->tm);

      if (pa->annealing_temp > 0.0) {
        if(pa->primer_args.weights.bound_gt && oligo->bound > pa->primer_args.opt_bound)
             penalty += pa->primer_args.weights.bound_gt * (oligo->bound - pa->primer_args.opt_bound);
        if (pa->primer_args.weights.bound_lt && oligo->bound < pa->primer_args.opt_bound)
             penalty += pa->primer_args.weights.bound_lt * (pa->primer_args.opt_bound - oligo->bound);
      }

      /* A negative PRIMER_OPT_GC_PERCENT sets no optimum: the GC
         weights are ignored then. */
      if (pa->primer_args.opt_gc_content >= 0) {
        if (pa->primer_args.weights.gc_content_gt && oligo->gc_content > pa->primer_args.opt_gc_content) {
          penalty += pa->primer_args.weights.gc_content_gt
            * (oligo->gc_content - pa->primer_args.opt_gc_content);
        }
        if (pa->primer_args.weights.gc_content_lt && oligo->gc_content < pa->primer_args.opt_gc_content) {
          penalty += pa->primer_args.weights.gc_content_lt
            * (pa->primer_args.opt_gc_content - oligo->gc_content);
        }
      }

      if (pa->primer_args.weights.length_lt && oligo->length < pa->primer_args.opt_size)
           penalty += pa->primer_args.weights.length_lt * (pa->primer_args.opt_size - oligo->length);
      if (pa->primer_args.weights.length_gt && oligo->length > pa->primer_args.opt_size)
           penalty += pa->primer_args.weights.length_gt * (oligo->length - pa->primer_args.opt_size);
      
      /* edited by M. Lepamets */
      if (pa->primer_args.weights.failure_rate) {
           penalty += pa->primer_args.weights.failure_rate * oligo->failure_rate;
      }     

      /* BEGIN: secondary structures */
      if (pa->thermodynamic_oligo_alignment==0) {

        if (pa->primer_args.weights.self_any)
           penalty += pa->primer_args.weights.self_any * oligo->self_any;
        if (pa->primer_args.weights.self_end)
           penalty += pa->primer_args.weights.self_end * oligo->self_end;

      } else if (pa->thermodynamic_oligo_alignment==1) {

        /* A structure costs more the closer its Tm t comes to the Tm of the
           oligo. With limit = oligo->tm - tm_cutoff (5 C, no tag sets it) the
           weight is multiplied by
             t - limit + 1        if t >= limit: 1 more per degree
             1 / (limit - t + 1)  if t <  limit: falls from 1 towards 0
           All terms with values of thal() have this form, also those of the
           internal oligo below and those in calc_pair_penalty(). */
        if (pa->primer_args.weights.self_any_th) {
          if ((oligo->tm - pa->primer_args.weights.tm_cutoff) <= oligo->self_any)
            penalty += pa->primer_args.weights.self_any_th 
              * (oligo->self_any - (oligo->tm - pa->primer_args.weights.tm_cutoff - 1.0));
          else
            penalty += pa->primer_args.weights.self_any_th 
              * (1/(oligo->tm - pa->primer_args.weights.tm_cutoff + 1.0 - oligo->self_any));
        }
     
        if (pa->primer_args.weights.self_end_th) {
          if ((oligo->tm - pa->primer_args.weights.tm_cutoff) <= oligo->self_end)
            penalty += pa->primer_args.weights.self_end_th 
              * (oligo->self_end - (oligo->tm - pa->primer_args.weights.tm_cutoff - 1.0));
          else
            penalty += pa->primer_args.weights.self_end_th 
              * (1/(oligo->tm - pa->primer_args.weights.tm_cutoff + 1.0 - oligo->self_end));
        }
     
        if (pa->primer_args.weights.hairpin_th) {
          if ((oligo->tm - pa->primer_args.weights.tm_cutoff) <= oligo->hairpin_th)
            penalty += pa->primer_args.weights.hairpin_th 
              * (oligo->hairpin_th - (oligo->tm - pa->primer_args.weights.tm_cutoff - 1.0));
          else
            penalty += pa->primer_args.weights.hairpin_th 
              * (1/(oligo->tm - pa->primer_args.weights.tm_cutoff + 1.0 - oligo->hairpin_th));
        }

      } else {
        PROGRAM_ERROR("illegal value for thermodynamic_oligo_alignment");
      }
       /* END: secondary structures */
     
      if (pa->primer_args.weights.num_ns)
           penalty += pa->primer_args.weights.num_ns * oligo->num_ns;
      /* Without a mispriming library no score is computed
         (repeat_sim.scores stays NULL), and the weight has no effect */
      if (pa->primer_args.weights.repeat_sim && oligo->repeat_sim.scores != NULL) {
        penalty += pa->primer_args.weights.repeat_sim
          * oligo->repeat_sim.scores[oligo->repeat_sim.max_index];
      }
      /* An infinite penalty is possible here if the client supplied
         'pick_anyway' and the primer overlaps the target. */
      if (!note_get_infinite_position_penalty(oligo)) {
        if(pa->primer_args.weights.position_penalty)
          penalty += pa->primer_args.weights.position_penalty * oligo->position_penalty;
      }
      if(pa->primer_args.weights.end_stability)
           penalty += pa->primer_args.weights.end_stability * oligo->end_stability;

      if(pa->primer_args.weights.seq_quality)
           penalty += pa->primer_args.weights.seq_quality *
             (pa->quality_range_max - oligo->seq_quality);

      /* Minimum quality of the 3' pentamer */
      if (pa->primer_args.weights.seq_end_quality) {
        penalty += pa->primer_args.weights.seq_end_quality *
          (pa->quality_range_max - oligo->seq_end_quality);
      }

      if (pa->primer_args.weights.template_mispriming && pa->thermodynamic_template_alignment==0) {
        PROGRAM_CHECK(oligo_max_template_mispriming(oligo) != ALIGN_SCORE_UNDEF);
        penalty += pa->primer_args.weights.template_mispriming *
          oligo_max_template_mispriming(oligo);
      }
                                            
      if (pa->primer_args.weights.template_mispriming_th && pa->thermodynamic_template_alignment==1) {

        PROGRAM_CHECK(oligo_max_template_mispriming_thermod(oligo) != ALIGN_SCORE_UNDEF);

        if((oligo->tm - pa->primer_args.weights.tm_cutoff) <= oligo_max_template_mispriming_thermod(oligo))
          penalty += pa->primer_args.weights.template_mispriming_th * 
            (oligo_max_template_mispriming_thermod(oligo) - (oligo->tm - pa->primer_args.weights.tm_cutoff - 1.0));
        if((oligo->tm - pa->primer_args.weights.tm_cutoff) > oligo_max_template_mispriming_thermod(oligo))
          penalty += pa->primer_args.weights.template_mispriming_th *
            (1/(oligo->tm - pa->primer_args.weights.tm_cutoff + 1.0 - oligo_max_template_mispriming_thermod(oligo)));
      }
      return penalty;
  } else if (oligo_type == OT_INTL) {
      if(pa->intl_args.weights.tm_gt && oligo->tm > pa->intl_args.opt_tm)
         penalty += pa->intl_args.weights.tm_gt * (oligo->tm - pa->intl_args.opt_tm);
      if(pa->intl_args.weights.tm_lt && oligo->tm < pa->intl_args.opt_tm)
         penalty += pa->intl_args.weights.tm_lt * (pa->intl_args.opt_tm - oligo->tm);

      /* oligo->bound is only computed with an annealing temperature;
         otherwise it holds OLIGOTM_ERROR. */
      if (pa->annealing_temp > 0.0) {
        if (pa->intl_args.weights.bound_gt && oligo->bound > pa->intl_args.opt_bound) {
          penalty += pa->intl_args.weights.bound_gt * (oligo->bound - pa->intl_args.opt_bound);
        }
        if (pa->intl_args.weights.bound_lt && oligo->bound < pa->intl_args.opt_bound) {
          penalty += pa->intl_args.weights.bound_lt * (pa->intl_args.opt_bound - oligo->bound);
        }
      }

      /* A negative PRIMER_INTERNAL_OPT_GC_PERCENT sets no optimum:
         the GC weights are ignored then. */
      if (pa->intl_args.opt_gc_content >= 0) {
        if (pa->intl_args.weights.gc_content_gt && oligo->gc_content > pa->intl_args.opt_gc_content) {
          penalty += pa->intl_args.weights.gc_content_gt
            * (oligo->gc_content - pa->intl_args.opt_gc_content);
        }
        if (pa->intl_args.weights.gc_content_lt && oligo->gc_content < pa->intl_args.opt_gc_content) {
          penalty += pa->intl_args.weights.gc_content_lt
            * (pa->intl_args.opt_gc_content - oligo->gc_content);
        }
      }

      if(pa->intl_args.weights.length_lt && oligo->length < pa->intl_args.opt_size)
         penalty += pa->intl_args.weights.length_lt * (pa->intl_args.opt_size - oligo->length);
      if(pa->intl_args.weights.length_gt && oligo->length  > pa->intl_args.opt_size)
         penalty += pa->intl_args.weights.length_gt * (oligo->length - pa->intl_args.opt_size);
      if(pa->intl_args.weights.self_any && pa->thermodynamic_oligo_alignment==0)
         penalty += pa->intl_args.weights.self_any * oligo->self_any;
      if(pa->intl_args.weights.self_end && pa->thermodynamic_oligo_alignment==0)
         penalty += pa->intl_args.weights.self_end * oligo->self_end;

      /* begin thermodynamical approach */
      if (pa->thermodynamic_oligo_alignment==1) {

        if (pa->intl_args.weights.self_any_th) {
          if ((oligo->tm - pa->intl_args.weights.tm_cutoff) <= oligo->self_any)
            penalty += 
              pa->intl_args.weights.self_any_th 
              * (oligo->self_any - (oligo->tm - pa->intl_args.weights.tm_cutoff - 1.0));
          else 
            penalty += 
              pa->intl_args.weights.self_any_th 
              * (1/(oligo->tm - pa->intl_args.weights.tm_cutoff + 1.0 - oligo->self_any));
        }

        if (pa->intl_args.weights.self_end_th) {
          if ((oligo->tm - pa->intl_args.weights.tm_cutoff) <= oligo->self_end) 
            penalty += 
              pa->intl_args.weights.self_end_th 
              * (oligo->self_end - (oligo->tm - pa->intl_args.weights.tm_cutoff - 1.0));
          else
            penalty += 
              pa->intl_args.weights.self_end_th 
              * (1/(oligo->tm - pa->intl_args.weights.tm_cutoff + 1.0 - oligo->self_end));
        }
     
        if (pa->intl_args.weights.hairpin_th) {
          if ((oligo->tm - pa->intl_args.weights.tm_cutoff) <= oligo->hairpin_th) 
            penalty += pa->intl_args.weights.hairpin_th * (oligo->hairpin_th - (oligo->tm - pa->intl_args.weights.tm_cutoff - 1.0));
          else
            penalty += pa->intl_args.weights.hairpin_th * (1/(oligo->tm - pa->intl_args.weights.tm_cutoff + 1.0 - oligo->hairpin_th));
        }
      }
      /* end thermodynamical approach */

      if(pa->intl_args.weights.num_ns)
         penalty += pa->intl_args.weights.num_ns * oligo->num_ns;
      /* Without a mishyb library no score is computed
         (repeat_sim.scores stays NULL), and the weight has no effect */
      if (pa->intl_args.weights.repeat_sim && oligo->repeat_sim.scores != NULL) {
        penalty += pa->intl_args.weights.repeat_sim
          * oligo->repeat_sim.scores[oligo->repeat_sim.max_index];
      }

      /* Internal oligos have no 3' end quality term:
         PRIMER_INTERNAL_WT_END_QUAL has no effect */
      if(pa->intl_args.weights.seq_quality)
         penalty += pa->intl_args.weights.seq_quality *
                     (pa->quality_range_max - oligo->seq_quality);

      return penalty;
  } else {
    PROGRAM_ERROR("unknown oligo type");
  }
}

/* Return max of oligo->template_mispriming_own and
   oligo->template_mispriming_other (max template mispriming on either
   strand). */
double 
oligo_max_template_mispriming(const primer_rec *oligo) {
   return oligo->template_mispriming_own > oligo->template_mispriming_other ?
     oligo->template_mispriming_own : oligo->template_mispriming_other;
}

/* The same: with thermodynamic_template_alignment=1 the two values are Tm in
   C instead of scores of dpal */
double 
oligo_max_template_mispriming_thermod(const primer_rec *oligo) {
   return oligo->template_mispriming_own > oligo->template_mispriming_other ?
     oligo->template_mispriming_own : oligo->template_mispriming_other;
}

/* Return the structure that belongs to the larger value */
char *
oligo_max_template_mispriming_struct(const primer_rec *oligo) {
   return oligo->template_mispriming_own > oligo->template_mispriming_other ?
     oligo->template_mispriming_own_struct : oligo->template_mispriming_other_struct;
}


/* Sort a given primer array by penalty */
static void
sort_oligo_list(oligo_array *oligo_list)
{
  qsort(&oligo_list->oligos[0], oligo_list->num_oligos, sizeof(*oligo_list->oligos),
        compare_oligos);
}

/* Compare function for sorting primer records. */
static int
compare_oligos(const void *element1, const void *element2)
{
  const primer_rec *oligo1 = (const primer_rec *) element1;
  const primer_rec *oligo2 = (const primer_rec *) element2;

  if(oligo1->penalty < oligo2->penalty) return -1;
  if (oligo1->penalty > oligo2->penalty) return 1;

  /*
   * We want compare_oligos to always return a non-0 result, because
   * different implementations of qsort differ in how they treat "equal"
   * elements, making it difficult to compare test output on different
   * systems.
   */
  if(oligo1->start > oligo2->start) return -1;
  if(oligo1->start < oligo2->start) return 1;
  if(oligo1->length < oligo2->length) return -1;
  return 1;
}

/* Compare two pairs: -1 if the first is better, 1 if the second is, 0 if they
   are the same. Penalties closer than PAIR_PENALTY_EPSILON count as equal;
   then positions and lengths decide. Because of this tolerance the order is
   not transitive: do not use it with qsort(). */
static int
compare_pairs(const void *element1, const void *element2)
{
  const primer_pair *pair1 = (const primer_pair *) element1;
  const primer_pair *pair2 = (const primer_pair *) element2;
  const double epsilon = PAIR_PENALTY_EPSILON;
  int compared1, compared2;

  if ((pair1->penalty + epsilon) < pair2->penalty) return -1;
  if (pair1->penalty > (pair2->penalty + epsilon)) return 1;

  /*
   * The following statements ensure that we get a stable order that
   * is the same on all systems.
   */

  compared1 = pair1->left->start;
  compared2 = pair2->left->start;
  if (compared1 > compared2) return -1; /* prefer left primers to the right. */
  if (compared1 < compared2) return 1;

  compared1 = pair1->right->start;
  compared2 = pair2->right->start;
  if (compared1 < compared2) return -1; /* prefer right primers to the left. */
  if (compared1 > compared2) return 1;

  compared1 = pair1->left->length;
  compared2 = pair2->left->length;
  if (compared1 < compared2) return -1; /* prefer shorter primers. */
  if (compared1 > compared2) return 1;

  compared1 = pair1->right->length;
  compared2 = pair2->right->length;
  if (compared1 < compared2) return -1; /* prefer shorter primers. */
  if (compared1 > compared2) return 1;

  return 0;
}

/*
 * Begin with the pair of left primer left_index and right primer right_index:
 * initialize *pair and run the checks that cost almost nothing, because they
 * need no alignment. Returns PAIR_OK if the pair passed them or must be used;
 * PAIR_FAILED otherwise. characterize_pair() does the rest.
 */
static int
check_pair_position_and_tm(p3retval *retval,
                           const p3_global_settings *pa,
                           const seq_args *sa,
                           int left_index, int right_index,
                           primer_pair *pair,
                           int first_visit) {
  pair_stats *pair_stats = &retval->best_pairs.pair_stats;
  int must_use = 0;
  double lower_tm;
  int i;
  tm_ret tm_res;   /* structure with Tm and bound (primer fraction) */

  memset(pair, 0, sizeof(*pair));

  pair->left = &retval->left_list.oligos[left_index];
  pair->right = &retval->right_list.oligos[right_index];
  pair->product_size = retval->right_list.oligos[right_index].start - retval->left_list.oligos[left_index].start+1;

  pair->spans_target = 0;
  pair->compl_any = pair->compl_end = 0;

  pair->compl_any_struct = NULL;
  pair->compl_end_struct = NULL;

  if (first_visit) { 
    pair_stats->considered++;
  }

  if (pa->primer_task == check_primers) {
    must_use = 1;
  }

  /* Primers in reversed order cannot be analyzed as a pair, even if
     the caller specified them (check_primers or must_use). The same
     applies to primers that run past each other: no product contains
     both, the calculated one would be shorter than a primer. Primers on
     the same bases only bind to each other. */
  if (pair->product_size < 1
      || pair->product_size < pair->left->length
      || pair->product_size < pair->right->length
      || (pair->product_size == pair->left->length
          && pair->product_size == pair->right->length)) {
    if (first_visit) {
      pair_stats->reversed++;
    }
    return PAIR_FAILED;
  }

  /* We must use the pair if the caller specified
     both the left and the right primer. */
  if (pair->left->must_use != 0 &&
      pair->right->must_use != 0) {
    must_use = 1;
  }

  pair->must_use = must_use;

  if (sa->targets.num_intervals > 0) {
    if (pair_spans_target(pair, sa)) {
      pair->spans_target = 1;
    } else {
      pair->spans_target = -1;
      if (first_visit) { pair_stats->spans_no_target++; }
      if (!must_use) return PAIR_FAILED;
    }
  }

  /* ============================================================= */

  /* Check that the pair is included in one of the specified ok regions */
  if ((sa->ok_regs.num_intervals > 0) && (!sa->ok_regs.any_pair)) {
    int is_in_ok_reg = 0;
    int left_first = pair->left->start, left_last = pair->left->start + pair->left->length - 1;
    int right_first = pair->right->start - pair->right->length + 1, right_last = pair->right->start;
    for (i=0; i<sa->ok_regs.num_intervals; i++) {
      if (sa->ok_regs.left_intervals[i][0] == -1
          && sa->ok_regs.left_intervals[i][1] == -1) {
        /* any left primer, check right primer */
        if ((right_first >= sa->ok_regs.right_intervals[i][0]) &&
            (right_last <= sa->ok_regs.right_intervals[i][0] + sa->ok_regs.right_intervals[i][1] - 1)) {
          is_in_ok_reg = 1;
          break;
        }
      } else if (sa->ok_regs.right_intervals[i][0] == -1
                 && sa->ok_regs.right_intervals[i][1] == -1) {
        /* any right primer, check the left primer */
        if ((left_first >= sa->ok_regs.left_intervals[i][0]) && 
            (left_last <= sa->ok_regs.left_intervals[i][0] + sa->ok_regs.left_intervals[i][1] - 1)) {
          is_in_ok_reg = 1;
          break;
        }
      } else {
        /* check both primers */
        if ((left_first >= sa->ok_regs.left_intervals[i][0]) && 
            (left_last <= sa->ok_regs.left_intervals[i][0] + sa->ok_regs.left_intervals[i][1] - 1) &&
            (right_first >= sa->ok_regs.right_intervals[i][0]) &&
            (right_last <= sa->ok_regs.right_intervals[i][0] + sa->ok_regs.right_intervals[i][1] - 1)) {
          is_in_ok_reg = 1;
          break;
        }  
      }
    }
    if (!is_in_ok_reg) {
      if (first_visit) { pair_stats->not_in_any_ok_reg++; }
      if (!must_use) return PAIR_FAILED;
    }
  }

  /* ============================================================= */
  /* Compute product Tm and related parameters; check constraints. */

  tm_res
    = long_seq_tm(sa->trimmed_seq, pair->left->start,
                  pair->right->start - pair->left->start + 1,
                  /* TO DO -- skewed, it would be better to not use primer_args
                     elements here */
                  pa->primer_args.salt_conc,
                  pa->primer_args.divalent_conc,
                  pa->primer_args.dntp_conc,
                  pa->primer_args.dmso_conc,
                  pa->primer_args.dmso_fact,
                  pa->primer_args.formamide_conc);
  pair->product_tm = tm_res.tm;

  PROGRAM_CHECK(pair->product_tm != OLIGOTM_ERROR);

  /* t_opt_a: optimal annealing temperature, equation (i) in Rychlik et al.
     (1990), Nucleic Acids Res 18:6409-12 */
  lower_tm
    = pair->left->tm > pair->right->tm ? pair->right->tm : pair->left->tm;
  pair->product_tm_oligo_tm_diff = pair->product_tm - lower_tm;
  pair->t_opt_a  = 0.3 * lower_tm + 0.7 * pair->product_tm - 14.9;

  if (pa->product_min_tm > PR_DEFAULT_PRODUCT_MIN_TM
      && pair->product_tm < pa->product_min_tm) {
    if (first_visit) { pair_stats->low_product_tm++; }
    if (!must_use) return PAIR_FAILED;
  }

  if (pa->product_max_tm < PR_DEFAULT_PRODUCT_MAX_TM
      && pair->product_tm > pa->product_max_tm) {
    if (first_visit) { pair_stats->high_product_tm++; }
    if (!must_use) return PAIR_FAILED;
  }

  pair->diff_tm = fabs(retval->left_list.oligos[left_index].tm - retval->right_list.oligos[right_index].tm);
  if (pair->diff_tm > pa->pair_max_diff_tm) {
    if (first_visit) { pair_stats->diff_tm++; }
    if (!must_use) return PAIR_FAILED;
  }

  /* End of product-temperature related computations. */
  /* ============================================================= */
  return PAIR_OK;
} /* check_pair_position_and_tm */

/*
 * Defines the other parameter values of a pair that passed
 * check_pair_position_and_tm(). Returns PAIR_OK if the pair is
 * acceptable; PAIR_FAILED otherwise.  This function sets the
 * various elements of *pair, and also calculates some key EXPENSIVE
 * parameters for individual primers if they have not been set yet.
 */
static int
characterize_pair(p3retval *retval,
                  const p3_global_settings *pa,
                  const seq_args *sa,
                  int left_index, int right_index, int int_num,
                  primer_pair *pair,
                  const dpal_arg_holder *dpal_holder,
                  const thal_arg_holder *thal_holder_primer,
                  int first_visit) {
  char left_full_seq[THAL_MAX_ALIGN+1], right_full_seq_revcomp[THAL_MAX_ALIGN+1],
    left_full_seq_revcomp[THAL_MAX_ALIGN+1], right_full_seq[THAL_MAX_ALIGN+1];
  double compl_end2;
  pair_stats *pair_stats = &retval->best_pairs.pair_stats;
  int must_use = pair->must_use;
  int newly_checked;  /* a mispriming check ran in this call */
  int overhang_len;
  const thal_args *thal_args_template
    = thal_use_end_for_template_mispriming
    ? thal_holder_primer->end1
    : thal_holder_primer->any;

  /* ============================================================= */
  /* BEGIN "EXPENSIVE" computations on _individual_ primers
     in the pair.  These have been postponed until
     this point in the interests of efficiency.

     A primer that fails one of these checks and is not itself "must
     use" (PRIMER_PICK_ANYWAY) makes the pair fail, also for
     check_primers: must_use of the pair only overrides the
     constraints on the pair. The pair is then not counted
     (considered--), because the primer is counted in the statistics
     of its own list.
  */

  /* ============================================================= */
  /* Estimate secondary structure and primer-dimer of _individual_
     primers if not already calculated. */

  /* left_full_seq is the left primer and right_full_seq the right primer, both
     5' to 3' with their overhangs; left_full_seq_revcomp and
     right_full_seq_revcomp are their reverse complements. So
     right_full_seq_revcomp reads like the template at the site of the right
     primer. */
  if (NULL != sa->overhang_left) {
    overhang_len = strlen(sa->overhang_left);
    strcpy(left_full_seq, sa->overhang_left);
    _pr_shift_substr(sa->trimmed_seq,
                     retval->left_list.oligos[left_index].start,
                     retval->left_list.oligos[left_index].length,
                     overhang_len,
                     left_full_seq);
  } else {
    _pr_substr(sa->trimmed_seq,
               retval->left_list.oligos[left_index].start,
               retval->left_list.oligos[left_index].length,
               left_full_seq);
  }
  _pr_substr(sa->trimmed_seq,
             retval->right_list.oligos[right_index].start - retval->right_list.oligos[right_index].length + 1,
             retval->right_list.oligos[right_index].length,
             right_full_seq_revcomp);
  if (NULL != sa->overhang_right) {
    overhang_len = strlen(sa->overhang_right);
    _pr_shift_substr(sa->overhang_right_revcomp, 0, overhang_len, retval->right_list.oligos[right_index].length, right_full_seq_revcomp);
  }
  p3_reverse_complement(left_full_seq, left_full_seq_revcomp);
  p3_reverse_complement(right_full_seq_revcomp, right_full_seq);

  if (retval->left_list.oligos[left_index].self_any == ALIGN_SCORE_UNDEF
      && pa->thermodynamic_oligo_alignment==0) {
    /* We have not yet computed the 'self_any' parameter,
       which is an estimate of self primer-dimer and secondary
       structure propensity. */
    dpal_oligo_compl(&retval->left_list.oligos[left_index], &pa->primer_args,
                &retval->left_list.oligo_stats, dpal_holder, left_full_seq, left_full_seq_revcomp);

    if (!OK_OR_MUST_USE(&retval->left_list.oligos[left_index])) {
      pair_stats->considered--;
      return PAIR_FAILED;
    }
  }
   /* Thermodynamic approach, fwd-primer */
   if (retval->left_list.oligos[left_index].self_any == ALIGN_SCORE_UNDEF 
       && pa->thermodynamic_oligo_alignment==1) {
      thal_oligo_compl(&retval->left_list.oligos[left_index], &pa->primer_args,
                          &retval->left_list.oligo_stats, thal_holder_primer, left_full_seq, left_full_seq);
      
      if (!OK_OR_MUST_USE(&retval->left_list.oligos[left_index])) {
         pair_stats->considered--;
         return PAIR_FAILED;
      }
   }   
   if (retval->left_list.oligos[left_index].hairpin_th == ALIGN_SCORE_UNDEF 
       && pa->thermodynamic_oligo_alignment==1) {
      thal_oligo_hairpin(&retval->left_list.oligos[left_index], &pa->primer_args,
                          &retval->left_list.oligo_stats, thal_holder_primer, left_full_seq);
      if (!OK_OR_MUST_USE(&retval->left_list.oligos[left_index])) {
         pair_stats->considered--;
         return PAIR_FAILED;
      }
   }
   
   /* End of thermodynamic approach */
   
  if (retval->right_list.oligos[right_index].self_any == ALIGN_SCORE_UNDEF && pa->thermodynamic_oligo_alignment==0) {
    dpal_oligo_compl(&retval->right_list.oligos[right_index], &pa->primer_args,
                &retval->right_list.oligo_stats, dpal_holder, right_full_seq, right_full_seq_revcomp);

    if (!OK_OR_MUST_USE(&retval->right_list.oligos[right_index])) {
      pair_stats->considered--;
      return PAIR_FAILED;
    }
  }
   /* Thermodynamic approach */
   if (retval->right_list.oligos[right_index].self_any == ALIGN_SCORE_UNDEF && pa->thermodynamic_oligo_alignment==1) {
      thal_oligo_compl(&retval->right_list.oligos[right_index], &pa->primer_args,
                          &retval->right_list.oligo_stats, thal_holder_primer, right_full_seq, right_full_seq);
      
      if (!OK_OR_MUST_USE(&retval->right_list.oligos[right_index])) {
         pair_stats->considered--;
         return PAIR_FAILED;
      }  
   }
   if (retval->right_list.oligos[right_index].hairpin_th == ALIGN_SCORE_UNDEF && pa->thermodynamic_oligo_alignment==1) {
      thal_oligo_hairpin(&retval->right_list.oligos[right_index], &pa->primer_args,
                    &retval->right_list.oligo_stats, thal_holder_primer, right_full_seq);
      if (!OK_OR_MUST_USE(&retval->right_list.oligos[right_index])) {
         pair_stats->considered--;
         return PAIR_FAILED;
      }
   }
   
   /* End of thermodynamic approach */
  /* End of secondary structure and primer-dimer of _individual_ 
     primers. */
  /* ============================================================= */


  /* ============================================================= */
  /* Mispriming of _individual_ primers to template and 
     to repeat libraries. */

  /* The repeat library check can already have run in
     calc_and_check_oligo_features() (PRIMER_WT_LIBRARY_MISPRIMING > 0)
     without the template check, so check each one separately.
     newly_checked limits the failure handling to the call that ran
     a check. */
  newly_checked = 0;
  if (retval->left_list.oligos[left_index].repeat_sim.scores == NULL) {
    /* We have not yet checked the oligo against the repeat library. */
    oligo_repeat_library_mispriming(&retval->left_list.oligos[left_index], pa, sa, OT_LEFT,
                                    &retval->left_list.oligo_stats,dpal_holder, &retval->glob_err);
    newly_checked = 1;
  }
  if (OK_OR_MUST_USE(&retval->left_list.oligos[left_index])
      && retval->left_list.oligos[left_index].template_mispriming_own == ALIGN_SCORE_UNDEF) {
    oligo_template_mispriming(&retval->left_list.oligos[left_index], pa, sa, OT_LEFT,
                              &retval->left_list.oligo_stats,
                              dpal_holder->local_end,
                              thal_args_template);
    if (retval->left_list.oligos[left_index].template_mispriming_own != ALIGN_SCORE_UNDEF) {
      newly_checked = 1;
    }
  }
  if (newly_checked && !OK_OR_MUST_USE(&retval->left_list.oligos[left_index])) {
    pair_stats->considered--;
    return PAIR_FAILED;
  }

  newly_checked = 0;
  if (retval->right_list.oligos[right_index].repeat_sim.scores == NULL) {
    oligo_repeat_library_mispriming(&retval->right_list.oligos[right_index], pa, sa, OT_RIGHT,
                                    &retval->right_list.oligo_stats, dpal_holder, &retval->glob_err);
    newly_checked = 1;
  }
  if (OK_OR_MUST_USE(&retval->right_list.oligos[right_index])
      && retval->right_list.oligos[right_index].template_mispriming_own == ALIGN_SCORE_UNDEF) {
    oligo_template_mispriming(&retval->right_list.oligos[right_index], pa, sa, OT_RIGHT,
                              &retval->right_list.oligo_stats,
                              dpal_holder->local_end,
                              thal_args_template);
    if (retval->right_list.oligos[right_index].template_mispriming_own != ALIGN_SCORE_UNDEF) {
      newly_checked = 1;
    }
  }
  if (newly_checked && !OK_OR_MUST_USE(&retval->right_list.oligos[right_index])) {
    pair_stats->considered--;
    return PAIR_FAILED;
  }
   
  /* End of mispriming of _individual_ primers to template and
     to repeat libraries. */
  /* ============================================================= */


  /* ============================================================= */
  /* The pair limits for library and template mispriming only add
     values of the single primers, which are known here. Check them
     before the expensive pair alignments below. */
  if ((pair->repeat_sim = pair_repeat_sim(pair, pa))
      > pa->pair_max_repeat_sim) {
    if (first_visit) { pair_stats->repeat_sim++; }
    if (!must_use) return PAIR_FAILED;
  }
  /* ============================================================= */


  /* ============================================================= */
  /* Calculate _pair_ mispriming, if necessary. */
 
   if (pa->thermodynamic_template_alignment == 0) {
     if (!dpal_need_pair_template_mispriming(pa))
        pair->template_mispriming = ALIGN_SCORE_UNDEF;
     else {
        PROGRAM_CHECK(pair->left->template_mispriming_own != ALIGN_SCORE_UNDEF);
        PROGRAM_CHECK(pair->left->template_mispriming_other != ALIGN_SCORE_UNDEF);
        PROGRAM_CHECK(pair->right->template_mispriming_own != ALIGN_SCORE_UNDEF);
        PROGRAM_CHECK(pair->right->template_mispriming_other != ALIGN_SCORE_UNDEF);
        /* Only primers on opposite strands can give a product: both
           on the strand they bind at their own site (template_mispriming_own),
           or both on the other strand (template_mispriming_other). */
        pair->template_mispriming =
           pair->left->template_mispriming_own + pair->right->template_mispriming_own;
        if ((pair->left->template_mispriming_other + pair->right->template_mispriming_other)
             > pair->template_mispriming) {
           pair->template_mispriming
           = pair->left->template_mispriming_other + pair->right->template_mispriming_other;
        }

        if (pa->pair_max_template_mispriming >= 0.0
             && pair->template_mispriming > pa->pair_max_template_mispriming) {
            if (first_visit) { pair_stats->template_mispriming++; }
            if (!must_use) return PAIR_FAILED;
        }
     }
   } else { /* thermodynamic approach */
     if (!thal_need_pair_template_mispriming(pa))
       pair->template_mispriming = ALIGN_SCORE_UNDEF;
     else {
       PROGRAM_CHECK(pair->left->template_mispriming_own != ALIGN_SCORE_UNDEF);
       PROGRAM_CHECK(pair->left->template_mispriming_other != ALIGN_SCORE_UNDEF);
       PROGRAM_CHECK(pair->right->template_mispriming_own != ALIGN_SCORE_UNDEF);
       PROGRAM_CHECK(pair->right->template_mispriming_other != ALIGN_SCORE_UNDEF);
       /* Only primers on opposite strands can give a product, see the
          dpal branch above */
       pair->template_mispriming =
           pair->left->template_mispriming_own + pair->right->template_mispriming_own;
       if ((pair->left->template_mispriming_other + pair->right->template_mispriming_other)
             > pair->template_mispriming) {
           pair->template_mispriming
           = pair->left->template_mispriming_other + pair->right->template_mispriming_other;
       }

       if (pa->pair_max_template_mispriming_th >= 0.0
           && pair->template_mispriming > pa->pair_max_template_mispriming_th) {
            if (first_visit) {
               pair_stats->template_mispriming++;
            }
            if (!must_use) return PAIR_FAILED;
       }
     }
   }
      
   /* End of calculating _pair_ mispriming if necessary. */
   /* ============================================================= */


  /* ============================================================= */
  /*
   * Similarity between left_full_seq and right_full_seq_revcomp is
   * equivalent to complementarity between right_full_seq_revcomp's
   * complement and left_full_seq.  (Both are taken from the same strand.)
   */
   if(pa->thermodynamic_oligo_alignment==0) {
      pair->compl_any = dpal_align(left_full_seq, right_full_seq_revcomp, dpal_holder->local);
      if (pair->compl_any > pa->pair_max_compl_any) {
         if (first_visit) { pair_stats->compl_any++; }
         if (!must_use) return PAIR_FAILED;
      }

      pair->compl_end = dpal_align(left_full_seq, right_full_seq_revcomp, dpal_holder->end);
      if (pair->compl_end > pa->pair_max_compl_end) {
         if (first_visit) { pair_stats->compl_end++; }
         if (!must_use) return PAIR_FAILED;
      }
   } else {
      /* thermodynamical approach */
      pair->compl_any = thal_align(left_full_seq, right_full_seq, thal_holder_primer->any);
      if (pair->compl_any > pa->pair_max_compl_any_th) {
         if (first_visit) {
            pair_stats->compl_any++;
         }
         if (!must_use) return PAIR_FAILED;
      }
      pair->compl_end = thal_align(left_full_seq, right_full_seq, thal_holder_primer->end1);
      compl_end2        = thal_align(left_full_seq, right_full_seq, thal_holder_primer->end2);
      if (pair->compl_end < compl_end2) {
         pair->compl_end = compl_end2;
      }
      if (pair->compl_end > pa->pair_max_compl_end_th) {
         if (first_visit) {
            pair_stats->compl_end++;
         }
         if (!must_use) return PAIR_FAILED;
      }
   }

  /* The alignment above ends at the 3' end of the left primer, this one at
     the 3' end of the right primer. The higher score counts, as with
     thal_res_end1 and thal_res_end2 in the thermodynamic branch. */
  if (pa->thermodynamic_oligo_alignment==0 && (compl_end2 = dpal_align(right_full_seq, left_full_seq_revcomp, dpal_holder->end))
      > pair->compl_end) {
    /* A pair that is used anyway was already counted above. */
    if (compl_end2 > pa->pair_max_compl_end
        && pair->compl_end <= pa->pair_max_compl_end) {
      if (first_visit) { pair_stats->compl_end++; }
      if (!must_use) return PAIR_FAILED;
    }
    pair->compl_end = compl_end2;
  }

  return PAIR_OK;
} /* characterize_pair */


/* Set oligo->position_penalty of a primer from the distance of its 3' end to
   the target: outside_penalty for each base between them, or inside_penalty for
   each base from the near end of the target to the 3' end. The penalty is
   marked as infinite (and is 0) if the 3' end lies beyond the target, or inside
   it without PRIMER_INSIDE_PENALTY. Reads only the first target: call it for
   records with exactly one. */
static void
compute_position_penalty(const p3_global_settings *pa,
                         const seq_args *sa,
                         primer_rec *oligo,
                         oligo_type oligo_type)
{
  int three_prime_pos;
  int is_inside = 0;
  int target_first, target_last;

  target_first = sa->targets.intervals[0][0];
  target_last = target_first + sa->targets.intervals[0][1] - 1;

  three_prime_pos = OT_LEFT == oligo_type
    ? oligo->start + oligo->length - 1 : oligo->start - oligo->length + 1;
  note_set_infinite_position_penalty(oligo,1);
  oligo->position_penalty = 0.0;

  if (OT_LEFT == oligo_type) {
    if (three_prime_pos <= target_last) {
      note_set_infinite_position_penalty(oligo,0);
      if (three_prime_pos < target_first)
        oligo->position_penalty = target_first - three_prime_pos - 1;
      else {
        oligo->position_penalty = three_prime_pos - target_first + 1;
        is_inside = 1;
      }
    }
  } else { /* OT_RIGHT == oligo_type */
    if (three_prime_pos >= target_first) {
      note_set_infinite_position_penalty(oligo,0);
      if (three_prime_pos > target_last) {
        oligo->position_penalty = three_prime_pos - target_last - 1;
      } else {
        oligo->position_penalty = target_last - three_prime_pos + 1;
        is_inside = 1;
      }
    }
  }
  if (!is_inside) {
    oligo->position_penalty *= pa->outside_penalty;
  } else if (pa->inside_penalty == PR_INFINITE_POSITION_PENALTY) {
    /* Overlap with the target is not allowed */
    oligo->position_penalty = 0.0;
    note_set_infinite_position_penalty(oligo,1);
  } else {
    oligo->position_penalty *= pa->inside_penalty;
  }
}

/* Return 1 if the pair spans one of the targets in sa->targets, otherwise 0.
   The 3' ends decide, for the right primer its leftmost base: neither may lie
   beyond the far end of the target, so a primer may overlap the target. The 3'
   end of the left primer must lie left of that of the right one. */
static int
pair_spans_target(const primer_pair *pair, const seq_args *sa)
{
  int i;
  int left_last = pair->left->start + pair->left->length - 1;
  int right_first = pair->right->start - pair->right->length + 1;
  int target_first, target_last;
  for (i = 0; i < sa->targets.num_intervals; i++) {
    target_first = sa->targets.intervals[i][0];
    target_last = target_first + sa->targets.intervals[i][1] - 1;
    if (left_last <= target_last
        && right_first >= target_first
        && left_last < right_first)
      return 1;
  }
  return 0;
}

/* Return the penalty of a pair, the weighted sum of its deviations from the
   optimum: smaller is better.
   The pair must have passed characterize_pair(), and pair->intl must be set
   if an internal oligo is picked. No term may be negative: the pair search
   stops when the penalties of the primers alone are too high. */
static double
calc_pair_penalty(const p3_global_settings *pa, primer_pair *pair)
{
  double penalty;
  double lower_tm;

  penalty = 0.0;
  lower_tm = pair->right->tm;
  if(pair->left->tm < pair->right->tm) lower_tm = pair->left->tm;
     
  if(pa->pr_pair_weights.primer_penalty)
    penalty += pa->pr_pair_weights.primer_penalty * (pair->left->penalty + pair->right->penalty);

  if(pa->pr_pair_weights.intl_penalty && pa->pick_right_primer
     && pa->pick_left_primer && pa->pick_intl_oligo)
    penalty += pa->pr_pair_weights.intl_penalty * pair->intl->penalty;

  if(pa->pr_pair_weights.diff_tm)
    penalty += pa->pr_pair_weights.diff_tm * pair->diff_tm;

  if (pa->thermodynamic_oligo_alignment==0) {
    if (pa->pr_pair_weights.compl_any)
      penalty += pa->pr_pair_weights.compl_any * pair->compl_any;
    if (pa->pr_pair_weights.compl_end)
      penalty += pa->pr_pair_weights.compl_end * pair->compl_end;
  } else if (pa->thermodynamic_oligo_alignment==1) {

    /* The same formula as in calc_oligo_penalty(), with the lower Tm of the two
       primers */
    if (pa->pr_pair_weights.compl_any_th && ((lower_tm - pa->pr_pair_weights.tm_cutoff) <= pair->compl_any))
      penalty += pa->pr_pair_weights.compl_any_th * (pair->compl_any - (lower_tm - pa->pr_pair_weights.tm_cutoff - 1.0));
    if (pa->pr_pair_weights.compl_any_th && ((lower_tm - pa->pr_pair_weights.tm_cutoff) > pair->compl_any))
      penalty += pa->pr_pair_weights.compl_any_th * (1/(lower_tm - pa->pr_pair_weights.tm_cutoff + 1.0 - pair->compl_any));
   
    if (pa->pr_pair_weights.compl_end_th && ((lower_tm - pa->pr_pair_weights.tm_cutoff) <= pair->compl_end))
      penalty += pa->pr_pair_weights.compl_end_th * (pair->compl_end - (lower_tm - pa->pr_pair_weights.tm_cutoff - 1.0));
    if (pa->pr_pair_weights.compl_end_th && ((lower_tm - pa->pr_pair_weights.tm_cutoff) > pair->compl_end))
      penalty += pa->pr_pair_weights.compl_end_th * (1/(lower_tm - pa->pr_pair_weights.tm_cutoff + 1.0 - pair->compl_end));
  } else {
    PROGRAM_ERROR("illegal value for thermodynamic_oligo_alignment");
  }

  /* A negative PRIMER_PRODUCT_OPT_TM sets no optimum: the product Tm
     weights are ignored then. */
  if (pa->product_opt_tm >= 0) {
    if (pa->pr_pair_weights.product_tm_lt && pair->product_tm < pa->product_opt_tm) {
      penalty += pa->pr_pair_weights.product_tm_lt *
        (pa->product_opt_tm - pair->product_tm);
    }

    if (pa->pr_pair_weights.product_tm_gt && pair->product_tm > pa->product_opt_tm) {
      penalty += pa->pr_pair_weights.product_tm_gt *
        (pair->product_tm - pa->product_opt_tm);
    }
  }

  /* A PRIMER_PRODUCT_OPT_SIZE of 0 or below means that there is no
     optimum product size: the size weights are not used then. */
  if (pa->product_opt_size > 0) {
    if (pa->pr_pair_weights.product_size_lt &&
        pair->product_size < pa->product_opt_size) {
      penalty += pa->pr_pair_weights.product_size_lt *
        (pa->product_opt_size - pair->product_size);
    }

    if (pa->pr_pair_weights.product_size_gt &&
        pair->product_size > pa->product_opt_size) {
      penalty += pa->pr_pair_weights.product_size_gt *
        (pair->product_size - pa->product_opt_size);
    }
  }

  if(pa->pr_pair_weights.repeat_sim)
    penalty += pa->pr_pair_weights.repeat_sim * pair->repeat_sim;

  if (pa->pr_pair_weights.template_mispriming && pa->thermodynamic_template_alignment==0) {
    PROGRAM_CHECK(pair->template_mispriming >= 0.0);
    penalty += pa->pr_pair_weights.template_mispriming * pair->template_mispriming;
  }
  if (pa->pr_pair_weights.template_mispriming_th && pa->thermodynamic_template_alignment==1) {
      PROGRAM_CHECK(pair->template_mispriming >= 0.0);
      if((lower_tm - pa->pr_pair_weights.tm_cutoff) <= pair->template_mispriming)
        penalty += pa->pr_pair_weights.template_mispriming_th * 
        (pair->template_mispriming - (lower_tm - pa->pr_pair_weights.tm_cutoff - 1.0));
      if((lower_tm - pa->pr_pair_weights.tm_cutoff) > pair->template_mispriming)
        penalty += pa->pr_pair_weights.template_mispriming_th *
        (1/(lower_tm - pa->pr_pair_weights.tm_cutoff + 1.0 - pair->template_mispriming));
   }
   PROGRAM_CHECK(penalty >= 0.0);
   return penalty;
}

/* End choose_primers() if dpal() failed: out of memory, or a program error,
   because every other failure is a bug in the call, such as a NULL sequence.
   Illegal characters are no failure: set_dpal_primer_args() turns that check
   off. */
static void
check_dpal_res(const dpal_results *dpal_res)
{
  if (dpal_res->score == DPAL_ERROR_SCORE) {
    if (errno == ENOMEM) {
      longjmp(_jmp_buf, 1);
    }
    program_error(dpal_res->msg);
  }
}

/* Return the score of the best alignment of seq1 and seq2 by dpal, 1 per
   matching base and never below 0. dpal looks for similar bases: to ask whether
   two oligos bind to each other, pass the reverse complement of one of them. An
   error ends choose_primers(), see check_dpal_res(). */
static double
dpal_align(const char *seq1,
      const char *seq2,
      const dpal_args *dpal_args) {
   dpal_results dpal_res;
  dpal((const unsigned char *) seq1, (const unsigned char *) seq2, dpal_args, DPM_FAST, &dpal_res);
  check_dpal_res(&dpal_res);
  return ((dpal_res.score < 0.0) ? 0.0 : dpal_res.score / PR_ALIGN_SCORE_PRECISION);
}

/* Replace *text_copy by a copy of new_text and free the old string. Returns 1
   if memory runs out; then *text_copy is NULL. */
static int
_set_string(char **text_copy, const char *new_text) {
  if (*text_copy) {
    free(*text_copy);
  }
  if (!(*text_copy = (char *) malloc(strlen(new_text) + 1)))
    return 1; /* ENOMEM */
  strcpy(*text_copy, new_text);
  return 0;
}

/* Return the melting temperature in C, never below 0, of the most stable
   structure of seq1 and seq2 by thal(). thal() looks for complementary bases:
   unlike for dpal_align(), pass both oligos as they are, 5' to 3', and for a
   hairpin the same one twice. An error ends choose_primers(), see
   handle_thal_error(). */
static double
thal_align(const char *seq1,
              const char *seq2,
              const thal_args *thal_args) 
{  
   thal_results thal_res;
   thal((const unsigned char *) seq1, (const unsigned char *) seq2, thal_args, THL_FAST, &thal_res);
   if (thal_res.tm == THAL_ERROR_SCORE) {
     handle_thal_error(&thal_res);
   }
   /* Extreme thermodynamic parameters can give a Tm that is NaN or
      infinite: an error of this record */
   if (!isfinite(thal_res.tm)) {
     snprintf(thal_res.msg, sizeof(thal_res.msg), "Thermodynamic alignment gave no "
              "finite melting temperature; check the thermodynamic "
              "parameters");
     errno = 0; /* not out of memory, see handle_thal_error() */
     handle_thal_error(&thal_res);
   }
   return ((thal_res.tm < 0.0) ? 0.0 : (double) (thal_res.tm));
}

/* Called when thal() returned THAL_ERROR_SCORE or a Tm that is not finite.
   Does not return: jumps back to choose_primers(), which reports out of
   memory or, for any other error, a per sequence error with the message
   in thal_res. */
static void
handle_thal_error(const thal_results *thal_res)
{
  if (errno == ENOMEM) {
    longjmp(_jmp_buf, 1);
  }
  /* Save the error string */
  if (!_set_string(&thal_error_msg, thal_res->msg)) {
    thal_error = 1;
  }
  longjmp(_jmp_buf, 1);
}

/* Free the secondary structure strings for selected primers */
void
destroy_secondary_structures(const p3_global_settings *pa,
                             p3retval *retval) {
  /* Number of oligos or pairs that are printed */
  int num_returned;
  if (pa == NULL || retval == NULL) {
    return;
  }

  /* Do we have a list of primers or pairs? */
  if (retval->output_type == primer_list) {
    /* For Primer Lists: Figure out how many primers are in
     * the array that can be printed. If more than needed,
     * set it to the number requested. */

    /* Get how many primers should be max. printed */
    num_returned = pa->num_return;
    if (num_returned > retval->left_list.num_oligos) {
      num_returned = retval->left_list.num_oligos;
    }
    for (int i = 0 ; i < num_returned ; i++) {
      destroy_oligo_sec_struct(&retval->left_list.oligos[i]);
    }
    num_returned = pa->num_return;
    if (num_returned > retval->right_list.num_oligos) {
      num_returned = retval->right_list.num_oligos;
    }
    for (int i = 0 ; i < num_returned ; i++) {
      destroy_oligo_sec_struct(&retval->right_list.oligos[i]);
    }
    num_returned = pa->num_return;
    if (num_returned > retval->intl_list.num_oligos) {
      num_returned = retval->intl_list.num_oligos;
    }
    for (int i = 0 ; i < num_returned ; i++) {
      destroy_oligo_sec_struct(&retval->intl_list.oligos[i]);
    }
  } else {
    /* Get how many pairs are printed */
    num_returned = retval->best_pairs.num_pairs;
    for (int i = 0 ; i < num_returned ; i++) {
      destroy_oligo_sec_struct(retval->best_pairs.pairs[i].left);
      destroy_oligo_sec_struct(retval->best_pairs.pairs[i].right);
      destroy_pair_sec_struct(&retval->best_pairs.pairs[i]);
      if (retval->intl_list.num_oligos > 0) {
        destroy_oligo_sec_struct(retval->best_pairs.pairs[i].intl);
      }
    }
  }
}

static void
destroy_oligo_sec_struct(primer_rec *oligo) {
  if (NULL == oligo) return;
  if (oligo->self_any_struct != NULL) {
    free(oligo->self_any_struct);
    oligo->self_any_struct = NULL;
  }
  if (oligo->self_end_struct != NULL) {
    free(oligo->self_end_struct);
    oligo->self_end_struct = NULL;
  }
  if (oligo->hairpin_struct != NULL) {
    free(oligo->hairpin_struct);
    oligo->hairpin_struct = NULL;
  }
  if (oligo->template_mispriming_own_struct != NULL) {
    free(oligo->template_mispriming_own_struct);
    oligo->template_mispriming_own_struct = NULL;
  }
  if (oligo->template_mispriming_other_struct != NULL) {
    free(oligo->template_mispriming_other_struct);
    oligo->template_mispriming_other_struct = NULL;
  }
}

static void
destroy_pair_sec_struct(primer_pair *pair) {
  if (NULL == pair) return;
  if (pair->compl_any_struct != NULL) {
    free(pair->compl_any_struct);
    pair->compl_any_struct = NULL;
  }
  if (pair->compl_end_struct != NULL) {
    free(pair->compl_end_struct);
    pair->compl_end_struct = NULL;
  }
}

/* Store a drawing: *sec_struct takes over new_sec_struct, which is malloc'ed or
   NULL, and frees the drawing that it held before. */
static void
replace_sec_struct(char **sec_struct, char *new_sec_struct) {
  if (*sec_struct != NULL) {
    free(*sec_struct);
  }
  *sec_struct = new_sec_struct;
}

/* For thermodynamic template mispriming of a left or right primer:
   the oligo as it is aligned (oligo_seq), the template strand that contains
   the oligo's own site (strand_own, with the site at
   [*site_first, *site_last]) and the other strand (strand_other).
   first and last are the oligo's positions in sa->trimmed_seq.
   Used for the score and for the structure, so that both look at
   the same sequences. */
static void
thal_template_strands(const seq_args *sa, oligo_type oligo_type,
                         int first, int last,
                         const char *site_seq, const char *site_seq_revcomp,
                         const char **oligo_seq, char **strand_own, char **strand_other,
                         int *site_first, int *site_last)
{
  int template_len = strlen(sa->upcased_seq);

  *site_first = sa->incl_start + first;
  *site_last = sa->incl_start + last;
  if (oligo_type == OT_RIGHT) {
    *oligo_seq = site_seq_revcomp;
    *strand_own = sa->upcased_seq;
    *strand_other = sa->upcased_seq_revcomp;
  } else {
    *oligo_seq = site_seq;
    *strand_own = sa->upcased_seq_revcomp;
    *strand_other = sa->upcased_seq;
    /* Positions in the reverse complement count from the other end. */
    int site_new_first = (template_len - *site_last) - 1;
    *site_last = (template_len - *site_first) - 1;
    *site_first = site_new_first;
  }
}

/* thal() on the first part_len bases of strand_part */
static void
thal_on_part(const char *oligo_seq, const char *strand_part, int part_len,
             const thal_args *thal_args, thal_mode thal_mode, thal_results *thal_res)
{
  char *part_copy = (char *) pr_safe_malloc(part_len + 1);
  memcpy(part_copy, strand_part, part_len);
  part_copy[part_len] = '\0';
  thal_res->sec_struct = NULL;
  thal((const unsigned char *) oligo_seq, (const unsigned char *) part_copy, thal_args, thal_mode, thal_res);
  free(part_copy);
}

/* Structure of the best thermodynamic alignment of oligo_seq to the first
   part_len bases of strand_part. *part_tm receives the score of the whole part,
   as thal_align() computes it, but without setting negative values to 0.
   Returns NULL if there is no structure.
   A drawing of the whole part would be as long as the template, so
   only the region around the binding site is drawn: one oligo length
   plus one loop on either side of it at first, widened until it gives
   the same score as the whole part. The caller frees the string. */
static char *
thal_template_part_struct(const char *oligo_seq, const char *strand_part, int part_len,
                        const thal_args *thal_args, double *part_tm)
{
  thal_results thal_res;
  int drawn_center, drawn_margin, drawn_first, drawn_end;

  *part_tm = -DBL_MAX;
  if (part_len <= 0) return NULL;
  thal_on_part(oligo_seq, strand_part, part_len, thal_args, THL_FAST, &thal_res);
  if (thal_res.tm == THAL_ERROR_SCORE) {
    handle_thal_error(&thal_res);
  }
  if (thal_res.align_end_2 < 1) {
    return NULL;
  }
  *part_tm = thal_res.tm;

  /* thal reads the second sequence from its 3' end, so align_end_2
     counts from the end: the terminal base pair is at part_len - align_end_2 */
  drawn_center = part_len - thal_res.align_end_2;
  for (drawn_margin = (int) strlen(oligo_seq) + thal_args->maxLoop; ; drawn_margin *= 2) {
    drawn_first = (drawn_center - drawn_margin > 0) ? drawn_center - drawn_margin : 0;
    drawn_end = (drawn_center + drawn_margin + 1 < part_len) ? drawn_center + drawn_margin + 1 : part_len;
    thal_on_part(oligo_seq, strand_part + drawn_first, drawn_end - drawn_first, thal_args, THL_STRUCT, &thal_res);
    if (thal_res.tm == THAL_ERROR_SCORE) {
      free(thal_res.sec_struct);
      handle_thal_error(&thal_res);
    }
    if (fabs(thal_res.tm - *part_tm) < 1e-6 || (drawn_first == 0 && drawn_end == part_len))
      return thal_res.sec_struct;
    free(thal_res.sec_struct);
  }
}

/* Fill template_mispriming_own_struct and template_mispriming_other_struct of
   a left or right primer. Like the other structures, only for values
   above 0 (thal_align() reports a negative Tm as 0). */
static void
recalc_thal_template_mispriming_struct(primer_rec *oligo, oligo_type oligo_type,
                                     const seq_args *sa,
                                     const thal_args *thal_args_template)
{
  char site_seq[MAX_PRIMER_LENGTH+1], site_seq_revcomp[MAX_PRIMER_LENGTH+1];
  const char *oligo_seq;
  char *strand_own, *strand_other, *struct_after_site;
  int first, last, site_first, site_last, template_len;
  double tm_before_site, tm_after_site;

  get_site_seq(oligo, sa, oligo_type, &first, &last, site_seq, site_seq_revcomp);
  thal_template_strands(sa, oligo_type, first, last, site_seq, site_seq_revcomp, &oligo_seq, &strand_own,
                           &strand_other, &site_first, &site_last);
  template_len = strlen(strand_own);

  if (oligo->template_mispriming_own > 0.0) {
    /* check the template 5' and 3' around the oligo's binding site. oligo
       owns the first structure at once: if memory runs out for the second
       one, it is not lost. */
    replace_sec_struct(&oligo->template_mispriming_own_struct,
                              thal_template_part_struct(oligo_seq, strand_own,
                                                      site_first, thal_args_template, &tm_before_site));
    struct_after_site = thal_template_part_struct(oligo_seq, strand_own + site_last + 1,
                                  template_len - site_last - 1, thal_args_template, &tm_after_site);
    if (tm_before_site > tm_after_site) {
      free(struct_after_site);
    } else {
      replace_sec_struct(&oligo->template_mispriming_own_struct, struct_after_site);
    }
  }
  if (oligo->template_mispriming_other > 0.0)
    replace_sec_struct(&oligo->template_mispriming_other_struct,
                              thal_template_part_struct(oligo_seq, strand_other, 
                                                      template_len, thal_args_template, &tm_before_site));
}

/* Calculate the secondary structures for selected primers */
static void
recalc_secondary_structures(const p3_global_settings *pa,
                            const seq_args *sa,
                            const dpal_arg_holder *dpal_holder,
                            const thal_arg_holder *thal_holder_primer,
                            const thal_arg_holder *thal_holder_intl,
                            p3retval *retval) {
  /* Number of oligos or pairs that are printed */
  int num_returned;

  /* Do we have a list of primers or pairs? */
  if (retval->output_type == primer_list) {
    /* For Primer Lists: Figure out how many primers are in
     * the array that can be printed. If more than needed,
     * set it to the number requested. */

    /* Get how many primers should be max. printed */
    num_returned = pa->num_return;
    if (num_returned > retval->left_list.num_oligos) {
      num_returned = retval->left_list.num_oligos;
    }
    for (int i = 0 ; i < num_returned ; i++) {
      recalc_oligo_sec_struct(&retval->left_list.oligos[i],0,pa,sa,dpal_holder,thal_holder_primer);
    }
    num_returned = pa->num_return;
    if (num_returned > retval->right_list.num_oligos) {
      num_returned = retval->right_list.num_oligos;
    }
    for (int i = 0 ; i < num_returned ; i++) {
      recalc_oligo_sec_struct(&retval->right_list.oligos[i],1,pa,sa,dpal_holder,thal_holder_primer);
    }
    num_returned = pa->num_return;
    if (num_returned > retval->intl_list.num_oligos) {
      num_returned = retval->intl_list.num_oligos;
    }
    for (int i = 0 ; i < num_returned ; i++) {
      recalc_oligo_sec_struct(&retval->intl_list.oligos[i],2,pa,sa,dpal_holder,thal_holder_intl);
    }
  } else {
    /* Get how many pairs are printed */
    num_returned = retval->best_pairs.num_pairs;
    for (int i = 0 ; i < num_returned ; i++) {
      recalc_oligo_sec_struct(retval->best_pairs.pairs[i].left,0,pa,sa,dpal_holder,thal_holder_primer);
      recalc_oligo_sec_struct(retval->best_pairs.pairs[i].right,1,pa,sa,dpal_holder,thal_holder_primer);
      recalc_pair_sec_struct(&retval->best_pairs.pairs[i],pa,sa,dpal_holder,thal_holder_primer);
      if (retval->intl_list.num_oligos > 0) {
        recalc_oligo_sec_struct(retval->best_pairs.pairs[i].intl,2,pa,sa,dpal_holder,thal_holder_intl);
      }
    }
  }
}

/* Draw the structures of an oligo for the _STRUCT tags, if their value is
   above 0: dimers with itself, hairpin and, for primers, template mispriming.
   For dimers and hairpin the value of the drawing replaces the one of the
   search, so a difference between them shows up in the output. */
static void
recalc_oligo_sec_struct(primer_rec *oligo,
                         const int oligo_type,  /* left 0, right 1, intl 2 */
                         const p3_global_settings *pa,
                         const seq_args *sa,
                         const dpal_arg_holder *dpal_holder,
                         const thal_arg_holder *thal_holder) {
  char full_seq[THAL_MAX_ALIGN+1], full_seq_revcomp[THAL_MAX_ALIGN+1];
  int overhang_len;
  /* full_seq is the oligo as it is printed, 5' to 3', a primer with its
     overhang; full_seq_revcomp is its reverse complement */
  if (oligo_type == 0) {   /*left */
    if (NULL != sa->overhang_left) {
      overhang_len = strlen(sa->overhang_left);
      strcpy(full_seq, sa->overhang_left);
      _pr_shift_substr(sa->trimmed_seq, oligo->start, oligo->length,
                       overhang_len, full_seq);
    } else {
      _pr_substr(sa->trimmed_seq, oligo->start, oligo->length, full_seq);
    }
    p3_reverse_complement(full_seq, full_seq_revcomp);
  } else if (oligo_type == 2) {   /* intl */
    /* full_seq is the printed oligo: PRIMER_INTERNAL_REV_COMP_G_RICH may
       print the reverse complement of the template */
    if (oligo->is_revcomp) {
      _pr_substr(sa->trimmed_seq, oligo->start, oligo->length, full_seq_revcomp);
      p3_reverse_complement(full_seq_revcomp, full_seq);
    } else {
      _pr_substr(sa->trimmed_seq, oligo->start, oligo->length, full_seq);
      p3_reverse_complement(full_seq, full_seq_revcomp);
    }
  } else {  /* right */
    _pr_substr(sa->trimmed_seq, oligo->start - oligo->length + 1,
                 oligo->length, full_seq_revcomp);

    if (NULL != sa->overhang_right) {
      overhang_len = strlen(sa->overhang_right);
      _pr_shift_substr(sa->overhang_right_revcomp, 0, overhang_len, oligo->length, full_seq_revcomp);
    }
    p3_reverse_complement(full_seq_revcomp, full_seq);
  }
  
  if (pa->thermodynamic_oligo_alignment==0) {
    dpal_results dpal_res_any, dpal_res_end;
    if (oligo->self_any > 0.0) {
      dpal((const unsigned char *) full_seq, (const unsigned char *) full_seq_revcomp, 
           dpal_holder->local, DPM_STRUCT, &dpal_res_any);
      check_dpal_res(&dpal_res_any);
      oligo->self_any = dpal_res_any.score / PR_ALIGN_SCORE_PRECISION;
      replace_sec_struct(&oligo->self_any_struct, dpal_res_any.sec_struct);
    }
    if (oligo->self_end > 0.0) {
      dpal((const unsigned char *) full_seq, (const unsigned char *) full_seq_revcomp, 
           dpal_holder->end, DPM_STRUCT, &dpal_res_end);
      check_dpal_res(&dpal_res_end);
      oligo->self_end = dpal_res_end.score / PR_ALIGN_SCORE_PRECISION;
      replace_sec_struct(&oligo->self_end_struct, dpal_res_end.sec_struct);
    }
  }
  /* Thermodynamic approach */
  if (pa->thermodynamic_oligo_alignment==1) {
    thal_results thal_res_any, thal_res_end1, thal_res_hairpin;
    if (oligo->self_any > 0.0 ) {
      thal((const unsigned char *) full_seq, (const unsigned char *) full_seq, 
           thal_holder->any, THL_STRUCT, &thal_res_any);
      if (thal_res_any.tm == THAL_ERROR_SCORE) {
        handle_thal_error(&thal_res_any);
      }
      oligo->self_any = thal_res_any.tm;
      replace_sec_struct(&oligo->self_any_struct, thal_res_any.sec_struct);
    }
    if (oligo->self_end > 0.0) {
      thal((const unsigned char *) full_seq, (const unsigned char *) full_seq, 
           thal_holder->end1, THL_STRUCT, &thal_res_end1);
      if (thal_res_end1.tm == THAL_ERROR_SCORE) {
        handle_thal_error(&thal_res_end1);
      }
      oligo->self_end = thal_res_end1.tm;
      replace_sec_struct(&oligo->self_end_struct, thal_res_end1.sec_struct);
    }
    if (oligo->hairpin_th > 0.0 ) {
      thal((const unsigned char *) full_seq, (const unsigned char *) full_seq, 
            thal_holder->hairpin, THL_STRUCT, &thal_res_hairpin);
      if (thal_res_hairpin.tm == THAL_ERROR_SCORE) {
        handle_thal_error(&thal_res_hairpin);
      }
      oligo->hairpin_th = thal_res_hairpin.tm;
      replace_sec_struct(&oligo->hairpin_struct, thal_res_hairpin.sec_struct);
    }
  }
  /* Template mispriming, thermodynamic approach; primers only */
  if (pa->thermodynamic_template_alignment == 1 && oligo_type != 2
      && oligo->template_mispriming_own != ALIGN_SCORE_UNDEF) {
    recalc_thal_template_mispriming_struct(oligo,
                                         oligo_type == 0 ? OT_LEFT : OT_RIGHT, sa,
                                         thal_use_end_for_template_mispriming
                                         ? thal_holder->end1
                                         : thal_holder->any);
  }
}

/* Draw the dimers of the two primers of a pair for the _STRUCT tags, if their
   value is above 0, and store the value of the drawing as well. The
   alignments are those of characterize_pair(); change both together. */
static void
recalc_pair_sec_struct(primer_pair *pair,
                       const p3_global_settings *pa,
                       const seq_args *sa,
                       const dpal_arg_holder *dpal_holder,
                       const thal_arg_holder *thal_holder_primer) {
  char left_full_seq[THAL_MAX_ALIGN+1], left_full_seq_revcomp[THAL_MAX_ALIGN+1];
  char right_full_seq_revcomp[THAL_MAX_ALIGN+1], right_full_seq[THAL_MAX_ALIGN+1];
  int overhang_len;

  /* The same sequences as in characterize_pair() */
  if (NULL != sa->overhang_left) {
    overhang_len = strlen(sa->overhang_left);
    strcpy(left_full_seq, sa->overhang_left);
    _pr_shift_substr(sa->trimmed_seq,
                     pair->left->start,
                     pair->left->length,
                     overhang_len,
                     left_full_seq);
  } else {
    _pr_substr(sa->trimmed_seq,
               pair->left->start,
               pair->left->length,
               left_full_seq);
  }
  _pr_substr(sa->trimmed_seq,
             pair->right->start - pair->right->length + 1,
             pair->right->length,
             right_full_seq_revcomp);
  if (NULL != sa->overhang_right) {
    overhang_len = strlen(sa->overhang_right);
    _pr_shift_substr(sa->overhang_right_revcomp, 0, overhang_len, pair->right->length, right_full_seq_revcomp);
  }
  p3_reverse_complement(left_full_seq, left_full_seq_revcomp);
  p3_reverse_complement(right_full_seq_revcomp, right_full_seq);

  if(pa->thermodynamic_oligo_alignment==0) {
    dpal_results dpal_res_any, dpal_res_end, dpal_res_end2;
    dpal_res_end2.sec_struct = NULL;
    if (pair->compl_any > 0.0) {
      dpal((const unsigned char *) left_full_seq, (const unsigned char *) right_full_seq_revcomp, dpal_holder->local, DPM_STRUCT, &dpal_res_any);
      check_dpal_res(&dpal_res_any);
      pair->compl_any = dpal_res_any.score / PR_ALIGN_SCORE_PRECISION;
      replace_sec_struct(&pair->compl_any_struct, dpal_res_any.sec_struct);
    }
    if (pair->compl_end > 0.0) {
      dpal((const unsigned char *) left_full_seq, (const unsigned char *) right_full_seq_revcomp, dpal_holder->end, DPM_STRUCT, &dpal_res_end);
      check_dpal_res(&dpal_res_end);
      pair->compl_end = dpal_res_end.score / PR_ALIGN_SCORE_PRECISION;
      replace_sec_struct(&pair->compl_end_struct, dpal_res_end.sec_struct);
      dpal((const unsigned char *) right_full_seq, (const unsigned char *) left_full_seq_revcomp, dpal_holder->end, DPM_STRUCT, &dpal_res_end2);
      check_dpal_res(&dpal_res_end2);
      if (dpal_res_end2.score / PR_ALIGN_SCORE_PRECISION > pair->compl_end){
        pair->compl_end = dpal_res_end2.score / PR_ALIGN_SCORE_PRECISION;
        replace_sec_struct(&pair->compl_end_struct, dpal_res_end2.sec_struct);
      } else {
        if (dpal_res_end2.sec_struct != NULL) {
          free(dpal_res_end2.sec_struct);
          dpal_res_end2.sec_struct = NULL;
        }
      }
    }
  } else {
    /* thermodynamical approach */
    thal_results thal_res_any, thal_res_end1, thal_res_end2;
    thal_res_any.sec_struct = NULL;
    thal_res_end1.sec_struct = NULL;
    thal_res_end2.sec_struct = NULL;
    if (pair->compl_any > 0.0) {
      thal((const unsigned char *) left_full_seq, (const unsigned char *) right_full_seq, thal_holder_primer->any, THL_STRUCT, &thal_res_any);
      if (thal_res_any.tm == THAL_ERROR_SCORE) {
        handle_thal_error(&thal_res_any);
      }
      pair->compl_any = thal_res_any.tm;
      replace_sec_struct(&pair->compl_any_struct, thal_res_any.sec_struct);
    }
    if (pair->compl_end > 0.0) {
      thal((const unsigned char *) left_full_seq, (const unsigned char *) right_full_seq, thal_holder_primer->end1, THL_STRUCT, &thal_res_end1);
      if (thal_res_end1.tm == THAL_ERROR_SCORE) {
        handle_thal_error(&thal_res_end1);
      }
      pair->compl_end = thal_res_end1.tm;
      replace_sec_struct(&pair->compl_end_struct, thal_res_end1.sec_struct);
      thal((const unsigned char *) left_full_seq, (const unsigned char *) right_full_seq, thal_holder_primer->end2, THL_STRUCT, &thal_res_end2);
      if (thal_res_end2.tm == THAL_ERROR_SCORE) {
        handle_thal_error(&thal_res_end2);
      }
      if (pair->compl_end < thal_res_end2.tm) {
        pair->compl_end = thal_res_end2.tm;
        replace_sec_struct(&pair->compl_end_struct, thal_res_end2.sec_struct);
      } else {
        if (thal_res_end2.sec_struct != NULL) {
          free(thal_res_end2.sec_struct);
          thal_res_end2.sec_struct = NULL;
        }
      }
    }
  }
}


/* Return 1 if sa->sequence has length bases from first (0-based) on,
   otherwise 0 */
static int
is_in_sequence(const seq_args *sa, int first, int length)
{
  if (NULL == sa->sequence) {
    return 0;
  }
  return first >= 0 && first <= (int) strlen(sa->sequence) - length;
}

/* See libprimer3.h for the next five functions. Each has its own static
   buffer. */
char *
pr_left_overhang_sequence(const seq_args *sa,
    const primer_rec *oligo)
{
  static P3_THREAD_LOCAL char full_seq[THAL_MAX_ALIGN+1];
  int overhang_len;
  if (NULL == sa || NULL == oligo
      || !is_in_sequence(sa, sa->incl_start + oligo->start, oligo->length)) {
    return NULL;
  }
  if (NULL != sa->overhang_left) {
    overhang_len = strlen(sa->overhang_left);
    _pr_substr(sa->overhang_left, 0, overhang_len, full_seq);
  } else {
    overhang_len = 0;
  }
  _pr_shift_substr(sa->sequence, sa->incl_start + oligo->start,
                   oligo->length, overhang_len, full_seq);
  return &full_seq[0];
}


char *
pr_oligo_sequence(const seq_args *sa,
    const primer_rec *oligo)
{
  static P3_THREAD_LOCAL char oligo_seq[THAL_MAX_ALIGN+1];
  if (NULL == sa || NULL == oligo
      || !is_in_sequence(sa, sa->incl_start + oligo->start, oligo->length)) {
    return NULL;
  }
  _pr_substr(sa->sequence, sa->incl_start + oligo->start, oligo->length, oligo_seq);
  return &oligo_seq[0];
}

char *
pr_right_overhang_sequence(const seq_args *sa,
    const primer_rec *oligo)
{
  static P3_THREAD_LOCAL char full_seq[THAL_MAX_ALIGN+1], oligo_seq[THAL_MAX_ALIGN+1];
  int first, overhang_len;
  if (NULL == sa || NULL == oligo) {
    return NULL;
  }
  first = sa->incl_start + oligo->start - oligo->length + 1;
  if (!is_in_sequence(sa, first, oligo->length)) {
    return NULL;
  }
  _pr_substr(sa->sequence, first, oligo->length, full_seq);
  p3_reverse_complement(full_seq,oligo_seq);
  if (NULL != sa->overhang_right) {
    overhang_len = strlen(sa->overhang_right);
    _pr_substr(sa->overhang_right, 0, overhang_len, full_seq);
  } else {
    overhang_len = 0;
  }
  _pr_shift_substr(oligo_seq, 0, oligo->length, overhang_len, full_seq);
  return &full_seq[0];
}

char *
pr_right_sequence(const seq_args *sa,
    const primer_rec *oligo)
{
  static P3_THREAD_LOCAL char site_seq[THAL_MAX_ALIGN+1], oligo_seq[THAL_MAX_ALIGN+1];
  int first;
  if (NULL == sa || NULL == oligo) {
    return NULL;
  }
  first = sa->incl_start + oligo->start - oligo->length + 1;
  if (!is_in_sequence(sa, first, oligo->length)) {
    return NULL;
  }
  _pr_substr(sa->sequence, first, oligo->length, site_seq);
  p3_reverse_complement(site_seq,oligo_seq);
  return &oligo_seq[0];
}

char *
pr_revcomp_intl_sequence(const seq_args *sa,
    const primer_rec *oligo)
{
  static P3_THREAD_LOCAL char site_seq[THAL_MAX_ALIGN+1], oligo_seq[THAL_MAX_ALIGN+1];
  if (NULL == sa || NULL == oligo
      || !is_in_sequence(sa, sa->incl_start + oligo->start, oligo->length)) {
    return NULL;
  }
  _pr_substr(sa->sequence, sa->incl_start + oligo->start, oligo->length, site_seq);
  p3_reverse_complement(site_seq,oligo_seq);
  return &oligo_seq[0];
}

/* Compute the dimer of an oligo with itself by dpal: set oligo->self_any and
   oligo->self_end (scores) and check the limits. If self_any is above its
   limit, self_end is not computed, unless must_use is set. full_seq is the
   oligo with its overhang, 5' to 3', full_seq_revcomp its reverse
   complement. */
static void
dpal_oligo_compl(primer_rec *oligo,
              const args_for_one_oligo_or_primer *oligo_args,
              oligo_stats *oligo_stats,
              const dpal_arg_holder *dpal_holder,
              const char *full_seq,
              const char *full_seq_revcomp)
{
   oligo->self_any = dpal_align(full_seq, full_seq_revcomp, dpal_holder->local);
   if (oligo->self_any > oligo_args->max_self_any) {
      op_set_high_self_any(oligo);
      oligo_stats->self_any++;
      /* Matters only for a check that runs after the list is complete, in the
         pair search or in complete_oligo_stats(). While a list is being
         filled, ok gets its value at the end. */
      oligo_stats->ok--;
      if (!oligo->must_use) return;
   }
   
   oligo->self_end = dpal_align(full_seq, full_seq_revcomp, dpal_holder->end);
   if (oligo->self_end > oligo_args->max_self_end) {
      op_set_high_self_end(oligo);
      oligo_stats->self_end++;
      oligo_stats->ok--;
      if (!oligo->must_use) return;
   }
}

/* The same by thal(); the values are melting temperatures in C. thal() needs
   no reverse complement: pass the oligo itself twice. */
static void
thal_oligo_compl(primer_rec *oligo,
                    const args_for_one_oligo_or_primer *oligo_args,
                    oligo_stats *oligo_stats,
                    const thal_arg_holder *thal_holder,
                    const char *full_seq,
                    const char *revc_oligo_seq)
{
   oligo->self_any = thal_align(full_seq, revc_oligo_seq, thal_holder->any);
   if(oligo->self_any > oligo_args->max_self_any_th) { 
      op_set_high_self_any(oligo);
      oligo_stats->self_any++;
      oligo_stats->ok--;
      if (!oligo->must_use) return;
   }  
   oligo->self_end = thal_align(full_seq, revc_oligo_seq, thal_holder->end1);  
   if(oligo->self_end > oligo_args->max_self_end_th){  
      op_set_high_self_end(oligo);
      oligo_stats->self_end++;
      oligo_stats->ok--;
      if (!oligo->must_use) return;
   }   
}

/* The same for the hairpin of an oligo: sets oligo->hairpin_th (Tm in C) */
static void 
thal_oligo_hairpin(primer_rec *oligo,
              const args_for_one_oligo_or_primer *oligo_args,
              oligo_stats *oligo_stats,
              const thal_arg_holder *thal_holder,
              const char *full_seq)
{
   oligo->hairpin_th = thal_align(full_seq, full_seq, thal_holder->hairpin);
   if(oligo->hairpin_th > oligo_args->max_hairpin_th) {
      op_set_high_hairpin_th(oligo);
      oligo_stats->hairpin_th++;
      oligo_stats->ok--;
      return;
   }
}

/* Find the best binding of a left or right primer outside its own site in the
   template by dpal, set oligo->template_mispriming_own and
   template_mispriming_other (scores) and check the limit. first and last are
   the leftmost and rightmost base of the primer, 0-based in trimmed_seq;
   site_seq is the template there and site_seq_revcomp its reverse complement,
   so a right primer is site_seq_revcomp. */
static void
dpal_primer_mispriming_to_template(primer_rec *oligo,
                              const p3_global_settings *pa,
                              const seq_args *sa,
                              oligo_type oligo_type,
                              oligo_stats *oligo_stats,
                              int first,
                              int last,
                              const char *site_seq,
                              const char *site_seq_revcomp,
                              const dpal_args *dpal_args
                              )
{
  const char *oligo_seq;
  char *strand_own_revcomp, *strand_other_revcomp;
  int site_new_first, template_len;
  int debug_level = 0;
  int site_first, site_last;
                  /* The site of the oligo in strand_own_revcomp, 0-based in the
                     full sequence; for a right primer in
                     upcased_seq_revcomp. */

  char   saved_base;
  double score_before_site;

  template_len = strlen(sa->upcased_seq);
  site_first = sa->incl_start + first;
  site_last = sa->incl_start + last;

  /* dpal looks for similar bases: strand_own_revcomp is the strand that reads
     like the primer. thal_template_strands() has to choose the other one,
     because thal() looks for complementary bases. In both cases
     template_mispriming_own stands for the strand that the primer binds at its
     own site. */
  if (oligo_type == OT_LEFT) {
    oligo_seq = &site_seq[0];
    strand_own_revcomp = &sa->upcased_seq[0];
    strand_other_revcomp = &sa->upcased_seq_revcomp[0];
  } else {  /* oligo_type == OT_RIGHT */
    if (debug_level)
      fprintf(stderr, "first_untrimmed = %d, last_untrimmed = %d\n",
              site_first, site_last);
    oligo_seq = &site_seq_revcomp[0];
    strand_own_revcomp = &sa->upcased_seq_revcomp[0];
    strand_other_revcomp = &sa->upcased_seq[0];
    /* We need to adjust site_first and site_last so that
       they are correct in the reverse-complemented
       sequence.
    */
    site_new_first = (template_len - site_last) - 1;
    site_last  = (template_len - site_first) - 1;
    site_first = site_new_first;
  }

  /* 1. Align to the template 5' of the oligo. The end mark is written into
     upcased_seq or upcased_seq_revcomp of sa, so the base must be put back. */
  saved_base = strand_own_revcomp[site_first];
  strand_own_revcomp[site_first] = '\0';

  score_before_site = dpal_align(oligo_seq, strand_own_revcomp, dpal_args);

  if (debug_level) {
    if (oligo_type == OT_LEFT) fprintf(stderr, "\n************ OLIGO = LEFT\n");
    else fprintf(stderr,              "\n************ OLIGO = RIGHT\n");
    fprintf(stderr, "first_untrimmed = %d, last_untrimmed = %d,first = %d, last = %d\n",
            site_first, site_last, first, last);

    fprintf(stderr, "5' of oligo: Score %f aligning %s against %s\n\n", score_before_site,
            oligo_seq, strand_own_revcomp);
  }

  strand_own_revcomp[site_first] = saved_base;

  /* 2. Align to the template 3' of the oligo. */
  oligo->template_mispriming_own
    = dpal_align(oligo_seq, &strand_own_revcomp[0] + site_last + 1, dpal_args);

  if (debug_level)
    fprintf(stderr, "3' of oligo Score %f aligning %s against %s\n\n",
            oligo->template_mispriming_own, oligo_seq, &strand_own_revcomp[0] + site_last + 1);

  /* 3. Take the max of 1. and 2. */
  if (score_before_site > oligo->template_mispriming_own)
    oligo->template_mispriming_own = score_before_site;

  /* 4. Align to the other strand, where the primer has no own site. */
  oligo->template_mispriming_other
    = dpal_align(oligo_seq, strand_other_revcomp, dpal_args);

  if (debug_level)
    fprintf(stderr, "other strand Score %f aligning %s against %s\n\n",
            oligo->template_mispriming_other, oligo_seq, strand_other_revcomp);

  if (pa->primer_args.max_template_mispriming >= 0) {
    if (oligo_max_template_mispriming(oligo)
        > pa->primer_args.max_template_mispriming) {
      op_set_high_template_mispriming(oligo);
      if (OT_LEFT == oligo_type || OT_RIGHT == oligo_type ) {
        oligo_stats->template_mispriming++;
        oligo_stats->ok--;
      } else {
        PROGRAM_ERROR("unknown oligo type");
      }
    } else {
      /* This oligo is ok, mark it so we do not do this check again. */
      oligo->template_mispriming_ok = 1;
    }
  }
}

/* The same by thal(); the values are melting temperatures in C. */
static void
thal_primer_mispriming_to_template(primer_rec *oligo,
                                      const p3_global_settings *pa,
                                      const seq_args *sa,
                                      oligo_type oligo_type,
                                      oligo_stats *oligo_stats,
                                      int first,
                                      int last,
                                      const char *site_seq,
                                      const char *site_seq_revcomp,
                                      const thal_args *thal_args_template)
{   
   const char *oligo_seq;
   char *strand_own, *strand_other;
   int debug_level = 0;
   int site_first, site_last;
   /* The site of the oligo in strand_own, 0-based in the full sequence */

   char   saved_base;
   double  tm_before_site;
   
   thal_template_strands(sa, oligo_type, first, last, site_seq, site_seq_revcomp, &oligo_seq, &strand_own,
                            &strand_other, &site_first, &site_last);
   
   /* 1. Align to strand_own before the site of the primer. */
   saved_base = strand_own[site_first];
   strand_own[site_first] = '\0';
   
   tm_before_site = thal_align(oligo_seq, strand_own, thal_args_template);
     
   if (debug_level) {
        if (oligo_type == OT_LEFT) fprintf(stdout, "\n************ OLIGO = LEFT\n");
        else fprintf(stdout,              "\n************ OLIGO = RIGHT\n");
        fprintf(stdout, "first_untrimmed = %d, last_untrimmed = %d, first = %d, last = %d\n",
                site_first, site_last, first, last);
        
        fprintf(stdout, "5' of oligo: Score %f aligning %s against %s\n\n", tm_before_site,
                oligo_seq, strand_own);
   }
   strand_own[site_first] = saved_base;
   
   /* 2. Align to strand_own after the site. */
   oligo->template_mispriming_own
     = thal_align(oligo_seq, &strand_own[0] + site_last + 1, thal_args_template);
   
   if (debug_level)
     fprintf(stdout, "3' of oligo Score %f aligning %s against %s\n\n",
             oligo->template_mispriming_own, oligo_seq, &strand_own[0] + site_last + 1);
   
   /* 3. Take the max of 1. and 2. */
   if (tm_before_site > oligo->template_mispriming_own)
     oligo->template_mispriming_own = tm_before_site;
   
   /* 4. Align to the other strand, where the primer has no own site. */
   oligo->template_mispriming_other
     = thal_align(oligo_seq, strand_other, thal_args_template);
   
   if (debug_level)
     fprintf(stdout,
             "In primer_mispriming_to_template_thermod\n"
             " other strand Score %f aligning %s against %s\n\n",
             oligo->template_mispriming_other, oligo_seq, strand_other);

   if (pa->primer_args.max_template_mispriming_th >= 0) {
     if (oligo_max_template_mispriming_thermod(oligo)
         > pa->primer_args.max_template_mispriming_th) {
       op_set_high_template_mispriming(oligo);
       if (OT_LEFT == oligo_type || OT_RIGHT == oligo_type ) {
         oligo_stats->template_mispriming++;
         oligo_stats->ok--;
       } else {
         PROGRAM_ERROR("unknown oligo type");
       }
     } else {
       /* This oligo is ok, mark it so we do not do this check again. */
       oligo->template_mispriming_ok = 1;
     }
   }
}

/* Get the place of an oligo in the template: *first and *last are its
   leftmost and rightmost base, 0-based in trimmed_seq, site_seq is the template
   there and site_seq_revcomp the reverse complement. So a left primer is
   site_seq, a right primer site_seq_revcomp and an internal oligo site_seq, or
   site_seq_revcomp with is_revcomp; all without overhang. Both need
   MAX_PRIMER_LENGTH + 1 bytes. */
static void
get_site_seq(primer_rec *oligo,
                                   const seq_args *sa,
                                   oligo_type oligo_type,  
                                   int *first, int *last,
                                   char *site_seq, char *site_seq_revcomp)
{
  *first =  (OT_LEFT == oligo_type || OT_INTL == oligo_type)
    ? oligo->start
    : oligo->start - oligo->length + 1;
  *last  =  (OT_LEFT == oligo_type || OT_INTL == oligo_type)
    ? oligo->start + oligo->length - 1
    : oligo->start;

  _pr_substr(sa->trimmed_seq, *first, oligo->length, site_seq);
  p3_reverse_complement(site_seq, site_seq_revcomp);
}

/* Compare an oligo with every sequence of its library by dpal and check the
   limit. oligo->repeat_sim.scores gets one score per sequence, multiplied by
   the weight of the sequence; max_index and min_index are the indexes of the
   highest and the lowest one. scores is allocated here and freed by
   free_oligo_repeat_sim_scores(); without a library it stays NULL. After a
   score above the limit the others stay undefined, unless must_use is set. */
static void
oligo_repeat_library_mispriming(primer_rec *oligo,
                                const p3_global_settings *pa,
                                const seq_args *sa,
                                oligo_type oligo_type,
                                oligo_stats *oligo_stats,
                                const dpal_arg_holder *dpal_holder,
                                pr_append_str *glob_err)
{
  char
    site_seq[MAX_PRIMER_LENGTH+1],  /* Template at the site of the oligo */
    site_seq_revcomp[MAX_PRIMER_LENGTH+1];  /* Its reverse complement */

  double score_weighted;
  const seq_lib *seq_lib;
  int i;
  int first, last; /* Indexes of first and last bases of the oligo in
                     sa->trimmed_seq, that is, WITHIN THE INCLUDED
                     REGION. */
  double   score_min, score_max;
  double max_repeat_sim;

  /* First, check the oligo against the repeat library. */
  if (OT_INTL == oligo_type) {
    seq_lib = pa->intl_args.seq_lib;
    max_repeat_sim = pa->intl_args.max_repeat_sim;
  } else {
    seq_lib = pa->primer_args.seq_lib;
    max_repeat_sim = pa->primer_args.max_repeat_sim;
  }

  get_site_seq(oligo, sa, oligo_type, &first, &last, site_seq, site_seq_revcomp);

  /*
   * Calculate maximum similarity to sequences from user defined repeat
   * library. Compare it with maximum allowed repeat similarity.
   */

  if (seq_lib_num_seqs(seq_lib) > 0) {
    /* Library exists and is non-empty. */

    oligo->repeat_sim.scores =
      (double *) pr_safe_malloc(seq_lib->num_seqs * sizeof(double));
    oligo->repeat_sim.max_index = oligo->repeat_sim.min_index = 0;
    score_max = score_min = 0.0;
    oligo->repeat_sim.library_seq_name = seq_lib->names[0];

    /* The library holds each sequence twice, as given and as its reverse
       complement. Left primers and internal oligos are compared with seqs[i],
       right primers with the opposite strand of the same entry. So two high
       scores with the same i mean that the pair could amplify this sequence,
       see pair_repeat_sim(). */
    for (i = 0; i < seq_lib->num_seqs; i++) {
      if (OT_LEFT == oligo_type)
        score_weighted = seq_lib->weights[i] *
          dpal_align(site_seq, seq_lib->seqs[i],
                (pa->lib_ambiguity_codes_consensus
                 ? dpal_holder->local_end_ambig
                 : dpal_holder->local_end));

      else if (OT_INTL == oligo_type)
        score_weighted = seq_lib->weights[i] *
          dpal_align(site_seq, seq_lib->seqs[i],
                (pa->lib_ambiguity_codes_consensus
                 ? dpal_holder->local_ambig
                 : dpal_holder->local));

      else
        score_weighted = seq_lib->weights[i] *
          dpal_align(site_seq_revcomp, seq_lib->seqs_revcomp[i],
                (pa->lib_ambiguity_codes_consensus
                 ? dpal_holder->local_end_ambig
                 : dpal_holder->local_end));

      if (score_weighted > SHRT_MAX || score_weighted < SHRT_MIN) {
        /* Cannot happen with the weights that p3_seq_lib.c accepts (up to
           100): a score is at most MAX_PRIMER_LENGTH */
        pr_append_new_chunk( glob_err,
         "Out of range error occurred calculating match to repeat library");
        return;
      }
      oligo->repeat_sim.scores[i] = score_weighted;
      if(score_weighted > score_max){
        score_max = score_weighted;
        oligo->repeat_sim.max_index = i;
        oligo->repeat_sim.library_seq_name = seq_lib->names[i];
      }
      if (i == 0 || score_weighted < score_min) {
        score_min = score_weighted;
        oligo->repeat_sim.min_index = i;
      }

      if (score_weighted > max_repeat_sim) {
        op_set_high_repeat_sim(oligo);
        oligo_stats->repeat_sim++;
        oligo_stats->ok--;
        if (!oligo->must_use) return;
      } /* if score_weighted > max_repeat_sim */
    } /* for */
  } /* if library exists and is non-empty */
  /* End of checking against the repeat library */  
}

/* Compute the template mispriming of a left or right primer by dpal or, with
   thermodynamic_template_alignment=1, by thal(), and check the limit. The
   values stay ALIGN_SCORE_UNDEF for an internal oligo, and if no limit or
   weight needs them. */
static void
oligo_template_mispriming(primer_rec *oligo,
                          const p3_global_settings *pa,
                          const seq_args *sa,
                          oligo_type oligo_type,
                          oligo_stats *oligo_stats,
                          const dpal_args *dpal_args,
                          const thal_args *thal_args_template)
{
  char
    site_seq[MAX_PRIMER_LENGTH+1],  /* Template at the site of the oligo */
    site_seq_revcomp[MAX_PRIMER_LENGTH+1];  /* Its reverse complement */

  int first, last; /* Indexes of first and last bases of the oligo in
                     sa->trimmed_seq, that is, WITHIN THE INCLUDED
                     REGION. */
  
  /* Check if we already did this and the oligo was ok. */
  if (oligo->template_mispriming_ok) {
    return;
  }

  get_site_seq(oligo, sa, oligo_type, &first, &last, site_seq, site_seq_revcomp);

  /* Calculate maximum similarity to ectopic sites in the template. */
  if (oligo_type == OT_RIGHT || oligo_type == OT_LEFT) {
    if (pa->thermodynamic_template_alignment == 0 && dpal_need_template_mispriming(pa))
      dpal_primer_mispriming_to_template(oligo, pa, sa, oligo_type,
                                    oligo_stats, first,
                                    last, site_seq, site_seq_revcomp, dpal_args);
    if (pa->thermodynamic_template_alignment == 1 && thal_need_template_mispriming(pa))
      thal_primer_mispriming_to_template(oligo, pa, sa, oligo_type,
                                            oligo_stats, first,
                                            last, site_seq, site_seq_revcomp, thal_args_template);
  }
}

/* Return the highest sum of the library scores of both primers for the same
   sequence, or 0 without a library, and point pair->library_seq_name to the
   name of that sequence. Both primers must have their scores already, see
   oligo_repeat_library_mispriming(). */
static double
pair_repeat_sim(primer_pair *pair,
                const p3_global_settings *pa) {
  int i, num_seqs;
  double score_sum_max, score_sum;
  primer_rec *left, *right;

  left = pair->left;
  right = pair->right;

  score_sum_max = 0.0;
  num_seqs = seq_lib_num_seqs(pa->primer_args.seq_lib);
  if (num_seqs == 0) {
    return 0.0;
  }
  pair->library_seq_name =  pa->primer_args.seq_lib->names[0] ;
  for (i = 0; i < num_seqs; i++) {
    score_sum = left->repeat_sim.scores[i] + right->repeat_sim.scores[i];
    if (score_sum > score_sum_max) {
      score_sum_max = score_sum;
      pair->library_seq_name =  pa->primer_args.seq_lib->names[i] ;
    }
  }
  return score_sum_max;
}

/* Set the two stop codons in the reading frame of sa->start_codon_pos, which
   must be set: stop_codon_pos is the first one to the right of the start
   codon, upstream_stop_codon_pos the first one to the left. Only the included
   region is searched, but both are 0-based in the full sequence, unlike the
   positions of the oligos; -1 if there is none. Only stop_codon_pos is
   printed (PRIMER_STOP_CODON_POSITION). */
static void
set_retval_both_stop_codons(const seq_args *sa, p3retval *retval) {
  retval->upstream_stop_codon_pos = find_stop_codon(sa->trimmed_seq,
                                                sa->start_codon_pos, -1);
  if (retval->upstream_stop_codon_pos != -1) {
    retval->upstream_stop_codon_pos += sa->incl_start;
  }
  retval->stop_codon_pos = find_stop_codon(sa->trimmed_seq,
                                             sa->start_codon_pos,  1);
  if (retval->stop_codon_pos != -1) {
    retval->stop_codon_pos += sa->incl_start;
  }
}

/*
 * 'seq' is the sequence in which to find the stop codon.
 * 'start_codon_pos' is the position of a start codon.
 *
 * There are two modes depending on 'direction'.
 *
 * If direction is 1:
 *
 * Return the index of the first stop codon to the right of
 * 'start_codon_pos' in 'seq' (in same frame).
 * If there is no such stop codon return -1.
 *
 * If direction is -1:
 *
 * If 'start_codon_pos' is negative then return -1.
 * Otherwise return the index of the first stop codon to the left of
 * 'start_codon_pos'.
 * If there is no such stop codon return -1.
 *
 * Note: we don't insist that the start codon be ATG, since in some
 * cases the caller will not have the full sequence in 'seq', nor even
 * know the position of the start codon relative to seq.
 */
static int
find_stop_codon(const char* seq,
                int start_codon_pos,
                int direction) {
  const char *codon, *base_ptr;
  int codon_step = 3 * direction;
  int seq_len = strlen(seq);

  if (seq_len < 3)
    return -1;  /* no codon fits */
  PROGRAM_CHECK(start_codon_pos <= (seq_len - 3));

  if (start_codon_pos < 0) {
    if (direction == 1) {
      start_codon_pos = ((start_codon_pos % 3) + 3) % 3;  /* same reading frame, >= 0 */
    } else {
      return -1;
    }
  }

  for (codon = &seq[start_codon_pos];
       codon >= &seq[0]
         && *codon
         && *(codon + 1)
         && *(codon + 2);
       codon += codon_step) {
    if ('T' != *codon && 't' != *codon) continue;
    base_ptr = codon + 1;
    if ('A' == *base_ptr || 'a' == *base_ptr) {
      base_ptr++;
      if  ('G' == *base_ptr || 'g' == *base_ptr || 'A' == *base_ptr || 'a' == *base_ptr)
        return codon - &seq[0];
    } else if ('G' == *base_ptr || 'g' == *base_ptr) {
      base_ptr++;
      if ('A' == *base_ptr || 'a' == *base_ptr)
        return codon - &seq[0];
    }
  }
  return -1;
}

int
strcmp_nocase(const char *text1, const char *text2)
{
  static P3_THREAD_LOCAL char swapped_case[UCHAR_MAX + 1];
  static P3_THREAD_LOCAL int swapped_case_filled = 0;
  int i;
  const char *text1_ptr, *text2_ptr;

  if(swapped_case_filled != 1){
    for(i = 0; i <= UCHAR_MAX; i++) swapped_case[i] = i;
    i = 'a'; swapped_case[i] = 'A'; i = 'b'; swapped_case[i] = 'B'; i = 'c'; swapped_case[i] = 'C';
    i = 'A'; swapped_case[i] = 'a'; i = 'B'; swapped_case[i] = 'b'; i = 'C'; swapped_case[i] = 'c';
    i = 'd'; swapped_case[i] = 'D'; i = 'e'; swapped_case[i] = 'E'; i = 'f'; swapped_case[i] = 'F';
    i = 'D'; swapped_case[i] = 'd'; i = 'E'; swapped_case[i] = 'e'; i = 'F'; swapped_case[i] = 'f';
    i = 'g'; swapped_case[i] = 'G'; i = 'h'; swapped_case[i] = 'H'; i = 'i'; swapped_case[i] = 'I';
    i = 'G'; swapped_case[i] = 'g'; i = 'H'; swapped_case[i] = 'h'; i = 'I'; swapped_case[i] = 'i';
    i = 'k'; swapped_case[i] = 'K'; i = 'l'; swapped_case[i] = 'L'; i = 'm'; swapped_case[i] = 'M';
    i = 'K'; swapped_case[i] = 'k'; i = 'L'; swapped_case[i] = 'l'; i = 'M'; swapped_case[i] = 'm';
    i = 'n'; swapped_case[i] = 'N'; i = 'o'; swapped_case[i] = 'O'; i = 'p'; swapped_case[i] = 'P';
    i = 'N'; swapped_case[i] = 'n'; i = 'O'; swapped_case[i] = 'o'; i = 'P'; swapped_case[i] = 'p';
    i = 'q'; swapped_case[i] = 'Q'; i = 'r'; swapped_case[i] = 'R'; i = 's'; swapped_case[i] = 'S';
    i = 'Q'; swapped_case[i] = 'q'; i = 'R'; swapped_case[i] = 'r'; i = 'S'; swapped_case[i] = 's';
    i = 't'; swapped_case[i] = 'T'; i = 'u'; swapped_case[i] = 'U'; i = 'v'; swapped_case[i] = 'V';
    i = 'T'; swapped_case[i] = 't'; i = 'U'; swapped_case[i] = 'u'; i = 'V'; swapped_case[i] = 'v';
    i = 'w'; swapped_case[i] = 'W'; i = 'x'; swapped_case[i] = 'X'; i = 'y'; swapped_case[i] = 'Y';
    i = 'W'; swapped_case[i] = 'w'; i = 'X'; swapped_case[i] = 'x'; i = 'Y'; swapped_case[i] = 'y';
    i = 'z'; swapped_case[i] = 'Z'; i = 'Z'; swapped_case[i] = 'z'; i = 'j'; swapped_case[i] = 'J';
    i = 'J'; swapped_case[i] = 'j';
    swapped_case_filled = 1;
  }

  if(text1 == NULL || text2 == NULL) return 1;
  if(strlen(text1) != strlen(text2)) return 1;
  text1_ptr = text1; text2_ptr = text2;
  while(*text1_ptr != '\0' && *text1_ptr != '\n' && *text2_ptr != '\0' && *text2_ptr != '\n'){
    /* char may be signed; bytes from 0x80 must not give a negative index */
    i = (unsigned char) *text1_ptr;
    if(*text1_ptr == *text2_ptr || swapped_case[i] == *text2_ptr ) {text1_ptr++; text2_ptr++; continue;}

    return 1;
  }
  return 0;
}

static void
free_repeat_sim_score(p3retval *retval)
{
  int i;

  free_oligo_repeat_sim_scores(&retval->checked_oligo);
  free_oligo_repeat_sim_scores(&retval->best_checked_oligo);

  for (i = 0; i < retval->left_list.num_oligos; i++) {
    if (retval->left_list.oligos[i].repeat_sim.scores != NULL) {
      free(retval->left_list.oligos[i].repeat_sim.scores);
      retval->left_list.oligos[i].repeat_sim.scores = NULL;
    }
  }

  for (i = 0; i < retval->right_list.num_oligos; i++) {
    if (retval->right_list.oligos[i].repeat_sim.scores != NULL) {
      free(retval->right_list.oligos[i].repeat_sim.scores);
      retval->right_list.oligos[i].repeat_sim.scores = NULL;
    }
  }

  for (i = 0; i < retval->intl_list.num_oligos; i++) {
    if (retval->intl_list.oligos[i].repeat_sim.scores != NULL) {
      free(retval->intl_list.oligos[i].repeat_sim.scores);
      retval->intl_list.oligos[i].repeat_sim.scores = NULL;
    }
  }
}

static void
free_oligo_repeat_sim_scores(primer_rec *oligo) 
{ 
  if (oligo->repeat_sim.scores != NULL) { 
    free(oligo->repeat_sim.scores); 
    oligo->repeat_sim.scores = NULL;
  } 
}

/* If the base at three_prime_pos is a lower-case a, c, g or t, set the problem
   in oligo, count it and return 1; otherwise return 0. three_prime_pos is the
   3' end of the oligo, 0-based in masked_seq, a copy of the included region
   that keeps the case (trimmed_orig_seq or a masked one).
   Edited by T. Koressaar for lowercase masking.
   Function created/Added by Eric Reppo, July 9, 2002 */
static int
is_lowercase_masked(int three_prime_pos,
                    const char *masked_seq,
                    primer_rec *oligo,
                    oligo_stats *oligo_stats)
{
  const char* base_ptr = &masked_seq[three_prime_pos];
  if ('a' == *base_ptr || 'c' == *base_ptr ||'g' == *base_ptr || 't' == *base_ptr) {
    op_set_masked_3_prime(oligo);
    oligo_stats->masked_3_prime++;
    return 1;
  }
  return 0;
}

/* Return 1 if an oligo does not match the patterns for its first or last
   five bases, otherwise 0. Counts the failure; the caller sets the problem.
   A pattern is five IUPAC codes, or NULL if there is none.
   Edited by A. Untergasser */
static int
fails_must_match(const p3_global_settings *pa, primer_rec *oligo, oligo_stats *oligo_stats,
                  /* The oligo itself, 5' to 3', also for a right primer: */
                  const char *oligo_seq, char *must_match_three_prime, char *must_match_five_prime)
{
  const char *base_ptr;
  char *pattern_ptr;
  int last_five_pos = oligo->length - 5;
  if (must_match_five_prime != NULL) {
    base_ptr = oligo_seq;
    pattern_ptr = must_match_five_prime;
    for (int i = 0; i < 5; i++) {
      if (!base_matches_code(*base_ptr, *pattern_ptr)) {
        oligo_stats->must_match_fail++;
        return 1;
      }
      base_ptr++;
      pattern_ptr++;
    }
  }
  if (must_match_three_prime != NULL) {
    base_ptr = oligo_seq;
    pattern_ptr = must_match_three_prime;
    base_ptr = base_ptr + last_five_pos;
    for (int i = 0; i < 5; i++) {
      if (!base_matches_code(*base_ptr, *pattern_ptr)) {
        oligo_stats->must_match_fail++;
        return 1;
      }
      base_ptr++;
      pattern_ptr++;
                }
  }
  return 0;
}

/* Return 1 if base (A, C, G, T or N) is one of the bases that iupac_code
   stands for, otherwise 0. N on either side matches everything. */
static int base_matches_code(const char base, const char iupac_code) 
{
  char upper_base = base;
  char upper_code = iupac_code;
  /* Convert to uppercase */
  if(base >= 'a' && base <= 'z'){
    upper_base = ('A' + base - 'a');
  }
  if(iupac_code >= 'a' && iupac_code <= 'z'){
    upper_code = ('A' + iupac_code - 'a');
  }
  
  if ( upper_base == upper_code ) {
    return 1;
  }
  if (( upper_base == 'N') || (upper_code == 'N')) {
    return 1;
  }
  if (upper_base == 'A') {
    if ((upper_code == 'R') || (upper_code == 'W') || (upper_code == 'M') ||
        (upper_code == 'H') || (upper_code == 'D') || (upper_code == 'V')){
      return 1;
    }
  }
  if (upper_base == 'G') {
    if ((upper_code == 'R') || (upper_code == 'S') || (upper_code == 'K') ||
        (upper_code == 'B') || (upper_code == 'D') || (upper_code == 'V')){
      return 1;
    }
  }
  if (upper_base == 'C') {
    if ((upper_code == 'Y') || (upper_code == 'S') || (upper_code == 'M') ||
        (upper_code == 'B') || (upper_code == 'H') || (upper_code == 'V')){
      return 1;
    }
  }
  if (upper_base == 'T') {
    if ((upper_code == 'Y') || (upper_code == 'W') || (upper_code == 'K') ||
        (upper_code == 'B') || (upper_code == 'H') || (upper_code == 'D')){
      return 1;
    }
  }
  return 0;
}

/* Return 1 if the pattern does not have exactly five IUPAC codes, otherwise
   0. */
static int must_match_is_invalid(char *pattern_ptr) 
{
  int i = 0;
  char upper_code;
  while (*pattern_ptr != '\0') {
    /* First to UPPER letters */
    if ((*pattern_ptr >= 'a') && (*pattern_ptr <= 'z')){
      upper_code = ('A' + (*pattern_ptr) - 'a');
    } else {
      upper_code = *pattern_ptr;
    }
    /* Second check that it is in Range A-Z */
    if ((upper_code < 'A') || (upper_code > 'Z')){
      return 1;
    }
    /* Check it is NACTGRYWSMKBHDV */
    if ((upper_code == 'N') ||
        (upper_code == 'A') || (upper_code == 'C') ||
        (upper_code == 'T') || (upper_code == 'G') ||
        (upper_code == 'R') || (upper_code == 'Y') ||
        (upper_code == 'W') || (upper_code == 'S') ||
        (upper_code == 'M') || (upper_code == 'K') ||
        (upper_code == 'B') || (upper_code == 'H') ||
        (upper_code == 'D') || (upper_code == 'V')){
      pattern_ptr++;
      i++;
    } else {
      return 1;
    }
  }
  /* Check it is 5 letters */
  if (i != 5) {
    return 1;
  }
  return 0;
}

/* Put the length bases of seq from first on into part_copy. */
void
_pr_substr(const char *seq, int first, int length, char *part_copy)
{
  int i;
  for(i=first;i<first+length;i++)part_copy[i-first]=seq[i];
  part_copy[length]='\0';
}

/* Put the length bases of seq from first on into part_copy, from part_pos
   on. */
void
_pr_shift_substr(const char *seq, int first, int length, int part_pos, char *part_copy)
{
  int i;
  for(i=first;i<first+length;i++)part_copy[part_pos+i-first]=seq[i];
  part_copy[part_pos+length]='\0';
}

/* Reverse and complement the sequence seq and put the result in seq_revcomp.
   WARNING: It is up to the caller to ensure that seq_revcomp points to enough
   space. */
void
p3_reverse_complement(const char *seq, char *seq_revcomp)
{
  const char *base_ptr = seq;
  char *revcomp_ptr = seq_revcomp;

  while (*base_ptr != '\0') base_ptr++;
  base_ptr--;
  while (base_ptr >= seq) {
    switch (*base_ptr)
      {
      case 'A': *revcomp_ptr='T'; break;
      case 'C': *revcomp_ptr='G'; break;
      case 'G': *revcomp_ptr='C'; break;
      case 'T': *revcomp_ptr='A'; break;

      case 'B': *revcomp_ptr='V'; break;
      case 'D': *revcomp_ptr='H'; break;
      case 'H': *revcomp_ptr='D'; break;
      case 'V': *revcomp_ptr='B'; break;
      case 'R': *revcomp_ptr='Y'; break;
      case 'Y': *revcomp_ptr='R'; break;
      case 'K': *revcomp_ptr='M'; break;
      case 'M': *revcomp_ptr='K'; break;
      case 'S': *revcomp_ptr='S'; break;
      case 'W': *revcomp_ptr='W'; break;

      case 'N': *revcomp_ptr='N'; break;

      case 'a': *revcomp_ptr='t'; break;
      case 'c': *revcomp_ptr='g'; break;
      case 'g': *revcomp_ptr='c'; break;
      case 't': *revcomp_ptr='a'; break;

      case 'b': *revcomp_ptr='v'; break;
      case 'd': *revcomp_ptr='h'; break;
      case 'h': *revcomp_ptr='d'; break;
      case 'v': *revcomp_ptr='b'; break;
      case 'r': *revcomp_ptr='y'; break;
      case 'y': *revcomp_ptr='r'; break;
      case 'k': *revcomp_ptr='m'; break;
      case 'm': *revcomp_ptr='k'; break;
      case 's': *revcomp_ptr='s'; break;
      case 'w': *revcomp_ptr='w'; break;

      case 'n': *revcomp_ptr='n'; break;

      default:  *revcomp_ptr='N'; break;
      }
    base_ptr--; revcomp_ptr++;
  }
  *revcomp_ptr = '\0';
}

/* 1 if the primers need this value, also if only the pair has a limit or
   weight: characterize_pair() adds the values of both primers. A negative
   limit means no limit. The _thermod functions are for
   thermodynamic_template_alignment=1. */
int
dpal_need_template_mispriming(const p3_global_settings *pa) {
  return
    pa->primer_args.max_template_mispriming >= 0
    || pa->primer_args.weights.template_mispriming > 0.0
    || dpal_need_pair_template_mispriming(pa);
}
int
thal_need_template_mispriming(const p3_global_settings *pa) {
     return
       pa->primer_args.max_template_mispriming_th >= 0
       || pa->primer_args.weights.template_mispriming_th > 0.0
       || thal_need_pair_template_mispriming(pa);
  }

int
dpal_need_pair_template_mispriming(const p3_global_settings *pa)
{
  return
    pa->pair_max_template_mispriming >= 0
    || pa->pr_pair_weights.template_mispriming > 0.0;
}

int
thal_need_pair_template_mispriming(const p3_global_settings *pa)
{   
   return
     pa->pair_max_template_mispriming_th >= 0
     || pa->pr_pair_weights.template_mispriming_th > 0.0;
}

/* Upcase a DNA string, seq, in place.  If ambiguity_code_ok is false,
   then the characters acgtnACGTN are 'recognized' and upcased.  If
   ambiguity_code_ok is true, then the IUB/IUPAC ambiguity codes are
   also 'recognized' and upcased.

   Change any unrecognized letters in *seq to 'N'

   Return the first unrecognized letter, if
   any, that is seen. Otherwise return '\0'. */
static char
dna_to_upper(char * seq, int ambiguity_code_ok)
{
  char *base_ptr = seq;
  int unrecognized_base = '\0';
  while (*base_ptr) {
    switch (*base_ptr) {
      case 'a': case 'A': *base_ptr='A'; break;
      case 'c': case 'C': *base_ptr='C'; break;
      case 'g': case 'G': *base_ptr='G'; break;
      case 't': case 'T': *base_ptr='T'; break;
      case 'n': case 'N': *base_ptr='N'; break;
      default:
        if (ambiguity_code_ok) {
          switch (*base_ptr) {
          case 'r': case 'R': *base_ptr = 'R'; break;
          case 'y': case 'Y': *base_ptr = 'Y'; break;
          case 'm': case 'M': *base_ptr = 'M'; break;
          case 'w': case 'W': *base_ptr = 'W'; break;
          case 's': case 'S': *base_ptr = 'S'; break;
          case 'k': case 'K': *base_ptr = 'K'; break;
          case 'd': case 'D': *base_ptr = 'D'; break;
          case 'h': case 'H': *base_ptr = 'H'; break;
          case 'v': case 'V': *base_ptr = 'V'; break;
          case 'b': case 'B': *base_ptr = 'B'; break;
          default:
            if (!unrecognized_base) unrecognized_base = *base_ptr;
            *base_ptr = 'N';
            break;
          }
        } else {
          if (!unrecognized_base) unrecognized_base = *base_ptr;
          *base_ptr = 'N';
        }
        break;
      }
    base_ptr++;
  }
  return unrecognized_base;
}

/* Returns 1 if a given primer or internal oligo is part of seq,
   otherwise 0. Case is ignored, and unrecognized bases count as N in
   both, as in trimmed_seq. */
static int
oligo_in_sequence(const char *seq, const char *given_site_seq)
{
  char *seq_copy, *given_site_seq_copy;
  size_t seq_copy_size;
  int is_in_seq = 0;

  if (seq == NULL || given_site_seq == NULL) {
    return 0;
  }
  /* One block for both copies: if memory runs out, none is left over */
  seq_copy_size = strlen(seq) + 1;
  seq_copy = (char *) pr_safe_malloc(seq_copy_size + strlen(given_site_seq) + 1);
  given_site_seq_copy = seq_copy + seq_copy_size;
  strcpy(seq_copy, seq);
  dna_to_upper(seq_copy, 0);
  strcpy(given_site_seq_copy, given_site_seq);
  dna_to_upper(given_site_seq_copy, 0);
  if (strstr(seq_copy, given_site_seq_copy) != NULL) {
    is_in_seq = 1;
  }
  free(seq_copy);
  return is_in_seq;
}

#define CHECK  if (num_written > space_left || num_written < 0) return "Internal error, not enough space for \"explain\" string";  write_ptr += num_written; space_left -= num_written
#define SP_AND_CHECK(FMT, VAL) { num_written = snprintf(write_ptr, space_left, FMT, VAL); CHECK; }
#define IF_SP_AND_CHECK(FMT, VAL) { if (VAL) { SP_AND_CHECK(FMT, VAL) } }
/* The next two functions return the counters as text for the ..._EXPLAIN
   tags, such as "considered 5, low tm 3, ok 2"; a counter of 0 is left out,
   except considered and ok. The text is in static storage. */
static const char *
p3_pair_explain_string(const pair_stats *pair_stats)
{
  /* WARNING WARNING WARNING

  Static, fixed-size buffer.  If you add more calls to SP_AND_CHECK or
  IF_SP_AND_CHECK, you need to make sure the buffer cannot overflow.
  */

  static P3_THREAD_LOCAL char explain_text[10000];
  char *write_ptr = explain_text;
  size_t space_left = 10000;
  size_t num_written;

  SP_AND_CHECK("considered %lld", pair_stats->considered)
  IF_SP_AND_CHECK(", no target %lld", pair_stats->spans_no_target)
  IF_SP_AND_CHECK(", unacceptable product size %lld", pair_stats->product_size)
  IF_SP_AND_CHECK(", low product Tm %lld", pair_stats->low_product_tm)
  IF_SP_AND_CHECK(", high product Tm %lld", pair_stats->high_product_tm)
  IF_SP_AND_CHECK(", tm diff too large %lld",pair_stats->diff_tm)
  IF_SP_AND_CHECK(", high any compl %lld", pair_stats->compl_any)
  IF_SP_AND_CHECK(", high end compl %lld", pair_stats->compl_end)
  IF_SP_AND_CHECK(", no internal oligo %lld", pair_stats->no_intl)
  IF_SP_AND_CHECK(", high mispriming library similarity %lld",
                  pair_stats->repeat_sim)
  IF_SP_AND_CHECK(", no overlap of required point %lld",
                  pair_stats->spans_no_junction)
  IF_SP_AND_CHECK(", primer in pair overlaps a primer in a better pair %lld",
                  pair_stats->too_close)
  IF_SP_AND_CHECK(", high template mispriming score %lld",
                  pair_stats->template_mispriming)
  IF_SP_AND_CHECK(", not in any ok region %lld",
                  pair_stats->not_in_any_ok_reg);
  IF_SP_AND_CHECK(", left primer to right of right primer %lld",
                  pair_stats->reversed);

  SP_AND_CHECK(", ok %lld", pair_stats->ok)

  return explain_text;
}

static const char *
p3_oligo_explain_string(const oligo_stats *oligo_stats)
{
  /* WARNING WARNING WARNING

  Static, fixed-size buffer.  If you add more calls to SP_AND_CHECK or
  IF_SP_AND_CHECK, you need to make sure the buffer cannot overflow.
  */

  static P3_THREAD_LOCAL char explain_text[10000];
  char *write_ptr = explain_text;
  size_t space_left = 10000;
  size_t num_written;

  IF_SP_AND_CHECK("sequencing locations %d, ", oligo_stats->sequencing_location)
  SP_AND_CHECK("considered %d", oligo_stats->considered)
  IF_SP_AND_CHECK(", too short %d", oligo_stats->too_short)
  IF_SP_AND_CHECK(", too long %d", oligo_stats->too_long)
  IF_SP_AND_CHECK(", would not amplify any of the ORF %d", oligo_stats->no_orf)
  IF_SP_AND_CHECK(", too many Ns %d", oligo_stats->num_ns)
  IF_SP_AND_CHECK(", overlap target %d", oligo_stats->overlaps_target)
  IF_SP_AND_CHECK(", overlap excluded region %d", oligo_stats->excluded)
  IF_SP_AND_CHECK(", GC content failed %d", oligo_stats->gc_content)
  IF_SP_AND_CHECK(", GC clamp failed %d", oligo_stats->gc_clamp)
  IF_SP_AND_CHECK(", high GC content at 3' end %d", oligo_stats->high_end_gc)
  IF_SP_AND_CHECK(", low tm %d", oligo_stats->low_tm)
  IF_SP_AND_CHECK(", high tm %d", oligo_stats->high_tm)
  IF_SP_AND_CHECK(", low fraction bound %d", oligo_stats->low_bound)
  IF_SP_AND_CHECK(", high fraction bound %d", oligo_stats->high_bound)
  IF_SP_AND_CHECK(", high any compl %d", oligo_stats->self_any)
  IF_SP_AND_CHECK(", high end compl %d", oligo_stats->self_end)
  IF_SP_AND_CHECK(", high hairpin stability %d", oligo_stats->hairpin_th)
  IF_SP_AND_CHECK(", high repeat similarity %d", oligo_stats->repeat_sim)
  IF_SP_AND_CHECK(", long poly-x seq %d", oligo_stats->poly_x)
  IF_SP_AND_CHECK(", low sequence quality %d", oligo_stats->seq_quality)
  IF_SP_AND_CHECK(", high 3' stability %d", oligo_stats->end_stability)
  IF_SP_AND_CHECK(", high template mispriming score %d",
                  oligo_stats->template_mispriming)
  IF_SP_AND_CHECK(", lowercase masking of 3' end %d",oligo_stats->masked_3_prime)
  IF_SP_AND_CHECK(", failed must_match requirements %d",oligo_stats->must_match_fail)
  IF_SP_AND_CHECK(", not in any ok left region %d", 
                  oligo_stats->not_in_any_left_ok_reg)
  IF_SP_AND_CHECK(", not in any ok right region %d", 
                  oligo_stats->not_in_any_right_ok_reg)
  IF_SP_AND_CHECK(", no overlap of required point %d",
                  oligo_stats->spans_no_junction)
  SP_AND_CHECK(", ok %d", oligo_stats->ok)
  return explain_text;
}
#undef CHECK
#undef SP_AND_CHECK
#undef IF_SP_AND_CHECK

const char *
p3_get_oligo_array_explain_string(const oligo_array *oligo_list)
{
  return p3_oligo_explain_string(&oligo_list->oligo_stats);
}

const char *
p3_get_pair_array_explain_string(const pair_array_t *best_pairs)
{
  return p3_pair_explain_string(&best_pairs->pair_stats);
}

const char *
libprimer3_release(void) 
{
  return "libprimer3 release " P3_RELEASE;
}

const char *
primer3_copyright(void) 
{
  return copyright;
}

/* ============================================================ */
/* BEGIN Internal and external functions for pr_append_str      */
/* ============================================================ */

/* pr_append_str is a string that grows with each call. The functions with
   _external in their name return 1 if memory runs out and can be called from
   everywhere. pr_append(), pr_append_w_sep() and pr_append_new_chunk() jump
   back to choose_primers() instead, so only functions that it calls may use
   them. A chunk is one message; "; " separates it from the one before. */

void
init_pr_append_str(pr_append_str *append_str) 
{
  append_str->data = NULL;
  append_str->storage_size = 0;
  append_str->out_of_memory = 0;
}

const char *
pr_append_str_chars(const pr_append_str *append_str) 
{
  return append_str->data;
}

pr_append_str *
create_pr_append_str() 
{
  /* We cannot use pr_safe_malloc here
     because this function will be called outside
     of the setjmp(....) */
  pr_append_str *append_str;

  append_str = (pr_append_str *) malloc(sizeof(pr_append_str));
  if (NULL == append_str) return NULL;
  init_pr_append_str(append_str);
  return append_str;
}

void
destroy_pr_append_str_data(pr_append_str *append_str) 
{
  if (NULL == append_str) return;
  free(append_str->data);
  append_str->data = NULL;
}

void
destroy_pr_append_str(pr_append_str *append_str) 
{
  if (append_str == NULL) return;
  destroy_pr_append_str_data(append_str);
  free(append_str);
}

int
pr_append_external(pr_append_str *append_str,  const char *new_text) 
{
  size_t text_len, new_text_len, new_size;
  char *new_data;

  if (NULL == append_str) {
    return 1;
  }
  if (NULL == new_text) {
    return 0; /* Nothing to append */
  }

  if (NULL == append_str->data) {
    append_str->storage_size = 24;
    append_str->data = (char *) malloc(append_str->storage_size);
    if (NULL == append_str->data) {
      append_str->out_of_memory = 1;
      return 1;
    }
    *append_str->data = '\0';
  }
  text_len = strlen(append_str->data);
  new_text_len = strlen(new_text);
  if (text_len + new_text_len + 1 > append_str->storage_size) {
    new_size = append_str->storage_size + 2 * (new_text_len + 1);
    new_data = (char *) realloc(append_str->data, new_size);
    if (NULL == new_data) {
      append_str->out_of_memory = 1; /* The text so far stays valid */
      return 1;
    }
    append_str->data = new_data;
    append_str->storage_size = new_size;
  }
  strcpy(append_str->data + text_len, new_text);
  return 0;
}

static void
pr_append_new_chunk(pr_append_str *append_str, const char *new_text)
{
  if (NULL == new_text) return;
  pr_append_w_sep(append_str, "; ", new_text);
}

int
pr_append_new_chunk_external(pr_append_str *append_str, const char *new_text)
{
  return(pr_append_w_sep_external(append_str, "; ", new_text));
}

int
pr_append_w_sep_external(pr_append_str *append_str,
                         const char *separator_text,
                         const char *new_text)
{
  if (NULL == new_text) {
    return 0; /* Nothing to append */
  }
  if (pr_is_empty(append_str)) {
    return(pr_append_external(append_str, new_text));
  } else {
    return(pr_append_external(append_str, separator_text)
           || pr_append_external(append_str, new_text));
  }
}

void
pr_set_empty(pr_append_str *append_str)
{
  if (NULL == append_str) {
    return;
  }
  if (NULL != append_str->data) *append_str->data = '\0';
  append_str->out_of_memory = 0;
}

int
pr_is_empty( const pr_append_str *append_str)
{
  return  NULL == append_str || NULL == append_str->data || '\0' == *append_str->data;
}

static void
pr_append_w_sep(pr_append_str *append_str,
                const char *separator_text,
                const char *new_text)
{
  if (pr_append_w_sep_external(append_str, separator_text, new_text)) longjmp(_jmp_buf, 1);
}

static void
pr_append(pr_append_str *append_str,
                 const char *new_text)
{
  if (pr_append_external(append_str, new_text)) longjmp(_jmp_buf, 1);
}

/* ============================================================ */
/* END internal and external functions for pr_append_str        */
/* ============================================================ */


/* =========================================================== */
/* Malloc and realloc wrappers that longjmp() on failure       */
/* =========================================================== */
static void *
pr_safe_malloc(size_t num_bytes)
{
  void *memory_block = malloc(num_bytes);
  if (NULL == memory_block) longjmp(_jmp_buf, 1);
  return memory_block;
}

static void *
pr_safe_realloc(void *old_memory_block, size_t num_bytes)
{
  void *memory_block = realloc(old_memory_block, num_bytes);
  if (NULL == memory_block) longjmp(_jmp_buf, 1);
  return memory_block;
}

/* =========================================================== */
/* End of malloc/realloc wrappers.                             */
/* =========================================================== */


/* ============================================================ */
/* START functions which check and modify the input             */
/* ============================================================ */

/* Limit long_val to the int range. Used where input positions are shifted:
   a position outside the int range is outside the sequence anyway, and
   the following checks report it. */
static int
clamp_to_int(long long long_val)
{
  if (long_val > INT_MAX) {
    return INT_MAX;
  }
  if (long_val < INT_MIN) {
    return INT_MIN;
  }
  return (int) long_val;
}

/* Makes a forced position (SEQUENCE_FORCE_*) 0-based and relative to
   the included region, which starts at the 0-based incl_start and has
   incl_length bases. A position that is not set stays
   PR_NULL_FORCE_POSITION. Returns 1 if the position is outside of the
   included region; *force_pos is then not changed. Computed in long long, so
   that values near the int limits do not overflow. */
static int
shift_force_position(int *force_pos, int first_base_index, int incl_start, int incl_length)
{
  long long long_val;

  if (*force_pos == PR_NULL_FORCE_POSITION) {
    return 0;
  }
  long_val = (long long) *force_pos - first_base_index - incl_start;
  if (long_val < 0 || long_val >= incl_length) {
    return 1;
  }
  *force_pos = (int) long_val;
  return 0;
}

/* Warns if the position given with a SEQUENCE_FORCE_* tag is not used */
static void
warn_if_position_unused(const char *tag, int given_force_pos, int used_force_pos,
                        const char *reason, pr_append_str *warnings)
{
  if (given_force_pos != PR_NULL_FORCE_POSITION && given_force_pos != used_force_pos) {
    pr_append_new_chunk(warnings, tag);
    pr_append(warnings, " has no effect ");
    pr_append(warnings, reason);
  }
}

/* Convert the record to its internal form: positions 0-based and relative to
   the included region, and the copies of the sequence (trimmed_seq,
   upcased_seq, the masked ones and so on). Also sets what the task implies:
   forced positions, a target, for check_primers a template. The input is not
   validated yet; _pr_data_control() does that afterwards. With an invalid
   included region trimmed_seq stays NULL, without an error here. */
static void
_adjust_seq_args(const p3_global_settings *pa,
                 seq_args *sa,
                 pr_append_str *per_sequence_err,
                 pr_append_str *warnings)
{
  int template_len, overhang_right_len;
  const int first_base_index = p3_get_first_base_index(pa, sa);

  /* Checked here, before any position is converted.
     PRIMER_FIRST_BASE_INDEX should be 0 or 1. SEQUENCE_FIRST_BASE_INDEX
     overrides it for this record, but only if it is 0 or 1. Without
     SEQUENCE_FIRST_BASE_INDEX another value of PRIMER_FIRST_BASE_INDEX
     applies as SEQUENCE_FIRST_BASE_INDEX, with a warning. */
  if (sa->first_base_index == PR_FIRST_BASE_INDEX_NOT_SET) {
    if (pa->first_base_index != 0 && pa->first_base_index != 1) {
      pr_append_new_chunk(warnings,
                          "PRIMER_FIRST_BASE_INDEX not 0 or 1, used as SEQUENCE_FIRST_BASE_INDEX");
    }
  } else if (sa->first_base_index <= PR_NULL_FORCE_POSITION) {
    pr_append_new_chunk(per_sequence_err, "Value too small at tag SEQUENCE_FIRST_BASE_INDEX");
    return;
  } else if (sa->first_base_index > PR_MAX_FIRST_BASE_INDEX) {
    pr_append_new_chunk(per_sequence_err, "Value too large at tag SEQUENCE_FIRST_BASE_INDEX");
    return;
  } else if (pa->first_base_index != 0 && pa->first_base_index != 1) {
    pr_append_new_chunk(per_sequence_err,
                        "SEQUENCE_FIRST_BASE_INDEX cannot be combined with PRIMER_FIRST_BASE_INDEX other than 0 or 1");
    return;
  }

  /* Create a seq for check primers if needed */
  if (pa->primer_task == check_primers) {
    if (NULL == sa->sequence) {
      fake_a_sequence(sa, pa);
    }
  }
  /* With a template, too, a primer to check is needed */
  if (pa->primer_task == check_primers && sa->left_input == NULL
      && sa->right_input == NULL && sa->intl_input == NULL) {
    pr_append_new_chunk(per_sequence_err, "No primers provided");
    return;
  }
  if (pa->primer_task == pick_sequencing_primers && sa->incl_length != -1) {
    pr_append_new_chunk(per_sequence_err,
                        "Task pick_sequencing_primers cannot be combined with included region");
    return;
  }

  /*
     Complain if there is no sequence; We need to check this
     error here, because this function cannot do its work if
     sa->sequence == NULL
  */
  if (NULL == sa->sequence) {
    if (pa->primer_task == check_primers) {
      pr_append_new_chunk(per_sequence_err, "No primers provided");
    } else {
      pr_append_new_chunk(per_sequence_err, "Missing SEQUENCE_TEMPLATE tag");
    }
    return;
  }

  /* Upper-case the overhangs before the reverse complement is copied:
     dpal cannot align lowercase letters. Illegal letters stay letters
     and are reported by _pr_data_control(). */
  if (NULL != sa->overhang_left) {
    for (char *base_ptr = sa->overhang_left; *base_ptr; base_ptr++)
      *base_ptr = (char) toupper((unsigned char) *base_ptr);
  }
  if (NULL != sa->overhang_right) {
    for (char *base_ptr = sa->overhang_right; *base_ptr; base_ptr++)
      *base_ptr = (char) toupper((unsigned char) *base_ptr);
  }

  /* Calculate once for all the reverse complement of the overhang_right */
  if (NULL != sa->overhang_right) {
    overhang_right_len = strlen(sa->overhang_right);
    sa->overhang_right_revcomp = (char *) pr_safe_malloc(overhang_right_len + 1);
    memset(sa->overhang_right_revcomp, '\0', overhang_right_len + 1);
    p3_reverse_complement(sa->overhang_right, sa->overhang_right_revcomp);
  }

  /* Positions and lengths are int */
  if (strlen(sa->sequence) >= INT_MAX) {
    pr_append_new_chunk(per_sequence_err, "SEQUENCE_TEMPLATE is too long");
    return;
  }
  template_len = strlen(sa->sequence);

  /* The tasks below change the positions. Like the input, all positions still
     count from first_base_index. */
  int given_force_left_start = sa->force_left_start;
  int given_force_left_end = sa->force_left_end;
  int given_force_right_start = sa->force_right_start;
  int given_force_right_end = sa->force_right_end;

  /* For pick_cloning_primers set the forced positions */
  if (pa->primer_task == pick_cloning_primers
      && template_len > 0 && sa->incl_length != 0) {
    if(sa->incl_length == -1) {
      sa->force_left_start = first_base_index;
      sa->force_right_start
        = clamp_to_int((long long) template_len + first_base_index - 1);
    } else {
      sa->force_left_start = sa->incl_start;
      sa->force_right_start
        = clamp_to_int((long long) sa->incl_start + sa->incl_length - 1);
    }
  }

  /* For pick_discriminative_primers set the forced positions */
  if (pa->primer_task == pick_discriminative_primers) {
    /* The 3' ends lie next to the target: the base before it and the base
       after it */
    if (sa->targets.num_intervals != 1) {
      pr_append_new_chunk(per_sequence_err,
                          "Task pick_discriminative_primers requires exactly one SEQUENCE_TARGET");
    }
    sa->force_left_end = clamp_to_int((long long) sa->targets.intervals[0][0] - 1);
    sa->force_right_end
      = clamp_to_int((long long) sa->targets.intervals[0][0] + sa->targets.intervals[0][1]);
  }

  /* The positions are only used for a primer that is picked, or that is
     given to check_primers. Otherwise drop them: they must not cause an
     error, for example if the target lies at the end of the template. */
  int use_left_force_pos = 0;
  int use_right_force_pos = 0;
  const char *left_reason = "with this PRIMER_TASK";
  const char *right_reason = "with this PRIMER_TASK";
  if (pa->primer_task == check_primers) {
    use_left_force_pos = (sa->left_input != NULL);
    use_right_force_pos = (sa->right_input != NULL);
  } else if (pa->primer_task != pick_primer_list
             && pa->primer_task != pick_sequencing_primers) {
    use_left_force_pos = pa->pick_left_primer;
    use_right_force_pos = pa->pick_right_primer;
    if (!use_left_force_pos) {
      left_reason = "without PRIMER_PICK_LEFT_PRIMER=1";
    }
    if (!use_right_force_pos) {
      right_reason = "without PRIMER_PICK_RIGHT_PRIMER=1";
    }
  }
  if (!use_left_force_pos) {
    sa->force_left_start = PR_NULL_FORCE_POSITION;
    sa->force_left_end = PR_NULL_FORCE_POSITION;
  }
  if (!use_right_force_pos) {
    sa->force_right_start = PR_NULL_FORCE_POSITION;
    sa->force_right_end = PR_NULL_FORCE_POSITION;
  }
  warn_if_position_unused("SEQUENCE_FORCE_LEFT_START", given_force_left_start,
                          sa->force_left_start, left_reason, warnings);
  warn_if_position_unused("SEQUENCE_FORCE_LEFT_END", given_force_left_end,
                          sa->force_left_end, left_reason, warnings);
  warn_if_position_unused("SEQUENCE_FORCE_RIGHT_START", given_force_right_start,
                          sa->force_right_start, right_reason, warnings);
  warn_if_position_unused("SEQUENCE_FORCE_RIGHT_END", given_force_right_end,
                          sa->force_right_end, right_reason, warnings);

  /* If no included region is specified,
   * use the whole sequence as included region */
  if (sa->incl_length == -1) {
    sa->incl_length = template_len;
    sa->incl_start = first_base_index;
  }

  /* Generate at least one target */
  if (pa->primer_task == pick_sequencing_primers && sa->targets.num_intervals == 0) {
    sa->targets.intervals[0][0] = first_base_index;
    sa->targets.intervals[0][1] = template_len;
    sa->targets.num_intervals = 1;
  }

  /* From here on incl_start is 0-based. start_codon_pos is now 0-based in the
     full sequence; _check_and_adjust_intervals() makes it relative to the
     included region. If it is not set, PR_DEFAULT_START_CODON_POS is shifted
     as well, but stays in the range of PR_START_CODON_POS_IS_NULL(). */
  sa->incl_start = clamp_to_int((long long) sa->incl_start - first_base_index);
  sa->start_codon_pos
    = clamp_to_int((long long) sa->start_codon_pos - first_base_index);

  /* Make the forced positions 0-based and relative to the included
     region. If the region itself is invalid, _pr_data_control()
     reports that. pick_discriminative_primers derives the two end
     positions from SEQUENCE_TARGET. */
  if (sa->incl_start > -1 && sa->incl_length > -1
      && sa->incl_start <= template_len
      && sa->incl_length <= template_len - sa->incl_start) {
    int is_discriminative = (pa->primer_task == pick_discriminative_primers);
    /* Without exactly one target the error above is enough */
    int skip_end_errors = is_discriminative && sa->targets.num_intervals != 1;
    if (shift_force_position(&sa->force_left_start, first_base_index,
                             sa->incl_start, sa->incl_length)) {
      pr_append_new_chunk(per_sequence_err,
                          "SEQUENCE_FORCE_LEFT_START outside of SEQUENCE_INCLUDED_REGION");
    }
    if (shift_force_position(&sa->force_left_end, first_base_index,
                             sa->incl_start, sa->incl_length)
        && !skip_end_errors) {
      if (is_discriminative) {
        pr_append_new_chunk(per_sequence_err,
                            "No room for a left primer between the start of SEQUENCE_INCLUDED_REGION and SEQUENCE_TARGET");
      } else {
        pr_append_new_chunk(per_sequence_err,
                            "SEQUENCE_FORCE_LEFT_END outside of SEQUENCE_INCLUDED_REGION");
      }
    }
    if (shift_force_position(&sa->force_right_start, first_base_index,
                             sa->incl_start, sa->incl_length)) {
      pr_append_new_chunk(per_sequence_err,
                          "SEQUENCE_FORCE_RIGHT_START outside of SEQUENCE_INCLUDED_REGION");
    }
    if (shift_force_position(&sa->force_right_end, first_base_index,
                             sa->incl_start, sa->incl_length)
        && !skip_end_errors) {
      if (is_discriminative) {
        pr_append_new_chunk(per_sequence_err,
                            "No room for a right primer between SEQUENCE_TARGET and the end of SEQUENCE_INCLUDED_REGION");
      } else {
        pr_append_new_chunk(per_sequence_err,
                            "SEQUENCE_FORCE_RIGHT_END outside of SEQUENCE_INCLUDED_REGION");
      }
    }
  }

  if (sa->incl_start > -1 && sa->incl_length > -1
      && sa->incl_start <= template_len
      && sa->incl_length <= template_len - sa->incl_start) {
    /* Copies included region into trimmed_seq */
    sa->trimmed_seq = (char *) pr_safe_malloc(sa->incl_length + 1);
    _pr_substr(sa->sequence, sa->incl_start, sa->incl_length, sa->trimmed_seq);

    /* Copies included region into trimmed_orig_seq */
    /* edited by T. Koressaar for lowercase masking */
    sa->trimmed_orig_seq = (char *) pr_safe_malloc(sa->incl_length + 1);
    _pr_substr(sa->sequence, sa->incl_start, sa->incl_length, sa->trimmed_orig_seq);

    /* Masks original trimmed sequence */
    /* edited by M. Lepamets */
    /* _pr_data_control() has not checked the picking flags yet, so
       test them for != 0, as the primer search does */
    if (pa->mask_template == 1
        && (pa->pick_left_primer != 0 || pa->pick_right_primer != 0)) {
       input_sequence *input_seq;
       output_sequence *output_seq;
       /* Local copy: pa is const, and the masking direction depends on
          the primer sides picked in this record */
       masker_parameters mp = pa->mp;
       mp.masking_direction = both_separately;
       if (pa->pick_right_primer == 0) mp.masking_direction = fwd;
       else if (pa->pick_left_primer == 0) mp.masking_direction = rev;

       /* The masker leaves lowercase bases of its input lowercase, and
          lowercase means masked. Bases that are lowercase in the
          template count as masked only with PRIMER_LOWERCASE_MASKING=1,
          so without it the masker gets an upper-case copy. */
       char *seq_to_mask = sa->trimmed_orig_seq;
       char *trimmed_upcased_seq = NULL;
       if (pa->lowercase_masking != 1) {
          trimmed_upcased_seq = (char *) pr_safe_malloc(sa->incl_length + 1);
          for (int i = 0; i <= sa->incl_length; i++) {
             trimmed_upcased_seq[i] = (char) toupper((unsigned char) sa->trimmed_orig_seq[i]);
          }
          seq_to_mask = trimmed_upcased_seq;
       }
       input_seq = create_input_sequence_from_string (seq_to_mask, per_sequence_err);
       output_seq =  create_output_sequence ((unsigned long long) sa->incl_length, mp.masking_direction, per_sequence_err);
       if (input_seq == NULL || output_seq == NULL) {
         delete_input_sequence (input_seq);
         delete_output_sequence (output_seq);
         free(trimmed_upcased_seq);
         longjmp(_jmp_buf, 1);   /* out of memory, as in pr_safe_malloc() */
       }

       read_and_mask_sequence (input_seq, output_seq, &mp, per_sequence_err, 0);
       /* read_and_mask_sequence() returns no code: a lack of memory shows
          only in the text of its message. Keep it in step with masker.c. */
       if (per_sequence_err->data != NULL
           && strstr(per_sequence_err->data, "Memory allocation") != NULL) {
         delete_input_sequence (input_seq);
         delete_output_sequence (output_seq);
         free(trimmed_upcased_seq);
         longjmp(_jmp_buf, 1);
       }
       /* sa takes the masked sequences over; delete_output_sequence()
          must not free them */
       if (mp.masking_direction == fwd) {
          sa->trimmed_masked_seq_left = output_seq->masked_seq;
       } else if (mp.masking_direction == rev) {
          sa->trimmed_masked_seq_right = output_seq->masked_seq;
       } else {
          sa->trimmed_masked_seq_left = output_seq->masked_seq_fwd;
          sa->trimmed_masked_seq_right = output_seq->masked_seq_rev;
       }
       output_seq->masked_seq = NULL;
       output_seq->masked_seq_fwd = NULL;
       output_seq->masked_seq_rev = NULL;
       delete_input_sequence (input_seq);
       delete_output_sequence (output_seq);
       free(trimmed_upcased_seq);
       /* The masked sequences are indexed like trimmed_seq, so they must
          have its length. After an error in read_and_mask_sequence() a
          wrong length is only its consequence. */
       if (((sa->trimmed_masked_seq_left
             && strlen(sa->trimmed_masked_seq_left) != (size_t) sa->incl_length)
            || (sa->trimmed_masked_seq_right
                && strlen(sa->trimmed_masked_seq_right) != (size_t) sa->incl_length))
           && pr_is_empty(per_sequence_err)) {
          pr_append_new_chunk(per_sequence_err,
                              "Masking the template failed: masked sequence "
                              "differs in length from the template");
       }
    }
                                                                                                           
    /* Copies the whole sequence into upcased_seq */
    sa->upcased_seq = (char *) pr_safe_malloc(strlen(sa->sequence) + 1);
    strcpy(sa->upcased_seq, sa->sequence);
    dna_to_upper(sa->upcased_seq, 1);
    /* We do not need to check for illegal characters in the return
       from dna_to_upper(), because errors are checked in
       _pr_data_control() for sa->trimmed_seq. */

    /* Copies the reverse complement of the whole sequence into
       upcased_seq_revcomp */
    sa->upcased_seq_revcomp = (char *) pr_safe_malloc(strlen(sa->sequence) + 1);
    p3_reverse_complement(sa->upcased_seq, sa->upcased_seq_revcomp);
  }

  if (_check_and_adjust_intervals(sa,
                                  template_len,
                                  first_base_index,
                                  per_sequence_err, warnings)) {
    return;
  }

  if (_check_and_adjust_junction_list(sa,
                                    sa->primer_overlap_junctions,
                                    &sa->num_primer_overlap_junctions,
                                    "SEQUENCE_OVERLAP_JUNCTION_LIST",
                                    template_len,
                                    first_base_index,
                                    per_sequence_err, warnings)) {
    return;
  }

  if (_check_and_adjust_junction_list(sa,
                                    sa->intl_overlap_junctions,
                                    &sa->num_intl_overlap_junctions,
                                    "SEQUENCE_INTERNAL_OVERLAP_JUNCTION_LIST",
                                    template_len,
                                    first_base_index,
                                    per_sequence_err, warnings)) {
    return;
  }

  /* The report prints the regions as given, not the narrowed ones */
  sa->ok_regs_given = sa->ok_regs;

  /* Update ok regions, if non empty. Only for primer pairs: primer lists
     have no product size. An invalid included region (trimmed_seq not
     set) is reported by _pr_data_control(). */
  if (sa->ok_regs.num_intervals > 0 && sa->trimmed_seq != NULL
      && pa->pick_left_primer && pa->pick_right_primer
      && pa->primer_task != pick_primer_list
      && pa->primer_task != pick_sequencing_primers) {
    _optimize_ok_reg_list(pa, sa, warnings);
  }

}

/*
 * This function uses the max/min product size info and the max/min
 * oligo length in order to reduce the ranges of the ok regions. On
 * some inputs this improves speed dramatically.
 */
static void
_optimize_ok_reg_list(const p3_global_settings *pa,
                          seq_args *sa,
                          pr_append_str *warnings)
{
  char warning_msg[255];
  /* We do this only if we enabled the optimization and
   * the primers were NOT specified. */
  if (!OPTIMIZE_OK_REGS || (sa->left_input) || (sa->right_input)) {
    return;
  }

  /* If any pair is allowed, no point in doing this */
  if (sa->ok_regs.any_pair) {
    return;
  }

  /* A pair given by forced positions is used with any product size */
  if (pa->pick_anyway
      && (sa->force_left_start != PR_NULL_FORCE_POSITION
          || sa->force_left_end != PR_NULL_FORCE_POSITION)
      && (sa->force_right_start != PR_NULL_FORCE_POSITION
          || sa->force_right_end != PR_NULL_FORCE_POSITION)) {
    return;
  }

  int product_min_size = INT_MAX;
  int product_max_size = 0;
  int min_size = pa->primer_args.min_size;
  int max_size = pa->primer_args.max_size;

  /* The sizes are validated only later in _pr_data_control(); with
     invalid values the sums below could overflow */
  if (min_size < 1 || max_size < 1 || min_size > MAX_PRIMER_LENGTH || max_size > MAX_PRIMER_LENGTH) {
    return;
  }

  /* With PRIMER_PICK_ANYWAY=1 a primer given by two forced positions can
     be shorter than min_size or longer than max_size. The sums below do not
     hold for it, so the regions are not narrowed then. */
  long long forced_left_len = min_size;
  long long forced_right_len = min_size;
  if (sa->force_left_start != PR_NULL_FORCE_POSITION
      && sa->force_left_end != PR_NULL_FORCE_POSITION) {
    forced_left_len = (long long) sa->force_left_end - sa->force_left_start + 1;
  }
  if (sa->force_right_start != PR_NULL_FORCE_POSITION
      && sa->force_right_end != PR_NULL_FORCE_POSITION) {
    forced_right_len = (long long) sa->force_right_start - sa->force_right_end + 1;
  }
  if (forced_left_len < min_size || forced_left_len > max_size
      || forced_right_len < min_size || forced_right_len > max_size) {
    return;
  }

  /* Determine min/max product size */
  for (int i=0; i<pa->num_product_size_ranges; i++) {
    if (pa->product_min_sizes[i] < product_min_size) { product_min_size = pa->product_min_sizes[i]; }
    if (pa->product_max_sizes[i] > product_max_size) { product_max_size = pa->product_max_sizes[i]; }
  }
  /* No range or a negative or too large size is reported by
     _pr_data_control() */
  if (pa->num_product_size_ranges < 1 || product_min_size < 0 || product_max_size > PR_MAX_PRODUCT_SIZE) {
    return;
  }

  /* The regions are relative to the included region: its last position */
  int trimmed_last = (int) strlen(sa->trimmed_seq) - 1;

  /* Update each region */
  for (int i=0; i<sa->ok_regs.num_intervals; i++) {
    int left_reg_first = -1, left_reg_last = -1, right_reg_first = -1, right_reg_last = -1;
    int left_reg_new_first = -1, left_reg_new_last = -1, right_reg_new_first = -1, right_reg_new_last = -1;
    /* An empty field is stored as -1,-1. A real region can start or
       end at -1 (relative to the included region), so the flags and
       not the values tell whether a side is known. */
    int left_reg_known = !(sa->ok_regs.left_intervals[i][0] == -1
                   && sa->ok_regs.left_intervals[i][1] == -1);
    int right_reg_known = !(sa->ok_regs.right_intervals[i][0] == -1
                   && sa->ok_regs.right_intervals[i][1] == -1);
    if (left_reg_known) {
      left_reg_first = sa->ok_regs.left_intervals[i][0];
      left_reg_last = sa->ok_regs.left_intervals[i][0]
        + sa->ok_regs.left_intervals[i][1] - 1;
    }
    if (right_reg_known) {
      right_reg_first = sa->ok_regs.right_intervals[i][0];
      right_reg_last = sa->ok_regs.right_intervals[i][0]
        + sa->ok_regs.right_intervals[i][1] - 1;
    }
    /* Compute new right region based on left range and min/max values
       of product size and oligo length */
    if (left_reg_known) {
      right_reg_new_first = left_reg_first + product_min_size - max_size - 1; /* -1 just to be safe */
      right_reg_new_last = left_reg_last - min_size + product_max_size + 1; /* +1 just to be safe */
      /* Move the start only if at least min_size bases remain before the end: a
         region that is too large only costs time. right_reg_last < min_size is
         also true for an empty field (right_reg_last is -1). */
      if ((!right_reg_known || (right_reg_new_first > right_reg_first)) && ((right_reg_new_first < right_reg_last - min_size) || (right_reg_last < min_size))) { right_reg_first = right_reg_new_first; }
      if ((!right_reg_known || (right_reg_new_last < right_reg_last)) && (right_reg_first < right_reg_new_last)) { right_reg_last = right_reg_new_last; }
      if (right_reg_first < 0) { right_reg_first = 0; }
      if (right_reg_last > trimmed_last) { right_reg_last = trimmed_last; }
      right_reg_known = 1;
    }
    /* Compute new left region based on right range and min/max values
       of product size and oligo length */
    if (right_reg_known) {
      left_reg_new_first = right_reg_first + min_size - product_max_size - 1; /* -1 just to be safe */
      left_reg_new_last = right_reg_last - product_min_size + max_size + 1; /* +1 just to be safe */
      /* The same for the left region */
      if ((!left_reg_known || (left_reg_new_first > left_reg_first)) && ((left_reg_new_first < left_reg_last - min_size) || (left_reg_last < min_size))) { left_reg_first = left_reg_new_first; }
      if ((!left_reg_known || (left_reg_new_last < left_reg_last)) && (left_reg_first < left_reg_new_last)) { left_reg_last = left_reg_new_last; }
      if (left_reg_first < 0) { left_reg_first = 0; }
      if (left_reg_last > trimmed_last) { left_reg_last = trimmed_last; }
    }

    /* The largest possible product, from left_reg_first to right_reg_last
       (both included), must be at least product_min_size long */
    if ((product_max_size > right_reg_first - left_reg_last) && (product_min_size <= right_reg_last - left_reg_first + 1)) {
      sa->ok_regs.left_intervals[i][0] = left_reg_first;
      sa->ok_regs.left_intervals[i][1] = left_reg_last - left_reg_first + 1;
      sa->ok_regs.right_intervals[i][0] = right_reg_first;
      sa->ok_regs.right_intervals[i][1] = right_reg_last - right_reg_first + 1;
    } else {
      /* Print the starts in input coordinates. An empty field
         (-1,-1) is printed as it is. */
      int input_offset = sa->incl_start + p3_get_first_base_index(pa, sa);
      int left_reg_printed_start = sa->ok_regs.left_intervals[i][0];
      int right_reg_printed_start = sa->ok_regs.right_intervals[i][0];
      if (!(sa->ok_regs.left_intervals[i][0] == -1
            && sa->ok_regs.left_intervals[i][1] == -1)) {
        left_reg_printed_start += input_offset;
      }
      if (!(sa->ok_regs.right_intervals[i][0] == -1
            && sa->ok_regs.right_intervals[i][1] == -1)) {
        right_reg_printed_start += input_offset;
      }
      snprintf(warning_msg, 255, "SEQUENCE_PRIMER_PAIR_OK_REGION_LIST[%d,%d,%d,%d] does not allow products of %d-%dbp", \
               left_reg_printed_start, \
               sa->ok_regs.left_intervals[i][1], \
               right_reg_printed_start, \
               sa->ok_regs.right_intervals[i][1], \
               product_min_size, \
               product_max_size);
      /* No primer fits into one base, so this entry allows no pair any
         more */
      sa->ok_regs.left_intervals[i][1] = 1;
      sa->ok_regs.right_intervals[i][1] = 1;
      pr_append_new_chunk(warnings, warning_msg);
    }
  }
  /* any_left and any_right not true anymore */
  sa->ok_regs.any_left = 0;
  sa->ok_regs.any_right = 0;
}

/* Build a template for check_primers without SEQUENCE_TEMPLATE and store it
   in sa->sequence: left primer, Ns, internal oligo, Ns, reverse complement of
   the right primer, filled up to the wanted product size. Without any oligo
   sa->sequence stays NULL. Always returns 0. */

static int
fake_a_sequence(seq_args *sa, const p3_global_settings *pa)
{
  long long product_size;
  int num_ns_to_fill;
  int num_ns_before_intl, num_ns_after_intl;
  size_t left_len = 0, right_len = 0, intl_len = 0;
  size_t given_total_len;
  char *template_ptr;

  /* Length of each given oligo, 0 if it was not given */
  if (sa->left_input) {
    left_len = strlen(sa->left_input);
  }
  if (sa->right_input) {
    right_len = strlen(sa->right_input);
  }
  if (sa->intl_input) {
    intl_len = strlen(sa->intl_input);
  }
  given_total_len = left_len + right_len + intl_len;

  /* Without any primer there is nothing to build;
     _adjust_seq_args() then reports "No primers provided". */
  if (given_total_len == 0) {
    return 0;
  }

  /* Determine the product size: the optimum if it is above 0,
     otherwise the middle of the first product size range. */
  if (pa->product_opt_size < 1) {
    product_size = ((long long) pa->product_min_sizes[0] + pa->product_max_sizes[0]) / 2;
  } else {
    product_size = pa->product_opt_size;
  }
  /* The sizes are validated only later in _pr_data_control() */
  if (product_size < 0) {
    product_size = 0;
  } else if (product_size > PR_MAX_PRODUCT_SIZE) {
    product_size = PR_MAX_PRODUCT_SIZE;
  }
  /* The length is made up, so keep it short enough for thal(), which
     checks the template mispriming */
  if (pa->thermodynamic_template_alignment == 1
      && product_size > THAL_MAX_SEQ) {
    product_size = THAL_MAX_SEQ;
  }

  /* Calculate how many Ns have to be added, never below 0. */
  num_ns_to_fill = (int) product_size - (int) given_total_len;
  if (num_ns_to_fill < 0) {
    num_ns_to_fill = 0;
  }
  num_ns_before_intl = num_ns_to_fill / 2;
  num_ns_after_intl = num_ns_to_fill - num_ns_before_intl;

  /* Allocate exactly what is written below */
  sa->sequence = (char *) pr_safe_malloc(given_total_len + num_ns_to_fill + 1);
  template_ptr = sa->sequence;
  if (sa->left_input){
    memcpy(template_ptr, sa->left_input, left_len);
    template_ptr += left_len;
  }
  memset(template_ptr, 'N', num_ns_before_intl);
  template_ptr += num_ns_before_intl;
  if (sa->intl_input){
    memcpy(template_ptr, sa->intl_input, intl_len);
    template_ptr += intl_len;
  }
  memset(template_ptr, 'N', num_ns_after_intl);
  template_ptr += num_ns_after_intl;
  if (sa->right_input){
    p3_reverse_complement(sa->right_input, template_ptr);
    template_ptr += right_len;
  }
  *template_ptr = '\0';
  return 0;
}

/* Penalties must not be negative: the pair search stops at a penalty
   of 0 and cuts the search with bounds that assume that no term
   lowers the penalty. A negative weight would also reward a deviation
   from the optimum. Every weight of calc_oligo_penalty() and
   calc_pair_penalty() needs an entry here. Appends one error per bad weight to
   glob_err and returns 1 if there is any. */
static int
check_weights(const p3_global_settings *pa, pr_append_str *glob_err)
{
  const struct { const char *tag; double val; } tag_weights[] = {
    { "PRIMER_WT_TM_GT",                       pa->primer_args.weights.tm_gt },
    { "PRIMER_WT_TM_LT",                       pa->primer_args.weights.tm_lt },
    { "PRIMER_WT_BOUND_GT",                    pa->primer_args.weights.bound_gt },
    { "PRIMER_WT_BOUND_LT",                    pa->primer_args.weights.bound_lt },
    { "PRIMER_WT_GC_PERCENT_GT",               pa->primer_args.weights.gc_content_gt },
    { "PRIMER_WT_GC_PERCENT_LT",               pa->primer_args.weights.gc_content_lt },
    { "PRIMER_WT_SIZE_LT",                     pa->primer_args.weights.length_lt },
    { "PRIMER_WT_SIZE_GT",                     pa->primer_args.weights.length_gt },
    { "PRIMER_WT_SELF_ANY",                    pa->primer_args.weights.self_any },
    { "PRIMER_WT_SELF_END",                    pa->primer_args.weights.self_end },
    { "PRIMER_WT_SELF_ANY_TH",                 pa->primer_args.weights.self_any_th },
    { "PRIMER_WT_SELF_END_TH",                 pa->primer_args.weights.self_end_th },
    { "PRIMER_WT_HAIRPIN_TH",                  pa->primer_args.weights.hairpin_th },
    { "PRIMER_WT_NUM_NS",                      pa->primer_args.weights.num_ns },
    { "PRIMER_WT_LIBRARY_MISPRIMING",          pa->primer_args.weights.repeat_sim },
    { "PRIMER_WT_SEQ_QUAL",                    pa->primer_args.weights.seq_quality },
    { "PRIMER_WT_END_QUAL",                    pa->primer_args.weights.seq_end_quality },
    { "PRIMER_WT_POS_PENALTY",                 pa->primer_args.weights.position_penalty },
    { "PRIMER_WT_END_STABILITY",               pa->primer_args.weights.end_stability },
    { "PRIMER_WT_TEMPLATE_MISPRIMING",         pa->primer_args.weights.template_mispriming },
    { "PRIMER_WT_TEMPLATE_MISPRIMING_TH",      pa->primer_args.weights.template_mispriming_th },
    { "PRIMER_WT_MASK_FAILURE_RATE",           pa->primer_args.weights.failure_rate },
    { "PRIMER_INTERNAL_WT_TM_GT",              pa->intl_args.weights.tm_gt },
    { "PRIMER_INTERNAL_WT_TM_LT",              pa->intl_args.weights.tm_lt },
    { "PRIMER_INTERNAL_WT_BOUND_GT",           pa->intl_args.weights.bound_gt },
    { "PRIMER_INTERNAL_WT_BOUND_LT",           pa->intl_args.weights.bound_lt },
    { "PRIMER_INTERNAL_WT_GC_PERCENT_GT",      pa->intl_args.weights.gc_content_gt },
    { "PRIMER_INTERNAL_WT_GC_PERCENT_LT",      pa->intl_args.weights.gc_content_lt },
    { "PRIMER_INTERNAL_WT_SIZE_LT",            pa->intl_args.weights.length_lt },
    { "PRIMER_INTERNAL_WT_SIZE_GT",            pa->intl_args.weights.length_gt },
    { "PRIMER_INTERNAL_WT_SELF_ANY",           pa->intl_args.weights.self_any },
    { "PRIMER_INTERNAL_WT_SELF_END",           pa->intl_args.weights.self_end },
    { "PRIMER_INTERNAL_WT_SELF_ANY_TH",        pa->intl_args.weights.self_any_th },
    { "PRIMER_INTERNAL_WT_SELF_END_TH",        pa->intl_args.weights.self_end_th },
    { "PRIMER_INTERNAL_WT_HAIRPIN_TH",         pa->intl_args.weights.hairpin_th },
    { "PRIMER_INTERNAL_WT_NUM_NS",             pa->intl_args.weights.num_ns },
    { "PRIMER_INTERNAL_WT_LIBRARY_MISHYB",     pa->intl_args.weights.repeat_sim },
    { "PRIMER_INTERNAL_WT_SEQ_QUAL",           pa->intl_args.weights.seq_quality },
    { "PRIMER_INTERNAL_WT_END_QUAL",           pa->intl_args.weights.seq_end_quality },
    { "PRIMER_PAIR_WT_PR_PENALTY",             pa->pr_pair_weights.primer_penalty },
    { "PRIMER_PAIR_WT_IO_PENALTY",             pa->pr_pair_weights.intl_penalty },
    { "PRIMER_PAIR_WT_DIFF_TM",                pa->pr_pair_weights.diff_tm },
    { "PRIMER_PAIR_WT_COMPL_ANY",              pa->pr_pair_weights.compl_any },
    { "PRIMER_PAIR_WT_COMPL_END",              pa->pr_pair_weights.compl_end },
    { "PRIMER_PAIR_WT_COMPL_ANY_TH",           pa->pr_pair_weights.compl_any_th },
    { "PRIMER_PAIR_WT_COMPL_END_TH",           pa->pr_pair_weights.compl_end_th },
    { "PRIMER_PAIR_WT_PRODUCT_TM_LT",          pa->pr_pair_weights.product_tm_lt },
    { "PRIMER_PAIR_WT_PRODUCT_TM_GT",          pa->pr_pair_weights.product_tm_gt },
    { "PRIMER_PAIR_WT_PRODUCT_SIZE_GT",        pa->pr_pair_weights.product_size_gt },
    { "PRIMER_PAIR_WT_PRODUCT_SIZE_LT",        pa->pr_pair_weights.product_size_lt },
    { "PRIMER_PAIR_WT_LIBRARY_MISPRIMING",     pa->pr_pair_weights.repeat_sim },
    { "PRIMER_PAIR_WT_TEMPLATE_MISPRIMING",    pa->pr_pair_weights.template_mispriming },
    { "PRIMER_PAIR_WT_TEMPLATE_MISPRIMING_TH", pa->pr_pair_weights.template_mispriming_th },
  };
  int i;
  int bad_weight = 0;

  for (i = 0; i < (int) (sizeof(tag_weights) / sizeof(tag_weights[0])); i++) {
    if (!isfinite(tag_weights[i].val) || tag_weights[i].val < 0.0) {
      pr_append_new_chunk(glob_err, tag_weights[i].tag);
      pr_append(glob_err, " must be >= 0");
      bad_weight = 1;
    } else if (tag_weights[i].val > MAX_PENALTY_WEIGHT) {
      pr_append_new_chunk(glob_err, tag_weights[i].tag);
      pr_append(glob_err, " must be <= ");
      pr_append(glob_err, MACRO_VAL_AS_STRING(MAX_PENALTY_WEIGHT));
      bad_weight = 1;
    }
  }
  return bad_weight;
}

/* Checks the optimum values of Tm and fraction bound and the limits they
   must lie between. Values far outside would make a penalty infinite, and
   then no pair is found. The negated test also rejects NaN. Appends one
   error per bad value to glob_err and returns 1 if there is any. */
static int
check_tm_and_bound(const p3_global_settings *pa, pr_append_str *glob_err)
{
  const struct { const char *tag; double val; int min_allowed; int max_allowed; } val_limits[] = {
    { "PRIMER_MIN_TM",             pa->primer_args.min_tm,    -200, 200 },
    { "PRIMER_OPT_TM",             pa->primer_args.opt_tm,    -200, 200 },
    { "PRIMER_MAX_TM",             pa->primer_args.max_tm,    -200, 200 },
    { "PRIMER_INTERNAL_MIN_TM",    pa->intl_args.min_tm,    -200, 200 },
    { "PRIMER_INTERNAL_OPT_TM",    pa->intl_args.opt_tm,    -200, 200 },
    { "PRIMER_INTERNAL_MAX_TM",    pa->intl_args.max_tm,    -200, 200 },
    { "PRIMER_MIN_BOUND",          pa->primer_args.min_bound,  -10, 110 },
    { "PRIMER_OPT_BOUND",          pa->primer_args.opt_bound,  -10, 110 },
    { "PRIMER_MAX_BOUND",          pa->primer_args.max_bound,  -10, 110 },
    { "PRIMER_INTERNAL_MIN_BOUND", pa->intl_args.min_bound,  -10, 110 },
    { "PRIMER_INTERNAL_OPT_BOUND", pa->intl_args.opt_bound,  -10, 110 },
    { "PRIMER_INTERNAL_MAX_BOUND", pa->intl_args.max_bound,  -10, 110 },
  };
  char error_msg[80];
  int i;
  int has_wrong_val = 0;

  for (i = 0; i < (int) (sizeof(val_limits) / sizeof(val_limits[0])); i++) {
    if (!(val_limits[i].val >= val_limits[i].min_allowed
          && val_limits[i].val <= val_limits[i].max_allowed)) {
      snprintf(error_msg, sizeof(error_msg), "%s must be between %d and %d",
               val_limits[i].tag, val_limits[i].min_allowed, val_limits[i].max_allowed);
      pr_append_new_chunk(glob_err, error_msg);
      has_wrong_val = 1;
    }
  }
  return has_wrong_val;
}

/* Checks the letters of a given primer or internal oligo (NULL if there
   is none). As in the template, letters other than A, C, G, T and N count
   as N with PRIMER_LIBERAL_BASE=1 and give a warning; with 0 they are an
   error. Returns 1 on error, otherwise 0. */
static int
check_given_oligo_bases(const p3_global_settings *pa,
                        const char *given_seq,
                        const char *tag,
                        pr_append_str *per_sequence_err,
                        pr_append_str *warnings)
{
  if (given_seq == NULL || strspn(given_seq, "ACGTNacgtn") == strlen(given_seq)) {
    return 0;
  }
  if (pa->liberal_base) {
    pr_append_new_chunk(warnings, "Unrecognized base in ");
    pr_append(warnings, tag);
    return 0;
  }
  pr_append_new_chunk(per_sequence_err, "Unrecognized base in ");
  pr_append(per_sequence_err, tag);
  return 1;
}

/* Set *lowest_end_stability and *highest_end_stability to the lowest and
   highest value that end_oligodg() gives for the last five bases of a primer of
   A, C, G and T with the Tm method tm_method (for SantaLucia 0.86 and 6.86, for
   Breslauer 4.60 and 13.40). The values follow from the nearest-neighbor
   tables; they are computed once and again only when the method changes.
   tm_method must be a valid tm_method_type. */
static void
end_stability_range(int tm_method, double *lowest_end_stability, double *highest_end_stability)
{
  static P3_THREAD_LOCAL int cached_tm_method = -1;
  static P3_THREAD_LOCAL double cached_lowest_end_stability = 0.0;
  static P3_THREAD_LOCAL double cached_highest_end_stability = 0.0;
  static const char all_bases[] = "ACGT";
  char pentamer[6];
  double end_stability;
  int i, k;

  if (tm_method != cached_tm_method) {
    pentamer[5] = '\0';
    for (i = 0; i < 1024; i++) {
      for (k = 0; k < 5; k++) {
        pentamer[k] = all_bases[(i >> (2 * (4 - k))) & 3];
      }
      end_stability = end_oligodg(pentamer, 5, tm_method);
      if (i == 0 || end_stability < cached_lowest_end_stability) {
        cached_lowest_end_stability = end_stability;
      }
      if (i == 0 || end_stability > cached_highest_end_stability) {
        cached_highest_end_stability = end_stability;
      }
    }
    cached_tm_method = tm_method;
  }
  *lowest_end_stability = cached_lowest_end_stability;
  *highest_end_stability = cached_highest_end_stability;
}

/* Check the settings and the record, after _adjust_seq_args(). Returns 1 if
   there is an error, otherwise 0. Errors of the settings go to glob_err,
   which is fatal, errors of this record to per_sequence_err. Also upper-cases
   trimmed_seq and turns its unknown bases into N, although sa is const. */
int
_pr_data_control(const p3_global_settings *pa,
                 const seq_args *sa,
                 pr_append_str *glob_err,
                 pr_append_str *per_sequence_err,
                 pr_append_str *warnings)
{
  static P3_THREAD_LOCAL char right_input_revcomp[MAX_PRIMER_LENGTH+1];
  int i, product_min_size, template_len, overhang_left_len, overhang_right_len;
  char unrecognized_base = '\0';
  overhang_left_len = 0;
  overhang_right_len = 0;

  template_len = strlen(sa->sequence);

  /* An empty primer or probe would be evaluated as an oligo of length 0 */
  if (sa->left_input && sa->left_input[0] == '\0') {
    pr_append_new_chunk(per_sequence_err, "Empty SEQUENCE_PRIMER");
    return 1;
  }
  if (sa->right_input && sa->right_input[0] == '\0') {
    pr_append_new_chunk(per_sequence_err, "Empty SEQUENCE_PRIMER_REVCOMP");
    return 1;
  }
  if (sa->intl_input && sa->intl_input[0] == '\0') {
    pr_append_new_chunk(per_sequence_err, "Empty SEQUENCE_INTERNAL_OLIGO");
    return 1;
  }

  /* If sequence quality is provided, is it as long as the sequence? */
  if (sa->num_quality_vals !=0 && sa->num_quality_vals != template_len)
    pr_append_new_chunk(per_sequence_err,
                        "Error in sequence quality data");

  if ((pa->min_left_three_prime_distance < -1) ||
      (pa->min_intl_three_prime_distance < -1) ||
      (pa->min_right_three_prime_distance < -1)) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE, PRIMER_INTERNAL_MIN_THREE_PRIME_DISTANCE "
                        "and PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE must be >= -1");
    return 1;
  }

  if ((pa->primer_args.min_seq_quality != 0 || pa->primer_args.min_seq_end_quality != 0
       || pa->intl_args.min_seq_quality != 0)
      && sa->num_quality_vals == 0) {
    pr_append_new_chunk(per_sequence_err, "Sequence quality data missing");
  }

  /* PR_NULL_FORCE_POSITION marks an unset forced position, so it must
     not be a valid position */
  if (pa->first_base_index <= PR_NULL_FORCE_POSITION) {
    pr_append_new_chunk(glob_err, "Value too small at tag PRIMER_FIRST_BASE_INDEX");
    return 1;
  }

  if (pa->primer_args.max_template_mispriming > SHRT_MAX && pa->thermodynamic_template_alignment == 0) {
    pr_append_new_chunk(glob_err, "Value too large at tag PRIMER_MAX_TEMPLATE_MISPRIMING");
    return 1;
  }

  if (pa->pair_max_template_mispriming > SHRT_MAX && pa->thermodynamic_template_alignment == 0) {
    pr_append_new_chunk(glob_err, "Value too large at tag PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING");
    return 1;
  }

  /* The library is always aligned with dpal, so these limits apply
     regardless of thermodynamic_oligo_alignment */
  if (pa->primer_args.max_repeat_sim > SHRT_MAX) {
    pr_append_new_chunk(glob_err, "Value too large at tag PRIMER_MAX_LIBRARY_MISPRIMING");
    return 1;
  }
  if (pa->primer_args.max_repeat_sim < 0) {
    pr_append_new_chunk(glob_err, "Value too small at tag PRIMER_MAX_LIBRARY_MISPRIMING");
    return 1;
  }

  if (pa->intl_args.max_repeat_sim > SHRT_MAX) {
    pr_append_new_chunk(glob_err, "Value too large at tag PRIMER_INTERNAL_MAX_LIBRARY_MISHYB");
    return 1;
  }
  if (pa->intl_args.max_repeat_sim < 0) {
    pr_append_new_chunk(glob_err, "Value too small at tag PRIMER_INTERNAL_MAX_LIBRARY_MISHYB");
    return 1;
  }

  if (pa->pair_max_repeat_sim > SHRT_MAX) {
    pr_append_new_chunk(glob_err, "Value too large at tag PRIMER_PAIR_MAX_LIBRARY_MISPRIMING");
    return 1;
  }
  if (pa->pair_max_repeat_sim < 0) {
    pr_append_new_chunk(glob_err, "Value too small at tag PRIMER_PAIR_MAX_LIBRARY_MISPRIMING");
    return 1;
  }
  if (pa->pair_max_diff_tm < 0) {
    pr_append_new_chunk(glob_err, "Value too small at tag PRIMER_PAIR_MAX_DIFF_TM");
    return 1;
  }

  if (pa->intl_args.max_template_mispriming >= 0 && pa->thermodynamic_template_alignment==0)
    pr_append_new_chunk(glob_err,
                        "PRIMER_INTERNAL_MAX_TEMPLATE_MISHYB is not supported");
  if (pa->intl_args.max_template_mispriming_th >= 0 && pa->thermodynamic_template_alignment==1)
    pr_append_new_chunk(glob_err,
                        "PRIMER_INTERNAL_MAX_TEMPLATE_MISHYB_TH is not supported");
  if (pa->primer_args.min_size < MIN_PRIMER_LENGTH) {
    pr_append_new_chunk(glob_err, "PRIMER_MIN_SIZE must be >= ");
    pr_append(glob_err, MACRO_VAL_AS_STRING(MIN_PRIMER_LENGTH));
  }

  if (pa->intl_args.min_size < MIN_PRIMER_LENGTH) {
    pr_append_new_chunk(glob_err, "PRIMER_INTERNAL_MIN_SIZE must be >= ");
    pr_append(glob_err, MACRO_VAL_AS_STRING(MIN_PRIMER_LENGTH));
  }

  if ((pa->pick_left_primer != 0 && pa->pick_left_primer != 1)
      || (pa->pick_right_primer != 0 && pa->pick_right_primer != 1)
      || (pa->pick_intl_oligo != 0 && pa->pick_intl_oligo != 1)) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_PICK_LEFT_PRIMER, PRIMER_PICK_RIGHT_PRIMER and "
                        "PRIMER_PICK_INTERNAL_OLIGO must be 0 or 1");
    return 1;
  }

  if (check_weights(pa, glob_err)) {
    return 1;
  }

  /* The quality penalty uses the difference to the upper limit */
  if (pa->quality_range_min < -MAX_PENALTY_WEIGHT
      || pa->quality_range_max > MAX_PENALTY_WEIGHT
      || pa->quality_range_min > pa->quality_range_max) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_QUALITY_RANGE_MIN and PRIMER_QUALITY_RANGE_MAX");
    return 1;
  }

  /* A negative position penalty would be a bonus. The only negative
     PRIMER_INSIDE_PENALTY is PR_INFINITE_POSITION_PENALTY (-1): no
     overlap with the target allowed. */
  if (!isfinite(pa->outside_penalty) || pa->outside_penalty < 0.0) {
    pr_append_new_chunk(glob_err, "PRIMER_OUTSIDE_PENALTY must be >= 0");
  } else if (pa->outside_penalty > MAX_PENALTY_WEIGHT) {
    pr_append_new_chunk(glob_err, "PRIMER_OUTSIDE_PENALTY must be <= ");
    pr_append(glob_err, MACRO_VAL_AS_STRING(MAX_PENALTY_WEIGHT));
  }
  if (!isfinite(pa->inside_penalty)
      || (pa->inside_penalty < 0.0
          && pa->inside_penalty != PR_INFINITE_POSITION_PENALTY)) {
    pr_append_new_chunk(glob_err, "PRIMER_INSIDE_PENALTY must be >= 0 or -1");
  } else if (pa->inside_penalty > MAX_PENALTY_WEIGHT) {
    pr_append_new_chunk(glob_err, "PRIMER_INSIDE_PENALTY must be <= ");
    pr_append(glob_err, MACRO_VAL_AS_STRING(MAX_PENALTY_WEIGHT));
  }

  if (pa->primer_args.max_size > MAX_PRIMER_LENGTH) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_MAX_SIZE exceeds built-in maximum of ");
    pr_append(glob_err, MACRO_VAL_AS_STRING(MAX_PRIMER_LENGTH));
    return 1;
  }

  if (pa->primer_args.opt_size > pa->primer_args.max_size) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_OPT_SIZE > PRIMER_MAX_SIZE");
    return 1;
  }

  if (pa->primer_args.opt_size < pa->primer_args.min_size) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_OPT_SIZE < PRIMER_MIN_SIZE");
    return 1;
  }

  if (pa->intl_args.max_size > MAX_PRIMER_LENGTH) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_INTERNAL_MAX_SIZE exceeds built-in maximum of ");
    pr_append(glob_err, MACRO_VAL_AS_STRING(MAX_PRIMER_LENGTH));
    return 1;
  }

  if (pa->intl_args.opt_size > pa->intl_args.max_size) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_INTERNAL_OPT_SIZE > PRIMER_INTERNAL_MAX_SIZE");
    return 1;
  }

  if (pa->intl_args.opt_size < pa->intl_args.min_size) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_INTERNAL_OPT_SIZE < PRIMER_INTERNAL_MIN_SIZE");
    return 1;
  }

  /* A GC clamp can not be bigger than the primer */
  if (pa->gc_clamp > pa->primer_args.min_size) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_GC_CLAMP > PRIMER_MIN_SIZE");
    return 1;
  }

  /* Must be >= 0 and <= 5 */
  if ((pa->max_end_gc < 0) 
      || (pa->max_end_gc > 5)) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_MAX_END_GC must be between 0 to 5");
    return 1;
  }

  /* PRIMER_MAX_END_GC=5 is no limit. Below 5, a longer GC clamp would
     reject every primer. */
  if (pa->max_end_gc < 5 && pa->gc_clamp > pa->max_end_gc) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_GC_CLAMP > PRIMER_MAX_END_GC");
    return 1;
  }

  /* Product size must be provided */
  if (0 == pa->num_product_size_ranges) {
    pr_append_new_chunk( glob_err,
                         "Empty value for PRIMER_PRODUCT_SIZE_RANGE");
    return 1;
  }
  for (i = 0; i < pa->num_product_size_ranges; i++) {
    if (pa->product_min_sizes[i] > pa->product_max_sizes[i] || pa->product_min_sizes[i] < 0) {
      pr_append_new_chunk(glob_err,
                          "Illegal element in PRIMER_PRODUCT_SIZE_RANGE");
      return 1;
    }
    if (pa->product_max_sizes[i] > PR_MAX_PRODUCT_SIZE) {
      pr_append_new_chunk(glob_err, "Value too large at tag PRIMER_PRODUCT_SIZE_RANGE (maximum "
                          MACRO_VAL_AS_STRING(PR_MAX_PRODUCT_SIZE) ")");
      return 1;
    }
  }
  if (pa->product_opt_size > PR_MAX_PRODUCT_SIZE) {
    pr_append_new_chunk(glob_err, "Value too large at tag PRIMER_PRODUCT_OPT_SIZE (maximum "
                        MACRO_VAL_AS_STRING(PR_MAX_PRODUCT_SIZE) ")");
    return 1;
  }

  /* Compared only if both are limits, see PR_DEFAULT_PRODUCT_MIN_TM */
  if (pa->product_min_tm > PR_DEFAULT_PRODUCT_MIN_TM
      && pa->product_max_tm < PR_DEFAULT_PRODUCT_MAX_TM
      && pa->product_min_tm > pa->product_max_tm) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_PRODUCT_MIN_TM > PRIMER_PRODUCT_MAX_TM");
    return 1;
  }
  /* No lower limit: a negative value sets no optimum */
  if (pa->product_opt_tm > 200) {
    pr_append_new_chunk(glob_err, "PRIMER_PRODUCT_OPT_TM must be <= 200");
    return 1;
  }

  product_min_size = INT_MAX;
  /* Check if the primer is bigger than the product */
  for(i=0;i<pa->num_product_size_ranges;i++)
    if(pa->product_min_sizes[i]<product_min_size) product_min_size=pa->product_min_sizes[i];

  if (pa->primer_args.max_size > product_min_size) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_MAX_SIZE > min PRIMER_PRODUCT_SIZE_RANGE");
    return 1;
  }

  if ((pa->pick_intl_oligo == 1 )
      && pa->intl_args.max_size > product_min_size) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_INTERNAL_MAX_SIZE > min PRIMER_PRODUCT_SIZE_RANGE");
    return 1;
  }

  /* There must be at least one primer returned */
  if (pa->num_return < 1) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_NUM_RETURN < 1");
    return 1;
  }

  if ((pa->primer_args.must_match_five_prime != NULL) && (strlen(pa->primer_args.must_match_five_prime) != 5)) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_MUST_MATCH_FIVE_PRIME must have 5 characters");
    return 1;
  }
  if ((pa->primer_args.must_match_three_prime != NULL) && (strlen(pa->primer_args.must_match_three_prime) != 5)) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_MUST_MATCH_THREE_PRIME must have 5 characters");
    return 1;
  }
  if ((pa->intl_args.must_match_five_prime != NULL) && (strlen(pa->intl_args.must_match_five_prime) != 5)) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_INTERNAL_MUST_MATCH_FIVE_PRIME must have 5 characters");
    return 1;
  }
  if ((pa->intl_args.must_match_three_prime != NULL) && (strlen(pa->intl_args.must_match_three_prime) != 5)) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_INTERNAL_MUST_MATCH_THREE_PRIME must have 5 characters");
    return 1;
  }

  if (sa->incl_length >= INT_MAX) {
    pr_append_new_chunk(per_sequence_err, "Value for SEQUENCE_INCLUDED_REGION too large");
    return 1;
  }

  /* Same condition as in _adjust_seq_args(), which creates trimmed_seq only
     for a valid region. The checks below use trimmed_seq. */
  if (sa->incl_start < 0 || sa->incl_length < 0
      || (long long) sa->incl_start + sa->incl_length > template_len) {
    pr_append_new_chunk(per_sequence_err, "Illegal value for SEQUENCE_INCLUDED_REGION");
    return 1;
  }

  /* A sequencing primer has no product, but must fit in the template */
  if (pa->primer_task == pick_sequencing_primers
      && sa->incl_length < pa->primer_args.min_size) {
    pr_append_new_chunk(per_sequence_err,
                        "SEQUENCE_TEMPLATE length < PRIMER_MIN_SIZE");
    return 1;
  }

  /* The product must fit in the included region */
  if (sa->incl_length < product_min_size && pa->pick_left_primer == 1
      && pa->pick_right_primer == 1) {
    if (pa->primer_task == check_primers) {
      pr_append_new_chunk(warnings,
                          "SEQUENCE_INCLUDED_REGION length < min PRIMER_PRODUCT_SIZE_RANGE");
    } else if (pa->primer_task != pick_primer_list
               && pa->primer_task != pick_sequencing_primers) {
      pr_append_new_chunk(per_sequence_err,
                          "SEQUENCE_INCLUDED_REGION length < min PRIMER_PRODUCT_SIZE_RANGE");
    }

    if (pa->primer_task == generic) {
      return 1;
    }
  }

  if (pa->max_end_stability < 0) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_MAX_END_STABILITY must be non-negative");
    return 1;
  }

  /* Does the template have start_codon_seq (ATG by default) at this position?
     The codon must not reach beyond the right end of the included region; it
     may lie left of it. */
  if (!PR_START_CODON_POS_IS_NULL(sa)) {
    if (!PR_POSITION_PENALTY_IS_NULL(pa)) {
      pr_append_new_chunk(per_sequence_err,
                          "Cannot accept both SEQUENCE_START_CODON_POSITION and non-default ");
      pr_append(per_sequence_err,
                "arguments for PRIMER_INSIDE_PENALTY or PRIMER_OUTSIDE_PENALTY");
    }
    /* _adjust_seq_args() has already made start_codon_pos relative to the
       included region, so compare with incl_length and add incl_start back when
       looking at the full sequence. */
    if (sa->start_codon_pos > sa->incl_length - 3) {
      pr_append_new_chunk(per_sequence_err,
                          "Start codon position not contained in SEQUENCE_INCLUDED_REGION");
      return 1;
    } else {
      if (sa->start_codon_seq[0] == 'X') {
        pr_append_new_chunk(per_sequence_err,
                            "No codon provided in SEQUENCE_START_CODON_SEQUENCE");
        return 1;
      }
      /* Left of the included region the codon only sets the reading
         frame, but it is compared if the template contains it */
      if (sa->incl_start + sa->start_codon_pos >= 0) {
        const char *codon = sa->sequence + sa->incl_start + sa->start_codon_pos;
        if (((char) toupper((unsigned char) codon[0]) != sa->start_codon_seq[0])
            || ((char) toupper((unsigned char) codon[1]) != sa->start_codon_seq[1])
            || ((char) toupper((unsigned char) codon[2]) != sa->start_codon_seq[2])) {
          pr_append_new_chunk(per_sequence_err,
                              "No start codon at SEQUENCE_START_CODON_POSITION");
          return 1;
        }
      }
    }
  }

  if (NULL != sa->quality) {
    if(pa->primer_args.min_seq_quality != 0 && pa->primer_args.min_seq_quality < pa->quality_range_min) {
      pr_append_new_chunk(glob_err,
                          "PRIMER_MIN_QUALITY < PRIMER_QUALITY_RANGE_MIN");
      return 1;
    }
    if (pa->primer_args.min_seq_quality != 0 && pa->primer_args.min_seq_quality > pa->quality_range_max) {
      pr_append_new_chunk(glob_err,
                          "PRIMER_MIN_QUALITY > PRIMER_QUALITY_RANGE_MAX");
      return 1;
    }
    if (pa->primer_args.min_seq_end_quality != 0 && pa->primer_args.min_seq_end_quality < pa->quality_range_min) {
      pr_append_new_chunk(glob_err,
                          "PRIMER_MIN_END_QUALITY < PRIMER_QUALITY_RANGE_MIN");
      return 1;
    }
    if (pa->primer_args.min_seq_end_quality != 0 && pa->primer_args.min_seq_end_quality > pa->quality_range_max) {
      pr_append_new_chunk(glob_err,
                          "PRIMER_MIN_END_QUALITY > PRIMER_QUALITY_RANGE_MAX");
      return 1;
    }
    if (pa->intl_args.min_seq_quality != 0 && pa->intl_args.min_seq_quality <pa->quality_range_min) {
      pr_append_new_chunk(glob_err,
                          "PRIMER_INTERNAL_MIN_QUALITY < PRIMER_QUALITY_RANGE_MIN");
      return 1;
    }
    if (pa->intl_args.min_seq_quality != 0 && pa->intl_args.min_seq_quality > pa->quality_range_max) {
      pr_append_new_chunk(glob_err,
                          "PRIMER_INTERNAL_MIN_QUALITY > PRIMER_QUALITY_RANGE_MAX");
      return 1;
    }
    for(i=0; i < sa->num_quality_vals; i++) {
      if(sa->quality[i] < pa->quality_range_min ||
         sa->quality[i] > pa->quality_range_max) {
        pr_append_new_chunk(per_sequence_err,
                            "Sequence quality score out of range");
        return 1;
      }
    }
  }
  else {
    /* Without SEQUENCE_QUALITY every oligo gets the highest quality
       (sequence_quality_is_ok()), so the quality weights add nothing */
    if (pa->primer_args.weights.seq_quality) {
      pr_append_new_chunk(warnings,
                          "PRIMER_WT_SEQ_QUAL has no effect without SEQUENCE_QUALITY");
    }
    if (pa->intl_args.weights.seq_quality) {
      pr_append_new_chunk(warnings,
                          "PRIMER_INTERNAL_WT_SEQ_QUAL has no effect without SEQUENCE_QUALITY");
    }
    if (pa->primer_args.weights.seq_end_quality) {
      pr_append_new_chunk(warnings,
                          "PRIMER_WT_END_QUAL has no effect without SEQUENCE_QUALITY");
    }
  }

  /* Checked before the template, which was made from these oligos if
     there is no SEQUENCE_TEMPLATE */
  if (check_given_oligo_bases(pa, sa->left_input,
                              "SEQUENCE_PRIMER", per_sequence_err, warnings)
      || check_given_oligo_bases(pa, sa->right_input,
                                 "SEQUENCE_PRIMER_REVCOMP",
                                 per_sequence_err, warnings)
      || check_given_oligo_bases(pa, sa->intl_input,
                                 "SEQUENCE_INTERNAL_OLIGO",
                                 per_sequence_err, warnings)) {
    return 1;
  }

  if ((unrecognized_base = dna_to_upper(sa->trimmed_seq, 0))) {
    if (pa->liberal_base) {
      pr_append_new_chunk(warnings,
                          "Unrecognized base in input sequence");
    } else {
      pr_append_new_chunk(per_sequence_err,
                          "Unrecognized base in input sequence");
      return 1;
    }
  }

  if (NULL != sa->overhang_left) {
    overhang_left_len = strlen(sa->overhang_left);
    if ((unsigned) pa->primer_args.max_size  + overhang_left_len > THAL_MAX_ALIGN) {
      pr_append_new_chunk(per_sequence_err,
           "PRIMER_MAX_SIZE + SEQUENCE_OVERHANG_LEFT exceeds built-in maximum of ");
      pr_append(per_sequence_err, MACRO_VAL_AS_STRING(THAL_MAX_ALIGN));
      return 1;
    }
    if ((unrecognized_base = dna_to_upper(sa->overhang_left, 0))) {
      pr_append_new_chunk(per_sequence_err, "Unrecognized base in left overhang");
      return 1;
    }
  }

  if (NULL != sa->overhang_right) {
    overhang_right_len = strlen(sa->overhang_right);
    if ((unsigned) pa->primer_args.max_size + overhang_right_len > THAL_MAX_ALIGN) {
      pr_append_new_chunk(per_sequence_err,
           "PRIMER_MAX_SIZE + SEQUENCE_OVERHANG_RIGHT exceeds built-in maximum of ");
      pr_append(per_sequence_err, MACRO_VAL_AS_STRING(THAL_MAX_ALIGN));
      return 1;
    }
    if ((unrecognized_base = dna_to_upper(sa->overhang_right, 0))) {
      pr_append_new_chunk(per_sequence_err, "Unrecognized base in right overhang");
      return 1;
    }
  }

  if (check_tm_and_bound(pa, glob_err)) {
    return 1;
  }

  if (pa->primer_args.opt_tm < pa->primer_args.min_tm
      || pa->primer_args.opt_tm > pa->primer_args.max_tm) {
    pr_append_new_chunk(glob_err,
                        "Optimum primer Tm lower than minimum or higher than maximum");
    return 1;
  }

  if (pa->intl_args.opt_tm < pa->intl_args.min_tm
      || pa->intl_args.opt_tm > pa->intl_args.max_tm) {
    pr_append_new_chunk(glob_err,
                        "Optimum internal oligo Tm lower than minimum or higher than maximum");
    return 1;
  }

  if (pa->primer_args.opt_bound < pa->primer_args.min_bound
      || pa->primer_args.opt_bound > pa->primer_args.max_bound) {
    pr_append_new_chunk(glob_err,
                        "Optimum primer fraction binding lower than minimum or higher than maximum");
    return 1;
  }

  if (pa->intl_args.opt_bound < pa->intl_args.min_bound
      || pa->intl_args.opt_bound > pa->intl_args.max_bound) {
    pr_append_new_chunk(glob_err,
                        "Optimum internal oligo fraction binding lower than minimum or higher than maximum");
    return 1;
  }

  if (pa->annealing_temp > 0.0) {
    if (pa->annealing_temp > 100.0) {
      pr_append_new_chunk(glob_err,
                          "Annealing temperature higher than 100 C");
      return 1;
    }
    if (pa->salt_corrections == 2) {
      pr_append_new_chunk(glob_err,
       "Primer binding does not work with Owczarzy salt correction (PRIMER_SALT_CORRECTIONS=2)");
      return 1;
    }
  }

  /* Without this check an unknown method makes every Tm the error
     value, and all oligos are rejected as "low tm" without a reason. */
  if ((int) pa->tm_method < (int) breslauer_1986
      || (int) pa->tm_method > (int) santalucia_2004) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_TM_FORMULA");
    return 1;
  }

  /* The possible 3' end stabilities depend on the table of
     PRIMER_TM_FORMULA, so a limit that suits one table can be useless
     or reject every primer with the other. 100 and more (the old
     default) turn the check off on purpose and are not reported. */
  if ((pa->pick_left_primer || pa->pick_right_primer)
      && pa->max_end_stability < 100.0) {
    double lowest_end_stability, highest_end_stability;
    end_stability_range(pa->tm_method, &lowest_end_stability,
                        &highest_end_stability);
    if (pa->max_end_stability >= highest_end_stability) {
      pr_append_new_chunk(warnings,
                          "PRIMER_MAX_END_STABILITY too high for "
                          "PRIMER_TM_FORMULA, no effect");
    } else if (pa->max_end_stability < lowest_end_stability) {
      pr_append_new_chunk(warnings,
                          "PRIMER_MAX_END_STABILITY too low for "
                          "PRIMER_TM_FORMULA, rejects all primers");
    }
  }
  if (pa->thermodynamic_oligo_alignment != 0 && pa->thermodynamic_oligo_alignment != 1) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT");
    return 1;
  }
  if (pa->mask_template != 0 && pa->mask_template != 1) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_MASK_TEMPLATE");
    return 1;
  }
  if (pa->thermodynamic_template_alignment != 0
      && pa->thermodynamic_template_alignment != 1) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_THERMODYNAMIC_TEMPLATE_ALIGNMENT");
    return 1;
  }
  if (pa->lowercase_masking != 0 && pa->lowercase_masking != 1) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_LOWERCASE_MASKING");
    return 1;
  }
  if (pa->explain_flag < 0 || pa->explain_flag > 2) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_EXPLAIN_FLAG");
    return 1;
  }
  if ((int) pa->salt_corrections < (int) schildkraut
      || (int) pa->salt_corrections > (int) owczarzy) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_SALT_CORRECTIONS");
    return 1;
  }

  if (pa->primer_args.min_gc_content > pa->primer_args.max_gc_content
      || pa->primer_args.min_gc_content < 0
      || pa->primer_args.max_gc_content > 100) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_MAX_GC and PRIMER_MIN_GC");
    return 1;
  }

  if (pa->intl_args.min_gc_content > pa->intl_args.max_gc_content
      || pa->intl_args.min_gc_content < 0
      || pa->intl_args.max_gc_content > 100) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_INTERNAL_MAX_GC and PRIMER_INTERNAL_MIN_GC");
    return 1;
  }
  /* No lower limit: a negative value sets no optimum */
  if (pa->primer_args.opt_gc_content > 100) {
    pr_append_new_chunk(glob_err, "PRIMER_OPT_GC_PERCENT must be <= 100");
    return 1;
  }
  if (pa->intl_args.opt_gc_content > 100) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_INTERNAL_OPT_GC_PERCENT must be <= 100");
    return 1;
  }
  if (pa->primer_args.max_num_ns < 0) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_MAX_NS_ACCEPTED");
    return 1;
  }
  if (pa->intl_args.max_num_ns < 0){
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_INTERNAL_MAX_NS_ACCEPTED");
    return 1;
  }
  if (pa->primer_args.max_self_any < 0 || pa->primer_args.max_self_any > SHRT_MAX
      || pa->primer_args.max_self_end < 0 || pa->primer_args.max_self_end > SHRT_MAX
      || pa->pair_max_compl_any < 0 || pa->pair_max_compl_any > SHRT_MAX 
      || pa->pair_max_compl_end < 0 || pa->pair_max_compl_end > SHRT_MAX) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for primer complementarity restrictions");
    return 1;
  }
  
  if (pa->primer_args.max_self_any_th < 0
      || pa->primer_args.max_self_end_th < 0 || pa->primer_args.max_hairpin_th < 0
      || pa->pair_max_compl_any_th < 0 || pa->pair_max_compl_end_th < 0) {
     pr_append_new_chunk(glob_err,
                         "Illegal value for primer complementarity restrictions (thermod. approach)");
     return 1;
  }
   
  if( pa->intl_args.max_self_any < 0 || pa->intl_args.max_self_any > SHRT_MAX
      || pa->intl_args.max_self_end < 0 || pa->intl_args.max_self_end > SHRT_MAX) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for internal oligo complementarity restrictions");
    return 1;
  }
  
  if( pa->intl_args.max_self_any_th < 0
      || pa->intl_args.max_self_end_th < 0 || pa->intl_args.max_hairpin_th < 0) {
     pr_append_new_chunk(glob_err,
                         "Illegal value for internal oligo complementarity restrictions");
     return 1;
  }
   
  /* The salt corrections take the logarithm of the concentration in
     mol/l, so a value that is 0 after the division is no salt. The
     negated tests down to formamide also reject NaN, which a program
     that uses the library can set. */
  if (!(pa->primer_args.salt_conc / 1000.0 > 0) || !(pa->primer_args.dna_conc > 0)) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for primer salt or dna concentration");
    return 1;
  }

  if (!(pa->primer_args.dntp_conc >= 0)
      || !(pa->primer_args.divalent_conc >= 0)) { /* added by T.Koressaar */
    pr_append_new_chunk(glob_err, "Illegal value for primer divalent salt or dNTP concentration");
    return 1;
  }

  if (!(pa->intl_args.salt_conc / 1000.0 > 0) || !(pa->intl_args.dna_conc > 0)) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for internal oligo salt or dna concentration");
    return 1;
  }

  if (!(pa->intl_args.dntp_conc >= 0)
      || !(pa->intl_args.divalent_conc >= 0)) { /* added by T.Koressaar */
    pr_append_new_chunk(glob_err,
                        "Illegal value for internal oligo divalent salt or dNTP concentration");
    return 1;
  }

  /* Negative values would reverse the DMSO and formamide corrections
     and raise the Tm */
  if (!(pa->primer_args.dmso_conc >= 0.0 && pa->primer_args.dmso_conc <= 100.0)
      || !(pa->primer_args.dmso_fact >= 0.0
           && pa->primer_args.dmso_fact <= PR_MAX_DMSO_FACTOR)
      || !(pa->primer_args.formamide_conc >= 0.0
           && pa->primer_args.formamide_conc <= PR_MAX_FORMAMIDE_CONC)) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for primer DMSO or formamide concentration "
                        "or DMSO factor");
    return 1;
  }

  if (!(pa->intl_args.dmso_conc >= 0.0 && pa->intl_args.dmso_conc <= 100.0)
      || !(pa->intl_args.dmso_fact >= 0.0
           && pa->intl_args.dmso_fact <= PR_MAX_DMSO_FACTOR)
      || !(pa->intl_args.formamide_conc >= 0.0
           && pa->intl_args.formamide_conc <= PR_MAX_FORMAMIDE_CONC)) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for internal oligo DMSO or formamide concentration "
                        "or DMSO factor");
    return 1;
  }

  /* Internal oligos and primers are usually in the same reaction;
     different salt conditions give Tm values that do not fit together */
  if (pa->pick_intl_oligo
      && (pa->pick_left_primer || pa->pick_right_primer)) {
    char salt_diff_tags[300];
    salt_diff_tags[0] = '\0';
    if (pa->intl_args.salt_conc != pa->primer_args.salt_conc) {
      strcat(salt_diff_tags, " PRIMER_INTERNAL_SALT_MONOVALENT");
    }
    if (pa->intl_args.divalent_conc != pa->primer_args.divalent_conc) {
      strcat(salt_diff_tags, " PRIMER_INTERNAL_SALT_DIVALENT");
    }
    if (pa->intl_args.dntp_conc != pa->primer_args.dntp_conc) {
      strcat(salt_diff_tags, " PRIMER_INTERNAL_DNTP_CONC");
    }
    if (salt_diff_tags[0] != '\0') {
      char warning_msg[sizeof(salt_diff_tags) + 120];
      snprintf(warning_msg, sizeof(warning_msg),
               "Internal oligo and primers are calculated for different "
               "salt conditions; differs from the primer value:%s",
               salt_diff_tags);
      pr_append_new_chunk(warnings, warning_msg);
    }

    char additive_diff_tags[150];
    additive_diff_tags[0] = '\0';
    if (pa->intl_args.dmso_conc != pa->primer_args.dmso_conc) {
      strcat(additive_diff_tags, " PRIMER_INTERNAL_DMSO_CONC");
    }
    if (pa->intl_args.dmso_fact != pa->primer_args.dmso_fact) {
      strcat(additive_diff_tags, " PRIMER_INTERNAL_DMSO_FACTOR");
    }
    if (pa->intl_args.formamide_conc != pa->primer_args.formamide_conc) {
      strcat(additive_diff_tags, " PRIMER_INTERNAL_FORMAMIDE_CONC");
    }
    if (additive_diff_tags[0] != '\0') {
      char warning_msg[sizeof(additive_diff_tags) + 120];
      snprintf(warning_msg, sizeof(warning_msg),
               "Internal oligo and primers are calculated for different "
               "DMSO or formamide settings; differs from the primer value:%s",
               additive_diff_tags);
      pr_append_new_chunk(warnings, warning_msg);
    }
  }

  if (!_PR_DEFAULT_POSITION_PENALTIES(pa) && sa->targets.num_intervals > 1) {
    pr_append_new_chunk(per_sequence_err,
                        "Non-default inside penalty or outside penalty ");
    pr_append(per_sequence_err,
              "is valid only when number of targets <= 1");
  }
  if (!_PR_DEFAULT_POSITION_PENALTIES(pa) && 0 == sa->targets.num_intervals) {
    pr_append_new_chunk(warnings,
                        "Non-default inside penalty or outside penalty ");
    pr_append(warnings,
              "has no effect when number of targets is 0");
  }
  /* check_primers uses the given primers without these flags */
  if (pa->primer_task != check_primers) {
    if (pa->pick_left_primer != 1 && sa->left_input) {
      pr_append_new_chunk(warnings,
                          "SEQUENCE_PRIMER has no effect without PRIMER_PICK_LEFT_PRIMER=1");
    }
    if (pa->pick_right_primer != 1 && sa->right_input) {
      pr_append_new_chunk(warnings,
                          "SEQUENCE_PRIMER_REVCOMP has no effect without PRIMER_PICK_RIGHT_PRIMER=1");
    }
  }
  if (pa->pick_intl_oligo != 1 && sa->intl_input) {
    pr_append_new_chunk(per_sequence_err,
                        "Not specified to pick internal oligos");
    pr_append(per_sequence_err,
              " but a specific internal oligo is provided");
  }
  if (sa->intl_input) {
    if (strlen(sa->intl_input) > MAX_PRIMER_LENGTH) {
      pr_append_new_chunk(per_sequence_err,
                          "Specified internal oligo exceeds built-in maximum of ");
      pr_append(per_sequence_err, MACRO_VAL_AS_STRING(MAX_PRIMER_LENGTH));
      return 1;
    }
    if (strlen(sa->intl_input) > (unsigned) pa->intl_args.max_size)
      pr_append_new_chunk(warnings,
                          "Specified internal oligo > PRIMER_INTERNAL_MAX_SIZE");

    if (strlen(sa->intl_input) < MIN_PRIMER_LENGTH) {
      pr_append_new_chunk(per_sequence_err,
                          "Specified internal oligo shorter than ");
      pr_append(per_sequence_err, MACRO_VAL_AS_STRING(MIN_PRIMER_LENGTH));
    } else if (strlen(sa->intl_input) < (unsigned) pa->intl_args.min_size) {
      pr_append_new_chunk(warnings,
                          "Specified internal oligo < PRIMER_INTERNAL_MIN_SIZE");
    }

    /* PRIMER_INTERNAL_NO_5_PRIME_G filters only the search; a specified
       oligo is used, but gets a warning. It is printed as given, so its
       first base is its 5' end. */
    if (pa->no_intl_5_prime_g > 0
        && toupper((unsigned char) sa->intl_input[0]) == 'G') {
      pr_append_new_chunk(warnings,
                          "Specified internal oligo has a G at the 5' end");
    }

    /* With PRIMER_INTERNAL_REV_COMP_G_RICH the oligo may also be given
       as the reverse complement, see add_given_oligo() */
    char intl_input_revcomp[MAX_PRIMER_LENGTH + 1];
    int revcomp_allowed = pa->revcomp_intl_g_rich > 0;
    p3_reverse_complement(sa->intl_input, intl_input_revcomp);
    if (!oligo_in_sequence(sa->sequence, sa->intl_input)
        && !(revcomp_allowed && oligo_in_sequence(sa->sequence, intl_input_revcomp))) {
      pr_append_new_chunk(per_sequence_err,
                          "Specified internal oligo not in sequence");
    } else if (!oligo_in_sequence(sa->trimmed_seq, sa->intl_input)
               && !(revcomp_allowed && oligo_in_sequence(sa->trimmed_seq, intl_input_revcomp))) {
      pr_append_new_chunk(per_sequence_err,
                          "Specified internal oligo not in Included Region");
    }
  }
  if (sa->left_input) {
    if (strlen(sa->left_input) > MAX_PRIMER_LENGTH) {
      pr_append_new_chunk(per_sequence_err,
                          "Specified left primer exceeds built-in maximum of ");
      pr_append(per_sequence_err, MACRO_VAL_AS_STRING(MAX_PRIMER_LENGTH));
      return 1;
    }
    if (strlen(sa->left_input) + overhang_left_len > THAL_MAX_ALIGN) {
      pr_append_new_chunk(per_sequence_err,
                          "Specified left primer + overhang exceeds built-in maximum of ");
      pr_append(per_sequence_err, MACRO_VAL_AS_STRING(THAL_MAX_ALIGN));
      return 1;
    }
    if (strlen(sa->left_input) > (unsigned) pa->primer_args.max_size)
      pr_append_new_chunk(warnings,
                          "Specified left primer > PRIMER_MAX_SIZE");
    if (strlen(sa->left_input) < MIN_PRIMER_LENGTH) {
      pr_append_new_chunk(per_sequence_err,
                          "Specified left primer shorter than ");
      pr_append(per_sequence_err, MACRO_VAL_AS_STRING(MIN_PRIMER_LENGTH));
    } else if (strlen(sa->left_input) < (unsigned) pa->primer_args.min_size) {
      pr_append_new_chunk(warnings,
                          "Specified left primer < PRIMER_MIN_SIZE");
    }
    if (!oligo_in_sequence(sa->sequence, sa->left_input)) {
      pr_append_new_chunk(per_sequence_err,
                          "Specified left primer not in sequence");
    } else if (!oligo_in_sequence(sa->trimmed_seq, sa->left_input)) {
      pr_append_new_chunk(per_sequence_err,
                          "Specified left primer not in Included Region");
    }
  }
  if (sa->right_input) {
    if (strlen(sa->right_input) > MAX_PRIMER_LENGTH) {
      pr_append_new_chunk(per_sequence_err,
                          "Specified right primer exceeds built-in maximum of ");
      pr_append(per_sequence_err, MACRO_VAL_AS_STRING(MAX_PRIMER_LENGTH));
      return 1;
    }
    if (strlen(sa->right_input) + overhang_right_len > THAL_MAX_ALIGN) {
      pr_append_new_chunk(per_sequence_err,
                          "Specified right primer + overhang exceeds built-in maximum of ");
      pr_append(per_sequence_err, MACRO_VAL_AS_STRING(THAL_MAX_ALIGN));
      return 1;
    }
    if (strlen(sa->right_input) < MIN_PRIMER_LENGTH) {
      pr_append_new_chunk(per_sequence_err,
                          "Specified right primer shorter than ");
      pr_append(per_sequence_err, MACRO_VAL_AS_STRING(MIN_PRIMER_LENGTH));
    } else if (strlen(sa->right_input) < (unsigned) pa->primer_args.min_size) {
      pr_append_new_chunk(warnings,
                          "Specified right primer < PRIMER_MIN_SIZE");
    }
    if (strlen(sa->right_input) > (unsigned) pa->primer_args.max_size)
      pr_append_new_chunk(warnings,
                          "Specified right primer > PRIMER_MAX_SIZE");
    p3_reverse_complement(sa->right_input,right_input_revcomp);
    if (!oligo_in_sequence(sa->sequence, right_input_revcomp)) {
      pr_append_new_chunk(per_sequence_err,
                          "Specified right primer not in sequence");
    } else if (!oligo_in_sequence(sa->trimmed_seq, right_input_revcomp)) {
      pr_append_new_chunk(per_sequence_err,
                          "Specified right primer not in Included Region");
    } else if (sa->left_input) {
      if (strcmp_nocase(sa->left_input, right_input_revcomp) == 0) {
        pr_append_new_chunk(per_sequence_err,
                          "Specified left and right primer are reverse complementary");
      }
      if (strcmp_nocase(sa->left_input, sa->right_input) == 0) {
        pr_append_new_chunk(warnings,
                          "Specified left and right primer are identical");
      }
    }
  }

  /* Only pairs are checked for the junctions, see
     choose_pair_or_triple() */
  if (sa->num_primer_overlap_junctions > 0
      && (!pa->pick_left_primer || !pa->pick_right_primer
          || pa->primer_task == pick_primer_list
          || pa->primer_task == pick_sequencing_primers)) {
    pr_append_new_chunk(warnings,
                        "SEQUENCE_OVERLAP_JUNCTION_LIST has no effect when no primer pairs are picked");
  }

  /* make_complete_oligo_lists() and pick_sequencing_primer_list() do
     not use given oligos */
  if (pa->primer_task == pick_primer_list
      || pa->primer_task == pick_sequencing_primers) {
    if (sa->left_input != NULL || sa->right_input != NULL
        || sa->intl_input != NULL) {
      pr_append_new_chunk(warnings,
                          "SEQUENCE_PRIMER, SEQUENCE_PRIMER_REVCOMP and SEQUENCE_INTERNAL_OLIGO have no effect with this PRIMER_TASK");
    }
  }

  /* Weights that cannot have an effect are allowed. A negative
     PRIMER_OPT_GC_PERCENT, PRIMER_INTERNAL_OPT_GC_PERCENT or
     PRIMER_PRODUCT_OPT_TM, and a PRIMER_PRODUCT_OPT_SIZE of 0 or
     below, set no optimum (the default): calc_oligo_penalty() and
     calc_pair_penalty() then ignore their weights without a warning. A weight
     that needs internal oligos or a library that is missing gives a warning. */
  if ((pa->pick_intl_oligo != 1) &&
      (pa->pr_pair_weights.intl_penalty)) {
    pr_append_new_chunk(warnings,
                        "PRIMER_PAIR_WT_IO_PENALTY has no effect when no internal oligo is picked");
  }

  /* As for any other lack of memory, choose_primers() returns NULL */
  if (pa->primer_args.seq_lib_out_of_memory
      || pa->intl_args.seq_lib_out_of_memory) {
    errno = ENOMEM;
    longjmp(_jmp_buf, 1);
  }
  /* A library that could not be read completely; primer3_core reports
     this already when it reads the record */
  if (pa->primer_args.seq_lib != NULL
      && pa->primer_args.seq_lib->error_text.data != NULL) {
    pr_append_new_chunk(glob_err, pa->primer_args.seq_lib->error_text.data);
    return 1;
  }
  if (pa->intl_args.seq_lib != NULL
      && pa->intl_args.seq_lib->error_text.data != NULL) {
    pr_append_new_chunk(glob_err, pa->intl_args.seq_lib->error_text.data);
    return 1;
  }
  /* p3_end_record() adds the reverse complements */
  if ((pa->primer_args.seq_lib != NULL
       && pa->primer_args.seq_lib->seqs_revcomp == NULL)
      || (pa->intl_args.seq_lib != NULL
          && pa->intl_args.seq_lib->seqs_revcomp == NULL)) {
    pr_append_new_chunk(glob_err,
                        "p3_end_record() missing after p3_init_library()");
    return 1;
  }

  if (pa->primer_args.weights.repeat_sim && (!seq_lib_num_seqs(pa->primer_args.seq_lib))) {
    pr_append_new_chunk(warnings,
                        "PRIMER_WT_LIBRARY_MISPRIMING has no effect without PRIMER_MISPRIMING_LIBRARY");
  }

  if (pa->intl_args.weights.repeat_sim && (!seq_lib_num_seqs(pa->intl_args.seq_lib))) {
    pr_append_new_chunk(warnings,
                        "PRIMER_INTERNAL_WT_LIBRARY_MISHYB has no effect without PRIMER_INTERNAL_MISHYB_LIBRARY");
  }

  if (pa->pr_pair_weights.repeat_sim && (!(seq_lib_num_seqs(pa->primer_args.seq_lib)))) {
    pr_append_new_chunk(warnings,
                        "PRIMER_PAIR_WT_LIBRARY_MISPRIMING has no effect without PRIMER_MISPRIMING_LIBRARY");
  }

  if (pa->sequencing.lead < 0) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_SEQUENCING_LEAD");
    return 1;
  }

  if (pa->sequencing.interval < 0) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_SEQUENCING_INTERVAL");
    return 1;
  }

  if (pa->sequencing.accuracy < 0) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_SEQUENCING_ACCURACY");
    return 1;
  }

  /* The upper limit keeps the position arithmetic in
     pick_sequencing_primer_list() inside int */
  if (pa->sequencing.spacing < 25 || pa->sequencing.spacing > 10000) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_SEQUENCING_SPACING");
    return 1;
  }

  if(pa->sequencing.interval > pa->sequencing.spacing) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_SEQUENCING_INTERVAL > PRIMER_SEQUENCING_SPACING");
    return 1;
  }

  if(pa->sequencing.accuracy > pa->sequencing.spacing) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_SEQUENCING_ACCURACY > PRIMER_SEQUENCING_SPACING");
    return 1;
  }

  if(pa->sequencing.lead > pa->sequencing.spacing) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_SEQUENCING_LEAD > PRIMER_SEQUENCING_SPACING");
    return 1;
  }

  if((sa->force_left_start != PR_NULL_FORCE_POSITION) && (sa->force_left_end != PR_NULL_FORCE_POSITION)
     && (sa->force_left_start > sa->force_left_end)) {
    pr_append_new_chunk(per_sequence_err,
                        "SEQUENCE_FORCE_LEFT_START > SEQUENCE_FORCE_LEFT_END");
    return 1;
  }

  if((sa->force_right_end != PR_NULL_FORCE_POSITION) && (sa->force_right_start != PR_NULL_FORCE_POSITION)
     && (sa->force_right_end > sa->force_right_start)) {
    pr_append_new_chunk(per_sequence_err,
                        "SEQUENCE_FORCE_RIGHT_END > SEQUENCE_FORCE_RIGHT_START");
    return 1;
  }

  /* Both on the same bases, see the same check of given primers */
  if (sa->force_left_start != PR_NULL_FORCE_POSITION
      && sa->force_left_end != PR_NULL_FORCE_POSITION
      && sa->force_left_start == sa->force_right_end
      && sa->force_left_end == sa->force_right_start) {
    pr_append_new_chunk(per_sequence_err,
                        "Forced left and right primer are reverse complementary");
    return 1;
  }

  /* With both ends forced the primer length is taken from the
     positions, not limited by PRIMER_MIN_SIZE or PRIMER_MAX_SIZE; the
     primer must have at least MIN_PRIMER_LENGTH bases, and the primer
     and the primer with its overhang must fit the oligo buffers. */
  if ((sa->force_left_start != PR_NULL_FORCE_POSITION) && (sa->force_left_end != PR_NULL_FORCE_POSITION)) {
    if (sa->force_left_end - sa->force_left_start + 1 < MIN_PRIMER_LENGTH) {
      pr_append_new_chunk(per_sequence_err,
                          "Forced left primer shorter than ");
      pr_append(per_sequence_err, MACRO_VAL_AS_STRING(MIN_PRIMER_LENGTH));
      return 1;
    }
    if (sa->force_left_end - sa->force_left_start >= MAX_PRIMER_LENGTH) {
      pr_append_new_chunk(per_sequence_err,
                          "Forced left primer longer than ");
      pr_append(per_sequence_err, MACRO_VAL_AS_STRING(MAX_PRIMER_LENGTH));
      return 1;
    }
    if (sa->force_left_end - sa->force_left_start + 1
        + overhang_left_len > THAL_MAX_ALIGN) {
      pr_append_new_chunk(per_sequence_err,
                          "Forced left primer + overhang longer than ");
      pr_append(per_sequence_err, MACRO_VAL_AS_STRING(THAL_MAX_ALIGN));
      return 1;
    }
  }

  if ((sa->force_right_start != PR_NULL_FORCE_POSITION) && (sa->force_right_end != PR_NULL_FORCE_POSITION)) {
    if (sa->force_right_start - sa->force_right_end + 1 < MIN_PRIMER_LENGTH) {
      pr_append_new_chunk(per_sequence_err,
                          "Forced right primer shorter than ");
      pr_append(per_sequence_err, MACRO_VAL_AS_STRING(MIN_PRIMER_LENGTH));
      return 1;
    }
    if (sa->force_right_start - sa->force_right_end >= MAX_PRIMER_LENGTH) {
      pr_append_new_chunk(per_sequence_err,
                          "Forced right primer longer than ");
      pr_append(per_sequence_err, MACRO_VAL_AS_STRING(MAX_PRIMER_LENGTH));
      return 1;
    }
    if (sa->force_right_start - sa->force_right_end + 1
        + overhang_right_len > THAL_MAX_ALIGN) {
      pr_append_new_chunk(per_sequence_err,
                          "Forced right primer + overhang longer than ");
      pr_append(per_sequence_err, MACRO_VAL_AS_STRING(THAL_MAX_ALIGN));
      return 1;
    }
  }

  if (pa->primer_args.min_5_prime_overlap_of_junction < 1) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_MIN_5_PRIME_OVERLAP_OF_JUNCTION");
    return 1;
  }

  if (pa->primer_args.min_3_prime_overlap_of_junction < 1) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_MIN_3_PRIME_OVERLAP_OF_JUNCTION");
    return 1;
  }

  if ((sa->num_primer_overlap_junctions > 0) &&
      (pa->primer_args.min_5_prime_overlap_of_junction > (pa->primer_args.max_size / 2))) {
    pr_append_new_chunk(per_sequence_err,
                        "PRIMER_MIN_5_PRIME_OVERLAP_OF_JUNCTION > PRIMER_MAX_SIZE / 2");
    return 1;
  }

  if ((sa->num_primer_overlap_junctions > 0) &&
      (pa->primer_args.min_3_prime_overlap_of_junction > (pa->primer_args.max_size / 2))) {
    pr_append_new_chunk(per_sequence_err,
                        "PRIMER_MIN_3_PRIME_OVERLAP_OF_JUNCTION > PRIMER_MAX_SIZE / 2");
    return 1;
  }
  
  if (pa->intl_args.min_5_prime_overlap_of_junction < 1) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_INTERNAL_MIN_5_PRIME_OVERLAP_OF_JUNCTION");
    return 1;
  }

  if (pa->intl_args.min_3_prime_overlap_of_junction < 1) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_INTERNAL_MIN_3_PRIME_OVERLAP_OF_JUNCTION");
    return 1;
  }

  if ((sa->num_intl_overlap_junctions > 0) &&
      (pa->intl_args.min_5_prime_overlap_of_junction > (pa->intl_args.max_size / 2))) {
    pr_append_new_chunk(per_sequence_err,
                        "PRIMER_INTERNAL_MIN_5_PRIME_OVERLAP_OF_JUNCTION > PRIMER_INTERNAL_MAX_SIZE / 2");
    return 1;
  }

  if ((sa->num_intl_overlap_junctions > 0) &&
      (pa->intl_args.min_3_prime_overlap_of_junction > (pa->intl_args.max_size / 2))) {
    pr_append_new_chunk(per_sequence_err,
                        "PRIMER_INTERNAL_MIN_3_PRIME_OVERLAP_OF_JUNCTION > PRIMER_INTERNAL_MAX_SIZE / 2");
    return 1;
  }

  if (pa->primer_args.divalent_conc > 0.0 && pa->primer_args.dntp_conc <= 0.0) {
    pr_append_new_chunk(warnings,
                        "PRIMER_SALT_DIVALENT > 0.0 "
                        "but PRIMER_DNTP_CONC <= 0.0; "
                        "use reasonable value for PRIMER_DNTP_CONC");
  }

  if (pa->pick_intl_oligo
      && pa->intl_args.divalent_conc > 0.0 && pa->intl_args.dntp_conc <= 0.0) {
    pr_append_new_chunk(warnings,
                        "PRIMER_INTERNAL_SALT_DIVALENT > 0.0 "
                        "but PRIMER_INTERNAL_DNTP_CONC <= 0.0; "
                        "use reasonable value for PRIMER_INTERNAL_DNTP_CONC");
  }

  if ((pa->primer_args.must_match_five_prime != NULL) &&
      (must_match_is_invalid(pa->primer_args.must_match_five_prime))) {
    pr_append_new_chunk(glob_err,
                        "Illegal values for PRIMER_MUST_MATCH_FIVE_PRIME");
    return 1;
  }

  if ((pa->primer_args.must_match_three_prime != NULL) &&
      (must_match_is_invalid(pa->primer_args.must_match_three_prime))) {
    pr_append_new_chunk(glob_err,
                        "Illegal values for PRIMER_MUST_MATCH_THREE_PRIME");
    return 1;
  }
  
  if ((pa->intl_args.must_match_five_prime != NULL) &&
      (must_match_is_invalid(pa->intl_args.must_match_five_prime))) {
    pr_append_new_chunk(glob_err,
                        "Illegal values for PRIMER_INTERNAL_MUST_MATCH_FIVE_PRIME");
    return 1;
  }
  
  if ((pa->intl_args.must_match_three_prime != NULL) &&
      (must_match_is_invalid(pa->intl_args.must_match_three_prime))) {
    pr_append_new_chunk(glob_err,
                        "Illegal values for PRIMER_INTERNAL_MUST_MATCH_THREE_PRIME");
    return 1;
  }
  
  return (NULL == per_sequence_err->data && NULL == glob_err->data) ? 0 : 1;
} /* _pr_data_control */

/* Make the overlap junctions of one tag relative to the included region.
   junctions holds *num_junctions positions: before the call they count from
   first_base_index, after it they are indexes in trimmed_seq. seq_len is the
   length of the whole template. A junction outside of the included region stays
   in the list, negative or beyond incl_length; it only gives a warning. Returns
   1 after an error in per_sequence_err, otherwise 0. */
static int
_check_and_adjust_junction_list(seq_args *sa,
                              int *junctions,
                              int *num_junctions, 
                              const char *tag,
                              int template_len,
                              int first_base_index,
                              pr_append_str *per_sequence_err,
                              pr_append_str *warnings) {
  int i;
  int outside_warned = 0;
  char junction_msg[255];

  if (*num_junctions == 0) {
    return 0;
  }

  for (i = 0; i < *num_junctions; i++) {
    /* Subtract first_base_index from the "must overlap" positions */
    junctions[i] = clamp_to_int((long long) junctions[i] - first_base_index);

    if (junctions[i] >= template_len) {
      snprintf(junction_msg, 255, "%s beyond end of sequence", tag);
      pr_append_new_chunk(per_sequence_err, junction_msg);
      return 1;
    }

    if (junctions[i] < 0) {
      snprintf(junction_msg, 255, "Negative %s position", tag);
      pr_append_new_chunk(per_sequence_err, junction_msg);
      return 1;
    }

    /* Make the junctions relative to the included region. */
    junctions[i] = clamp_to_int((long long) junctions[i] - sa->incl_start);

    /* A junction outside of the included region gives only a warning. */
    if (junctions[i] < 0 
        || junctions[i] >= sa->incl_length) {
      if (!outside_warned) {
        snprintf(junction_msg, 255, "%s outside of SEQUENCE_INCLUDED_REGION", tag);
        pr_append_new_chunk(warnings, junction_msg);
        outside_warned = 1;
      }
    }
  }

  return 0;
}

/*
 * Takes an upper case oligo sequence and a maximum allowed number of
 * identical consecutive base pairs. Returns 0 if a run of more than
 * max_poly_x base pairs is not possible for oligo_seq and 1 otherwise.
 *
 * N can be any base and poly_x should be the worst case possible
 * corner cases:
 * NNG poly_x=3
 * ANA poly_x=3
 * CNN poly_x=3
 * TNNG poly_x=3
 * GNGNG poly_x=5
 * ANGNG poly_x=4
 *
 * Algorithm - one scan: a run counts the bases of one kind and the Ns
 * next to them. When a new base starts, the Ns just before it may be
 * this base, too, so its run starts with these Ns.
 */
static int
_pr_violates_poly_x(const char *oligo_seq, int max_poly_x) {
  int i;
  int run_len = 0;  /* length of the current run, Ns included */
  int num_ns_at_end = 0;  /* Ns at the end of the current run */
  char run_base = 'N';  /* base of the current run, 'N' while only Ns */

  if (max_poly_x < 1) {
    return 0;
  }
  for (i = 0; oligo_seq[i] != '\0'; i++) {
    if (oligo_seq[i] == 'N') {
      run_len++;
      num_ns_at_end++;
    } else if (oligo_seq[i] == run_base || run_base == 'N') {
      run_base = oligo_seq[i];
      run_len++;
      num_ns_at_end = 0;
    } else {
      /* A new base: the Ns just before it may be this base, too */
      run_base = oligo_seq[i];
      run_len = num_ns_at_end + 1;
      num_ns_at_end = 0;
    }
    if (run_len > max_poly_x) {
      return 1;
    }
  }
  return 0;
}

/* Make the targets, the excluded regions, the ok regions and the start codon
   relative to the included region, so that they are indexes in trimmed_seq.
   incl_start and start_codon_pos must already be 0-based in the whole template
   (see _adjust_seq_args()); the intervals still count from first_base_index.
   Returns 1 after an error in per_sequence_err, otherwise 0. */
static int
_check_and_adjust_intervals(seq_args *sa,
                            int template_len,
                            int first_base_index,
                            pr_append_str * per_sequence_err,
                            pr_append_str *warnings) {
  /* The left and the right OK regions give each warning only once */
  int ok_reg_outside_warned = 0;
  int ok_reg_before_warned = 0;

  if (_check_and_adjust_interval_list("SEQUENCE_TARGET",
                                   sa->targets.num_intervals, 
                                   sa->targets.intervals,
                                   template_len,
                                   first_base_index,
                                   per_sequence_err, sa, warnings, 0, NULL, NULL)
      == 1) return 1;
  sa->start_codon_pos = clamp_to_int((long long) sa->start_codon_pos - sa->incl_start);

  if (_check_and_adjust_interval_list("SEQUENCE_EXCLUDED_REGION",
                                   sa->excluded_regs.num_intervals, sa->excluded_regs.intervals,
                                   template_len, first_base_index, 
                                   per_sequence_err, sa, warnings, 0, NULL, NULL)
      == 1) return 1;

  if (_check_and_adjust_interval_list("SEQUENCE_INTERNAL_EXCLUDED_REGION",
                                   sa->intl_excluded_regs.num_intervals,
                                   sa->intl_excluded_regs.intervals,
                                   template_len,
                                   first_base_index,
                                   per_sequence_err, sa, warnings, 0, NULL, NULL)
      == 1) return 1;
  if (_check_and_adjust_interval_list("SEQUENCE_PRIMER_PAIR_OK_REGION_LIST",
                                   sa->ok_regs.num_intervals, 
                                   sa->ok_regs.left_intervals,
                                   template_len,
                                   first_base_index,
                                   per_sequence_err, sa, warnings, 1,
                                   &ok_reg_outside_warned,
                                   &ok_reg_before_warned)
      == 1) return 1;
  if (_check_and_adjust_interval_list("SEQUENCE_PRIMER_PAIR_OK_REGION_LIST",
                                   sa->ok_regs.num_intervals, 
                                   sa->ok_regs.right_intervals,
                                   template_len,
                                   first_base_index,
                                   per_sequence_err, sa, warnings, 1,
                                   &ok_reg_outside_warned,
                                   &ok_reg_before_warned)
      == 1) return 1;
  return 0;
}

/*
 * Make the intervals (start and length) of one tag relative to the included
 * region. The starts count from first_base_index before the call; after it they
 * are indexes in trimmed_seq. A part before the sequence is cut off. An
 * interval that leaves the included region is not cut, so its start can be
 * negative. Both give a warning.
 * With empty_allowed, -1,-1 is an empty region and is not changed.
 * outside_warned and before_warned remember these warnings, so that several
 * calls for one tag do not repeat them; NULL if there is only one call.
 * Returns 1 after an error in per_sequence_err, otherwise 0.
 */
static int
_check_and_adjust_interval_list(const char *tag,
                             int num_intervals,
                             interval_array_t intervals,
                             int template_len,
                             int first_base_index,
                             pr_append_str *per_sequence_err,
                             seq_args *sa,
                             pr_append_str *warnings,
                             int empty_allowed,
                             int *outside_warned,
                             int *before_warned)
{
  int i;
  int own_outside_warned = 0;
  int own_before_warned = 0;

  /* NULL: the tag is checked with this call only */
  if (outside_warned == NULL) {
    outside_warned = &own_outside_warned;
  }
  if (before_warned == NULL) {
    before_warned = &own_before_warned;
  }

  /* Subtract the first_base_index from the start positions in the interval
     array */
  for (i = 0; i < num_intervals; i++) {
    if (empty_allowed && (intervals[i][0] == -1) && (intervals[i][1] == -1))
      continue;
    /* A region is empty if its length is -1; the start may be -1 with
       a negative first_base_index */
    if (empty_allowed && (intervals[i][0] != -1) && (intervals[i][1] == -1)) {
      pr_append_new_chunk(per_sequence_err, tag);
      pr_append(per_sequence_err, " illegal interval");
      return 1;
    }
    intervals[i][0] = clamp_to_int((long long) intervals[i][0] - first_base_index);
    if (intervals[i][0] < 0) {
      /* A negative length is reported below */
      if (intervals[i][1] >= 0) {
        if ((long long) intervals[i][0] + intervals[i][1] <= 0) {
          pr_append_new_chunk(per_sequence_err, tag);
          pr_append(per_sequence_err, " before start of sequence");
          return 1;
        }
        if (!*before_warned) {
          pr_append_new_chunk(warnings, tag);
          pr_append(warnings, " starts before the sequence");
          *before_warned = 1;
        }
      }
      /* Drop the part before the sequence */
      intervals[i][1] = clamp_to_int((long long) intervals[i][1] + intervals[i][0]);
      intervals[i][0] = 0;
    }
  }
  for (i=0; i < num_intervals; i++) {
    if (empty_allowed && (intervals[i][0] == -1) && (intervals[i][1] == -1))
      continue;
    if ((long long) intervals[i][0] + intervals[i][1] > template_len) {
      pr_append_new_chunk(per_sequence_err, tag);
      pr_append(per_sequence_err, " beyond end of sequence");
      return 1;
    }
    /* Cause the interval start to be relative to the included region. */
    intervals[i][0] = clamp_to_int((long long) intervals[i][0] - sa->incl_start);
    /* Check that intervals are within the included region. */
    if (intervals[i][0] < 0
        || (long long) intervals[i][0] + intervals[i][1] > sa->incl_length) {
      if (!*outside_warned) {
        pr_append_new_chunk(warnings, tag);
        pr_append(warnings,
                  " outside of SEQUENCE_INCLUDED_REGION");
        *outside_warned = 1;
      }
    }
    if (intervals[i][1] < 0) {
      pr_append_new_chunk(per_sequence_err, "Negative ");
      pr_append(per_sequence_err, tag);
      pr_append(per_sequence_err, " length");
      return 1;
    }
  }
  return 0;
} /* _check_and_adjust_interval_list */

/* ============================================================ */
/* END functions that check and modify the input                */
/* ============================================================ */

/* ============================================================ */
/* BEGIN create primer files functions                          */
/* ============================================================ */

/* Open a file for p3_print_oligo_lists(). Returns NULL on error; error_text
   holds the message then, or none if memory ran out. */
static FILE *
open_oligo_list_file(const char *oligo_list_file_name, pr_append_str *error_text)
{
  FILE *oligo_list_file = fopen(oligo_list_file_name, "w");

  if (NULL == oligo_list_file && errno != ENOMEM) {
    if (!pr_append_new_chunk_external(error_text, "Unable to open file ")
        && !pr_append_external(error_text, oligo_list_file_name)) {
      pr_append_external(error_text, " for writing");
    }
  }
  return oligo_list_file;
}

/* 
   Creates up to three files, the names of which are based on the
   argument 'oligo_list_prefix'.  One file is a table of forward primers, one
   a table of reverse primers, and one a table of internal
   hybridization oligos, depending on what the caller to
   choose_primers() requested (in the 'pa' argument).  Returns 0 on
   success, 1 on error.  If a file cannot be opened or written, a
   message is appended to error_text; an error without a message is out of
   memory (errno is ENOMEM). Used to implement P3_FILE_FLAG=1.
 */
int
p3_print_oligo_lists(const p3retval *retval,
                     const seq_args *sa,
                     const p3_global_settings *pa,
                     pr_append_str *error_text,
                     const char *oligo_list_prefix)
{
  /* The index of the first base of the sequence */
  int   first_base_index = p3_get_first_base_index(pa, sa);
  int   write_failed;
  /* Start building up a filename */
  char *oligo_list_file_name;
  FILE *oligo_list_file;

  if (setjmp(_jmp_buf) != 0) {
    /* Only a safeguard: at present no function called here uses longjmp(). */
    return 1;
  }

  /* The lists need all values of every oligo; choose_primers() computes
     them only with file_flag set or when it returns lists. */
  if (!pa->file_flag && retval->output_type != primer_list) {
    pr_append_new_chunk_external(error_text,
        "p3_print_oligo_lists() needs file_flag set before choose_primers()");
    return 1;
  }
  if (oligo_list_prefix == NULL) {
    pr_append_new_chunk_external(error_text, "No file name for the oligo lists");
    return 1;
  }
  oligo_list_file_name = (char *) malloc(strlen(oligo_list_prefix) + 5);
  if (NULL == oligo_list_file_name) return 1; /* ENOMEM */

  /* Check if the left primers have to be printed */
  if( pa->pick_left_primer ) {
    /* Create the file name and open file*/
    strcpy(oligo_list_file_name, oligo_list_prefix);
    strcat(oligo_list_file_name, ".for");
    if (!(oligo_list_file = open_oligo_list_file(oligo_list_file_name, error_text))) {
      free(oligo_list_file_name);
      return 1;
    }

    /* Print the content to the file */
    write_failed = 
      p3_print_one_oligo_list(sa, retval->left_list.num_oligos,
                              retval->left_list.oligos, OT_LEFT,
                              first_base_index, NULL != pa->primer_args.seq_lib, 
                              oligo_list_file,pa->thermodynamic_oligo_alignment);
    /* A short list can fail only when the buffer is written in fclose() */
    if (fclose(oligo_list_file) != 0) {
      write_failed = 1;
    }
    if (write_failed) {
      if (!pr_append_new_chunk_external(error_text, "Unable to write file ")) {
        pr_append_external(error_text, oligo_list_file_name);
      }
      free(oligo_list_file_name);
      return 1;
    }
  }

  /* Check if the right primers have to be printed */
  if (pa->pick_right_primer) {
    strcpy(oligo_list_file_name, oligo_list_prefix);
    strcat(oligo_list_file_name, ".rev");
    if (!(oligo_list_file = open_oligo_list_file(oligo_list_file_name, error_text))) {
      free(oligo_list_file_name);
      return 1;
    }
    /* Print the content to the file */
    write_failed = p3_print_one_oligo_list(sa, retval->right_list.num_oligos,
                                  retval->right_list.oligos, OT_RIGHT,
                                  first_base_index, NULL != pa->primer_args.seq_lib, 
                                  oligo_list_file, pa->thermodynamic_oligo_alignment);

    /* A short list can fail only when the buffer is written in fclose() */
    if (fclose(oligo_list_file) != 0) {
      write_failed = 1;
    }
    if (write_failed) {
      if (!pr_append_new_chunk_external(error_text, "Unable to write file ")) {
        pr_append_external(error_text, oligo_list_file_name);
      }
      free(oligo_list_file_name);
      return 1;
    }
  }

  /* Check if the internal oligos have to be printed */
  if (pa->pick_intl_oligo) {
    /* If pairs are picked, choose_primers() does not sort them. Sort a
       copy, because the pairs point to the oligos. */
    oligo_array intl_list_sorted = retval->intl_list;
    size_t num_bytes = intl_list_sorted.num_oligos * sizeof(primer_rec);
    intl_list_sorted.oligos = (primer_rec *) malloc(num_bytes + 1);
    if (intl_list_sorted.oligos == NULL) {
      free(oligo_list_file_name);
      return 1; /* ENOMEM */
    }
    memcpy(intl_list_sorted.oligos, retval->intl_list.oligos, num_bytes);
    sort_oligo_list(&intl_list_sorted);

    /* Create the file name and open file*/
    strcpy(oligo_list_file_name, oligo_list_prefix);
    strcat(oligo_list_file_name, ".int");
    if (!(oligo_list_file = open_oligo_list_file(oligo_list_file_name, error_text))) {
      free(intl_list_sorted.oligos);
      free(oligo_list_file_name);
      return 1;
    }
    /* Print the content to the file */
    write_failed = p3_print_one_oligo_list(sa, intl_list_sorted.num_oligos,
                                  intl_list_sorted.oligos, OT_INTL,
                                  first_base_index, 
                                  NULL != pa->intl_args.seq_lib, 
                                  oligo_list_file, pa->thermodynamic_oligo_alignment);
    free(intl_list_sorted.oligos);
    /* A short list can fail only when the buffer is written in fclose() */
    if (fclose(oligo_list_file) != 0) {
      write_failed = 1;
    }
    if (write_failed) {
      if (!pr_append_new_chunk_external(error_text, "Unable to write file ")) {
        pr_append_external(error_text, oligo_list_file_name);
      }
      free(oligo_list_file_name);
      return 1;
    }
  }
  free(oligo_list_file_name);
  return 0;
}

/* Print out the content of one primer array */
/* Return 1 on error, otherwise 0. */
int
p3_print_one_oligo_list(const seq_args *sa,
                        int num_oligos,
                        const primer_rec *oligos,
                        const oligo_type oligo_type,
                        const int first_base_index,
                        const int print_repeat_sim,
                        FILE  *oligo_list_file,
                        const int thermodynamic_oligo_alignment)
{
  int i;

  /* Print out the header for the table */
  if (print_oligo_list_header(oligo_list_file, oligo_type, first_base_index, print_repeat_sim, thermodynamic_oligo_alignment))
    return 1; /* error */
  /* Iterate over the array */
  for (i = 0; i < num_oligos; i++) {
    /* Print each single oligo */
    if (print_oligo_list_line(oligo_list_file, sa, i, &oligos[i], oligo_type,
                    first_base_index, print_repeat_sim, thermodynamic_oligo_alignment))
      return 1; /* error */
  }
  return 0; /* success */
}

/* Print the three header lines of a list file. The columns must fit the
   formats in print_oligo_list_line(). Returns 1 on error, otherwise 0. */
static int
print_oligo_list_header(FILE *oligo_list_file,
                  oligo_type oligo_type,
                  int first_base_index,
                  int print_repeat_sim,
                  int thermodynamic_oligo_alignment)
{
  int num_written;
  num_written = fprintf(oligo_list_file, "ACCEPTABLE %s\n",
                OT_LEFT == oligo_type ? "LEFT PRIMERS"
                : OT_RIGHT == oligo_type ? "RIGHT PRIMERS" : "INTERNAL OLIGOS");
  if (num_written < 0) return 1;

  num_written = fprintf(oligo_list_file, "                               %4d-based     ",
                first_base_index);
  if (num_written < 0) return 1;

   if(thermodynamic_oligo_alignment)
     num_written = fprintf(oligo_list_file, "#                self   self hair-");
   else 
     num_written = fprintf(oligo_list_file, "#               self  self");
   if (num_written < 0) return 1;
   if (print_repeat_sim)
     num_written = fprintf(oligo_list_file, "   lib");
   if (num_written < 0) return 1;
   num_written = fprintf(oligo_list_file, "  qual-\n");
   if (num_written < 0) return 1;
   
   num_written = fprintf(oligo_list_file, "   # sequence                       start ln  ");
   if (num_written < 0) return 1;
   
   num_written = fprintf(oligo_list_file, "N   GC%%     Tm");
   if (num_written < 0) return 1;
   if(thermodynamic_oligo_alignment)
     num_written = fprintf(oligo_list_file, " any_th end_th   pin");
   else 
     num_written = fprintf(oligo_list_file, "   any   end");
   if (num_written < 0) return 1;
   if (print_repeat_sim)
     num_written = fprintf(oligo_list_file, "   sim   lity\n");
   else
     num_written = fprintf(oligo_list_file, "   lity\n");
   
  if (num_written < 0) return 1;
  return 0;
}

/* Print the line of one oligo in a list file; oligo_index is its number there.
   The columns must fit print_oligo_list_header(). Returns 1 on error, otherwise
   0. */
static int
print_oligo_list_line(FILE *oligo_list_file,
            const seq_args *sa,
            int oligo_index,
            const primer_rec *oligo,
            oligo_type oligo_type,
            int first_base_index,
            int print_repeat_sim,
            int thermodynamic_oligo_alignment)
{
  int num_written;

  /* WARNING, *full_seq points to static storage that is overwritten on next
     call to the pr_oligo_*sequence functions. The oligos are printed
     as in the Boulder-IO output: primers with their overhangs and
     internal oligos reversed by PRIMER_INTERNAL_REV_COMP_G_RICH as
     the reverse complement. */
  char *full_seq;
  if (OT_LEFT == oligo_type) {
    full_seq = pr_left_overhang_sequence(sa, oligo);
  } else if (OT_RIGHT == oligo_type) {
    full_seq = pr_right_overhang_sequence(sa, oligo);
  } else if (oligo->is_revcomp > 0) {
    full_seq = pr_revcomp_intl_sequence(sa, oligo);
  } else {
    full_seq = pr_oligo_sequence(sa, oligo);
  }
  if (NULL == full_seq) {
    return 1; /* The oligo does not lie in the sequence */
  }

  num_written = fprintf(oligo_list_file,
                "%4d %-30s %5d %2d %2d %5.2f %5.3f %5.2f %5.2f", 
                oligo_index, full_seq, oligo->start+sa->incl_start + first_base_index,
                oligo->length,
                oligo->num_ns, oligo->gc_content, oligo->tm,
                oligo->self_any,
                oligo->self_end);
  if (num_written < 0) return 1;

  if (1==thermodynamic_oligo_alignment) {
    num_written = fprintf(oligo_list_file, " %5.2f", oligo->hairpin_th);
    if (num_written < 0) return 1;
  }

  if (num_written < 0) return 1;
  if (print_repeat_sim) {
    if (NULL != oligo->repeat_sim.scores) {
      num_written = fprintf(oligo_list_file, " %5.2f",
                    oligo->repeat_sim.scores[oligo->repeat_sim.max_index]);
    } else {
      num_written = fprintf(oligo_list_file, " %5s", "");
    }
    if (num_written < 0) return 1;
  }
  num_written = fprintf(oligo_list_file, " %6.3f\n", oligo->penalty);
  if (num_written < 0) return 1;
  else return 0;
}

/* ============================================================ */
/* END create primer files functions                            */
/* ============================================================ */

/* ============================================================
  * BEGIN p3_read_line, a utility used
  * both for reading boulder input and for reading sequence
  * libraries.
  * ============================================================ */

#define INIT_BUF_SIZE 1024

/* Return the line without the UTF-8 byte order mark that some Windows
   editors write at the start of a file */
static char *
skip_byte_order_mark(char *input_line)
{
  if (!strncmp(input_line, "\xEF\xBB\xBF", 3)) {
    return input_line + 3;
  }
  return input_line;
}

/* Read a line of any length from input_file.  Return a pointer to static
 * storage containing the line.  Any trailing newline is stripped off.
 * Be careful -- there is only one static buffer, so subsequent calls
 * will replace the string pointed to by the return value.
 *
 * Return NULL at end of file and on error, and set errno to tell them
 * apart (see libprimer3.h). The function does not use pr_safe_malloc(),
 * because it is called outside of the setjmp() in choose_primers().
 * Used in seq_lib functions and also exported.
 */
char*
p3_read_line(FILE *input_file)
{
  static P3_THREAD_LOCAL size_t storage_size;
  static P3_THREAD_LOCAL char *input_line = NULL;

  size_t space_left, new_size;
  char *write_ptr, *line_end;
  int saved_errno;

  if (NULL == input_line) {
    input_line = (char *) malloc(INIT_BUF_SIZE);
    if (NULL == input_line) {
      errno = ENOMEM;
      return NULL;
    }
    storage_size = INIT_BUF_SIZE;
  }
  write_ptr = input_line;
  space_left = storage_size;
  while (1) {
    errno = 0;
    if (fgets(write_ptr, (int) space_left, input_file) == NULL) {
      if (ferror(input_file)) {
        saved_errno = errno;
        if (0 == saved_errno) {
          saved_errno = EIO;
        }
        goto release_buffer;
      }
      /* End of file. */
      if (write_ptr == input_line) {
        saved_errno = 0;
        goto release_buffer;
      }
      return skip_byte_order_mark(input_line); /* Last line without a newline */
    }
    if ((line_end = strchr(write_ptr, '\n')) != NULL) {
      *line_end = '\0';
      /* Compare with input_line, not write_ptr: the '\r' of a Windows line end
         can be the last character of the previous piece, with the '\n' alone in
         this one. */
      if ((line_end > input_line) && (*(line_end - 1) == '\r')) {
        *(line_end - 1) = '\0';
      }
      return skip_byte_order_mark(input_line);
    }

    /* fgets() stops at a newline, at the end of the file or when the
       buffer is full. If none of these happened, it read a NUL byte,
       and strchr() did not see the rest of the line. */
    if (strlen(write_ptr) < space_left - 1) {
      if (feof(input_file)) {
        return skip_byte_order_mark(input_line); /* Last line without a newline */
      }
      saved_errno = EILSEQ;
      goto release_buffer;
    }

    /* The buffer is full, but we did not get the whole line. */
    if (storage_size >= (size_t) INT_MAX) {
      saved_errno = EOVERFLOW;
      goto release_buffer;
    }
    if (storage_size >= INT_MAX / 2) {
      new_size = INT_MAX;
    } else {
      new_size = storage_size * 2;
    }
    line_end = (char *) realloc(input_line, new_size);
    if (NULL == line_end) {
      saved_errno = ENOMEM;
      goto release_buffer;
    }
    write_ptr = line_end + storage_size - 1; /* The terminating NUL of what was read so far */
    input_line = line_end;
    storage_size = new_size;
    space_left = storage_size - (write_ptr - input_line);
  }

 release_buffer:
  free(input_line);
  input_line = NULL;
  storage_size = 0;
  errno = saved_errno;
  return NULL;
}

/* ============================================================ */
/* END p3_read_line                                             */
/* ============================================================ */

/* ============================================================ */
/* BEGIN 'get' functions for seq_args                           */
/* ============================================================ */

const interval_array_t2 *
p3_get_sa_targets(const seq_args *sargs) {
  return &sargs->targets ;
}

const interval_array_t2 *
p3_get_sa_excluded_regs(const seq_args *sargs) {
  return &sargs->excluded_regs ;
}

const interval_array_t2 *
p3_get_sa_intl_excluded_regs(const seq_args *sargs) {
  return &sargs->intl_excluded_regs ;
}

const interval_array_t4 *
p3_get_sa_ok_regs(const seq_args *sargs)
{
  return &sargs->ok_regs;
}

const int* 
p3_get_sa_overlap_junctions(const seq_args *sargs)
{
  return sargs->primer_overlap_junctions;
}

const int*
p3_get_sa_intl_overlap_junctions(const seq_args *sargs)
{
  return sargs->intl_overlap_junctions;
}

/* ============================================================ */
/* END 'get' functions for seq_args                             */
/* ============================================================ */

int 
p3_get_sa_num_quality_vals(seq_args *sargs) {
  return sargs->num_quality_vals ;
}

/* ============================================================ */
/* BEGIN 'set' functions for seq_args                           */
/* ============================================================ */

int
p3_set_sa_sequence(seq_args *sargs, const char *sequence) {
  return _set_string(&sargs->sequence, sequence) ;
}

void
p3_set_sa_primer_sequence_quality(seq_args *sargs, int quality) {
  /* Out of memory is not reported here; use
     p3_sa_add_to_quality_array() to detect it. */
  (void) p3_sa_add_to_quality_array(sargs, quality);
}

int
p3_set_sa_sequence_name(seq_args *sargs, const char* sequence_name) {
 return _set_string(&sargs->sequence_name, sequence_name);
}

int 
p3_set_sa_left_input(seq_args *sargs, const char *s) {
 return _set_string(&sargs->left_input, s);
}

int 
p3_set_sa_right_input(seq_args *sargs, const char *s) {
 return _set_string(&sargs->right_input, s);
}

int 
p3_set_sa_intl_input(seq_args *sargs, const char *s) {
 return _set_string(&sargs->intl_input, s);
}

void
p3_set_sa_incl_start(seq_args *sargs, int incl_s) {
  sargs->incl_start = incl_s;
}

void
p3_set_sa_incl_length(seq_args *sargs, int incl_l) {
  sargs->incl_length = incl_l;
}

/* Also drops the buffer: without quality values quality must be NULL,
   sequence_quality_is_ok() tests it and not num_quality_vals. */
void 
p3_set_sa_empty_quality(seq_args *sargs) {
  free(sargs->quality);
  sargs->quality = NULL;
  sargs->quality_storage_size = 0;
  sargs->num_quality_vals = 0;
}

/* Called from read_boulder.c, outside of the setjmp() in
   choose_primers(), so no pr_safe_malloc() or pr_safe_realloc(). */
int
p3_sa_add_to_quality_array(seq_args *sa, int base_quality) {
  int num_quality_vals = sa->num_quality_vals;
  int *new_quality;
  if (sa->quality_storage_size == 0) {
    new_quality = (int *) malloc(sizeof(*sa->quality) * 3000);
    if (NULL == new_quality) {
      return 1;
    }
    sa->quality = new_quality;
    sa->quality_storage_size = 3000;
  }
  if (num_quality_vals > sa->quality_storage_size - 1) {
    new_quality = (int *) realloc(sa->quality,
                        sizeof(*sa->quality)
                        * sa->quality_storage_size * 2);
    if (NULL == new_quality) {
      return 1;
    }
    sa->quality = new_quality;
    sa->quality_storage_size *= 2;
  }
  sa->quality[num_quality_vals] = base_quality;
  sa->num_quality_vals++;
  return 0;
}

int
p3_sa_add_to_overlap_junctions_array(seq_args *sa, int junction)
{
  int num_junctions = sa->num_primer_overlap_junctions;
  if (num_junctions >= PR_MAX_INTERVAL_ARRAY) return 1;
  sa->primer_overlap_junctions[sa->num_primer_overlap_junctions++] = junction;
  return 0;
}

int
p3_sa_add_to_intl_overlap_junctions_array(seq_args *sa, int junction)
{
  int num_junctions = sa->num_intl_overlap_junctions;
  if (num_junctions >= PR_MAX_INTERVAL_ARRAY) return 1;
  sa->intl_overlap_junctions[sa->num_intl_overlap_junctions++] = junction;
  return 0;
}

void
p3_set_sa_start_codon_pos(seq_args *sargs, int start_codon_pos) {
  sargs->start_codon_pos = start_codon_pos;
}

void
p3_set_sa_first_base_index(seq_args *sargs, int first_base_index) {
  sargs->first_base_index = first_base_index;
}

int
p3_get_first_base_index(const p3_global_settings *pa, const seq_args *sa) {
  if (sa->first_base_index != PR_FIRST_BASE_INDEX_NOT_SET) {
    return sa->first_base_index;
  }
  return pa->first_base_index;
}

int
p3_add_to_sa_targets(seq_args *sa, int interval_start, int interval_length) {
  return p3_add_to_interval_array(&sa->targets, interval_start, interval_length);
}

int
p3_add_to_sa_excluded_regs(seq_args *sa, int interval_start, int interval_length) {
  return p3_add_to_interval_array(&sa->excluded_regs, interval_start, interval_length);
}

int
p3_add_to_sa_intl_excluded_regs(seq_args *sa, int interval_start, int interval_length) {
  return p3_add_to_interval_array(&sa->intl_excluded_regs, interval_start, interval_length);
}

int
p3_add_to_sa_ok_regs(seq_args *sa, int left_reg_start, int left_reg_length, int right_reg_start, int right_reg_length)
{
  return p3_add_to_2_interval_array(&sa->ok_regs, left_reg_start, left_reg_length, right_reg_start, right_reg_length);
}

/* ============================================================ */
/* END 'set' functions for seq_args                             */
/* ============================================================ */

/* ============================================================ */
/* BEGIN 'get' functions for p3_global_settings                 */
/* ============================================================ */

args_for_one_oligo_or_primer *
p3_get_gs_primer_args(p3_global_settings * p) {
  return &p->primer_args;
}

args_for_one_oligo_or_primer *
p3_get_gs_intl_args(p3_global_settings * p) {
  return &p->intl_args;
}

/* ============================================================ */
/* END 'get' functions for p3_global_settings                   */
/* ============================================================ */


/* ============================================================ */
/* BEGIN 'set' functions for p3_global_settings                 */
/* ============================================================ */

void
p3_set_gs_product_min_size (p3_global_settings * p , int val, int i) {
  /* product_min_sizes has PR_MAX_INTERVAL_ARRAY entries */
  if (i < 0 || i >= PR_MAX_INTERVAL_ARRAY) {
    return;
  }
  p->product_min_sizes[i] = val ;
}

void
p3_set_gs_product_max_size (p3_global_settings * p , int val, int i) {
  /* product_max_sizes has PR_MAX_INTERVAL_ARRAY entries */
  if (i < 0 || i >= PR_MAX_INTERVAL_ARRAY) {
    return;
  }
  p->product_max_sizes[i] = val ;
}

void
p3_set_gs_primer_opt_size(p3_global_settings * p , int val) {
  p->primer_args.opt_size = val ;
}

void
p3_set_gs_primer_min_size(p3_global_settings * p , int val) {
  p->primer_args.min_size = val ;
}

void
p3_set_gs_primer_max_size(p3_global_settings * p , int val) {
  p->primer_args.max_size = val ;
}

void
p3_set_gs_primer_max_poly_x(p3_global_settings * p , int val) {
  p->primer_args.max_poly_x = val;

}

void
p3_set_gs_primer_opt_tm(p3_global_settings * p , double d) {
  p->primer_args.opt_tm = d ;
}

void
p3_set_gs_primer_opt_gc_percent(p3_global_settings * p , double d) {
  p->primer_args.opt_gc_content = d ;
}

void
p3_set_gs_primer_min_tm(p3_global_settings * p , double d) {
  p->primer_args.min_tm = d ;
}
void
p3_set_gs_primer_max_tm(p3_global_settings * p , double d) {
  p->primer_args.max_tm = d;
}

void
p3_set_gs_primer_opt_bound(p3_global_settings * p , double d) {
  p->primer_args.opt_bound = d ;
}

void
p3_set_gs_primer_min_bound(p3_global_settings * p , double d) {
  p->primer_args.min_bound = d ;
}
void
p3_set_gs_primer_max_bound(p3_global_settings * p , double d) {
  p->primer_args.max_bound = d;
}

void
p3_set_gs_primer_max_diff_tm(p3_global_settings * p , double val) {
  p->pair_max_diff_tm = val;
}

void
p3_set_gs_primer_tm_santalucia(p3_global_settings * p,
                               tm_method_type val) {
  p->tm_method = val ;
}

void
p3_set_gs_primer_salt_corrections(p3_global_settings * p,
                                  salt_correction_type val) {
  p->salt_corrections = val;
}

void
p3_set_gs_primer_annealing_temp(p3_global_settings * p,
                                double val) {
  p->annealing_temp = val;
}

void
p3_set_gs_primer_min_gc(p3_global_settings * p , double val) {
  p->primer_args.min_gc_content = val ;
}

void
p3_set_gs_primer_max_gc(p3_global_settings * p , double val) {
   p->primer_args.max_gc_content = val ;
}

void
p3_set_gs_primer_salt_conc(p3_global_settings * p , double val) {
  p->primer_args.salt_conc = val ;
}

void
p3_set_gs_primer_divalent_conc(p3_global_settings * p , double val)
{
 p->primer_args.divalent_conc = val;
}

void
p3_set_gs_primer_dntp_conc(p3_global_settings * p , double val)
{
  p->primer_args.dntp_conc = val ;
}

void
p3_set_gs_primer_dna_conc(p3_global_settings * p , double val)
{
  p->primer_args.dna_conc = val ;
}

void
p3_set_gs_primer_dmso_conc(p3_global_settings * p , double val)
{
  p->primer_args.dmso_conc = val ;
}

void
p3_set_gs_primer_dmso_fact(p3_global_settings * p , double val)
{
  p->primer_args.dmso_fact = val ;
}

void
p3_set_gs_primer_formamide_conc(p3_global_settings * p , double val)
{
  p->primer_args.formamide_conc = val ;
}

void
p3_set_gs_primer_num_ns_accepted(p3_global_settings * p , int val)
{
  p->primer_args.max_num_ns = val ;
}

void
p3_set_gs_primer_product_opt_size(p3_global_settings * p , int val)
{
  p->product_opt_size = val ;
}

void
p3_set_gs_primer_self_any(p3_global_settings * p , double val)
{
  p->primer_args.max_self_any = val;
}

void
p3_set_gs_primer_self_any_th(p3_global_settings * p , double val)
{
  p->primer_args.max_self_any_th = val;
}

void
p3_set_gs_primer_self_end(p3_global_settings * p , double val)
{
  p->primer_args.max_self_end = val;
}

void
p3_set_gs_primer_self_end_th(p3_global_settings * p , double val)
{
   p->primer_args.max_self_end_th = val;
}

void
p3_set_gs_primer_hairpin_th(p3_global_settings * p , double val) {
   p->primer_args.max_hairpin_th = val;
}

void
p3_set_gs_primer_explain_flag(p3_global_settings * p , int val)
{
  p->explain_flag = val;
}

void
p3_set_gs_primer_file_flag(p3_global_settings * p , int file_flag)
{
  p->file_flag = file_flag;
}

void
p3_set_gs_pick_anyway(p3_global_settings * p , int pick_anyway)
{
  p->pick_anyway = pick_anyway ;
}

void
p3_set_gs_gc_clamp(p3_global_settings * p , int gc_clamp)
{
  p->gc_clamp = gc_clamp;
}

void
p3_set_gs_primer_liberal_base(p3_global_settings * p , int val) {
  p->liberal_base = val;
}

void
p3_set_gs_primer_first_base_index(p3_global_settings * p , int first_base_index){
  p->first_base_index = first_base_index;
}

void
p3_set_gs_primer_num_return(p3_global_settings * p , int val) {
  p->num_return = val ;
}

void
p3_set_gs_primer_min_quality(p3_global_settings * p , int val) {
  p->primer_args.min_seq_quality = val ;
}

void
p3_set_gs_primer_min_end_quality(p3_global_settings * p , int val) {
  p->primer_args.min_seq_end_quality = val ;
}

void
p3_set_gs_primer_quality_range_min(p3_global_settings * p , int val) {
  p->quality_range_min = val ;
}

void
p3_set_gs_primer_quality_range_max(p3_global_settings * p , int val) {
  p->quality_range_max = val ;
}

void
p3_set_gs_primer_product_max_tm(p3_global_settings * p , double val) {
  p->product_max_tm = val ;
}

void
p3_set_gs_primer_product_min_tm(p3_global_settings * p , double val) {
  p->product_min_tm = val ;
}

void
p3_set_gs_primer_product_opt_tm(p3_global_settings * p , double val) {
  p->product_opt_tm = val ;
}

int
p3_set_gs_primer_task(p3_global_settings * pa , const char * task_tmp)
{
  if (!strcmp_nocase(task_tmp, "pick_pcr_primers")) {
    pa->primer_task = generic;
    pa->pick_left_primer = 1;
    pa->pick_right_primer = 1;
    pa->pick_intl_oligo = 0;
  } else if (!strcmp_nocase(task_tmp, "pick_pcr_primers_and_hyb_probe")) {
    pa->primer_task = generic;
    pa->pick_left_primer = 1;
    pa->pick_right_primer = 1;
    pa->pick_intl_oligo = 1;
  } else if (!strcmp_nocase(task_tmp, "pick_left_only")) {
    pa->primer_task = generic;
    pa->pick_left_primer = 1;
    pa->pick_right_primer = 0;
    pa->pick_intl_oligo = 0;
  } else if (!strcmp_nocase(task_tmp, "pick_right_only")) {
    pa->primer_task = generic;
    pa->pick_left_primer = 0;
    pa->pick_right_primer = 1;
    pa->pick_intl_oligo = 0;
  } else if (!strcmp_nocase(task_tmp, "pick_hyb_probe_only")) {
    pa->primer_task = generic;
    pa->pick_left_primer = 0;
    pa->pick_right_primer = 0;
    pa->pick_intl_oligo = 1;
  } else if (!strcmp_nocase(task_tmp, "generic")) {
    pa->primer_task = generic;
  } else if (!strcmp_nocase(task_tmp, "pick_detection_primers")) {
    pa->primer_task = generic; /* Deliberate duplication for
                                    backward compatibility. */
  } else if (!strcmp_nocase(task_tmp, "pick_cloning_primers")) {
    pa->primer_task = pick_cloning_primers;
  } else if (!strcmp_nocase(task_tmp, "pick_discriminative_primers")) {
    pa->primer_task = pick_discriminative_primers;
  } else if (!strcmp_nocase(task_tmp, "pick_sequencing_primers")) {
    pa->primer_task = pick_sequencing_primers;
  } else if (!strcmp_nocase(task_tmp, "pick_primer_list")) {
    pa->primer_task = pick_primer_list;
  } else if (!strcmp_nocase(task_tmp, "check_primers")) {
    pa->primer_task = check_primers;
  } else {
    return 1;
  }
  return 0;
}

void
p3_set_gs_primer_pick_right_primer(p3_global_settings * p , int pick_right_primer)
{
  p->pick_right_primer = pick_right_primer;
}

void
p3_set_gs_primer_pick_internal_oligo(p3_global_settings * p , int pick_internal_oligo)
{
  p->pick_intl_oligo = pick_internal_oligo;
}

void
p3_set_gs_primer_pick_left_primer(p3_global_settings * p , int pick_left_primer) {
  p->pick_left_primer = pick_left_primer;
}

void
p3_set_gs_primer_internal_oligo_opt_size(p3_global_settings * p , int val) {
  p->intl_args.opt_size = val ;
}

void
p3_set_gs_primer_internal_oligo_max_size(p3_global_settings * p , int val) {
  p->intl_args.max_size = val ;
}

void
p3_set_gs_primer_internal_oligo_min_size(p3_global_settings * p , int val) {
  p->intl_args.min_size = val ;
}

void
p3_set_gs_primer_internal_oligo_max_poly_x(p3_global_settings * p , int val) {
  p->intl_args.max_poly_x = val ;
}

void
p3_set_gs_primer_internal_oligo_opt_tm(p3_global_settings * p , double val) {
  p->intl_args.opt_tm = val ;
}

void
p3_set_gs_primer_internal_oligo_opt_gc_percent(p3_global_settings * p , double val) {
  p->intl_args.opt_gc_content = val ;
}

void
p3_set_gs_primer_internal_oligo_max_tm(p3_global_settings * p , double val) {
  p->intl_args.max_tm = val ;
}

void
p3_set_gs_primer_internal_oligo_min_tm(p3_global_settings * p , double val) {
  p->intl_args.min_tm = val ;
}

void
p3_set_gs_primer_internal_oligo_opt_bound(p3_global_settings * p , double val) {
  p->intl_args.opt_bound = val ;
}

void
p3_set_gs_primer_internal_oligo_max_bound(p3_global_settings * p , double val) {
  p->intl_args.max_bound = val ;
}

void
p3_set_gs_primer_internal_oligo_min_bound(p3_global_settings * p , double val) {
  p->intl_args.min_bound = val ;
}

void
p3_set_gs_primer_internal_oligo_min_gc(p3_global_settings * p , double val) {
  p->intl_args.min_gc_content = val ;
}

void
p3_set_gs_primer_internal_oligo_max_gc(p3_global_settings * p , double val) {
  p->intl_args.max_gc_content = val ;
}

void
p3_set_gs_primer_internal_oligo_salt_conc(p3_global_settings * p , double val) {
  p->intl_args.salt_conc = val ;
}

void
p3_set_gs_primer_internal_oligo_divalent_conc(p3_global_settings * p , double val) {
  p->intl_args.divalent_conc = val ;
}

void
p3_set_gs_primer_internal_oligo_dntp_conc(p3_global_settings * p , double val) {
  p->intl_args.dntp_conc = val ;
}

void
p3_set_gs_primer_internal_oligo_dna_conc(p3_global_settings * p , double val) {
  p->intl_args.dna_conc = val ;
}

void
p3_set_gs_primer_internal_oligo_dmso_conc(p3_global_settings * p , double val) {
  p->intl_args.dmso_conc = val ;
}

void
p3_set_gs_primer_internal_oligo_dmso_fact(p3_global_settings * p , double val) {
  p->intl_args.dmso_fact = val ;
}

void
p3_set_gs_primer_internal_oligo_formamide_conc(p3_global_settings * p , double val) {
  p->intl_args.formamide_conc = val ;
}

void
p3_set_gs_primer_internal_oligo_num_ns(p3_global_settings * p , int val) {
  p->intl_args.max_num_ns = val ;
}

void
p3_set_gs_primer_internal_oligo_min_quality(p3_global_settings * p , int val) {
  p->intl_args.min_seq_quality = val ;
}

void
p3_set_gs_primer_internal_oligo_self_any(p3_global_settings * p , double val) {
  p->intl_args.max_self_any = val;
}

void
p3_set_gs_primer_internal_oligo_self_any_th(p3_global_settings * p , double val) {   
  p->intl_args.max_self_any_th = val;
}

void
p3_set_gs_primer_internal_oligo_self_end(p3_global_settings * p , double val) {
  p->intl_args.max_self_end = val;
}

void
p3_set_gs_primer_internal_oligo_self_end_th(p3_global_settings * p , double val) {  
   p->intl_args.max_self_end_th = val;
}

void
p3_set_gs_primer_internal_oligo_hairpin_th(p3_global_settings * p , double val) {
      p->intl_args.max_hairpin_th = val;
}


void
p3_set_gs_primer_max_mispriming(p3_global_settings * p , double val) {
  p->primer_args.max_repeat_sim = val;
}

void
p3_set_gs_primer_internal_oligo_max_mishyb(p3_global_settings * p , double val) {
  p->intl_args.max_repeat_sim = val;
}

void
p3_set_gs_primer_pair_max_mispriming(p3_global_settings * p , double val) {
  p->pair_max_repeat_sim = val;
}

void
p3_set_gs_primer_max_template_mispriming(p3_global_settings * p , double val) {
  p->primer_args.max_template_mispriming = val;
}

void
p3_set_gs_primer_max_template_mispriming_th(p3_global_settings * p , double val) {  
  p->primer_args.max_template_mispriming_th = val;
}

void
p3_set_gs_primer_lib_ambiguity_codes_consensus(p3_global_settings * p , int val) {
  p->lib_ambiguity_codes_consensus = val ;
}

void
p3_set_gs_primer_inside_penalty(p3_global_settings * p , double val) {
  p->inside_penalty = val ;
}

void
p3_set_gs_primer_outside_penalty(p3_global_settings * p , double val) {
  p->outside_penalty = val ;
}

/*
 * Replace the library; a NULL or empty path removes it.  The new
 * library is NULL on ENOMEM, and seq_lib_out_of_memory is set.  On
 * other errors the library is only partly read and
 * seq_lib->error_text.data is set.  choose_primers() returns both errors.
 */
void
p3_set_gs_primer_mispriming_library(p3_global_settings * p , char * path) {
  destroy_seq_lib(p->primer_args.seq_lib);
  p->primer_args.seq_lib = NULL;
  p->primer_args.seq_lib_out_of_memory = 0;
  if (NULL != path && '\0' != *path) {
    p->primer_args.seq_lib = read_and_create_seq_lib(path, "mispriming library");
    if (NULL == p->primer_args.seq_lib) {
      p->primer_args.seq_lib_out_of_memory = 1;
    }
  }
}

/* See p3_set_gs_primer_mispriming_library() */
void
p3_set_gs_primer_internal_oligo_mishyb_library(p3_global_settings * p , char * path) {
  destroy_seq_lib(p->intl_args.seq_lib);
  p->intl_args.seq_lib = NULL;
  p->intl_args.seq_lib_out_of_memory = 0;
  if (NULL != path && '\0' != *path) {
    p->intl_args.seq_lib = read_and_create_seq_lib(path, "internal oligo mishyb library");
    if (NULL == p->intl_args.seq_lib) {
      p->intl_args.seq_lib_out_of_memory = 1;
    }
  }
}

void
p3_set_gs_primer_max_end_stability(p3_global_settings * p , double val) {
  p->max_end_stability = val ;
}

void
p3_set_gs_primer_lowercase_masking(p3_global_settings * p , int val) {
  p->lowercase_masking = val ;
}

void
p3_set_gs_primer_thermodynamic_oligo_alignment(p3_global_settings * p , int val) {   
   p->thermodynamic_oligo_alignment = val ;
}

void
p3_set_gs_primer_thermodynamic_template_alignment(p3_global_settings * p , int val) {   
   p->thermodynamic_template_alignment = val ;
}

void
p3_set_gs_primer_wt_tm_gt(p3_global_settings * p , double val) {
  p->primer_args.weights.tm_gt = val ;
}

void
p3_set_gs_primer_wt_tm_lt(p3_global_settings * p , double val) {
  p->primer_args.weights.tm_lt = val ;
}

void
p3_set_gs_primer_wt_bound_gt(p3_global_settings * p , double val) {
  p->primer_args.weights.bound_gt = val ;
}

void
p3_set_gs_primer_wt_bound_lt(p3_global_settings * p , double val) {
  p->primer_args.weights.bound_lt = val ;
}

void
p3_set_gs_primer_wt_gc_percent_gt(p3_global_settings * p , double val) {
  p->primer_args.weights.gc_content_gt = val ;
}

void
p3_set_gs_primer_wt_gc_percent_lt(p3_global_settings * p , double val) {
  p->primer_args.weights.gc_content_lt = val ;
}

void
p3_set_gs_primer_wt_size_lt(p3_global_settings * p , double val) {
  p->primer_args.weights.length_lt = val ;
}

void
p3_set_gs_primer_wt_size_gt(p3_global_settings * p , double val) {
  p->primer_args.weights.length_gt = val ;
}

void
p3_set_gs_primer_wt_compl_any(p3_global_settings * p , double val) {
  p->primer_args.weights.self_any = val ;
}

void
p3_set_gs_primer_wt_compl_any_th(p3_global_settings * p , double val) {   
   p->primer_args.weights.self_any_th = val ;
}

void
p3_set_gs_primer_wt_compl_end(p3_global_settings * p , double val) {
  p->primer_args.weights.self_end = val ;
}

void
p3_set_gs_primer_wt_compl_end_th(p3_global_settings * p , double val) {   
     p->primer_args.weights.self_end_th = val ;
}

void
p3_set_gs_primer_wt_hairpin_th(p3_global_settings * p , double val) {
   p->primer_args.weights.hairpin_th = val ;
}

void
p3_set_gs_primer_wt_num_ns(p3_global_settings * p , double val) {
  p->primer_args.weights.num_ns = val ;
}

void
p3_set_gs_primer_wt_rep_sim(p3_global_settings * p , double val) {
  p->primer_args.weights.repeat_sim = val ;
}

void
p3_set_gs_primer_wt_seq_qual(p3_global_settings * p , double val) {
  p->primer_args.weights.seq_quality = val ;
}

void
p3_set_gs_primer_wt_end_qual(p3_global_settings * p , double val) {
  p->primer_args.weights.seq_end_quality = val ;
}

void
p3_set_gs_primer_wt_pos_penalty(p3_global_settings * p , double val){
  p->primer_args.weights.position_penalty = val ;
}

void
p3_set_gs_primer_wt_end_stability(p3_global_settings * p , double val) {
  p->primer_args.weights.end_stability = val ;
}

void
p3_set_gs_primer_wt_template_mispriming(p3_global_settings * p , double val) {
  p->primer_args.weights.template_mispriming = val ;
}

void
p3_set_gs_primer_wt_template_mispriming_th(p3_global_settings * p , double val) {   
     p->primer_args.weights.template_mispriming_th = val ;
}

void
p3_set_gs_primer_io_wt_tm_gt(p3_global_settings * p , double val) {
  p->intl_args.weights.tm_gt = val ;
}

void
p3_set_gs_primer_io_wt_tm_lt(p3_global_settings * p , double val){
  p->intl_args.weights.tm_lt = val ;
}

void
p3_set_gs_primer_io_wt_bound_gt(p3_global_settings * p , double val) {
  p->intl_args.weights.bound_gt = val ;
}

void
p3_set_gs_primer_io_wt_bound_lt(p3_global_settings * p , double val){
  p->intl_args.weights.bound_lt = val ;
}

void
p3_set_gs_primer_io_wt_gc_percent_gt(p3_global_settings * p , double val) {
  p->intl_args.weights.gc_content_gt = val ;
}

void
p3_set_gs_primer_io_wt_gc_percent_lt(p3_global_settings * p , double val) {
  p->intl_args.weights.gc_content_lt = val ;

}

void
p3_set_gs_primer_io_wt_size_lt(p3_global_settings * p , double val) {
  p->intl_args.weights.length_lt = val ;
}

void
p3_set_gs_primer_io_wt_size_gt(p3_global_settings * p , double val) {
  p->intl_args.weights.length_gt = val ;
}

void
p3_set_gs_primer_io_wt_compl_any(p3_global_settings * p , double val) {
  p->intl_args.weights.self_any = val ;
}

void
p3_set_gs_primer_io_wt_compl_any_th(p3_global_settings * p , double val) {
     p->intl_args.weights.self_any_th = val ;
}

void
p3_set_gs_primer_io_wt_compl_end(p3_global_settings * p , double val) {
  p->intl_args.weights.self_end = val ;
}

void
p3_set_gs_primer_io_wt_compl_end_th(p3_global_settings * p , double val) {
     p->intl_args.weights.self_end_th = val ;
}

void
p3_set_gs_primer_io_wt_hairpin_th(p3_global_settings * p , double val) {   
   p->intl_args.weights.hairpin_th = val ;
}

void
p3_set_gs_primer_io_wt_num_ns(p3_global_settings * p , double val) {
  p->intl_args.weights.num_ns = val ;
}

void
p3_set_gs_primer_io_wt_rep_sim(p3_global_settings * p , double val) {
  p->intl_args.weights.repeat_sim = val ;
}

void
p3_set_gs_primer_io_wt_seq_qual(p3_global_settings * p , double val) {
  p->intl_args.weights.seq_quality = val ;
}

void
p3_set_gs_primer_io_wt_end_qual(p3_global_settings * p , double val) {
  p->intl_args.weights.seq_end_quality = val ;
}

void
p3_set_gs_primer_pair_wt_pr_penalty(p3_global_settings * p , double val) {
  p->pr_pair_weights.primer_penalty = val ;
}

void
p3_set_gs_primer_pair_wt_io_penalty(p3_global_settings * p , double val) {
  p->pr_pair_weights.intl_penalty = val ;
}

void
p3_set_gs_primer_pair_wt_diff_tm(p3_global_settings * p , double val) {
  p->pr_pair_weights.diff_tm = val ;
}

void
p3_set_gs_primer_pair_wt_compl_any(p3_global_settings * p , double val) {
  p->pr_pair_weights.compl_any = val ;
}

void
p3_set_gs_primer_pair_wt_compl_any_th(p3_global_settings * p , double val) {   
   p->pr_pair_weights.compl_any_th = val ;
}

void
p3_set_gs_primer_pair_wt_compl_end(p3_global_settings * p , double val) {
  p->pr_pair_weights.compl_end = val ;
}

void
p3_set_gs_primer_pair_wt_compl_end_th(p3_global_settings * p , double val) {   
   p->pr_pair_weights.compl_end_th = val ;
}

void
p3_set_gs_primer_pair_wt_product_tm_lt(p3_global_settings * p , double val) {
  p->pr_pair_weights.product_tm_lt = val ;
}

void
p3_set_gs_primer_pair_wt_product_tm_gt(p3_global_settings * p , double val) {
  p->pr_pair_weights.product_tm_gt = val ;
}

void
p3_set_gs_primer_pair_wt_product_size_gt(p3_global_settings * p , double val) {
  p->pr_pair_weights.product_size_gt = val ;
}

void
p3_set_gs_primer_pair_wt_product_size_lt(p3_global_settings * p , double val) {
  p->pr_pair_weights.product_size_lt = val ;
}

void
p3_set_gs_primer_pair_wt_rep_sim(p3_global_settings * p , double val) {
  p->pr_pair_weights.repeat_sim = val ;
}

void
p3_set_gs_primer_pair_wt_template_mispriming(p3_global_settings * p , double val) {
  p->pr_pair_weights.template_mispriming = val ;
}

void
p3_set_gs_primer_pair_wt_template_mispriming_th(p3_global_settings * p , double val){   
     p->pr_pair_weights.template_mispriming_th = val ;
}

void
p3_set_gs_lib_ambiguity_codes_consensus(p3_global_settings * p,
                                        int lib_ambiguity_codes_consensus)
{
  p->lib_ambiguity_codes_consensus = lib_ambiguity_codes_consensus;
}

void
p3_set_gs_quality_range_min(p3_global_settings * p , int quality_range_min){
  p->quality_range_min = quality_range_min;
}

void
p3_set_gs_quality_range_max(p3_global_settings * p , int quality_range_max){
  p->quality_range_max = quality_range_max ;
}

void 
p3_set_gs_max_end_gc(p3_global_settings *p, int max_end_gc) {
  p->max_end_gc = max_end_gc;
}

void
p3_set_gs_max_end_stability(p3_global_settings * p , double max_end_stability){
  p->max_end_stability = max_end_stability;
}

void
p3_set_gs_lowercase_masking(p3_global_settings * p , int lowercase_masking){
  p->lowercase_masking = lowercase_masking;
}

void
p3_set_gs_outside_penalty(p3_global_settings * p , double outside_penalty){
  p->outside_penalty = outside_penalty;
}

void
p3_set_gs_inside_penalty(p3_global_settings * p , double inside_penalty){
  p->inside_penalty = inside_penalty;
}

void
p3_set_gs_pair_max_template_mispriming(p3_global_settings * p,
                                       double  pair_max_template_mispriming)
{
  p->pair_max_template_mispriming = pair_max_template_mispriming;
}

void
p3_set_gs_pair_max_template_mispriming_th(p3_global_settings * p,
                                          double  pair_max_template_mispriming_th)
{
  p->pair_max_template_mispriming_th = pair_max_template_mispriming_th;
}


void
p3_set_gs_pair_repeat_compl(p3_global_settings * p, double pair_repeat_compl)
{
  p->pair_max_repeat_sim = pair_repeat_compl;
}

void
p3_set_gs_pair_compl_any(p3_global_settings * p , double pair_compl_any)
{
  p->pair_max_compl_any = pair_compl_any;
}

void
p3_set_gs_pair_compl_any_th(p3_global_settings * p , double pair_compl_any_th) 
{
  p->pair_max_compl_any_th = pair_compl_any_th;
}

void
p3_set_gs_pair_compl_end(p3_global_settings * p , double  pair_compl_end)
{
  p->pair_max_compl_end = pair_compl_end;
}

void
p3_set_gs_pair_compl_end_th(p3_global_settings * p , double  pair_compl_end_th) 
{   
  p->pair_max_compl_end_th = pair_compl_end_th;
}

void
p3_set_gs_min_left_three_prime_distance(p3_global_settings *p, int min_distance) 
{
  p->min_left_three_prime_distance = min_distance;
}

void
p3_set_gs_min_internal_three_prime_distance(p3_global_settings *p, int min_distance)
{
  p->min_intl_three_prime_distance = min_distance;
}

void
p3_set_gs_min_right_three_prime_distance(p3_global_settings *p, int min_distance) 
{
  p->min_right_three_prime_distance = min_distance;
}

void 
p3_set_gs_min_5_prime_overlap_of_junction(p3_global_settings *p, int min_5_prime)
{
  p->primer_args.min_5_prime_overlap_of_junction = min_5_prime;
}

void 
p3_set_gs_min_3_prime_overlap_of_junction(p3_global_settings *p, int min_3_prime)
{
  p->primer_args.min_3_prime_overlap_of_junction = min_3_prime;
}

void
p3_set_gs_min_5_internal_overlap_of_junction(p3_global_settings *p, int min_5_prime)
{
  p->intl_args.min_5_prime_overlap_of_junction = min_5_prime;
}

void
p3_set_gs_min_3_internal_overlap_of_junction(p3_global_settings *p, int min_3_prime)
{
  p->intl_args.min_3_prime_overlap_of_junction = min_3_prime;
}

void
p3_set_gs_primer_pick_anyway(p3_global_settings * p , int val) {
  p->pick_anyway = val ;
}

void
p3_set_gs_primer_gc_clamp(p3_global_settings * p , int val) {
  p->gc_clamp = val;
}

void
p3_empty_gs_product_size_range(p3_global_settings *pa) {
  pa->num_product_size_ranges = 0;
}

int
p3_add_to_gs_product_size_range(p3_global_settings *pa,
                                int product_min_size, int product_max_size) {
  if (pa->num_product_size_ranges >= PR_MAX_INTERVAL_ARRAY)
    return 1;
  pa->product_min_sizes[pa->num_product_size_ranges]  = product_min_size;
  pa->product_max_sizes[pa->num_product_size_ranges]  = product_max_size;
  pa->num_product_size_ranges++;
  return 0;
}

/* ============================================================ */
/* END 'set' functions for p3_global_settings                   */
/* ============================================================ */


/* ============================================================ */
/* START functions for setting and getting oligo problems       */
/* ============================================================ */

static void
initialize_op(primer_rec *oligo) {
  oligo->problems.bits = 0UL;  /* 0UL is the unsigned long zero */
}

/* The meaning of the bits in oligo_problems.bits.
 * A problem sets its OP_... bit and OP_HAS_PROBLEM.
 * calc_and_check_oligo_features() stops at the first problem, unless the
 * oligo must be used, and sets OP_COMPLETELY_CHECKED at its end. An oligo
 * without problems has only this bit; the pair search can still add a
 * problem later.
 * The NOTE_... bits are no problems, but notes for later steps of
 * calc_and_check_oligo_features() and for calc_oligo_penalty(). */

#define OP_HAS_PROBLEM                 (1UL <<  0)
#define OP_COMPLETELY_CHECKED          (1UL <<  1)
#define NOTE_OVERLAPS_TARGET           (1UL <<  2)
#define NOTE_OVERLAPS_EXCLUDED_REG     (1UL <<  3)
#define NOTE_INFINITE_POSITION_PENALTY (1UL <<  4)
#define OP_HIGH_BOUND                  (1UL <<  5)
#define OP_LOW_BOUND                   (1UL <<  6)
#define OP_NOT_IN_ANY_OK_REG           (1UL <<  7)
#define OP_TOO_MANY_NS                 (1UL <<  8) /* 3prime problem*/
#define OP_OVERLAPS_TARGET             (1UL <<  9) /* 3prime problem*/
#define OP_HIGH_GC_CONTENT             (1UL << 10)
#define OP_LOW_GC_CONTENT              (1UL << 11)
#define OP_HIGH_TM                     (1UL << 12)
#define OP_LOW_TM                      (1UL << 13)
#define OP_OVERLAPS_EXCLUDED_REG       (1UL << 14) /* 3prime problem*/
#define OP_HIGH_SELF_ANY               (1UL << 15) /* 3prime problem*/
#define OP_HIGH_SELF_END               (1UL << 16)
#define OP_NO_GC_CLAMP                 (1UL << 17) /* 3prime problem*/
#define OP_HIGH_END_STABILITY          (1UL << 18) /* 3prime problem*/
#define OP_HIGH_POLY_X                 (1UL << 19) /* 3prime problem*/
#define OP_LOW_SEQ_QUALITY             (1UL << 20) /* 3prime problem*/
#define OP_LOW_SEQ_END_QUALITY         (1UL << 21) /* 3prime problem*/
#define OP_HIGH_REPEAT_SIM             (1UL << 22) /* 3prime problem*/
#define OP_HIGH_TEMPLATE_MISPRIMING    (1UL << 23)
#define OP_MASKED_3_PRIME              (1UL << 24)
#define OP_TOO_LONG                    (1UL << 25) /* 3prime problem*/
#define OP_TOO_SHORT                   (1UL << 26)
#define OP_DOES_NOT_AMPLIFY_ORF        (1UL << 27)
#define OP_TOO_MANY_GC_AT_END          (1UL << 28) /* 3prime problem*/
#define OP_HIGH_HAIRPIN_TH             (1UL << 29)
#define OP_MUST_MATCH_FAIL             (1UL << 30)
#define OP_SPANS_NO_JUNCTION           (1UL << 31)

/* No bit is free: unsigned long has only 32 bits on Windows and in
   WebAssembly. More bits need a wider type for oligo_problems.bits. */

/* all bits 1 except bits 0 to 4 */
/* (~0UL) ^ 31UL = 1111 1111  1111 1111  1111 1111  1110 0000 */
static unsigned long int problem_mask = (~0UL) ^ 31UL;
/* The problems marked "3prime problem" above: every longer oligo with the
   same 3' sequence has them, too. A new mark must also go into this number.
   310297344UL = 0001 0010  0111 1110  1100 0011  0000 0000 */
static unsigned long int extension_problem_mask = 310297344UL;

int
op_has_no_problem_yet(const primer_rec *oligo) {
  return (oligo->problems.bits == 0UL);
}

int
p3_ol_is_completely_checked(const primer_rec *oligo) {
  return (oligo->problems.bits & OP_COMPLETELY_CHECKED) != 0;
}
 
/* 
   Return 1 iff the argument 'oligo' has any problems -- i.e.
   violations of design constraints.
 */
int
p3_ol_has_any_problem(const primer_rec *oligo) {
  return (oligo->problems.bits & problem_mask) != 0;
}

/* Return 1 if every longer oligo with the same 3' sequence would have a
   problem of this one, too. The loops over the lengths stop then. */
static int
any_5_prime_ol_extension_has_problem(const primer_rec *oligo,
                                     const p3_global_settings *pa,
                                     const seq_args *sa,
                                     oligo_type oligo_type) {
  unsigned long int extension_mask = extension_problem_mask;
  if (pa->thermodynamic_oligo_alignment == 1
      || (oligo_type == OT_LEFT && sa->overhang_left != NULL)
      || (oligo_type == OT_RIGHT && sa->overhang_right != NULL)) {
    /* The Tm of a self dimer is not monotone in the oligo length, and
       with PRIMER_INTERNAL_REV_COMP_G_RICH a longer internal oligo may
       be printed in the other orientation. With an overhang the base
       that a longer primer adds lies between the overhang and the rest
       of the primer. So a longer oligo with the same 3' sequence can be
       legal. */
    extension_mask &= ~OP_HIGH_SELF_ANY;
  }
  return (oligo->problems.bits & extension_mask) != 0;
}

/*  
    Return a string that details the problems in 'oligo', i.e. the
    constraints that 'oligo' violates.  WARNING: Returns a pointer to
    static storage, which is over-written on next call.
 */
#define ADD_OP_STR(COND, STR) if (problem_bits & COND) { new_text = STR; strcpy(write_ptr, new_text); write_ptr += strlen(new_text); }
const char *
p3_get_ol_problem_string(const primer_rec *oligo) {
  /* WARNING, make sure all error strings concatenated will not overflow this
     buffer. */
  static P3_THREAD_LOCAL char problem_text[4096*2];
  char *write_ptr = problem_text;
  const char *new_text;
  unsigned long int problem_bits = oligo->problems.bits;
  problem_text[0] = '\0';

  if (
      (problem_bits & OP_HAS_PROBLEM)
      &&
      !(problem_bits & OP_COMPLETELY_CHECKED)
      ) {
    new_text = " Not completely checked;";
    strcpy(write_ptr, new_text);
    write_ptr += strlen(new_text);
  }

  {
    ADD_OP_STR(OP_TOO_MANY_NS,
               " Too many Ns;")
    ADD_OP_STR(OP_OVERLAPS_TARGET,
               " Overlaps target;")
    ADD_OP_STR(OP_HIGH_GC_CONTENT,
               " GC content too high;")
    ADD_OP_STR(OP_LOW_GC_CONTENT,
               " GC content too low;")
    ADD_OP_STR(OP_HIGH_TM,
               " Temperature too high;")
    ADD_OP_STR(OP_LOW_TM,
               " Temperature too low;")
    ADD_OP_STR(OP_HIGH_BOUND,
               " Fraction bound too high;")
    ADD_OP_STR(OP_LOW_BOUND,
               " Fraction bound too low;")
    ADD_OP_STR(OP_OVERLAPS_EXCLUDED_REG,
               " Overlaps an excluded region;")
    ADD_OP_STR(OP_NOT_IN_ANY_OK_REG,
               " Not in any ok region;")
    ADD_OP_STR(OP_HIGH_SELF_ANY,
               " Similarity to self too high;")
    ADD_OP_STR(OP_HIGH_SELF_END,
               " Similarity to 3' end of self too high;")
    ADD_OP_STR(OP_HIGH_HAIRPIN_TH,
               " Hairpin stability too high;")
    ADD_OP_STR(OP_NO_GC_CLAMP,
               " No 3' GC clamp;")
    ADD_OP_STR(OP_TOO_MANY_GC_AT_END,
               " Too many GCs at 3' end;")
    ADD_OP_STR(OP_HIGH_END_STABILITY,
               " 3' end too stable (delta-G too high);")
    ADD_OP_STR(OP_HIGH_POLY_X,
               " Contains too-long poly nucleotide tract;")
    ADD_OP_STR(OP_LOW_SEQ_QUALITY,
               " Template sequence quality too low;")
    ADD_OP_STR(OP_LOW_SEQ_END_QUALITY,
               " Template sequence quality at 3' end too low;")
    ADD_OP_STR(OP_HIGH_REPEAT_SIM,
               " Similarity to non-template sequence too high;")
    ADD_OP_STR(OP_HIGH_TEMPLATE_MISPRIMING,
               " Similarity to multiple sites in template;")
    ADD_OP_STR(OP_MASKED_3_PRIME,
               " 3' base overlaps masked sequence;")
    ADD_OP_STR(OP_TOO_LONG,
               " Too long;")
    ADD_OP_STR(OP_TOO_SHORT,
               " Too short;")
    ADD_OP_STR(OP_DOES_NOT_AMPLIFY_ORF,
               " Would not amplify an open reading frame;")
    ADD_OP_STR(OP_MUST_MATCH_FAIL,
               " Failed must_match requirements;")
    ADD_OP_STR(OP_SPANS_NO_JUNCTION,
               " Does not overlap a required point;")
  }
  return problem_text;
}
#undef ADD_OP_STR

static void 
note_set_overlaps_target(primer_rec *oligo, int val){
  if (val == 0) {
    oligo->problems.bits |= NOTE_OVERLAPS_TARGET;
    oligo->problems.bits ^= NOTE_OVERLAPS_TARGET;  
  } else {
    oligo->problems.bits |= NOTE_OVERLAPS_TARGET;
  }
}

static int
note_get_overlaps_target(const primer_rec *oligo) {
  return (oligo->problems.bits & NOTE_OVERLAPS_TARGET) != 0;
}

static void 
note_set_overlaps_excluded_reg(primer_rec *oligo, int val){
  if (val == 0) {
    oligo->problems.bits |= NOTE_OVERLAPS_EXCLUDED_REG;
    oligo->problems.bits ^= NOTE_OVERLAPS_EXCLUDED_REG;  
  } else {
    oligo->problems.bits |= NOTE_OVERLAPS_EXCLUDED_REG;
  }
}

static int
note_get_overlaps_excluded_reg(const primer_rec *oligo) {
  return (oligo->problems.bits & NOTE_OVERLAPS_EXCLUDED_REG) != 0;
}

static void 
note_set_infinite_position_penalty(primer_rec *oligo, int val){
  if (val == 0) {
    oligo->problems.bits |= NOTE_INFINITE_POSITION_PENALTY;
    oligo->problems.bits ^= NOTE_INFINITE_POSITION_PENALTY;  
  } else {
    oligo->problems.bits |= NOTE_INFINITE_POSITION_PENALTY;
  }
}

static int
note_get_infinite_position_penalty(const primer_rec *oligo) {
  return (oligo->problems.bits & NOTE_INFINITE_POSITION_PENALTY) != 0;
}

static void
op_set_does_not_amplify_orf(primer_rec *oligo) {
  oligo->problems.bits |= OP_DOES_NOT_AMPLIFY_ORF;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_completely_checked(primer_rec *oligo) {
  oligo->problems.bits |= OP_COMPLETELY_CHECKED;
}

static void
op_set_must_match_fail(primer_rec *oligo) {
  oligo->problems.bits |= OP_MUST_MATCH_FAIL;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_spans_no_junction(primer_rec *oligo) {
  oligo->problems.bits |= OP_SPANS_NO_JUNCTION;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_too_many_ns(primer_rec *oligo) {
  oligo->problems.bits |= OP_TOO_MANY_NS;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_overlaps_target(primer_rec *oligo) {
  oligo->problems.bits |= OP_OVERLAPS_TARGET;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_high_gc_content(primer_rec *oligo) {
  oligo->problems.bits |= OP_HIGH_GC_CONTENT;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_low_gc_content(primer_rec *oligo) {
  oligo->problems.bits |= OP_LOW_GC_CONTENT;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_high_tm(primer_rec *oligo) {
  oligo->problems.bits |= OP_HIGH_TM;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_low_tm(primer_rec *oligo) {
  oligo->problems.bits |= OP_LOW_TM;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_high_bound(primer_rec *oligo) {
  oligo->problems.bits |= OP_HIGH_BOUND;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_low_bound(primer_rec *oligo) {
  oligo->problems.bits |= OP_LOW_BOUND;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_overlaps_excluded_reg(primer_rec *oligo) {
  oligo->problems.bits |= OP_OVERLAPS_EXCLUDED_REG;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_not_in_any_ok_reg(primer_rec *oligo) {
  oligo->problems.bits |= OP_NOT_IN_ANY_OK_REG;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_high_self_any(primer_rec *oligo) {
  oligo->problems.bits |= OP_HIGH_SELF_ANY;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_high_self_end(primer_rec *oligo) {
  oligo->problems.bits |= OP_HIGH_SELF_END;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_high_hairpin_th(primer_rec *oligo) {
   oligo->problems.bits |= OP_HIGH_HAIRPIN_TH;
   oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_no_gc_clamp(primer_rec *oligo) {
  oligo->problems.bits |= OP_NO_GC_CLAMP;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_too_many_gc_at_end(primer_rec *oligo) {
  oligo->problems.bits |= OP_TOO_MANY_GC_AT_END;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

/* Must not be called on a hybridization probe / internal oligo */
static void
op_set_high_end_stability(primer_rec *oligo) {
  oligo->problems.bits |= OP_HIGH_END_STABILITY;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_high_poly_x(primer_rec *oligo) {
  oligo->problems.bits |= OP_HIGH_POLY_X;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_low_seq_quality(primer_rec *oligo) {
  oligo->problems.bits |= OP_LOW_SEQ_QUALITY;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_low_seq_end_quality(primer_rec *oligo) {
  oligo->problems.bits |= OP_LOW_SEQ_END_QUALITY;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_high_repeat_sim(primer_rec *oligo) {
  oligo->problems.bits |= OP_HIGH_REPEAT_SIM;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_high_template_mispriming(primer_rec *oligo) {
  oligo->problems.bits |= OP_HIGH_TEMPLATE_MISPRIMING;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}
   
static void
op_set_masked_3_prime(primer_rec *oligo) {
  oligo->problems.bits |= OP_MASKED_3_PRIME;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_too_long(primer_rec *oligo) {
  oligo->problems.bits |= OP_TOO_LONG;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

static void
op_set_too_short(primer_rec *oligo) {
  oligo->problems.bits |= OP_TOO_SHORT;
  oligo->problems.bits |= OP_HAS_PROBLEM;
}

/* ============================================================ */
/* END functions for setting and getting oligo problems         */
/* ============================================================ */


/* ============================================================ */
/* START functions for getting values from p3retvals            */
/* ============================================================ */

char *
p3_get_rv_and_gs_warnings(const p3retval *retval,
                          const p3_global_settings *pa) {

  /* Called from the output functions, outside of the setjmp() in
     choose_primers(), so only the _external append functions are
     used here. */
  pr_append_str combined_warnings;
  int out_of_memory = 0;

  if (NULL == retval || NULL == pa) {
    errno = 0;
    return NULL;
  }

  init_pr_append_str(&combined_warnings);

  /* Without a calculation the libraries were not used */
  if (!retval->tag_error && seq_lib_warning_data(pa->primer_args.seq_lib)) {
    out_of_memory = out_of_memory || pr_append_new_chunk_external(&combined_warnings,
                   seq_lib_warning_data(pa->primer_args.seq_lib));
  }

  if (!retval->tag_error && seq_lib_warning_data(pa->intl_args.seq_lib)) {
    out_of_memory = out_of_memory || pr_append_new_chunk_external(&combined_warnings,
                   seq_lib_warning_data(pa->intl_args.seq_lib));
    out_of_memory = out_of_memory || pr_append_external(&combined_warnings, " (for internal oligo)");
  }

  if (!pr_is_empty(&retval->warnings)) {
    out_of_memory = out_of_memory || pr_append_new_chunk_external(&combined_warnings,
                                              retval->warnings.data);
  }

  if (out_of_memory) {
    free(combined_warnings.data);
    errno = ENOMEM;
    return NULL;
  }
  if (pr_is_empty(&combined_warnings)) {
    free(combined_warnings.data);
    errno = 0;
    return NULL;
  }
  return combined_warnings.data;
}

const char *
p3_get_rv_global_errors(const p3retval *retval) {
  return retval->glob_err.data;
}

const char *
p3_get_rv_per_sequence_errors(const p3retval *retval) {
  return retval->per_sequence_err.data;
}

p3_output_type
p3_get_rv_output_type(const p3retval *r) {
  return r->output_type;
}

const char *
p3_get_rv_warnings(const p3retval *r) {
  return pr_append_str_chars(&r->warnings);
}

int
p3_get_rv_stop_codon_pos(p3retval *r) {
  return r->stop_codon_pos;
}

/* ============================================================ */
/* END functions for getting values from p3retvals            */
/* ============================================================ */

/* Return "" for NULL: printf("%s") must not get NULL. */
static const char *
_null_to_empty(const char *text_or_null)
{
  if (text_or_null == NULL) {
    return "";
  }
  return text_or_null;
}

/* Return the file name of a mispriming library, "" without a library. */
static const char *
_library_file_name(const seq_lib *seq_lib)
{
  if (seq_lib == NULL) {
    return "";
  }
  return _null_to_empty(seq_lib->library_path);
}

/* Print the intervals as start,length like in the input. */
static void
_print_intervals(const char *title, const interval_array_t2 *interval_list)
{
  int i;

  if (interval_list->num_intervals > 0) {
    printf("%s_count %i\n", title, interval_list->num_intervals);
    printf("%s_list [\n", title);
    for (i = 0; i < interval_list->num_intervals; i++) {
      printf("   %i,%i\n", interval_list->intervals[i][0], interval_list->intervals[i][1]);
    }
    printf("]\n");
  }
}

void 
p3_print_args(const p3_global_settings *pa, seq_args *sa)
{
  int i;

  if (pa != NULL) {
    printf("=============\n");
    printf("BEGIN GLOBAL ARGS\n") ;
    printf("  primer_task %i\n", pa->primer_task);
    printf("  pick_left_primer %i\n", pa->pick_left_primer);
    printf("  pick_right_primer %i\n", pa->pick_right_primer);
    printf("  pick_internal_oligo %i\n", pa->pick_intl_oligo);
    printf("  rev_comp_internal_oligo_g_c %i\n", pa->revcomp_intl_g_rich);
    printf("  no_internal_oligo_5_G %i\n", pa->no_intl_5_prime_g);
    printf("  file_flag %i\n", pa->file_flag) ;
    printf("  explain_flag %i\n", pa->explain_flag);
    printf("  first_base_index %i\n", pa->first_base_index);
    printf("  liberal_base %i\n", pa->liberal_base );
    printf("  num_return %i\n", pa->num_return) ;
    printf("  pick_anyway %i\n", pa->pick_anyway);
    printf("  lib_ambiguity_codes_consensus %i\n",
           pa->lib_ambiguity_codes_consensus) ;
    printf("  quality_range_min %i\n", pa->quality_range_min) ;
    printf("  quality_range_max %i\n", pa->quality_range_max) ;

    printf("  tm_santalucia %i\n", pa->tm_method) ;
    printf("  salt_corrections %i\n", pa->salt_corrections) ;
    printf("  annealing_temp %f\n", pa->annealing_temp) ;
    printf("  max_end_stability %f\n", pa->max_end_stability) ;
    printf("  gc_clamp %i\n", pa->gc_clamp) ;
    printf("  max_end_gc %i\n", pa->max_end_gc);
    printf("  lowercase_masking %i\n", pa->lowercase_masking) ;
    printf("  thermodynamic_oligo_alignment %i\n", pa->thermodynamic_oligo_alignment);
    printf("  thermodynamic_template_alignment %i\n", pa->thermodynamic_template_alignment);
    /* The path of loaded parameters is not stored */
    printf("  thermodynamic_parameters loaded %i\n",
           pa->thal_parameters.stack_ds != NULL);
    printf("  show_secondary_structure_alignment %i\n",
           pa->show_secondary_structure_alignment);
    printf("  sequencing lead %i spacing %i interval %i accuracy %i\n",
           pa->sequencing.lead, pa->sequencing.spacing,
           pa->sequencing.interval, pa->sequencing.accuracy);
    printf("  outside_penalty %f\n", pa->outside_penalty) ;
    printf("  inside_penalty %f\n", pa->inside_penalty) ;
    printf("  number of product size ranges: %d\n", pa->num_product_size_ranges);
    printf("  product size ranges:\n");
    for (i = 0; i < pa->num_product_size_ranges; i++) {
      printf("  %d - %d \n", pa->product_min_sizes[i], pa->product_max_sizes[i]);
    }
    printf("  product_opt_size %i\n", pa->product_opt_size) ;
    printf("  product_max_tm %f\n", pa->product_max_tm) ;
    printf("  product_min_tm %f\n", pa->product_min_tm) ;
    printf("  product_opt_tm %f\n", pa->product_opt_tm) ;
    printf("  pair_max_template_mispriming %f\n", pa->pair_max_template_mispriming) ;
    printf("  pair_max_template_mispriming_th %f\n", pa->pair_max_template_mispriming_th) ;
    printf("  pair_repeat_compl %f\n", pa->pair_max_repeat_sim) ;
    printf("  pair_compl_any %f\n", pa->pair_max_compl_any) ;
    printf("  pair_compl_end %f\n", pa->pair_max_compl_end) ;
    printf("  pair_compl_any_th %f\n", pa->pair_max_compl_any_th) ;
    printf("  pair_compl_end_th %f\n", pa->pair_max_compl_end_th) ;
    printf("  max_diff_tm %f\n", pa->pair_max_diff_tm);
     
    printf("  min_left_three_prime_distance %i\n", pa->min_left_three_prime_distance) ;
    printf("  min_internal_three_prime_distance %i\n", pa->min_intl_three_prime_distance) ;
    printf("  min_right_three_prime_distance %i\n", pa->min_right_three_prime_distance) ;
    printf("  min_5_prime_overlap_of_junction %i\n", pa->primer_args.min_5_prime_overlap_of_junction);
    printf("  min_3_prime_overlap_of_junction %i\n", pa->primer_args.min_3_prime_overlap_of_junction);
    printf("  min_5_internal_overlap_of_junction %i\n", pa->intl_args.min_5_prime_overlap_of_junction);
    printf("  min_3_internal_overlap_of_junction %i\n", pa->intl_args.min_3_prime_overlap_of_junction);
    printf("  mask_template %i\n", pa->mask_template);
    printf("  failure_rate %f\n", pa->mp.failure_rate_cutoff);
    printf("  nucl_masked_in_5p_direction %i\n", pa->mp.num_masked_5p);
    printf("  nucl_masked_in_3p_direction %i\n", pa->mp.num_masked_3p);
    printf("  list_prefix %s\n", pa->mp.list_prefix);
    printf("  dump %i\n", pa->dump_args);

    printf("  begin pr_pair_weights\n") ;
    printf("    primer_quality %f\n", pa->pr_pair_weights.primer_penalty) ;
    printf("    io_quality %f\n", pa->pr_pair_weights.intl_penalty) ;
    printf("    diff_tm %f\n", pa->pr_pair_weights.diff_tm) ;
    printf("    compl_any %f\n", pa->pr_pair_weights.compl_any) ;
    printf("    compl_end %f\n", pa->pr_pair_weights.compl_end) ;
    printf("    compl_any_th %f\n", pa->pr_pair_weights.compl_any_th) ;
    printf("    compl_end_th %f\n", pa->pr_pair_weights.compl_end_th) ;
    printf("    temp_cutoff %f\n", pa->pr_pair_weights.tm_cutoff);
    printf("    product_tm_lt %f\n", pa->pr_pair_weights.product_tm_lt) ;
    printf("    product_tm_gt %f\n", pa->pr_pair_weights.product_tm_gt) ;
    printf("    product_size_lt %f\n", pa->pr_pair_weights.product_size_lt) ;
    printf("    product_size_gt %f\n", pa->pr_pair_weights.product_size_gt) ;
    printf("    repeat_sim %f\n", pa->pr_pair_weights.repeat_sim) ;
    printf("    template_mispriming %f\n", pa->pr_pair_weights.template_mispriming) ;
    printf("    template_mispriming_th %f\n", pa->pr_pair_weights.template_mispriming_th) ;
    printf("  end pair_weights\n") ;


    printf("\n\n");
    printf("=============\n");
    printf("BEGIN primer_args\n");
    printf("begin oligo_weights\n");
    printf("temp_gt %f\n", pa->primer_args.weights.tm_gt) ;
    printf("temp_lt %f\n", pa->primer_args.weights.tm_lt) ;
    printf("bound_gt %f\n", pa->primer_args.weights.bound_gt) ;
    printf("bound_lt %f\n", pa->primer_args.weights.bound_lt) ;
    printf("gc_content_gt %f\n", pa->primer_args.weights.gc_content_gt) ;
    printf("gc_content_lt %f\n", pa->primer_args.weights.gc_content_lt) ;
    printf("compl_any %f\n", pa->primer_args.weights.self_any) ;
    printf("compl_end %f\n", pa->primer_args.weights.self_end) ;
    printf("compl_any_th %f\n", pa->primer_args.weights.self_any_th) ;
    printf("compl_end_th %f\n", pa->primer_args.weights.self_end_th) ;
    printf("hairpin %f\n", pa->primer_args.weights.hairpin_th) ;
    printf("temp_cutoff %f\n", pa->primer_args.weights.tm_cutoff);
    printf("repeat_sim %f\n", pa->primer_args.weights.repeat_sim) ;
    printf("length_lt %f\n", pa->primer_args.weights.length_lt) ;
    printf("length_gt %f\n", pa->primer_args.weights.length_gt) ;
    printf("seq_quality %f\n", pa->primer_args.weights.seq_quality) ;
    printf("end_quality %f\n", pa->primer_args.weights.seq_end_quality) ;
    printf("pos_penalty %f\n", pa->primer_args.weights.position_penalty) ;
    printf("end_stability %f\n", pa->primer_args.weights.end_stability) ;
    printf("num_ns %f\n", pa->primer_args.weights.num_ns) ;
    printf("template_mispriming %f\n", pa->primer_args.weights.template_mispriming) ;
    printf("template_mispriming_th %f\n", pa->primer_args.weights.template_mispriming_th) ;
    printf("failure_rate %f\n", pa->primer_args.weights.failure_rate) ;
    printf("end oligo_weights\n") ;

    printf("repeat_lib %s\n", _library_file_name(pa->primer_args.seq_lib));
    printf("opt_tm %f\n", pa->primer_args.opt_tm) ;
    printf("min_tm %f\n", pa->primer_args.min_tm) ;
    printf("max_tm %f\n", pa->primer_args.max_tm) ;
    printf("opt_bound %f\n", pa->primer_args.opt_bound) ;
    printf("min_bound %f\n", pa->primer_args.min_bound) ;
    printf("max_bound %f\n", pa->primer_args.max_bound) ;
    printf("opt_gc_content %f\n", pa->primer_args.opt_gc_content) ;
    printf("max_gc %f\n", pa->primer_args.max_gc_content) ;
    printf("min_gc %f\n", pa->primer_args.min_gc_content) ;
    printf("salt_conc %f\n", pa->primer_args.salt_conc);
    printf("divalent_conc %f\n", pa->primer_args.divalent_conc) ;
    printf("dntp_conc %f\n", pa->primer_args.dntp_conc) ;
    printf("dna_conc %f\n", pa->primer_args.dna_conc) ;
    printf("dmso_conc %f\n", pa->primer_args.dmso_conc) ;
    printf("dmso_fact %f\n", pa->primer_args.dmso_fact) ;
    printf("formamide_conc %f\n", pa->primer_args.formamide_conc) ;
    printf("num_ns_accepted %i\n", pa->primer_args.max_num_ns) ;
    printf("opt_size %i\n", pa->primer_args.opt_size) ;
    printf("min_size %i\n", pa->primer_args.min_size) ;
    printf("max_size %i\n", pa->primer_args.max_size) ;
    printf("max_poly_x %i\n", pa->primer_args.max_poly_x) ;
    printf("min_end_quality %i\n", pa->primer_args.min_seq_end_quality) ;
    printf("min_quality %i\n", pa->primer_args.min_seq_quality) ;
    printf("max_self_any %f\n", pa->primer_args.max_self_any) ;
    printf("max_self_end %f\n", pa->primer_args.max_self_end) ;
    printf("max_self_any_th %f\n", pa->primer_args.max_self_any_th) ;
    printf("max_self_end_th %f\n", pa->primer_args.max_self_end_th) ;
    printf("max_hairpin %f\n", pa->primer_args.max_hairpin_th) ;
    printf("max_repeat_compl %f\n", pa->primer_args.max_repeat_sim) ;
    printf("max_template_mispriming %f\n", pa->primer_args.max_template_mispriming) ;
    printf("max_template_mispriming_th %f\n", pa->primer_args.max_template_mispriming_th) ;
    printf("must_match_five_prime %s\n",
           _null_to_empty(pa->primer_args.must_match_five_prime));
    printf("must_match_three_prime %s\n",
           _null_to_empty(pa->primer_args.must_match_three_prime));
    printf("end primer args\n") ;

    printf("begin internal oligo args (p->o_args.)\n") ;

    printf("  begin internal oligo_weights (p->o_args.weights.)\n") ;
    printf("    temp_gt %f\n", pa->intl_args.weights.tm_gt) ;
    printf("    temp_lt %f\n", pa->intl_args.weights.tm_lt) ;
    printf("    bound_gt %f\n", pa->intl_args.weights.bound_gt) ;
    printf("    bound_lt %f\n", pa->intl_args.weights.bound_lt) ;
    printf("    gc_content_gt %f\n", pa->intl_args.weights.gc_content_gt) ;
    printf("    gc_content_lt %f\n", pa->intl_args.weights.gc_content_lt) ;
    printf("    compl_any %f\n", pa->intl_args.weights.self_any) ;
    printf("    compl_end %f\n", pa->intl_args.weights.self_end) ;
    printf("    compl_any_th %f\n", pa->intl_args.weights.self_any_th) ;
    printf("    compl_end_th %f\n", pa->intl_args.weights.self_end_th) ;
    printf("    hairpin %f\n", pa->intl_args.weights.hairpin_th) ;
    printf("    temp_cutoff %f\n", pa->intl_args.weights.tm_cutoff);
    printf("    repeat_sim %f\n", pa->intl_args.weights.repeat_sim) ;
    printf("    length_lt %f\n", pa->intl_args.weights.length_lt) ;
    printf("    length_gt %f\n", pa->intl_args.weights.length_gt) ;
    printf("    seq_quality %f\n", pa->intl_args.weights.seq_quality) ;
    printf("    end_quality %f\n", pa->intl_args.weights.seq_end_quality) ;
    printf("    pos_penalty %f\n", pa->intl_args.weights.position_penalty) ;
    printf("    end_stability %f\n", pa->intl_args.weights.end_stability) ;
    printf("    num_ns %f\n", pa->intl_args.weights.num_ns) ;
    printf("    template_mispriming %f\n", pa->intl_args.weights.template_mispriming);
    printf("    template_mispriming_th %f\n", pa->intl_args.weights.template_mispriming_th);
    printf("    failure_rate %f\n", pa->intl_args.weights.failure_rate);
    printf("  end internal oligo_weights\n") ;

    printf("  repeat_lib %s\n", _library_file_name(pa->intl_args.seq_lib));
    printf("  opt_tm %f\n", pa->intl_args.opt_tm) ;
    printf("  min_tm %f\n", pa->intl_args.min_tm) ;
    printf("  max_tm %f\n", pa->intl_args.max_tm) ;
    printf("  opt_bound %f\n", pa->intl_args.opt_bound) ;
    printf("  min_bound %f\n", pa->intl_args.min_bound) ;
    printf("  max_bound %f\n", pa->intl_args.max_bound) ;
    printf("  opt_gc_content %f\n", pa->intl_args.opt_gc_content) ;
    printf("  max_gc %f\n", pa->intl_args.max_gc_content) ;
    printf("  min_gc %f\n", pa->intl_args.min_gc_content) ;
    printf("  salt_conc %f\n", pa->intl_args.salt_conc);
    printf("  divalent_conc %f\n", pa->intl_args.divalent_conc) ;
    printf("  dntp_conc %f\n", pa->intl_args.dntp_conc) ;
    printf("  dna_conc %f\n", pa->intl_args.dna_conc) ;
    printf("  dmso_conc %f\n", pa->intl_args.dmso_conc) ;
    printf("  dmso_fact %f\n", pa->intl_args.dmso_fact) ;
    printf("  formamide_conc %f\n", pa->intl_args.formamide_conc) ;
    printf("  num_ns_accepted %i\n", pa->intl_args.max_num_ns) ;
    printf("  opt_size %i\n", pa->intl_args.opt_size) ;
    printf("  min_size %i\n", pa->intl_args.min_size) ;
    printf("  max_size %i\n", pa->intl_args.max_size) ;
    printf("  max_poly_x %i\n", pa->intl_args.max_poly_x) ;
    printf("  min_end_quality %i\n", pa->intl_args.min_seq_end_quality) ;
    printf("  min_quality %i\n", pa->intl_args.min_seq_quality) ;
    printf("  max_self_any %f\n", pa->intl_args.max_self_any) ;
    printf("  max_self_end %f\n", pa->intl_args.max_self_end) ;
    printf("  max_self_any_th %f\n", pa->intl_args.max_self_any_th);
    printf("  max_self_end_th %f\n", pa->intl_args.max_self_end_th);
    printf("  max_hairpin %f\n", pa->intl_args.max_hairpin_th);
    printf("  max_repeat_compl %f\n", pa->intl_args.max_repeat_sim) ;
    printf("  must_match_five_prime %s\n",
           _null_to_empty(pa->intl_args.must_match_five_prime));
    printf("  must_match_three_prime %s\n",
           _null_to_empty(pa->intl_args.must_match_three_prime));
    printf("  end internal oligo args\n");
    printf("\n");
    printf("END GLOBAL ARGS\n");
    printf("=============\n");
    printf("\n");
  }

  if (sa != NULL) {
    printf("=============\n");
    printf("BEGIN SEQUENCE ARGS\n") ;
    _print_intervals("tar2", &sa->targets);
    _print_intervals("excl2", &sa->excluded_regs);
    _print_intervals("excl_internal2", &sa->intl_excluded_regs);

    if (sa->ok_regs.num_intervals > 0) {
      printf("ok_regions_count %i\n", sa->ok_regs.num_intervals);
      printf("ok_regions any_left %i any_right %i any_pair %i\n",
             sa->ok_regs.any_left, sa->ok_regs.any_right,
             sa->ok_regs.any_pair);
      printf("ok_regions_list [\n");
      for (i = 0; i < sa->ok_regs.num_intervals; i++) {
        printf("   %i,%i,%i,%i\n",
               sa->ok_regs.left_intervals[i][0], sa->ok_regs.left_intervals[i][1],
               sa->ok_regs.right_intervals[i][0], sa->ok_regs.right_intervals[i][1]);
      }
      printf("]\n");
    }

    if (sa->num_primer_overlap_junctions > 0) {
      printf("primer_overlap_junctions_count %i\n",
             sa->num_primer_overlap_junctions);
      printf("primer_overlap_junctions_list [\n");
      for (i = 0; i < sa->num_primer_overlap_junctions; i++) {
        printf("   %i\n", sa->primer_overlap_junctions[i]);
      }
      printf("]\n");
    }

    if (sa->num_intl_overlap_junctions > 0) {
      printf("intl_overlap_junctions_count %i\n",
             sa->num_intl_overlap_junctions);
      printf("intl_overlap_junctions_list [\n");
      for (i = 0; i < sa->num_intl_overlap_junctions; i++) {
        printf("   %i\n", sa->intl_overlap_junctions[i]);
      }
      printf("]\n");
    }

    printf("incl_s %i\n", sa->incl_start) ;
    printf("incl_l %i\n", sa->incl_length) ;
    printf("start_codon_pos %i\n", sa->start_codon_pos) ;
    printf("start_codon_seq %s\n", sa->start_codon_seq);
    printf("first_base_index %i\n", sa->first_base_index) ;
    printf("n_quality %i\n", sa->num_quality_vals) ;
    /* TO DO printf("quality%i\", sa->quality) ; */
    printf("quality_storage_size %i\n", sa->quality_storage_size) ;
    printf("*sequence %s\n", _null_to_empty(sa->sequence)) ;
    printf("*sequence_name %s\n", _null_to_empty(sa->sequence_name)) ;
    printf("*trimmed_seq %s\n", _null_to_empty(sa->trimmed_seq)) ;
    printf("*trimmed_orig_seq %s\n", _null_to_empty(sa->trimmed_orig_seq)) ;
    printf("*trimmed_masked_seq %s\n", _null_to_empty(sa->trimmed_masked_seq_left)) ;
    printf("*trimmed_masked_seq_r %s\n", _null_to_empty(sa->trimmed_masked_seq_right)) ;
    printf("*upcased_seq %s\n", _null_to_empty(sa->upcased_seq)) ;
    printf("*upcased_seq_r %s\n", _null_to_empty(sa->upcased_seq_revcomp)) ;
    printf("*left_input %s\n", _null_to_empty(sa->left_input)) ;
    printf("*right_input %s\n", _null_to_empty(sa->right_input)) ;
    printf("*internal_input %s\n", _null_to_empty(sa->intl_input)) ;
    printf("force_left_start %i\n", sa->force_left_start) ;
    printf("force_left_end %i\n", sa->force_left_end) ;
    printf("force_right_start %i\n", sa->force_right_start) ;
    printf("force_right_end %i\n", sa->force_right_end) ;
    printf("*overhang_left %s\n", _null_to_empty(sa->overhang_left));
    printf("*overhang_right %s\n", _null_to_empty(sa->overhang_right));
    printf("END SEQUENCE ARGS\n") ;
    printf("=============\n");
    printf("\n");
  }
}
