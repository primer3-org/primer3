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
 * OPTIMIZE_OK_REGIONS 1 allows _optimize_ok_regions_list() to use the
 * max/min product size info and the max/min oligo length to reduce
 * the sizes of the ok regions (while still generating the same primer
 * pairs in the same order).  Set OPTIMIZE_OK_REGIONS to 0 to confirm
 * that the results do not change.  (The output tags
 * PRIMER_{LEFT,RIGHT,PAIR}_EXPLAIN _will_ likely change.)
 */
#define OPTIMIZE_OK_REGIONS 1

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
   in _pr_data_control(). primer_must_match() and the PRIMER_MAX_END_GC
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

#define TRIMMED_SEQ_LEN(X) ((X)->incl_l)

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
  thal_args *hairpin_th;
} thal_arg_holder;

/* The working state of choose_primers() is in static variables, here and
   in the functions below. */
static P3_THREAD_LOCAL jmp_buf _jmp_buf;

static P3_THREAD_LOCAL int thermodynamic_alignment_length_error = 0;
static P3_THREAD_LOCAL char *thermodynamic_alignment_length_error_msg = NULL;

/* The program check that failed, otherwise NULL */
static P3_THREAD_LOCAL const char *program_error_msg = NULL;

/* Leave choose_primers() because of a bug in Primer3; it returns message as
   a fatal error. As for every longjmp() in this file, only functions that
   are called by choose_primers() may use this and the two macros. */
[[noreturn]] static void
program_error(const char *message)
{
  program_error_msg = message;
  longjmp(_jmp_buf, 1);
}

/* In place of assert() and abort(), which would end the whole program */
#define PROGRAM_ERROR(TEXT)                                                  \
  program_error("libprimer3.cc:" MACRO_VALUE_AS_STRING(__LINE__) ", " TEXT)
#define PROGRAM_CHECK(COND)                                                  \
  do {                                                                       \
    if (!(COND)) {                                                           \
      PROGRAM_ERROR(#COND);                                                  \
    }                                                                        \
  } while (0)

/* Working memory of choose_pair_or_triple(), here so that
   free_pair_memory() can free it after a longjmp(). Both arrays have one
   element per right primer, in the order of retval->rev.
   max_j_seen: the largest index in retval->fwd that was examined with this
     right primer in the current product size range, -1 if none
   pairs: a hash map from the index in retval->fwd to the scored pair, or to
     NULL if the pair was chosen or has no internal oligo left. A rejected
     pair has no entry. */
static P3_THREAD_LOCAL int *max_j_seen;
static P3_THREAD_LOCAL std::unordered_map<int, primer_pair*> **pairs;

/* Function declarations. */

static void  pr_set_default_global_args(p3_global_settings *);
static void _adjust_seq_args(const p3_global_settings *pa,
                             seq_args *sa,
                             pr_append_str *nonfatal_err,
                             pr_append_str *warning);
static int  shift_force_position(int *pos, int first_base_index,
                                 int incl_s, int incl_l);
static int  clamp_to_int(long long v);

static void _optimize_ok_regions_list(const p3_global_settings *pa,
                                      seq_args *sa,
                                      pr_append_str *warning);

static int any_5_prime_ol_extension_has_problem(const primer_rec *,
                                                const p3_global_settings *,
                                                const seq_args *, oligo_type);

static int p3_ol_is_uninitialized(const primer_rec *);

static int fake_a_sequence(seq_args *sa, const p3_global_settings *pa);

static int    check_weights(const p3_global_settings *, pr_append_str *);

static int    _pr_data_control(const p3_global_settings *,
                               const seq_args *,
                               pr_append_str *glob_err,
                               pr_append_str *nonfatal_err,
                               pr_append_str *warning);

static void   end_stability_range(int tm_method,
                                  double *lowest,
                                  double *highest);

static int    _pr_need_pair_template_mispriming(const p3_global_settings *pa);
static int    _pr_need_pair_template_mispriming_thermod(const p3_global_settings *pa);

static int    _pr_need_template_mispriming(const p3_global_settings *);
static int    _pr_need_template_mispriming_thermod(const p3_global_settings *);

static void   _pr_substr(const char *, int, int, char *);
static void   _pr_shift_substr(const char *, int, int, int, char *);

static int    _pr_violates_poly_x(const char *oligo_seq, int max_poly_x);

static int    _check_and_adjust_intervals(seq_args *sa,
                                          int seq_len,
                                          int first_index,
                                          pr_append_str * nonfatal_err,
                                          pr_append_str *warning);

static int    _check_and_adjust_overlap_pos(seq_args *sa,
                                            int *list,
                                            int *count,
                                            const char *tag,
                                            int seq_len,
                                            int first_index,
                                            pr_append_str * nonfatal_err,
                                            pr_append_str *warning);

static int    _check_and_adjust_1_interval(const char *,
                                           int num,
                                           interval_array_t,
                                           int,
                                           int first_index,
                                           pr_append_str *err,
                                           seq_args *,
                                           pr_append_str
                                           *warning, int, int *, int *);

static void   sort_primer_array(oligo_array *);

static void   add_pair(const primer_pair *, pair_array_t *);

static double align(const char *, const char*, const dpal_args *a);

static double align_thermod(const char *, const char *, const thal_args *a);

static void handle_thal_error(const thal_results *r);

static void destroy_primer_sec_struct(primer_rec *p_rec);

static void destroy_pair_sec_struct(primer_pair *ppair);

static void save_overwrite_sec_struct(char **base, char *inp);

static void recalc_secondary_structures(const p3_global_settings *pa,
                                        const seq_args *sa,
                                        const dpal_arg_holder *dpal_arg_to_use,
                                        const thal_arg_holder *thal_arg_to_use,
                                        const thal_arg_holder *thal_oligo_arg_to_use,
                                        p3retval *retval);

static void recalc_primer_sec_struct(primer_rec *p_rec,
                                     const int rev,
                                     const p3_global_settings *pa,
                                     const seq_args *sa,
                                     const dpal_arg_holder *dpal_arg_to_use,
                                     const thal_arg_holder *thal_arg_to_use);
static void recalc_pair_sec_struct(primer_pair *ppair,
                                   const p3_global_settings *pa,
                                   const seq_args *sa,
                                   const dpal_arg_holder *dpal_arg_to_use,
                                   const thal_arg_holder *thal_arg_to_use);

static int    check_pair_position_and_tm(p3retval *,
                                         const p3_global_settings *,
                                         const seq_args *,
                                         int, int,
                                         primer_pair *,
                                         int update_stats);

static int    characterize_pair(p3retval *p,
                                const p3_global_settings *,
                                const seq_args *,
                                int, int, int,
                                primer_pair *,
                                const dpal_arg_holder*,
                                const thal_arg_holder*,
                                int update_stats);

/* Pair penalties closer than this count as equal in
   compare_primer_pair(); the order is then decided by position. */
#define PAIR_QUALITY_EPSILON 1e-6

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
                                     oligo_stats *global_oligo_stats,
                                     const args_for_one_oligo_or_primer *);

static double intl_penalty_lower_bound(const p3retval *,
                                       const p3_global_settings *);

static int    choose_internal_oligo(p3retval *,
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
static int    more_g_as_c_test(int start, int len, const char *sequence);

static int    make_detection_primer_lists(p3retval *,
                                const p3_global_settings *,
                                const seq_args *,
                                const dpal_arg_holder *,
                                const thal_arg_holder *);

static int    make_complete_primer_lists(p3retval *retval,
                                const p3_global_settings *pa,
                                const seq_args *sa,
                                const dpal_arg_holder *dpal_arg_to_use,
                                const thal_arg_holder *thal_arg_to_use,
                                const thal_arg_holder *thal_oligo_arg_to_use);

static int    add_primers_to_check(p3retval *retval,
                                const p3_global_settings *pa,
                                const seq_args *sa,
                                const dpal_arg_holder *dpal_arg_to_use,
                                const thal_arg_holder *thal_arg_to_use,
                                const thal_arg_holder *thal_oligo_arg_to_use);

static int    pick_sequencing_primer_list(p3retval *retval,
                                const p3_global_settings *pa,
                                const seq_args *sa,
                                const dpal_arg_holder *dpal_arg_to_use,
                                const thal_arg_holder *thal_arg_to_use);

static int    make_internal_oligo_list(p3retval *,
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

static int    pick_primer_range(const int, const int, int *,
                                oligo_array *,
                                const p3_global_settings *,
                                const seq_args *,
                                const dpal_arg_holder *,
                                const thal_arg_holder *,
                                p3retval *retval);

static int    add_one_primer(const char *, int *, oligo_array *,
                             const p3_global_settings *,
                             const seq_args *,
                             const dpal_arg_holder *,
                             const thal_arg_holder *,
                             p3retval *);

static int   add_one_primer_by_position(int, int, int *,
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

static double obj_fn(const p3_global_settings *, primer_pair *);

static int    left_oligo_in_pair_overlaps_used_oligo(const primer_rec *left,
                                                     const primer_pair *best_pair,
                                                     int min_dist);

static int    intl_oligo_in_pair_overlaps_used_oligo(const primer_rec *left,
                                                     const primer_pair *best_pair,
                                                     int min_dist);

static int    right_oligo_in_pair_overlaps_used_oligo(const primer_rec *right,
                                                      const primer_pair *best_pair,
                                                      int min_dist);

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

static void   pr_append_new_chunk(pr_append_str *x, const char *s);

static int    pair_spans_target(const primer_pair *, const seq_args *);
static void   pr_append_w_sep(pr_append_str *, const char *, const char *);
static void*  pr_safe_malloc(size_t x);
static void*  pr_safe_realloc(void *p, size_t x);

static int    compare_primer_pair(const void *, const void*);

static int    primer_rec_comp(const void *, const void *);
static int    print_list_header(FILE *, oligo_type, int, int, int);
static int    print_oligo(FILE *, const seq_args *, int, const primer_rec *,
                          oligo_type, int, int,int);
static int    oligo_in_sequence(const char *, const char *);

static double p_obj_fn(const p3_global_settings *, primer_rec *, int );

static void   complete_oligo_checks(primer_rec *, oligo_type, oligo_stats *,
                                    const p3_global_settings *, const seq_args *,
                                    const dpal_arg_holder *,
                                    const thal_arg_holder *);

static void   complete_oligo_stats(p3retval *, const p3_global_settings *,
                                   const seq_args *, const dpal_arg_holder *,
                                   const thal_arg_holder *,
                                   const thal_arg_holder *);

static void   oligo_compl(primer_rec *,
                          const args_for_one_oligo_or_primer *po_args,
                          oligo_stats *,
                          const dpal_arg_holder *,
                          const char *oligo_seq,
                          const char *revc_oligo_seq
                          );
static void   oligo_compl_thermod(primer_rec *, /* TO DO 2012-06-01 -- update by removing last argument. */
                          const args_for_one_oligo_or_primer *po_args,
                          oligo_stats *,
                          const thal_arg_holder *,
                          const char *oligo_seq,
                          const char *revc_oligo_seq
                          );
static void   oligo_hairpin(primer_rec *,
                            const args_for_one_oligo_or_primer *po_args,
                            oligo_stats *,
                            const thal_arg_holder *,
                            const char *oligo_seq
                            );

static void   oligo_compute_sequence_and_reverse(primer_rec *,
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
static void   free_primer_repeat_sim_score(primer_rec *); 

/* edited by T. Koressaar for lowercase masking:  */
static int    is_lowercase_masked(int position,
                                   const char *sequence,
                                   primer_rec *h,
                                   oligo_stats *);

static int    primer_must_match(const p3_global_settings *pa,
                                primer_rec *h,
                                oligo_stats *stats,
                                const char *input_oligo_seq,
                                char *match_three_prime,
                                char *match_five_prime);
static int    compare_nucleotides(const char a, const char b);
static int    test_must_match_parameters(char *test);

static void set_retval_both_stop_codons(const seq_args *sa, p3retval *retval);

/* Functions to set bitfield parameters for oligos (or primers) */
static void bf_set_overlaps_target(primer_rec *, int);
static int bf_get_overlaps_target(const primer_rec *);
static void bf_set_overlaps_excl_region(primer_rec *, int);
static int bf_get_overlaps_excl_region(const primer_rec *);
static void bf_set_infinite_pos_penalty(primer_rec *, int);
static int bf_get_infinite_pos_penalty(const primer_rec *);

/* Functions to record problems with oligos (or primers) */
static void initialize_op(primer_rec *);
static void op_set_completely_written(primer_rec *);
static void op_set_must_match_err(primer_rec *);
static void op_set_too_many_ns(primer_rec *);
static void op_set_overlaps_target(primer_rec *);
static void op_set_high_gc_content(primer_rec *);
static void op_set_low_gc_content(primer_rec *);
static void op_set_high_tm(primer_rec *);
static void op_set_low_tm(primer_rec *);
static void op_set_high_bound(primer_rec *);
static void op_set_low_bound(primer_rec *);
static void op_set_overlaps_excluded_region(primer_rec *);
static void op_set_not_in_any_ok_region(primer_rec *);
static void op_set_high_self_any(primer_rec *oligo);
static void op_set_high_self_end(primer_rec *oligo);
static void op_set_high_hairpin_th(primer_rec *oligo);
static void op_set_no_gc_clamp(primer_rec *);
static void op_set_too_many_gc_at_end(primer_rec *);
static void op_set_high_end_stability(primer_rec *);
static void op_set_high_poly_x(primer_rec *);
static void op_set_low_sequence_quality(primer_rec *);
static void op_set_low_end_sequence_quality(primer_rec *oligo);
static void op_set_high_similarity_to_non_template_seq(primer_rec *);
static void op_set_high_similarity_to_multiple_template_sites(primer_rec *);
static void op_set_overlaps_masked_sequence(primer_rec *);
static void op_set_too_long(primer_rec *);
static void op_set_too_short(primer_rec *);
static void op_set_does_not_amplify_orf(primer_rec *);
static void op_set_does_not_overlap_junction(primer_rec *);
/* End functions to set problems in oligos */

/* Global static variables. */
static const char *primer3_copyright_char_star = "\n"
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
static const int use_end_for_th_template_mispriming = 1;

/* See libprimer3.h: without effect */
void
p3_set_program_name(const char *pname) 
{
  (void) pname;
}

/* ============================================================ */
/* BEGIN functions for global settings                          */
/* ============================================================ */

/* Allocate space for global settings and fill in defaults */
p3_global_settings *
p3_create_global_settings() 
{
  p3_global_settings *r;

  if (!(r = (p3_global_settings *) malloc(sizeof(*r)))) {
    return NULL;
  }

  pr_set_default_global_args(r);
  if (NULL == r->mp.list_prefix) {
    free(r);
    return NULL;
  }

  return r;
}

/* Free the space of global settings */
void
p3_destroy_global_settings(p3_global_settings *a) 
{
  if (NULL != a) {
    if (NULL != a->p_args.must_match_five_prime) {
      free(a->p_args.must_match_five_prime);
    }
    if (NULL != a->p_args.must_match_three_prime) {
      free(a->p_args.must_match_three_prime);
    }
    if (NULL != a->o_args.must_match_five_prime) {
      free(a->o_args.must_match_five_prime);
    }
    if (NULL != a->o_args.must_match_three_prime) {
      free(a->o_args.must_match_three_prime);
    }
    thal_free_parameters(&a->thermodynamic_parameters);
    if (NULL != a->mp.list_prefix) {
      free(a->mp.list_prefix);
    }
    if (a->kmer_lists_loaded) {
      delete_formula_parameters(a->mp.fp, a->mp.nlists);
    }
    destroy_seq_lib(a->p_args.repeat_lib);
    destroy_seq_lib(a->o_args.repeat_lib);
    free(a);
  }
}

/* Write the default values into the p3_global_settings struct */
static void
pr_set_default_global_args(p3_global_settings *a)
{
  memset(a, 0, sizeof(*a));

  /* Arguments for primers ================================= */
  a->p_args.opt_size          = 20;
  a->p_args.min_size          = 18;
  a->p_args.max_size          = 27;

  a->p_args.opt_tm            = 60.0;
  a->p_args.min_tm            = 57.0;
  a->p_args.max_tm            = 63.0;

  a->p_args.opt_bound         = 97.0;
  a->p_args.min_bound         = -10.0;
  a->p_args.max_bound         = 110.0;

  a->p_args.min_gc            = 20.0;
  a->p_args.opt_gc_content    = PR_OPT_NOT_SET;
  a->p_args.max_gc            = 80.0;
  a->p_args.salt_conc         = 50.0;
  a->p_args.divalent_conc     = 1.5;
  a->p_args.dntp_conc         = 0.6;

  a->p_args.dna_conc          = 50.0;
  a->p_args.dmso_conc         = 0.0;
  a->p_args.dmso_fact         = 0.6;
  a->p_args.formamide_conc     = 0.0;
  a->p_args.num_ns_accepted   = 0;
  a->p_args.max_self_any      = 8.0;
  a->p_args.max_self_end      = 3.0;
  a->p_args.max_self_any_th   = 47.0;
  a->p_args.max_self_end_th   = 47.0;
  a->p_args.max_hairpin_th    = 47.0;
  a->p_args.max_poly_x        = 5;
  a->p_args.max_repeat_compl  = 12.0;
  a->p_args.min_quality       = 0;
  a->p_args.min_end_quality   = 0;
  a->p_args.max_template_mispriming = 12.0;
  a->p_args.max_template_mispriming_th = PR_UNDEFINED_ALIGN_OPT;
  /* The following apply only to primers (and not to internal
     oligos). */
  a->gc_clamp                 = 0;
  a->max_end_gc               = 5;

/* Weights for the objective function of primers. */
  a->p_args.weights.compl_any     = 0;
  a->p_args.weights.compl_any_th  = 0;
  a->p_args.weights.compl_end     = 0;
  a->p_args.weights.compl_end_th  = 0;
  a->p_args.weights.end_quality   = 0;
  a->p_args.weights.end_stability = 0;
  a->p_args.weights.gc_content_gt = 0;
  a->p_args.weights.gc_content_lt = 0;
  a->p_args.weights.hairpin_th    = 0;
  a->p_args.weights.length_gt     = 1;
  a->p_args.weights.length_lt     = 1;
  a->p_args.weights.num_ns        = 0;
  a->p_args.weights.pos_penalty   = 1;
  a->p_args.weights.repeat_sim    = 0;
  a->p_args.weights.seq_quality   = 0;
  a->p_args.weights.temp_cutoff   = 5;
  a->p_args.weights.temp_gt       = 1;
  a->p_args.weights.temp_lt       = 1;
  a->p_args.weights.bound_gt      = 0;
  a->p_args.weights.bound_lt      = 0;
  a->p_args.weights.template_mispriming = 0.0;
  a->p_args.weights.template_mispriming_th = 0.0;
  a->p_args.must_match_five_prime  = NULL;
  a->p_args.must_match_three_prime = NULL;
  /* End of weights for the objective function of primers. */

  /* End of arguments for primers =========================== */

  a->max_diff_tm         = 100.0;
  a->tm_santalucia       = santalucia_auto;
  a->salt_corrections    = santalucia;
  a->annealing_temp      = -10.0;
  a->pair_compl_any      = 8.0;
  a->pair_compl_end      = 3.0;
  a->pair_compl_any_th   = 47.0;
  a->pair_compl_end_th   = 47.0;
  a->thermodynamic_oligo_alignment = 1;
  a->thermodynamic_template_alignment = 0;
  thal_set_null_parameters(&a->thermodynamic_parameters);
  a->show_secondary_structure_alignment = 0;
  a->liberal_base        = 1;
  a->explain_flag        = 1;
  a->primer_task         = generic;
  a->pick_left_primer    = 1;
  a->pick_right_primer   = 1;
  a->pick_internal_oligo = 0;
  a->rev_comp_internal_oligo_g_c = 0;
  a->no_internal_oligo_5_G = 0;
  a->first_base_index    = 0;
  a->num_return          = 5;
  a->pr_min[0]           = 100;
  a->pr_max[0]           = 300;
  a->num_intervals       = 1;
  a->pair_repeat_compl   = 24.0;
  a->quality_range_min   = 0;
  a->quality_range_max   = 100;
  a->outside_penalty     = PR_DEFAULT_OUTSIDE_PENALTY;
  a->inside_penalty      = PR_DEFAULT_INSIDE_PENALTY;
  /* Rejects every 3' end with 4 or 5 G/C and none with 2 or fewer
     (SantaLucia table); see the warnings in _pr_data_control(). */
  a->max_end_stability   = 4.2;
  a->lowercase_masking   = 0;
  a->product_max_tm      = PR_DEFAULT_PRODUCT_MAX_TM;
  a->product_min_tm      = PR_DEFAULT_PRODUCT_MIN_TM;
  a->product_opt_tm      = PR_OPT_NOT_SET;
  a->product_opt_size    = PR_OPT_NOT_SET;
  a->pair_max_template_mispriming = 24.0;
  a->pair_max_template_mispriming_th = PR_UNDEFINED_ALIGN_OPT;
  a->o_args.opt_size        = 20;
  a->o_args.min_size        = 18;
  a->o_args.max_size        = 27;
  /* Probes should melt above the primers. 63/66/69 at 1.5 mM Mg
     picks about the same oligos as 57/60/63 did at 0 mM Mg. */
  a->o_args.opt_tm          = 66.0;
  a->o_args.min_tm          = 63.0;
  a->o_args.max_tm          = 69.0;
  a->o_args.opt_bound       = 97.0;
  a->o_args.min_bound       = -10.0;
  a->o_args.max_bound       = 110.0;
  a->o_args.min_gc          = 20.0;
  a->o_args.max_gc          = 80.0;
  a->o_args.opt_gc_content  = PR_OPT_NOT_SET;
  a->o_args.max_poly_x      = 5;
  a->o_args.salt_conc       = 50.0;
  /* Internal oligos are in the same reaction as the primers */
  a->o_args.divalent_conc   = 1.5;
  a->o_args.dntp_conc       = 0.6;
  a->o_args.dna_conc        = 50.0;
  a->o_args.dmso_conc       = 0.0;
  a->o_args.dmso_fact       = 0.6;
  a->o_args.formamide_conc   = 0.0;
  a->o_args.num_ns_accepted = 0;
  a->o_args.max_self_any    = 12.0;
  a->o_args.max_self_end    = 12.0;
  a->o_args.max_self_any_th = 47.0;
  a->o_args.max_self_end_th = 47.0;
  a->o_args.max_hairpin_th  = 47.0;
  a->o_args.max_repeat_compl= 12.0;

  a->o_args.min_quality           = 0;
  a->o_args.min_end_quality       = 0;
  a->o_args.max_template_mispriming = PR_UNDEFINED_ALIGN_OPT;
  a->o_args.max_template_mispriming_th = PR_UNDEFINED_ALIGN_OPT;
  a->o_args.weights.temp_cutoff   = 5;
  a->o_args.weights.temp_gt       = 1;
  a->o_args.weights.temp_lt       = 1;
  a->o_args.weights.bound_gt      = 0;
  a->o_args.weights.bound_lt      = 0;
  a->o_args.weights.length_gt     = 1;
  a->o_args.weights.length_lt     = 1;
  a->o_args.weights.gc_content_gt = 0;
  a->o_args.weights.gc_content_lt = 0;
  a->o_args.weights.compl_any     = 0;
  a->o_args.weights.compl_end     = 0;
  a->o_args.weights.compl_any_th  = 0;
  a->o_args.weights.compl_end_th  = 0;
  a->o_args.weights.hairpin_th    = 0;
  a->o_args.weights.num_ns        = 0;
  a->o_args.weights.repeat_sim    = 0;
  a->o_args.weights.seq_quality   = 0;
  a->o_args.weights.end_quality   = 0;
  a->o_args.must_match_five_prime  = NULL;
  a->o_args.must_match_three_prime = NULL;

  a->pr_pair_weights.primer_quality  = 1;
  a->pr_pair_weights.io_quality      = 0;
  a->pr_pair_weights.diff_tm         = 0;
  a->pr_pair_weights.compl_any       = 0;
  a->pr_pair_weights.compl_end       = 0;
  a->pr_pair_weights.compl_any_th    = 0;
  a->pr_pair_weights.compl_end_th    = 0;
  a->pr_pair_weights.temp_cutoff     = 5;
  a->pr_pair_weights.repeat_sim      = 0;

  a->pr_pair_weights.product_tm_lt   = 0;
  a->pr_pair_weights.product_tm_gt   = 0;
  a->pr_pair_weights.product_size_lt = 0;
  a->pr_pair_weights.product_size_gt = 0;

  a->lib_ambiguity_codes_consensus   = 0;
  /*  1 is _NOT_ what one normally wants, since many libraries
      contain strings of N, which then match every oligo (very bad).
  */

  a->min_left_three_prime_distance     = 3;
  a->min_internal_three_prime_distance = -1;
  a->min_right_three_prime_distance    = 3;

  a->sequencing.lead                 = 50;
  a->sequencing.spacing              = 500;
  a->sequencing.interval             = 250;
  a->sequencing.accuracy             = 20;
  
  a->p_args.min_5_prime_overlap_of_junction = 7;
  a->p_args.min_3_prime_overlap_of_junction = 4;
  a->o_args.min_5_prime_overlap_of_junction = 3;
  a->o_args.min_3_prime_overlap_of_junction = 3;

  a->mask_template                   = 0;
  a->masking_parameters_changed      = 0;
  a->mp.mdir                         = both_separately;
  a->mp.failure_rate                 = 0.1;
  a->mp.nucl_masked_in_5p_direction  = 1;
  a->mp.nucl_masked_in_3p_direction  = 0;
  a->mp.print_sequence               = 0;
  a->mp.do_soft_masking              = 1;
  a->mp.nlists                       = DEFAULT_NLISTS;
  /* Called outside of the setjmp() in choose_primers(), so no
     pr_safe_malloc(). The callers check for NULL. */
  a->mp.list_prefix                  = (char *) malloc (strlen (DEFAULT_LIST_FILE_PREFIX) + 1);
  if (NULL != a->mp.list_prefix) {
    strcpy (a->mp.list_prefix, DEFAULT_LIST_FILE_PREFIX);
  }
  a->mp.fp                           = NULL;
  a->mp.formula_intercept            = DEFAULT_INTERCEPT;  
}

/* Add a pair of integers to an  array of intervals */
int
p3_add_to_interval_array(interval_array_t2 *interval_arr, int i1, int i2)
{
  int c = interval_arr->count;
  if (c >= PR_MAX_INTERVAL_ARRAY) return 1;
  interval_arr->pairs[c][0] = i1;
  interval_arr->pairs[c][1] = i2;
  interval_arr->count++;
  return  0;
}

/* Add 2 pairs of integers to an array of 2 intervals */
int
p3_add_to_2_interval_array(interval_array_t4 *interval_arr, int i1, int i2, int i3, int i4)
{
  int c = interval_arr->count;
  if (c >= PR_MAX_INTERVAL_ARRAY) return 1;
  /* A region is empty if its length is -1. The start may be -1 with
     a negative PRIMER_FIRST_BASE_INDEX. */
  if ((i1 != -1) && (i2 == -1)) {
    return 2;
  }
  if ((i3 != -1) && (i4 == -1)) {
    return 2;
  }
  interval_arr->left_pairs[c][0] = i1;
  interval_arr->left_pairs[c][1] = i2;
  interval_arr->right_pairs[c][0] = i3;
  interval_arr->right_pairs[c][1] = i4;
  if ((i1 == -1) && (i2 == -1))
    interval_arr->any_left = 1;
  if ((i3 == -1) && (i4 == -1))
    interval_arr->any_right = 1;
  if ((i1 == -1) && (i2 == -1) && (i3 == -1) && (i4 == -1))
    interval_arr->any_pair = 1;
  interval_arr->count++;
  return  0;
}

/* ============================================================ */
/* END functions for global settings                            */
/* ============================================================ */

int
  interval_array_t2_count(const interval_array_t2 *array)
{
  return array->count;
}
  
const int *
  interval_array_t2_get_pair(const interval_array_t2 *array, int i)
{
  if (i < 0 || i >= array->count) {
    return NULL;
  }
  return array->pairs[i];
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
  p3retval *state = (p3retval *)malloc(sizeof(*state));
  if (!state)
    return NULL;

  state->fwd.oligo
    = (primer_rec *) malloc(sizeof(*state->fwd.oligo)  * INITIAL_LIST_LEN);

  state->rev.oligo
    = (primer_rec *) malloc(sizeof(*state->rev.oligo)  * INITIAL_LIST_LEN);

  state->intl.oligo
    = (primer_rec *) malloc(sizeof(*state->intl.oligo) * INITIAL_LIST_LEN);

  if (state->fwd.oligo == NULL
      || state->rev.oligo == NULL
      || state->intl.oligo == NULL) {
    free(state->fwd.oligo);
    free(state->rev.oligo);
    free(state->intl.oligo);
    free(state);
    return NULL;
  }

  state->fwd.storage_size  = INITIAL_LIST_LEN;
  state->rev.storage_size  = INITIAL_LIST_LEN;
  state->intl.storage_size = INITIAL_LIST_LEN;

  state->fwd.num_elem  = 0;
  state->rev.num_elem  = 0;
  state->intl.num_elem = 0;

  state->fwd.type  = OT_LEFT;
  state->intl.type = OT_INTL;
  state->rev.type  = OT_RIGHT;

  state->best_pairs.storage_size = 0;
  state->best_pairs.pairs = NULL;
  state->best_pairs.num_pairs = 0;

  init_pr_append_str(&state->glob_err);
  init_pr_append_str(&state->per_sequence_err);
  init_pr_append_str(&state->warnings);

  memset(&state->fwd.expl,  0, sizeof(state->fwd.expl));
  memset(&state->rev.expl,  0, sizeof(state->rev.expl));
  memset(&state->intl.expl, 0, sizeof(state->intl.expl));

  memset(&state->best_pairs.expl, 0, sizeof(state->best_pairs.expl));

  /* No stop codon; after an error choose_primers() does not set them */
  state->stop_codon_pos = -1;
  state->upstream_stop_codon = -1;

  state->output_type = primer_pairs;
  state->program_error = 0;
  state->tag_error = 0;

  memset(&state->checked_oligo, 0, sizeof(state->checked_oligo));
  memset(&state->best_checked_oligo, 0, sizeof(state->best_checked_oligo));

  return state;
}
/* ============================================================ */
/* BEGIN functions for dpal_arg_holder                          */
/* ============================================================ */

/* The holder and what it points to, in one block: if memory runs out,
   nothing is left over */
typedef struct dpal_arg_block {
  dpal_arg_holder holder;
  dpal_args args[5];
} dpal_arg_block;

/* Create the dpal arg holder */
static dpal_arg_holder *
create_dpal_arg_holder () 
{
  dpal_arg_block *block
    = (dpal_arg_block *) pr_safe_malloc(sizeof(dpal_arg_block));
  dpal_arg_holder *h = &block->holder;

  /* Library sequences and the template (upcased_seq) keep their
     ambiguity codes.  Without PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS
     such a code is an unknown base, so score it like N; set_dpal_args()
     alone leaves INT_MIN there, which no alignment can pass. */
  h->local = &block->args[0];
  set_dpal_args(h->local);
  dpal_set_ambiguity_codes_like_n(h->local);
  h->local->flag = DPAL_LOCAL;

  h->end = &block->args[1];
  set_dpal_args(h->end);
  dpal_set_ambiguity_codes_like_n(h->end);
  h->end->flag = DPAL_GLOBAL_END;

  h->local_end = &block->args[2];
  set_dpal_args(h->local_end);
  dpal_set_ambiguity_codes_like_n(h->local_end);
  h->local_end->flag = DPAL_LOCAL_END;

  h->local_ambig = &block->args[3];
  *h->local_ambig = *h->local;
  PROGRAM_CHECK(dpal_set_ambiguity_code_matrix(h->local_ambig));

  h->local_end_ambig = &block->args[4];
  *h->local_end_ambig = *h->local_end;
  PROGRAM_CHECK(dpal_set_ambiguity_code_matrix(h->local_end_ambig));

  return h;
}

/* Free the dpal arg holder */
static void
destroy_dpal_arg_holder(dpal_arg_holder *h) 
{
  free(h);  /* The holder is at the start of its dpal_arg_block */
}

/* This is a static variable that is initialized once
   in choose_primers().  We make this variable have
   'file' scope, we do not have to remember to free the associated
   storage after each call to choose_primers(). */
static P3_THREAD_LOCAL dpal_arg_holder *dpal_arg_to_use = NULL;

/* ============================================================ */
/* END functions for dpal_arg_holder                            */
/* ============================================================ */

/* ============================================================ */
/* BEGIN functions for thal_arg_holder                           */
/* ============================================================ */
/* One block, as for dpal */
typedef struct thal_arg_block {
  thal_arg_holder holder;
  thal_args args[4];
} thal_arg_block;

/* Create the thal arg holder */
static thal_arg_holder *
create_thal_arg_holder (const args_for_one_oligo_or_primer *po_args)
{
   thal_arg_block *block
     = (thal_arg_block *) pr_safe_malloc(sizeof(thal_arg_block));
   thal_arg_holder *h = &block->holder;
   /* thal() corrects the Tm of the structures for DMSO and formamide
      as oligotm() corrects the Tm of the oligos, which the structure
      values are compared with. */
   
   h->any = &block->args[0];
   set_thal_default_args(h->any);
   h->any->type = thal_any;
   h->any->mv = po_args->salt_conc;
   h->any->dv = po_args->divalent_conc;
   h->any->dntp = po_args->dntp_conc;
   h->any->dna_conc = po_args->dna_conc;
   h->any->dmso_conc = po_args->dmso_conc;
   h->any->dmso_fact = po_args->dmso_fact;
   h->any->formamide_conc = po_args->formamide_conc;
   
   h->end1 = &block->args[1];
   set_thal_default_args(h->end1);
   h->end1->type = thal_end1;
   h->end1->mv = po_args->salt_conc;
   h->end1->dv = po_args->divalent_conc;
   h->end1->dntp = po_args->dntp_conc;
   h->end1->dna_conc = po_args->dna_conc;
   h->end1->dmso_conc = po_args->dmso_conc;
   h->end1->dmso_fact = po_args->dmso_fact;
   h->end1->formamide_conc = po_args->formamide_conc;
   
   h->end2 = &block->args[2];
   set_thal_default_args(h->end2);
   h->end2->type = thal_end2;
   h->end2->mv = po_args->salt_conc;
   h->end2->dv = po_args->divalent_conc;
   h->end2->dntp = po_args->dntp_conc;
   h->end2->dna_conc = po_args->dna_conc;
   h->end2->dmso_conc = po_args->dmso_conc;
   h->end2->dmso_fact = po_args->dmso_fact;
   h->end2->formamide_conc = po_args->formamide_conc;
   
   h->hairpin_th = &block->args[3];
   set_thal_default_args(h->hairpin_th); 
   h->hairpin_th->type = thal_hairpin;
   h->hairpin_th->mv = po_args->salt_conc;
   h->hairpin_th->dv = po_args->divalent_conc;
   h->hairpin_th->dntp = po_args->dntp_conc;
   h->hairpin_th->dna_conc = po_args->dna_conc;
   h->hairpin_th->dimer = 0;
   h->hairpin_th->dmso_conc = po_args->dmso_conc;
   h->hairpin_th->dmso_fact = po_args->dmso_fact;
   h->hairpin_th->formamide_conc = po_args->formamide_conc;
   
   return h;
}

/* Free the thal arg holder */
static void
destroy_thal_arg_holder(thal_arg_holder *h) 
{  
  free(h);  /* The holder is at the start of its thal_arg_block */
}

/* The arguments for thal(): thal_arg_to_use with the concentrations for
   primers, thal_oligo_arg_to_use with those for internal oligos. Most
   functions have a parameter thal_arg_to_use, which hides the variable
   here; for internal oligos the caller passes thal_oligo_arg_to_use. */
static P3_THREAD_LOCAL thal_arg_holder *thal_arg_to_use = NULL;
static P3_THREAD_LOCAL thal_arg_holder *thal_oligo_arg_to_use = NULL;
/* ============================================================ */
/* END functions for thal_arg_holder                            */
/* ============================================================ */

/* Deallocate a primer3 state */
void
destroy_p3retval(p3retval *state)
{
  int i;

  if (!state)
    return;

  free_repeat_sim_score(state);

  /* The structure texts that destroy_secondary_structures() has not
     freed already */
  for (i = 0; i < state->fwd.num_elem; i++) {
    destroy_primer_sec_struct(&state->fwd.oligo[i]);
  }
  for (i = 0; i < state->rev.num_elem; i++) {
    destroy_primer_sec_struct(&state->rev.oligo[i]);
  }
  for (i = 0; i < state->intl.num_elem; i++) {
    destroy_primer_sec_struct(&state->intl.oligo[i]);
  }
  for (i = 0; i < state->best_pairs.num_pairs; i++) {
    destroy_pair_sec_struct(&state->best_pairs.pairs[i]);
  }

  free(state->fwd.oligo);
  free(state->rev.oligo);
  free(state->intl.oligo);
  if (state->best_pairs.storage_size != 0 && state->best_pairs.pairs)
    free(state->best_pairs.pairs);

  destroy_pr_append_str_data(&state->glob_err);
  destroy_pr_append_str_data(&state->per_sequence_err);
  destroy_pr_append_str_data(&state->warnings);

  free(state);
}

void 
destroy_dpal_thal_arg_holder() {
   /* Reset the pointers, so that the next call of choose_primers()
      creates new holders and a second call of this function does
      nothing. */
   if (dpal_arg_to_use) {
     destroy_dpal_arg_holder(dpal_arg_to_use);
     dpal_arg_to_use = NULL;
   }
   if (thal_arg_to_use) {
     destroy_thal_arg_holder(thal_arg_to_use);
     thal_arg_to_use = NULL;
   }
   if (thal_oligo_arg_to_use) {
     destroy_thal_arg_holder(thal_oligo_arg_to_use);
     thal_oligo_arg_to_use = NULL;
   }
}

const oligo_array *
p3_get_rv_fwd(const p3retval *r) {
  return &r->fwd;
}

const oligo_array *
p3_get_rv_intl(const p3retval *r) {
  return &r->intl;
}

const oligo_array *
p3_get_rv_rev(const p3retval *r) {
  return &r->rev;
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
  seq_args *r = (seq_args *) malloc(sizeof(*r));
  if (NULL == r) return NULL; /* Out of memory */
  memset(r, 0, sizeof(*r));
  r->start_codon_pos = PR_DEFAULT_START_CODON_POS;
  r->start_codon_seq[0] = 'A';
  r->start_codon_seq[1] = 'T';
  r->start_codon_seq[2] = 'G';
  r->start_codon_seq[3] = '\0';
  r->incl_l = -1; /* Indicates logical NULL. */
  r->first_base_index = PR_FIRST_BASE_INDEX_NOT_SET;

  r->force_left_start = PR_NULL_FORCE_POSITION; /* Indicates logical NULL. */
  r->force_left_end = PR_NULL_FORCE_POSITION; /* Indicates logical NULL. */
  r->force_right_start = PR_NULL_FORCE_POSITION; /* Indicates logical NULL. */
  r->force_right_end = PR_NULL_FORCE_POSITION; /* Indicates logical NULL. */
  r->primer_overlap_junctions_count = 0;
  r->intl_overlap_junctions_count = 0;

  r->n_quality = 0;
  r->quality = NULL;

  r->overhang_left = NULL;
  r->overhang_right = NULL;
  r->overhang_right_rv = NULL;

  return r;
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

  free(sa->trimmed_masked_seq);
  free(sa->trimmed_masked_seq_r);

  free(sa->upcased_seq);
  free(sa->upcased_seq_r);

  free(sa->left_input);
  free(sa->right_input);
  free(sa->internal_input);

  free(sa->overhang_left);
  free(sa->overhang_right);
  free(sa->overhang_right_rv);

  free(sa);
}

/* ============================================================ */
/* END functions for seq_args                                   */
/* ============================================================ */


/* Frees the memory of choose_pair_or_triple(), see max_j_seen and pairs;
   does nothing if there is none. rev_num_elem is the number of right
   primers. */
static void free_pair_memory(int rev_num_elem)
{
  std::unordered_map<int, primer_pair*> *hmap;
  std::unordered_map<int, primer_pair*>::iterator it;
  primer_pair *pp;
  int i;

  free(max_j_seen);
  max_j_seen = NULL;
  /* NULL if an error ended the record outside of the pair search */
  if (pairs == NULL) {
    return;
  }
  for (i=0; i<rev_num_elem; i++) {
    hmap = pairs[i];
    if (hmap) {
      for (it=hmap->begin(); it!=hmap->end(); it++) {
        pp = it->second;
        if (pp != NULL)
          delete pp;
      }
      delete hmap;
    }
  }
  free(pairs);
  pairs = NULL;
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

  if (pa->dump) {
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
   * (pr_safe_malloc(), pr_append(), align() ...).
   */
  if (setjmp(_jmp_buf) != 0) {
    /* Check if a program check failed. Reset the message first: if
       memory runs out here, the code comes back to setjmp(). */
    if (program_error_msg != NULL) {
      const char *message = program_error_msg;
      program_error_msg = NULL;
      free_pair_memory(retval->rev.num_elem);
      retval->program_error = 1;
      pr_append_new_chunk(&retval->glob_err, "Program error (");
      pr_append(&retval->glob_err, message);
      pr_append(&retval->glob_err, ")");
      return retval;
    }
    /* Check if thal() reported an error, for example because the template is
       too long */
    if (thermodynamic_alignment_length_error == 1) {
      thermodynamic_alignment_length_error = 0;
      /* Set per sequence error */
      pr_append_new_chunk(&retval->per_sequence_err, 
                          thermodynamic_alignment_length_error_msg);
      free(thermodynamic_alignment_length_error_msg);
      thermodynamic_alignment_length_error_msg = NULL;
      /* Other necessary cleanup. */
      free_pair_memory(retval->rev.num_elem);
      return retval;
    }
    /* This was a memory error. */
    free_pair_memory(retval->rev.num_elem);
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

  if (pa->dump) {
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
    retval->upstream_stop_codon = -1;
    retval->stop_codon_pos = -1;
  }

  /* The arguments for dpal() are always the same and are created once. Those
     for thal() hold the concentrations of pa, so they are created for each
     call. */
  if (dpal_arg_to_use == NULL)
    dpal_arg_to_use = create_dpal_arg_holder();
  /* Reset the pointers first: if create_thal_arg_holder() runs out of
     memory, it leaves with longjmp and assigns nothing. */
  if(thal_arg_to_use == NULL) {
    thal_arg_to_use = create_thal_arg_holder(&pa->p_args);
  } else {
    destroy_thal_arg_holder(thal_arg_to_use);
    thal_arg_to_use = NULL;
    thal_arg_to_use = create_thal_arg_holder(&pa->p_args);
  }
  if(thal_oligo_arg_to_use == NULL) {
    thal_oligo_arg_to_use = create_thal_arg_holder(&pa->o_args);
  } else {
    destroy_thal_arg_holder(thal_oligo_arg_to_use);
    thal_oligo_arg_to_use = NULL;
    thal_oligo_arg_to_use = create_thal_arg_holder(&pa->o_args);
  }
  /* 0 if the pair search cannot find a pair, for example without any
     left primer. The oligo lists are finished nevertheless. */
  int pair_possible = 1;
  if (pa->primer_task == pick_primer_list) {
    make_complete_primer_lists(retval, pa, sa,
                               dpal_arg_to_use,thal_arg_to_use,thal_oligo_arg_to_use);
  } else if (pa->primer_task == pick_sequencing_primers) {
    pick_sequencing_primer_list(retval, pa, sa,
                                dpal_arg_to_use,thal_arg_to_use);
  } else if (pa->primer_task == check_primers) {
    add_primers_to_check(retval, pa, sa,
                         dpal_arg_to_use, thal_arg_to_use, thal_oligo_arg_to_use);
  } else { /* The general way to pick primers */
    /* Populate the forward and reverse primer lists */
    if (make_detection_primer_lists(retval, pa, sa,
                                    dpal_arg_to_use,thal_arg_to_use) != 0) {
      pair_possible = 0;
    }
    /* Populate the internal oligo lists. Without a pair they are only
       needed for the list files and the complete statistics. */
    if (pa->pick_internal_oligo
        && (pair_possible || pa->file_flag || pa->explain_flag == 2)) {
      if (make_internal_oligo_list(retval, pa, sa,
                                   dpal_arg_to_use,thal_oligo_arg_to_use) != 0
          && retval->output_type == primer_pairs) {
        /* Without internal oligo there is no pair */
        pair_possible = 0;
      }
    }
  }

  if (pa->pick_right_primer &&
      (pa->primer_task != pick_sequencing_primers))
    sort_primer_array(&retval->rev);

  if (pa->pick_left_primer &&
      (pa->primer_task != pick_sequencing_primers))
    sort_primer_array(&retval->fwd);

  /* If we are returning a list of internal oligos, sort them by their
     'goodness'. We do not care if these are sorted if we end up in
     choose_pair_or_triple(), since this calls
     choose_internal_oligo(), which selects the best internal oligo
     for a given primer pair. */
  if (retval->output_type == primer_list && pa->pick_internal_oligo == 1)
    sort_primer_array(&retval->intl);

  /* Select primer pairs if needed */
  if (retval->output_type == primer_pairs) {
    if (pair_possible) {
      choose_pair_or_triple(retval, pa, sa, dpal_arg_to_use, thal_arg_to_use,
         thal_oligo_arg_to_use, &retval->best_pairs);
    }

    /* PRIMER_EXPLAIN_FLAG=2: also run the postponed checks that the pair
       search did not need, so that the counters are complete */
    if (pa->explain_flag == 2)
      complete_oligo_stats(retval, pa, sa, dpal_arg_to_use,
                           thal_arg_to_use, thal_oligo_arg_to_use);
  }

  /* Calculate secondary structures only for the selected primers */
  if (pa->show_secondary_structure_alignment == 1) {
    recalc_secondary_structures(pa, sa, dpal_arg_to_use, thal_arg_to_use,
                                thal_oligo_arg_to_use, retval);
  }

  if (pa->dump) {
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
   that the pair search did not reach, only to complete the counters in stats
   (PRIMER_EXPLAIN_FLAG=2). Must run after the pair search, because it marks
   oligos as bad. */
static void
complete_oligo_checks(primer_rec *h, oligo_type l, oligo_stats *stats,
                      const p3_global_settings *pa, const seq_args *sa,
                      const dpal_arg_holder *dpal_arg_to_use,
                      const thal_arg_holder *thal_arg_to_use)
{
  char s[THAL_MAX_ALIGN+1], s_rev[THAL_MAX_ALIGN+1];
  const char *oligo, *oligo_rev;  /* 5'->3' oligo and its reverse complement */
  const args_for_one_oligo_or_primer *po_args;
  int overhang_len;

  if (OT_INTL == l) {
    po_args = &pa->o_args;
  } else {
    po_args = &pa->p_args;
  }

  if (p3_ol_has_any_problem(h) || h->must_use) {
    return;
  }

  /* Build the sequences the same way as characterize_pair() does. */
  if (OT_LEFT == l) {
    if (NULL != sa->overhang_left) {
      overhang_len = strlen(sa->overhang_left);
      strcpy(s, sa->overhang_left);
      _pr_shift_substr(sa->trimmed_seq, h->start, h->length, overhang_len, s);
    } else {
      _pr_substr(sa->trimmed_seq, h->start, h->length, s);
    }
    p3_reverse_complement(s, s_rev);
    oligo = s;
    oligo_rev = s_rev;
  } else if (OT_RIGHT == l) {
    _pr_substr(sa->trimmed_seq, h->start - h->length + 1, h->length, s);
    if (NULL != sa->overhang_right) {
      overhang_len = strlen(sa->overhang_right);
      _pr_shift_substr(sa->overhang_right_rv, 0, overhang_len, h->length, s);
    }
    p3_reverse_complement(s, s_rev);
    oligo = s_rev;
    oligo_rev = s;
  } else {
    _pr_substr(sa->trimmed_seq, h->start, h->length, s);
    p3_reverse_complement(s, s_rev);
    /* PRIMER_INTERNAL_REV_COMP_G_RICH prints the reverse complement */
    if (h->rev_comp) {
      oligo = s_rev;
      oligo_rev = s;
    } else {
      oligo = s;
      oligo_rev = s_rev;
    }
  }

  if (pa->thermodynamic_oligo_alignment == 0) {
    if (h->self_any == ALIGN_SCORE_UNDEF)
      oligo_compl(h, po_args, stats, dpal_arg_to_use, oligo, oligo_rev);
  } else {
    if (h->self_any == ALIGN_SCORE_UNDEF)
      oligo_compl_thermod(h, po_args, stats, thal_arg_to_use, oligo, oligo);
    if (!p3_ol_has_any_problem(h) && h->hairpin_th == ALIGN_SCORE_UNDEF)
      oligo_hairpin(h, po_args, stats, thal_arg_to_use, oligo);
  }
}

/* Runs complete_oligo_checks() for all oligos in the three lists */
static void
complete_oligo_stats(p3retval *retval, const p3_global_settings *pa,
                     const seq_args *sa,
                     const dpal_arg_holder *dpal_arg_to_use,
                     const thal_arg_holder *thal_arg_to_use,
                     const thal_arg_holder *thal_oligo_arg_to_use)
{
  int i;

  for (i = 0; i < retval->fwd.num_elem; i++)
    complete_oligo_checks(&retval->fwd.oligo[i], OT_LEFT, &retval->fwd.expl,
                          pa, sa, dpal_arg_to_use, thal_arg_to_use);
  for (i = 0; i < retval->rev.num_elem; i++)
    complete_oligo_checks(&retval->rev.oligo[i], OT_RIGHT, &retval->rev.expl,
                          pa, sa, dpal_arg_to_use, thal_arg_to_use);
  for (i = 0; i < retval->intl.num_elem; i++)
    complete_oligo_checks(&retval->intl.oligo[i], OT_INTL, &retval->intl.expl,
                          pa, sa, dpal_arg_to_use, thal_oligo_arg_to_use);
}
/* ============================================================ */
/* END complete_oligo_stats()                                   */
/* ============================================================ */

/* For choose_pair_or_triple(): return 1 if product_size lies in a product
   size range before range_index, otherwise 0 */
static int
is_in_earlier_range(const p3_global_settings *pa, double product_size,
                    int range_index)
{
  int k;

  for (k = 0; k < range_index; k++) {
    if (product_size >= pa->pr_min[k] && product_size <= pa->pr_max[k]) {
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
   retval->fwd and retval->rev must be sorted by penalty, because the search
   stops at the first primer that is too bad. It runs the postponed checks,
   so it can still reject oligos, and sets overlaps for oligos too close to a
   chosen one. The pairs point into the three oligo lists, so do not sort or
   enlarge these afterwards. The counters are in retval->best_pairs.expl. */
static void
choose_pair_or_triple(p3retval *retval,
                      const p3_global_settings *pa,
                      const seq_args *sa,
                      const dpal_arg_holder *dpal_arg_to_use,
                      const thal_arg_holder *thal_arg_to_use,
                      const thal_arg_holder *thal_oligo_arg_to_use,
                      pair_array_t *best_pairs) {
  int i,j;   /* Loop index. */
  int n_int; /* Index of the internal oligo */
  int more_intl_oligos = 1;
  int valid_intl;
  double intl_bound; /* lower bound of the internal oligo part of the
                        pair penalty, see intl_penalty_lower_bound() */
  int update_stats = 1;  /* Flag to indicate whether pair_stats
                            should be updated. */
  primer_pair ppair;         /* The current pair which is being evaluated. */
  primer_pair the_best_pair; /* The best pair is being "remembered". */
  pair_stats *pair_expl = &retval->best_pairs.expl; /* For statistics */

  int product_size_range_index = 0;
  int trace_me = 0;
  int the_best_i, the_best_j;

  /* The elements of pairs for the current right primer and for the one of the
     best pair */
  std::unordered_map<int, primer_pair*> *hmap, *best_hmap = NULL;

  std::unordered_map<int, primer_pair*>::iterator it;
  primer_pair *pp, *best_pp = NULL;
  int pair_found = 0;

  /* The smallest distance between the 3' ends of two left primers and of
     two right primers. It is off (-1) on a side whose 3' end the user has
     fixed: every pair has this end, so a distance would allow only one
     pair. */
  int min_left_distance = pa->min_left_three_prime_distance;
  int min_right_distance = pa->min_right_three_prime_distance;
  if (sa->left_input != NULL
      || sa->force_left_end != PR_NULL_FORCE_POSITION) {
    min_left_distance = -1;
  }
  if (sa->right_input != NULL
      || sa->force_right_end != PR_NULL_FORCE_POSITION) {
    min_right_distance = -1;
  }

  /* One element more than needed: with an empty list of right primers
     the size would be 0, and calloc() and malloc() may return NULL for
     size 0, which would be taken for out of memory. */
  pairs =
    (std::unordered_map<int, primer_pair*>**) 
    calloc (retval->rev.num_elem + 1,
            sizeof(std::unordered_map<int, primer_pair*>*));
  if (!pairs) longjmp(_jmp_buf, 1);
  
  memset(&the_best_pair, 0, sizeof(the_best_pair));
  /* One element more, as for pairs */
  max_j_seen = (int *) malloc(sizeof(int) * (retval->rev.num_elem + 1));
  if (!max_j_seen) longjmp(_jmp_buf, 1);
  for (i = 0; i < retval->rev.num_elem; i++) max_j_seen[i] = -1;

  /* Without left or right primers there is no pair. The loop below
     reads fwd.oligo[0], which is not initialized if the list of left
     primers is empty (check_primers with a rejected left primer). */
  if (retval->fwd.num_elem == 0 || retval->rev.num_elem == 0) {
    free_pair_memory(retval->rev.num_elem);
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

    memset(&the_best_pair, 0, sizeof(the_best_pair));

    /* the_best_i < 0: no pair found yet in this pass */
    the_best_i = -1;
    the_best_j = -1;
    /* To start put penalty to the maximum */
    the_best_pair.pair_quality = DBL_MAX;

    intl_bound = intl_penalty_lower_bound(retval, pa);

    /* Iterate over the reverse primers. */
    for (i = 0; i < retval->rev.num_elem; i++) {

      hmap = pairs[i];  
      /* Pairs[i] is NULL if there has never been an assignment to
         pairs[i] because pairs was allocated by calloc, which
         sets the allocated memory to 0. */

      /* Only use a primer that *might be* legal or that the caller
         has provided and specified as "must use".  Primers are *NOT*
         FULLY ASSESSED until the call to characterize_pair(), in
         order to avoid expensive computations (mostly alignments)
         unless necessary. */
      if (!OK_OR_MUST_USE(&retval->rev.oligo[i])) {
        /* Can free the memory used by the hmap associated to this
           reverse primer */
        if (hmap) {
          for (it=hmap->begin(); it!=hmap->end(); it++) {
            /* it->second is the second element (i.e. the 'value', as
               opposed to the 'key'). */
            pp = it->second;
            delete pp;
          }
          if (hmap == best_hmap) best_hmap = NULL;
          delete hmap;
          hmap = NULL;
          pairs[i] = NULL;
        }
        continue;
      }

      /* The lists are sorted and no term of obj_fn() is negative, so the part
         of the two primers is a lower bound of the pair penalty. If it is
         worse than the best pair of this pass, so are all pairs with this
         and the following right primers. */
      if (pa->pr_pair_weights.primer_quality *
           (retval->rev.oligo[i].quality + retval->fwd.oligo[0].quality)
              > the_best_pair.pair_quality + PAIR_QUALITY_EPSILON) {
        break;
      }
      /* The same with the smallest possible internal oligo part, in
         the order in which obj_fn() adds it. Within
         PAIR_QUALITY_EPSILON the position decides, so the pair might
         still win there. */
      if (intl_bound > 0.0
          && pa->pr_pair_weights.primer_quality *
             (retval->rev.oligo[i].quality + retval->fwd.oligo[0].quality)
             + intl_bound
             > the_best_pair.pair_quality + PAIR_QUALITY_EPSILON) {
        break;
      }

      if (!more_intl_oligos) {
        break;
      }

      if (retval->rev.oligo[i].overlaps) {
        /* Count a right primer only once in each product size range, not
           in every pass: after that all its pairs count as seen. */
        if (max_j_seen[i] < retval->fwd.num_elem) {
          if (trace_me)
            fprintf(stderr,
                    "i=%d, j=%d, overlaps_oligo_in_better_pair++\n",
                    i, j);
          pair_expl->overlaps_oligo_in_better_pair++;
          max_j_seen[i] = retval->fwd.num_elem;
        }
        /* Can free the memory used by the hmap associated to this reverse primer */
        if (hmap) {
          for (it=hmap->begin(); it!=hmap->end(); it++) {
            /* it->second is the second element (i.e. the 'value', as
               opposed to the 'key'). */
            pp = it->second;
            delete pp;
          }
          if (hmap == best_hmap) best_hmap = NULL;
          delete hmap;
          hmap = NULL;
          pairs[i] = NULL;
        }
        continue;
      }

      /* Loop over forward primers */
      for (j=0; j<retval->fwd.num_elem; j++) {

        /* We check the reverse oligo again, because we may
           have determined that it is "not ok", even though
           (as a far as we knew), it was ok above. */
        if (!OK_OR_MUST_USE(&retval->rev.oligo[i])) {
          /* Can free the memory used by the hmap associated to this reverse primer */
          if (hmap) {
            for (it=hmap->begin(); it!=hmap->end(); it++) {
              /* it->second is the second element (i.e. the 'value', as
                 opposed to the 'key'). */
              pp = it->second;
              delete pp;
            }
            if (hmap == best_hmap) best_hmap = NULL;
            delete hmap;
            hmap = NULL;
            pairs[i] = NULL;
          }
          break;
        }

        /* Only use a primer that is legal, or that the caller
           has provided and specified as "must use". */
        if (!OK_OR_MUST_USE(&retval->fwd.oligo[j])) continue;

        /* The same bound for this left primer and the following ones */
        if (pa->pr_pair_weights.primer_quality *
            (retval->fwd.oligo[j].quality + retval->rev.oligo[i].quality) 
            > the_best_pair.pair_quality + PAIR_QUALITY_EPSILON) {
          break;
        }
        if (intl_bound > 0.0
            && pa->pr_pair_weights.primer_quality *
               (retval->fwd.oligo[j].quality + retval->rev.oligo[i].quality)
               + intl_bound
               > the_best_pair.pair_quality + PAIR_QUALITY_EPSILON) {
          break;
        }

        if (!more_intl_oligos) {
          break;
        }

        /* Need to have this here because if we break just above, then,
           at a later iteration, we may need to examine the oligo
           pair with reverse oligo at i and forward oligo at j. */
        update_stats = 0;
        if (j > max_j_seen[i]) {
          if (trace_me)
            fprintf(stderr, 
                    "updates ON: i=%d, j=%d, max_j_seen[%d]=%d\n", 
                    i, j, i, max_j_seen[i]);
          max_j_seen[i] = j;
          if (trace_me)
            fprintf(stderr, "max_j_seen[%d] --> %d\n", i, max_j_seen[i]);
          if (trace_me) fprintf(stderr, "updates on\n");
          update_stats = 1;
        }

        if (retval->fwd.oligo[j].overlaps) {
          /* The stats will not keep track of the pair correctly
             after the first pass, because an oligo might
             have been legal on one pass but become illegal on
             a subsequent pass. */
          if (update_stats) {
            if (trace_me)
              fprintf(stderr,
                      "i=%d, j=%d, overlaps_oligo_in_better_pair++\n",
                      i, j);
            pair_expl->overlaps_oligo_in_better_pair++;
          }
          continue;
        }

        /* 1 if the pair is kept although it breaks a limit for pairs: the
           user wants both primers (PRIMER_PICK_ANYWAY=1), or the task is
           check_primers. check_pair_position_and_tm() tests the same; keep
           both in step. */
        int must_use = 0;
        if ((pa->primer_task == check_primers) || 
            ((retval->fwd.oligo[j].must_use != 0) &&
             (retval->rev.oligo[i].must_use != 0))) {
          must_use = 1;
        }
        
        /* Determine if overlap with an overlap point is required, and
           if so, whether one of the primers in the pairs overlaps
           that point. */
        if ((sa->primer_overlap_junctions_count > 0)
            && !(retval->rev.oligo[i].overlaps_overlap_position
                 || retval->fwd.oligo[j].overlaps_overlap_position)
            ) {
          if (update_stats) {
            /* check_pair_position_and_tm() counts a pair that must be used */
            if (!must_use) {
              pair_expl->considered++;
            }
            pair_expl->does_not_overlap_a_required_point++;
          }
          if (!must_use) continue;
        }

        /* Check product size now */
        double product_size 
          = retval->rev.oligo[i].start - retval->fwd.oligo[j].start+1;

        if (product_size < pa->pr_min[product_size_range_index] ||
            product_size > pa->pr_max[product_size_range_index]) {
          if (update_stats) {
            /* As above */
            if (!must_use)
              pair_expl->considered++;
            pair_expl->product++; 
          }
          if (!must_use) continue;
        }

        /* Check if pair was already computed */
        pair_found = 0;
        if (hmap) {
          it = hmap->find(j);
          if (it != hmap->end()) {
            pair_found = 1;

            /* it->second is the second element (i.e. the 'value', as
               opposed to the 'key'). */
            pp = it->second; 
            if (pp && pa->pick_internal_oligo
                && (NULL == pp->intl || pp->intl->overlaps)) {
              /* The stored internal oligo was used by a selected triple:
                 choose another one. The other values of the pair do not
                 depend on it. */
              if (choose_internal_oligo(retval, pp->left, pp->right,
                                        &n_int, &more_intl_oligos, sa, pa,
                                        dpal_arg_to_use, thal_oligo_arg_to_use)!=0) {
                if (update_stats) {
                  pair_expl->considered++;
                  pair_expl->internal++;
                }
                delete pp;
                it->second = NULL;
                pp = NULL;
              } else {
                pp->intl = &retval->intl.oligo[n_int];
                pp->pair_quality = obj_fn(pa, pp);
              }
            }
            if (pp) { 
              /* The pair was computed, it isn't illegal and it wasn't
                 selected yet */
              if (update_stats) {
                pair_expl->considered++;
                if (trace_me)
                  fprintf(stderr, "ok++\n");
                pair_expl->ok++;
              }
              /* Check if this is a better pair */
              if (the_best_i < 0
                  || compare_primer_pair(pp, &the_best_pair) < 0) {
                the_best_pair = *pp;
                the_best_i = i;
                the_best_j = j;
                best_hmap = hmap;
                best_pp = pp;
              }
              
              /* There cannot be a better pair */
              if (the_best_pair.pair_quality == 0) {
                break;
              } 
            } /* else - pp is NULL - it has no internal oligo left or
                 is already selected */
          }
        } else {
          /* Create this hashmap */
          hmap = new std::unordered_map<int, primer_pair*>;
          pairs[i] = hmap;
        }

        if (!pair_found) {
          /* Rejected pairs are not stored, because there can be millions
             of them. A pair without an entry was rejected if it was
             examined before: in this range (update_stats is 0) or in an
             earlier one, which is left only after all its pairs were
             examined. The first range also examines all pairs that must
             be used, whatever their size. */
          if (!update_stats
              || (must_use && product_size_range_index > 0)
              || is_in_earlier_range(pa, product_size,
                                     product_size_range_index)) {
            continue;
          }
          int pick_intl = pa->pick_right_primer && pa->pick_left_primer
            && pa->pick_internal_oligo;
          /* The order saves time: first the checks that cost almost
             nothing, then the internal oligo, for which the whole list
             is searched, and last the expensive alignments. Pairs given
             by the user get the internal oligo last, so that they are
             assessed completely. The first call initializes ppair. */
          int intl_first = pick_intl && !must_use;
          int tmp =
            check_pair_position_and_tm(retval, pa, sa, j, i, &ppair,
                                       update_stats);
          if (tmp == PAIR_OK && intl_first) {
            if (choose_internal_oligo(retval, ppair.left, ppair.right,
                                      &n_int, &more_intl_oligos, sa, pa,
                                      dpal_arg_to_use, thal_oligo_arg_to_use)!=0) {
              if (update_stats) {
                pair_expl->internal++;
              }
              continue;
            }
          }
          if (tmp == PAIR_OK) {
            tmp =
              characterize_pair(retval, pa, sa, j, i,
                                product_size_range_index,
                                &ppair, dpal_arg_to_use,
                                thal_arg_to_use,
                                update_stats);
          }
          if (tmp == PAIR_OK) {

            /* Choose internal oligo if needed */
            if (pick_intl && !intl_first) {
              if (choose_internal_oligo(retval, ppair.left, ppair.right,
                                        &n_int, &more_intl_oligos, sa, pa,
                                        dpal_arg_to_use, thal_oligo_arg_to_use)!=0) {

                /* We were UNable to choose an internal oligo. */
                if (update_stats) { 
                  pair_expl->internal++;
                }
                continue;
              }
            }
            if (pick_intl) {
              /* We DID choose an internal oligo, and we
                 set ppair.intl to point to it. */
              ppair.intl = &retval->intl.oligo[n_int];
            }

            if (update_stats) { 
              if (trace_me)
                fprintf(stderr, "ok++\n");
              pair_expl->ok++;
            }

            /* Calculate the pair penalty */
            ppair.pair_quality = obj_fn(pa, &ppair);
 
            /* Save the pair. The entry in the hash map comes first: if
               there is no memory for it, no pair is lost. */
            (*hmap)[j] = NULL;
            pp = new primer_pair;
            *pp = ppair;
            (*hmap)[j] = pp;
              
            /* The current pair (ppair) is the new best pair if it is
               better than the best pair so far. */
            if (the_best_i < 0
                || compare_primer_pair(&ppair, &the_best_pair) < 0) {
              the_best_pair = ppair;
              the_best_i = i;
              the_best_j = j;
              best_hmap = hmap;
              best_pp = pp;
            }

            /* There cannot be a better pair */
            if (the_best_pair.pair_quality == 0) {
              break;
            }
          }
        }
      }  /* for (j=0; j<retval->fwd.num_elem; j++) -- inner loop */

      /* Check if there cannot be a better pair than best found */
      if (the_best_pair.pair_quality == 0) {
        break;
      }

    } /* for (i = 0; i < retval->rev.num_elem; i++) --- outer loop */

    if (!more_intl_oligos) {
      /* No internal oligo can be used any more. No pair gets lost: if this
         pass had found one, its internal oligo would still be usable. */
      break;
    }

    if (the_best_i < 0) {
      /* No pair was found. Try another product-size-range,
       if one exists. */

      product_size_range_index++;
      /* Re-set the high-water marks for the indices
         for reverse and forward primers:  */
      for (i = 0; i < retval->rev.num_elem; i++) max_j_seen[i] = -1;

      if (!(product_size_range_index < pa->num_intervals)) {
        /* We ran out of product-size-ranges. Exit the while loop. */
        break;
      }

    } else {
      /* Store the best pair for output */

      if (trace_me)
        fprintf(stderr, "ADD pair i=%d, j=%d\n", the_best_i, the_best_j);

      if (!pa->pick_internal_oligo || !(sa->intl_overlap_junctions_count > 0)) {
        add_pair(&the_best_pair, best_pairs);
      } else {
        valid_intl = 1;
        for (j = 0; j < best_pairs->num_pairs; j++) {
          if (intl_oligo_in_pair_overlaps_used_oligo(best_pairs->pairs[j].intl,
                                                     &the_best_pair,
                                                     pa->min_internal_three_prime_distance)) {
            valid_intl = 0;
          }
        }
        if (valid_intl) {
          add_pair(&the_best_pair, best_pairs);
        } else {
          /* The stored internal oligo is used by a selected triple;
             the next pass chooses another one for this pair */
          best_pp->intl = NULL;
          continue;
        }
      }

      /* Mark the pair as already selected */
      delete best_pp;
      (*best_hmap)[the_best_j] = NULL;

      /* Update the overlaps flags */
      for (i = 0; i < retval->rev.num_elem; i++) {
        if (right_oligo_in_pair_overlaps_used_oligo(&retval->rev.oligo[i],
                                                    &the_best_pair,
                                                    min_right_distance)) {
          retval->rev.oligo[i].overlaps = 1;
        }
      }
      for (j = 0; j < retval->fwd.num_elem; j++) {
        if (left_oligo_in_pair_overlaps_used_oligo(&retval->fwd.oligo[j],
                                                   &the_best_pair,
                                                   min_left_distance)) {
          retval->fwd.oligo[j].overlaps = 1;
        }
      }
      /* Only exclude oligos if an overlap position is given */
      if ((pa->pick_internal_oligo) && (sa->intl_overlap_junctions_count > 0)) {
        for (j = 0; j < retval->intl.num_elem; j++) {
          if (intl_oligo_in_pair_overlaps_used_oligo(&retval->intl.oligo[j],
                                                     &the_best_pair,
                                                     pa->min_internal_three_prime_distance)) {
            retval->intl.oligo[j].overlaps = 1;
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
  free_pair_memory(retval->rev.num_elem);
}
/* ============================================================ */
/* END choose_pair_or_triple                                    */
/* ============================================================ */

/* Lower bound of the internal oligo part of the pair penalty
   (PRIMER_PAIR_WT_IO_PENALTY times the penalty of the internal
   oligo): the smallest penalty of an internal oligo that
   choose_internal_oligo() can still use. Internal oligos only become
   worse or unusable during the pair search, so the value stays a
   lower bound until it is computed again. */
static double
intl_penalty_lower_bound(const p3retval *retval,
                         const p3_global_settings *pa)
{
  const primer_rec *h;
  double min = DBL_MAX;
  int k;

  if (!(pa->pick_left_primer && pa->pick_right_primer
        && pa->pick_internal_oligo)
      || pa->pr_pair_weights.io_quality <= 0.0) {
    return 0.0;
  }
  for (k = 0; k < retval->intl.num_elem; k++) {
    h = &retval->intl.oligo[k];
    if (h->overlaps) {
      continue;
    }
    if (OK_OR_MUST_USE(h) && h->quality < min) {
      min = h->quality;
    }
  }
  if (min == DBL_MAX) {
    return 0.0;
  }
  return pa->pr_pair_weights.io_quality * min;
}

/* ============================================================ */
/* BEGIN choose_internal_oligo */
/* ============================================================ */

/* Finds the internal oligo with the smallest penalty that lies completely
   between the primers left and right. Returns 0 and its index in
   retval->intl in *nm, or 1 if there is none. *more_intl_oligos becomes 0 if
   no oligo of the list can be used any more, whatever the pair. Runs the
   postponed checks of the oligos it looks at, so it can still reject some. */
static int
choose_internal_oligo(p3retval *retval,
                      const primer_rec *left,
                      const primer_rec *right,
                      int *nm,
                      int *more_intl_oligos,
                      const seq_args *sa,
                      const p3_global_settings *pa,
                      const dpal_arg_holder *dpal_arg_to_use,
                      const thal_arg_holder *thal_arg_to_use
                      )
{
  int i,k;
  double min;
  char oligo_seq[MAX_PRIMER_LENGTH+1], revc_oligo_seq[MAX_PRIMER_LENGTH+1];
  const char *p_seq, *p_revc;
  primer_rec *h;
  min = DBL_MAX;  /* a large penalty must not hide every oligo */
  i = -1;
  *more_intl_oligos = 0;

  for (k=0; k < retval->intl.num_elem; k++) {
    h = &retval->intl.oligo[k];  /* h is the record for the oligo currently
                                    under consideration */
    /* Only oligos that may still be usable count. Oligos that have
       not been fully checked yet are OK until a check fails, so the
       search does not stop too early. Oligos too close to one of a
       selected triple are not usable, given ones (must_use) included:
       choose_pair_or_triple() would reject the triple without end. */
    if (h->overlaps) {
      continue;
    }
    if (OK_OR_MUST_USE(h)) {
      *more_intl_oligos = 1;
    }

    if ((h->start > (left->start + (left->length-1)))
        && ((h->start + (h->length-1))
            < (right->start-right->length+1))
        && (h->quality < min)
        && (OK_OR_MUST_USE(h))) {

      /* p_seq is the printed oligo, p_revc its reverse complement;
         PRIMER_INTERNAL_REV_COMP_G_RICH may print the reverse
         complement of the template. */
      _pr_substr(sa->trimmed_seq, h->start, h->length, oligo_seq);
      p3_reverse_complement(oligo_seq, revc_oligo_seq);
      if (h->rev_comp) {
        p_seq = revc_oligo_seq;
        p_revc = oligo_seq;
      } else {
        p_seq = oligo_seq;
        p_revc = revc_oligo_seq;
      }

      if (h->self_any == ALIGN_SCORE_UNDEF && pa->thermodynamic_oligo_alignment==0) {
        oligo_compl(h, &pa->o_args, &retval->intl.expl,
                    dpal_arg_to_use, p_seq, p_revc);
        if (!OK_OR_MUST_USE(h)) continue;
      }
       
      if (h->self_any == ALIGN_SCORE_UNDEF && pa->thermodynamic_oligo_alignment==1) {
        oligo_compl_thermod(h, &pa->o_args, &retval->intl.expl,
                            thal_arg_to_use, p_seq, p_seq);
        if (!OK_OR_MUST_USE(h)) continue;
      }
      if(h->hairpin_th == ALIGN_SCORE_UNDEF && pa->thermodynamic_oligo_alignment==1) {
        oligo_hairpin(h, &pa->o_args,
                      &retval->intl.expl, thal_arg_to_use,
                      p_seq);
        if (!OK_OR_MUST_USE(h)) continue;
      }
       
      if (h->repeat_sim.score == NULL) {
        oligo_repeat_library_mispriming(h, pa, sa, OT_INTL, &retval->intl.expl,
                                        dpal_arg_to_use, &retval->glob_err);
        if (!OK_OR_MUST_USE(h)) continue;
      }

      min = h->quality;
      i=k;

    } /* if ((h->start.... */

  }  /* for (k=0;..... */

  *nm = i;
  if(*nm < 0) return 1;
  return 0;
}
/* ============================================================ */
/* END choose_internal_oligo */
/* ============================================================ */



/* 
   Translate the values in the stats struct into a warning string.
   Call this function only if the 'stat's contains the _errors_
   associated with a given primer i.e. that primer was supplied by the
   caller and pick_anyway is set.
*/
int
add_must_use_warnings(pr_append_str *warning,
                      const char* text,
                      const oligo_stats *stats)
{
  /* Called from main(), outside of the setjmp() in choose_primers(),
     so only the _external append functions are used here. */
  const char *sep = "/";
  const struct { int flag; const char *reason; } reasons[] = {
    { stats->size_min, "Too short" },
    { stats->size_max, "Too long" },
    { stats->ns, "Too many Ns" },
    { stats->target, "Overlaps Target" },
    { stats->excluded, "Overlaps Excluded Region" },
    { stats->gc, "Unacceptable GC content" },
    { stats->gc_clamp, "No GC clamp" },
    { stats->gc_end_high, "Too many GCs at 3' end" },
    { stats->temp_min, "Tm too low" },
    { stats->temp_max, "Tm too high" },
    { stats->bound_min, "Fraction bound too low" },
    { stats->bound_max, "Fraction bound too high" },
    { stats->compl_any, "High self complementarity" },
    { stats->compl_end, "High end self complementarity" },
    { stats->hairpin_th, "High hairpin stability (thermod. approach)" },
    { stats->repeat_score, "High similarity to mispriming or mishyb library" },
    { stats->poly_x, "Long poly-X" },
    { stats->seq_quality, "Low sequence quality" },
    { stats->stability, "High 3' stability" },
    { stats->template_mispriming, "High template mispriming score" },
    { stats->no_orf, "Would not amplify any ORF" },
    { stats->not_in_any_left_ok_region, "Not in any ok left region" },
    { stats->not_in_any_right_ok_region, "Not in any ok right region" },
    { stats->does_not_overlap_a_required_point,
      "Does not overlap a required point" },
    /* edited by T. Koressaar for lowercase masking: */
    { stats->gmasked, "Masked with lowercase letter" },
    { stats->must_match_fail, "Failed must_match requirements" }
  };
  pr_append_str s;
  size_t i;
  int err = 0;

  init_pr_append_str(&s);

  for (i = 0; i < sizeof(reasons) / sizeof(reasons[0]); i++) {
    if (reasons[i].flag) {
      if (pr_append_w_sep_external(&s, sep, reasons[i].reason)) {
        free(s.data);
        return 1;
      }
    }
  }

  if (s.data) {
    err = pr_append_new_chunk_external(warning, text)
      || pr_append_external(warning, " is unacceptable: ")
      || pr_append_external(warning, s.data);
    free(s.data);
  }
  return err;
}

/* The next three functions return 1 if an oligo is too close to the one of
   the same kind in best_pair, so that only one of them can be returned,
   otherwise 0:
     min_dist == -1: never too close
     min_dist ==  0: too close if both have the same start and length
     min_dist  >  0: too close if their 3' ends are less than min_dist apart
   For an internal oligo the rightmost base counts as the 3' end, also if it
   is printed as its reverse complement. */
static int
right_oligo_in_pair_overlaps_used_oligo(const primer_rec *right,
                                        const primer_pair *best_pair,
                                        int min_dist)
{
  int best_pos, pair_pos;

  if (min_dist == -1)
    return 0;

  best_pos = best_pair->right->start - best_pair->right->length + 1;

  pair_pos = right->start - right->length + 1;

  if ((abs(best_pos - pair_pos) < min_dist)
      && (min_dist != 0)) { return 1; }
  
  if ((best_pair->right->length == right->length)
      && (best_pair->right->start == right->start)
      && (min_dist == 0)) {
    return 1;
  }

  return 0;
}

static int
left_oligo_in_pair_overlaps_used_oligo(const primer_rec *left,
                                       const primer_pair *best_pair,
                                       int min_dist)
{
  int best_pos, pair_pos;

  if (min_dist == -1)
    return 0;

  best_pos =  best_pair->left->start + best_pair->left->length - 1;

  pair_pos = left->start + left->length -  1;

  if ((abs(best_pos - pair_pos) < min_dist)
      && (min_dist != 0)) { return 1; }
  
  if ((best_pair->left->length == left->length)
      && (best_pair->left->start == left->start)
      && (min_dist == 0)) {
    return 1;
  }

  return 0;
}

static int
intl_oligo_in_pair_overlaps_used_oligo(const primer_rec *left,
                                       const primer_pair *best_pair,
                                       int min_dist)
{
  int best_pos, pair_pos;

  if (min_dist == -1)
    return 0;

  best_pos =  best_pair->intl->start + best_pair->intl->length - 1;

  pair_pos = left->start + left->length -  1;

  if ((abs(best_pos - pair_pos) < min_dist)
      && (min_dist != 0)) { return 1; }

  if ((best_pair->intl->length == left->length)
      && (best_pair->intl->start == left->start)
      && (min_dist == 0)) {
    return 1;
  }

  return 0;
}

/* Add 'pair' to 'retpair'; always appends. */
static void
add_pair(const primer_pair *pair,
         pair_array_t *retpair)
{
  /* If array is not initialised, start with room for INITIAL_NUM_RETURN
     pairs */
  if (0 == retpair->storage_size) {
    retpair->storage_size = INITIAL_NUM_RETURN;
    retpair->pairs
      = (primer_pair *)
      pr_safe_malloc(retpair->storage_size * sizeof(*retpair->pairs));
  } else {
    if (retpair->storage_size == retpair->num_pairs) {
      /* We need more space, so realloc double the space*/
      retpair->storage_size *= 2;
      retpair->pairs
        = (primer_pair *)
        pr_safe_realloc(retpair->pairs,
                        retpair->storage_size * sizeof(*retpair->pairs));
    }
  }
  /* Copy the pair into the storage place */
  retpair->pairs[retpair->num_pairs] = *pair;
  retpair->num_pairs++;
}

/*
 * Make lists of acceptable left and right primers.  After return, the
 * lists are stored in retval->fwd.oligo and retval->rev.oligo and the
 * corresponding list sizes are stored in retval->fwd.num_elem and
 * retval->rev.num_elem.  If primer pairs are picked, return 1 if one
 * of lists is empty or if leftmost left primer and rightmost right
 * primer do not provide sufficient product size.
 */
static int
make_detection_primer_lists(p3retval *retval,
                            const p3_global_settings *pa,
                            const seq_args *sa,
                            const dpal_arg_holder *dpal_arg_to_use,
                            const thal_arg_holder *thal_arg_to_use)
{
  int left, right;
  int length, start;
  int i,n,/*k,*/ pr_min;
  int tar_l, tar_r, f_b, r_b;
  pair_stats *pair_expl = &retval->best_pairs.expl; /* To store the statistics for pairs */

  /* Var to save the very left and very right primer */
  left = right = 0;

  /* Set pr_min to the very smallest
     allowable product size. */
  pr_min = INT_MAX;
  for (i=0; i < pa->num_intervals; i++)
    if(pa->pr_min[i] < pr_min)
      pr_min = pa->pr_min[i];

  /* Get the length of the sequence */
  n = strlen(sa->trimmed_seq);

  tar_r = 0; /* Rightmost target start */
  tar_l = n; /* Leftmost target end */

  /* Iterate over target array */
  for (i=0; i < sa->tar2.count; i++) {

    /* Select the rightmost target start */
    if (sa->tar2.pairs[i][0] > tar_r)
      tar_r = sa->tar2.pairs[i][0];

    /* Select the leftmost target end */
    if (sa->tar2.pairs[i][0] + sa->tar2.pairs[i][1] - 1 < tar_l)
      tar_l = sa->tar2.pairs[i][0] + sa->tar2.pairs[i][1] - 1;
  }

  /* Without a target, or if primers may overlap it, the target does not
     limit the primers. A target can start at 0, so test the count. */
  if (sa->tar2.count == 0 || !_PR_DEFAULT_POSITION_PENALTIES(pa)) {
    tar_r = n;
    tar_l = -1;
  }

  /* Where the 3' ends can lie: f_b is the rightmost place for a left primer,
     r_b the leftmost place for a right primer. The smallest product must fit
     in, and a pair must include at least one target: the left primer ends
     before the rightmost target start (tar_r), the right primer after the
     leftmost target end (tar_l). pick_primer_range() does not check f_b
     again; it lies in the sequence, because _pr_data_control() rejects a
     PRIMER_MAX_SIZE above the smallest product size. */
  if (retval->output_type == primer_list && pa->pick_left_primer == 1)
    f_b = n - 1;
  else if (tar_r - 1 < n - pr_min + pa->p_args.max_size - 1
           && !(pa->pick_anyway && sa->left_input))
    f_b=tar_r - 1;
  else
    f_b = n - pr_min + pa->p_args.max_size-1;

  if (pa->pick_left_primer) {
    /* We will need a left primer. */
    left=n; right=0;
    length = f_b - pa->p_args.min_size + 1;
    start = pa->p_args.min_size - 1;

    /* Use the primer provided */
     if (sa->left_input) {
      add_one_primer(sa->left_input, &left, &retval->fwd,
                     pa, sa, dpal_arg_to_use, thal_arg_to_use, retval);
         
    }
    /* Pick primers at one position */
    else if(sa->force_left_start != PR_NULL_FORCE_POSITION ||
                sa->force_left_end != PR_NULL_FORCE_POSITION) {
      pick_primers_by_position(sa->force_left_start, sa->force_left_end,
                               &left, &retval->fwd, pa, sa,
                               dpal_arg_to_use, thal_arg_to_use, retval);
    }
    /* Or pick all good in the given range */
    else {
       pick_primer_range(start, length, &left, &retval->fwd,
                        pa, sa, dpal_arg_to_use, thal_arg_to_use, retval);
    }

  }  /* if (pa->pick_left_primer) */
   if (retval->output_type == primer_list && pa->pick_right_primer == 1)
    r_b = 0;
  else if (tar_l+1>pr_min - pa->p_args.max_size
           && !(pa->pick_anyway && sa->right_input))
    r_b = tar_l+1;
  else
    r_b = pr_min - pa->p_args.max_size;

  if ( pa->pick_right_primer ) {

    /* We will need a right primer */
    length = n-pa->p_args.min_size - r_b + 1;
    start = r_b;

    /* Use the primer provided */
    if (sa->right_input) {
      add_one_primer(sa->right_input, &right, &retval->rev,
                     pa, sa, dpal_arg_to_use, thal_arg_to_use, retval);
    }
    /* Pick primers at one position */
    else if(sa->force_right_start != PR_NULL_FORCE_POSITION ||
                sa->force_right_end != PR_NULL_FORCE_POSITION) {
      pick_primers_by_position(sa->force_right_start, sa->force_right_end,
                               &right, &retval->rev, pa, sa,
                               dpal_arg_to_use, thal_arg_to_use, retval);
    }
    /* Or pick all good in the given range */
    else {
      pick_primer_range(start, length, &right, &retval->rev,
                        pa, sa, dpal_arg_to_use, thal_arg_to_use, retval);
    }
  }

  /*
   * For primer pairs return 1 if either the left primer list or the
   * right primer list is empty or if leftmost left primer and
   * rightmost right primer do not provide sufficient product size.
   * Without pairs the list of internal oligos is still needed.
   */

  if (retval->output_type == primer_pairs
      && ((pa->pick_left_primer && 0 == retval->fwd.num_elem)
          || (pa->pick_right_primer && 0 == retval->rev.num_elem))) {
    return 1;
  } else if (!((sa->right_input)
                && (sa->left_input))
             /* With PRIMER_PICK_ANYWAY=1, primers at forced positions
                form a pair whatever the product size. They are the
                only ones in their list. */
             && !(retval->fwd.num_elem > 0 && retval->rev.num_elem > 0
                  && retval->fwd.oligo[0].must_use
                  && retval->rev.oligo[0].must_use)
             && pa->pick_left_primer
             && pa->pick_right_primer
             && (right - left) < (pr_min - 1)) {
    pair_expl->product    = 1;
    pair_expl->considered = 1;
    return 1;
  } else return 0;
} /* make_detection_primer_lists */

/*
 * Make complete list of acceptable internal oligos in retval->intl.oligo
 * and place the number of valid elements in retval->intl.num_elem.  Return 1
 * if there are no acceptable internal oligos; otherwise return 0.
 */
static int
make_internal_oligo_list(p3retval *retval,
                         const p3_global_settings *pa,
                         const seq_args *sa,
                         const dpal_arg_holder *dpal_arg_to_use,
                         const thal_arg_holder *thal_arg_to_use)
{
  int ret;
  int left = 0;

  /* Use the primer provided */
  if (sa->internal_input) {
          ret = add_one_primer(sa->internal_input, &left, &retval->intl,
                               pa, sa, dpal_arg_to_use, thal_arg_to_use, retval);
  }
  else {
    /* Pick all good in the given range */

    /* Use the settings to select a proper range */
    int length = strlen(sa->trimmed_seq) - pa->o_args.min_size;
    int start = pa->o_args.min_size - 1;
    int left = 0;

    ret = pick_primer_range(start, length, &left, &retval->intl,
                            pa, sa, dpal_arg_to_use, thal_arg_to_use,
                            retval);
  }
  return ret;
} /* make_internal_oligo_list */

/*
 * For PRIMER_TASK=pick_primer_list: fills retval->fwd, retval->rev and
 * retval->intl with all acceptable oligos, as far as the pick flags ask for
 * them. Always returns 0; an empty list is no error.
 */
static int
make_complete_primer_lists(p3retval *retval,
                  const p3_global_settings *pa,
                  const seq_args *sa,
                  const dpal_arg_holder *dpal_arg_to_use,
                  const thal_arg_holder *thal_arg_to_use,
                  const thal_arg_holder *thal_oligo_arg_to_use)
{
  int extreme;
  int length, start;
  int n;

  /* Get the length of the sequence */
   n = strlen(sa->trimmed_seq);
   if (pa->pick_left_primer) {
    /* We will need a left primer. */
    extreme = 0;
    length = n - pa->p_args.min_size;
    start = pa->p_args.min_size - 1;

    /* Pick all good in the given range */
    pick_primer_range(start, length, &extreme, &retval->fwd,
                      pa, sa, dpal_arg_to_use, thal_arg_to_use, retval);

  }  /* if (pa->pick_left_primer) */
  if ( pa->pick_right_primer ) {
    /* We will need a right primer */
    extreme = n;
    length = n - pa->p_args.min_size + 1;
    start = 0;

    /* Pick all good in the given range */
    pick_primer_range(start, length, &extreme, &retval->rev,
                      pa, sa, dpal_arg_to_use, thal_arg_to_use, retval);
  }

  if ( pa->pick_internal_oligo ) {
    /* We will need an internal oligo */
    length = n - pa->o_args.min_size;
    start = pa->o_args.min_size - 1;
    extreme = 0;

    /* Pick all good in the given range */
    pick_primer_range(start, length, &extreme, &retval->intl,
                      pa, sa, dpal_arg_to_use, thal_oligo_arg_to_use, retval);
  }

  return 0;
} /* make_complete_primer_lists */

/*
 * For PRIMER_TASK=check_primers: adds the given primers and the given
 * internal oligo to retval->fwd, retval->rev and retval->intl, once for
 * every place where they bind. One that fails a check is only added with
 * PRIMER_PICK_ANYWAY=1. Always returns 0.
 */
static int
add_primers_to_check(p3retval *retval,
                     const p3_global_settings *pa,
                     const seq_args *sa,
                     const dpal_arg_holder *dpal_arg_to_use,
                     const thal_arg_holder *thal_arg_to_use,
                     const thal_arg_holder *thal_oligo_arg_to_use)
{
  int extreme = 0; /* Required when calling add_one_primer
                      but not used in the current function. */

  if (sa->left_input) {
    add_one_primer(sa->left_input, &extreme, &retval->fwd,
                   pa, sa, dpal_arg_to_use, thal_arg_to_use, retval);
  }

  if (sa->right_input) {
    add_one_primer(sa->right_input, &extreme, &retval->rev,
                   pa, sa, dpal_arg_to_use, thal_arg_to_use, retval);
  }

  if (sa->internal_input) {
    add_one_primer(sa->internal_input, &extreme, &retval->intl,
                   pa, sa, dpal_arg_to_use, thal_oligo_arg_to_use, retval);
  }

  return 0;
} /* add_primers_to_check */

/*
 * For PRIMER_TASK=pick_sequencing_primers: calculates the places along each
 * target where primers are needed and adds the best primer of each place to
 * retval->fwd and retval->rev. The lists stay in this order and are not
 * sorted by penalty. A place without an acceptable primer gives a warning.
 * Always returns 0.
 */
static int
pick_sequencing_primer_list(p3retval *retval,
                            const p3_global_settings *pa,
                            const seq_args *sa,
                            const dpal_arg_holder *dpal_arg_to_use,
                            const thal_arg_holder *thal_arg_to_use)
{
  int length, start, end;
  int n;
  int primer_nr; /* number of primers we need to pick */
  int tar_n; /* counter for the targets */
  int step_nr; /* counter to step through the targets */
  int sequenced_len; /* bp sequenced in good quality */
  int extra_seq; /* bp sequenced additionally on both sides */

  /* best location for the 3' end of the fwd primer: */
  int pr_position_f;

  /* best location for the 3' end of the rev primer: */
  int pr_position_r;

  /* Give the warnings about moved positions only once */
  int warned_f = 0;
  int warned_r = 0;

  /* Get the length of the sequence */
  n = strlen(sa->trimmed_seq);

  /* For each target needed loop*/
  for (tar_n=0; tar_n < sa->tar2.count; tar_n++) {

    /* Calculate the amount of primers needed */
    primer_nr = 1;
    if ((pa->pick_left_primer) && (pa->pick_right_primer)){
      sequenced_len = pa->sequencing.interval;
      while(sequenced_len < sa->tar2.pairs[tar_n][1]) {
        primer_nr++;
        sequenced_len = pa->sequencing.spacing * (primer_nr - 1)
          + pa->sequencing.interval;
      }
    } else {
      sequenced_len = pa->sequencing.spacing;
      while(sequenced_len < sa->tar2.pairs[tar_n][1]) {
        primer_nr++;
        sequenced_len = pa->sequencing.spacing * primer_nr;
      }
    }
    /* Calculate the overlap on the sides */
    extra_seq = (sequenced_len - sa->tar2.pairs[tar_n][1]) / 2;

    /* Pick primers for each position. Step k reads from
       A = target start - extra_seq + spacing * k on. The forward primer ends
       lead bases before A, the reverse primer lead bases after A + interval,
       so that both strands read A to A + interval. If only one strand is
       picked, each read covers spacing bases instead. */
    for ( step_nr = 0 ; step_nr < primer_nr ; step_nr++ ) {
      pr_position_f = sa->tar2.pairs[tar_n][0] - extra_seq
        + ( pa->sequencing.spacing * step_nr )
        - pa->sequencing.lead;
      if ((pa->pick_left_primer) && (pa->pick_right_primer)) {
        pr_position_r = sa->tar2.pairs[tar_n][0] - extra_seq
          + ( pa->sequencing.spacing * step_nr )
          + pa->sequencing.interval
          + pa->sequencing.lead;
      } else {
          pr_position_r = sa->tar2.pairs[tar_n][0] - extra_seq
            + ( pa->sequencing.spacing * (step_nr+1))
            + pa->sequencing.lead;        
      }
      /* Check if calculated positions make sense */
      /* position_f cannot be outside included region */
      if (pr_position_f < (pa->p_args.min_size -1)) {
        pr_position_f = pa->p_args.min_size - 1;
      }
      if (pr_position_f > (n - pa->p_args.min_size - 1)) {
        pr_position_f = n - pa->p_args.min_size - 1;
        /* Happens e.g. with a target at the end of the sequence */
        if (pa->pick_left_primer && !warned_f) {
          warned_f = 1;
          pr_append_new_chunk(&retval->warnings,
                              "Forward sequencing primer position beyond "
                              "end of sequence, moved to the end");
        }
      }
      /* position_r cannot be outside included region */
      if (pr_position_r < (pa->p_args.min_size - 1)) {
        pr_position_r = pa->p_args.min_size - 1;
        /* Happens e.g. with a small interval and a target at the start */
        if (pa->pick_right_primer && !warned_r) {
          warned_r = 1;
          pr_append_new_chunk(&retval->warnings,
                              "Reverse sequencing primer position before "
                              "start of sequence, moved to the start");
        }
      }
      if (pr_position_r > (n - pa->p_args.min_size - 1)) {
        pr_position_r = n - pa->p_args.min_size - 1;
      }
      /* Now all pr_positions are within the sequence */
      if (pa->pick_left_primer) {
        /* Set the start and length for the regions */
        /* Search the 3' end from p - accuracy to p + accuracy,
           cut at the ends of the sequence */
        start = pr_position_f - pa->sequencing.accuracy;
        if (start < 0) {
          start = 0;
        }
        end = pr_position_f + pa->sequencing.accuracy;
        if (end > n - 1) {
          end = n - 1;
        }
        length = end - start + 1;
        /* Pick the best one in the given range */
        retval->fwd.expl.sequencing_location++;
        pick_only_best_primer(start, length, &retval->fwd,
                              pa, sa, dpal_arg_to_use, thal_arg_to_use, retval);
      }
      if (pa->pick_right_primer) {
        /* Search the 3' end from p - accuracy to p + accuracy,
           cut at the ends of the sequence */
        start = pr_position_r - pa->sequencing.accuracy;
        if (start < 0) {
          start = 0;
        }
        end = pr_position_r + pa->sequencing.accuracy;
        if (end > n - 1) {
          end = n - 1;
        }
        length = end - start + 1;
        /* Pick the best one in the given range */
        retval->rev.expl.sequencing_location++;
        pick_only_best_primer(start, length, &retval->rev,
                              pa, sa, dpal_arg_to_use, thal_arg_to_use, retval);
      }
    }

  } /* End of Target Loop */

  /* Set ok only now, see pick_primer_range() */
  retval->fwd.expl.ok = retval->fwd.num_elem;
  retval->rev.expl.ok = retval->rev.num_elem;
  /* Add a warning if not all primers will be printed */
  if (retval->fwd.num_elem > pa->num_return 
                  || retval->rev.num_elem > pa->num_return) {
    pr_append_new_chunk( &retval->warnings,
     "Increase PRIMER_NUM_RETURN to obtain all sequencing primers");
  }
    
  return 0;
} /* pick_sequencing_primer_list */

/* Add *orec to the list, which owns its scores against the library then */
static void
add_oligo_to_oligo_array(oligo_array *oarray, primer_rec *orec) {
  /* Allocate some space for primers if needed */
  if (NULL == oarray->oligo) {
    oarray->storage_size = INITIAL_LIST_LEN;
    oarray->oligo
      = (primer_rec *)
      pr_safe_malloc(sizeof(*oarray->oligo) * oarray->storage_size);
  }
  /* If there is no space on the array, allocate new space */
  if ((oarray->num_elem + 1) >= oarray->storage_size) { /* TO DO, is +1 really needed? */
    oarray->storage_size += (oarray->storage_size >> 1);
    oarray->oligo
      = (primer_rec *)
      pr_safe_realloc(oarray->oligo,
                      oarray->storage_size * sizeof(*oarray->oligo));
  }
  oarray->oligo[oarray->num_elem] = *orec;
  oarray->num_elem++;
  orec->repeat_sim.score = NULL;
}

/* Return 1 if s is already in x as a chunk of pr_append_new_chunk(). The
   end is checked, because "1 - 118" is also the start of "1 - 1186". */
static int
_has_chunk(const pr_append_str *x, const char *s)
{
  size_t len = strlen(s);
  const char *p;

  if (x->data == NULL) {
    return 0;
  }
  for (p = strstr(x->data, s); p != NULL; p = strstr(p + 1, s)) {
    if (p[len] == '\0' || p[len] == ';') {
      return 1;
    }
  }
  return 0;
}

/* Finds the best oligo whose 3' end lies at start to start + length - 1,
   0-based in trimmed_seq (pick_primer_range() also includes start + length),
   and appends it to the list. If there is none, it adds a warning. Returns 1
   if the list is empty, otherwise 0. */
static int
pick_only_best_primer(const int start,
                      const int length,
                      oligo_array *oligo,
                      const p3_global_settings *pa,
                      const seq_args *sa,
                      const dpal_arg_holder *dpal_arg_to_use,
                      const thal_arg_holder *thal_arg_to_use,
                      p3retval *retval)
{
  /* Variables for the loop */
  int i, j, primer_size_small, primer_size_large;
  int n, found_primer;
  char message[80];
  const char *not_found;
  int first_pos;

  /* Array to store one primer sequences in */
  char oligo_seq[MAX_PRIMER_LENGTH+1];

  /* Struct to store the primer parameters in */
  primer_rec &h = retval->checked_oligo;
  primer_rec &best = retval->best_checked_oligo;
  memset(&h, 0, sizeof(primer_rec));
  memset(&best, 0, sizeof(primer_rec));
  best.quality = DBL_MAX;  /* a large penalty must not hide every primer */
  found_primer = 0;

  /* Set n to the length of included region */
  n = strlen(sa->trimmed_seq);

  /* Conditions for primer length */
  if (oligo->type == OT_INTL) {
    primer_size_small=pa->o_args.min_size;
    primer_size_large=pa->o_args.max_size;
  }
  else {
    primer_size_small=pa->p_args.min_size;
    primer_size_large=pa->p_args.max_size;
  }

  /* Loop over locations in the sequence */
  for(i = start + length - 1; i >= start; i--) {
    oligo_seq[0] = '\0';

    /* Loop over possible primer lengths, from min to max */
    for (j = primer_size_small; j <= primer_size_large; j++) {
      /* Set the length of the primer */
      h.length = j;

      /* Set repeat_sim to NULL as indicator that the repeat_sim
         struct is not initialized. */
      h.repeat_sim.score = NULL;

      /* Figure out positions for left primers and internal oligos */
      if (oligo->type != OT_RIGHT) {
        /* Skip the primer if it is bigger than the sequence left */
        if(i-j < -1) continue;

        /* Set the start of the primer */
        h.start = i - j + 1;
        h.rev_comp = 0;

        /* Put the real primer sequence in oligo_seq */
        _pr_substr(sa->trimmed_seq, h.start, j, oligo_seq);
      } else {
        /* Figure out positions for reverse primers */
        /* Skip the primer if it is bigger than the sequence left */
        if(i+j > n) continue;

        /* Set the start of the primer */
        h.start = i+j-1;
        h.rev_comp = 1;

        /* The template strand; the primer is its reverse complement */
        _pr_substr(sa->trimmed_seq,  i, j, oligo_seq);

      }

      /* Do not force primer3 to use this oligo */
      h.must_use = 0;

      h.overlaps = 0;

      /* Add it to the considered statistics */
      oligo->expl.considered++;
      /* Calculate all the primer parameters */
      calc_and_check_oligo_features(pa, &h, oligo->type, dpal_arg_to_use, thal_arg_to_use,
                                    sa, &oligo->expl, retval, oligo_seq);

      /* If primer has to be used or is OK */
      if (OK_OR_MUST_USE(&h)) {
        /* Calculate the penalty */
        h.quality = p_obj_fn(pa, &h, oligo->type);
        /* Keep the primer if it is the best one so far */
        if (h.quality < best.quality) {
          /* Free memory used by previous best primer. */
          free_primer_repeat_sim_score(&best);
          best = h;
          h.repeat_sim.score = NULL;
          found_primer = 1;
        } else {
          /* Free memory used by this primer. */
          free_primer_repeat_sim_score(&h);
        }
      }
      else {
        /* Free memory used by this primer. */
        free_primer_repeat_sim_score(&h);
        if (any_5_prime_ol_extension_has_problem(&h, pa, sa, oligo->type)) {
          /* Break from the inner for loop, because there is no
             legal longer oligo with the same 3' sequence. */
          break;
        }
      }
    } /* j: Loop over possible primer length from min to max */
  } /* i: Loop over the sequence */

  if (found_primer == 1) {
    /* Add the best to the array */
    add_oligo_to_oligo_array(oligo, &best);
    /* The caller sets the final value, see pick_primer_range() */
    oligo->expl.ok = oligo->expl.ok + 1;
  } else {
    if (oligo->type == OT_RIGHT) {
      not_found = "No right primer found in range";
    } else {
      not_found = "No left primer found in range";
    }
    /* No incl_s: pick_sequencing_primers, the only task that comes here, does
       not allow an included region */
    first_pos = start + p3_get_first_base_index(pa, sa);
    snprintf(message, sizeof(message), "%s %d - %d", not_found,
             first_pos, first_pos + length - 1);
    /* Positions moved to the same end of the sequence have the same range */
    if (!_has_chunk(&retval->warnings, message)) {
      pr_append_new_chunk(&retval->warnings, message);
    }
  }
  if (oligo->num_elem == 0) return 1;
  else return 0;
} /* pick_only_best_primer */

/* Appends to the list all oligos of an allowed length that pass the checks
   and whose 3' base (internal oligo: rightmost base) lies at start to
   start + length, both included, 0-based in trimmed_seq. *extreme, set by the
   caller, is moved to the leftmost start of a left primer or to the rightmost
   start of a right primer. Returns 1 if the list is empty, otherwise 0. */
static int
pick_primer_range(const int start, const int length, int *extreme,
                  oligo_array *oligo, const p3_global_settings *pa,
                  const seq_args *sa,
                  const dpal_arg_holder *dpal_arg_to_use,
                  const thal_arg_holder *thal_arg_to_use,
                  p3retval *retval)
{
  /* Variables for the loop */
  int i, j;
  int primer_size_small, primer_size_large;
  int pr_min, n;
  char five_prime_G;

  /* Array to store one primer sequences in */
  char oligo_seq[MAX_PRIMER_LENGTH+1];

  /* Struct to store the primer parameters in */
  primer_rec &h = retval->checked_oligo;
  memset(&h, 0, sizeof(primer_rec));

  /* Set pr_min to the very smallest
     allowable product size. */
  pr_min = INT_MAX;
  for (i=0; i < pa->num_intervals; i++)
    if(pa->pr_min[i] < pr_min)
      pr_min = pa->pr_min[i];

  /* Set n to the length of included region */
  n = strlen(sa->trimmed_seq);

  if (oligo->type == OT_INTL) {
    primer_size_small=pa->o_args.min_size; 
    primer_size_large=pa->o_args.max_size;
  }
  else {
    primer_size_small=pa->p_args.min_size;
    primer_size_large=pa->p_args.max_size;
  }

  /* Loop over locations in the sequence */
  for(i = start + length; i >= start; i--) {
    oligo_seq[0] = '\0';

    /* Loop over possible primer lengths, from min to max */
    for (j = primer_size_small; j <= primer_size_large; j++) {

      /* Set the length of the primer */
      h.length = j;

      /* Figure out positions for left primers and internal oligos */
      if (oligo->type != OT_RIGHT) {
        /* Check if the product is of sufficient size */
        if (i-j > n-pr_min-1 && retval->output_type == primer_pairs
            && oligo->type == OT_LEFT) continue;

        /* Break if the primer is bigger than the sequence left */
        if (i-j < -1) break;

        /* Set the start of the primer */
        h.start = i - j + 1;
        h.rev_comp = 0;

        /* Put the real primer sequence in oligo_seq */
        _pr_substr(sa->trimmed_seq, h.start, j, oligo_seq);
      } else {
        /* Figure out positions for reverse primers */
        /* Check if the product is of sufficient size */
        if (i+j < pr_min && retval->output_type == primer_pairs) continue;

        /* Break if the primer is bigger than the sequence left*/
        if (i+j > n) break;

        /* Set the start of the primer */
        h.start = i+j-1;
        h.rev_comp = 1;

        /* The template strand; the primer is its reverse complement */
        _pr_substr(sa->trimmed_seq,  i, j, oligo_seq);

      }

      /* Check that no G is 5' on probes and if reverse needed */
      if (oligo->type == OT_INTL) {
        five_prime_G = oligo_seq[0];
        if (pa->rev_comp_internal_oligo_g_c > 0) {
          h.rev_comp = more_g_as_c_test(0, j, oligo_seq);
          if (h.rev_comp > 0) {
            five_prime_G = oligo_seq[j-1];
            if (oligo_seq[j-1] == 'C') {
              five_prime_G = 'G';
            } else {
              five_prime_G = 'A';
            }
          }
        }
        if ((pa->no_internal_oligo_5_G > 0) && (five_prime_G == 'G')) {
          continue;
        }
      }

      /* Do not force primer3 to use this oligo */
      h.must_use = 0;
 
      h.overlaps = 0;

      /* Add it to the considered statistics */
      oligo->expl.considered++;
      /* Calculate all the primer parameters */
      calc_and_check_oligo_features(pa, &h, oligo->type, dpal_arg_to_use, thal_arg_to_use,
                                    sa, &oligo->expl, retval, oligo_seq);
       /* If primer has to be used or is OK */
      if (OK_OR_MUST_USE(&h)) {
        /* Calculate the penalty */
        h.quality = p_obj_fn(pa, &h, oligo->type);
        /* Save the primer in the array */
        add_oligo_to_oligo_array(oligo, &h);
        /* Update the most extreme primer variable */
        if (( h.start < *extreme) && (oligo->type != OT_RIGHT))
          *extreme = h.start;
        /* Update the most extreme primer variable */
        if ((h.start > *extreme) && (oligo->type == OT_RIGHT))
          *extreme = h.start;
      } else {
        /* Free memory used by this primer. */
        free_primer_repeat_sim_score(&h);
        if (any_5_prime_ol_extension_has_problem(&h, pa, sa, oligo->type)) {
          /* Break from the inner for loop, because there is no
             legal longer oligo with the same 3' sequence. */
          break;
        }
      }
    } /* j: Loop over possible primer length from min to max */
  } /* i: Loop over the sequence */

  /* Set ok only now: the alignment checks lower it for every oligo that they
     reject, because they can also run later, in the pair search. */
  oligo->expl.ok = oligo->num_elem;

  if (oligo->num_elem == 0) return 1;
  else return 0;
} /* pick_primer_range */

/* Returns 0 if SEQUENCE_FORCE_* or PRIMER_TASK fixes another position
   for the primer h, otherwise 1 */
static int
is_at_forced_position(const primer_rec *h, oligo_type type,
                      const seq_args *sa)
{
  int force_start = PR_NULL_FORCE_POSITION;
  int force_end = PR_NULL_FORCE_POSITION;
  int end = h->start + h->length - 1;

  if (type == OT_LEFT) {
    force_start = sa->force_left_start;
    force_end = sa->force_left_end;
  } else if (type == OT_RIGHT) {
    force_start = sa->force_right_start;
    force_end = sa->force_right_end;
    end = h->start - h->length + 1;
  }
  if (force_start != PR_NULL_FORCE_POSITION && force_start != h->start) {
    return 0;
  }
  if (force_end != PR_NULL_FORCE_POSITION && force_end != end) {
    return 0;
  }
  return 1;
}

/* Searches trimmed_seq for a given oligo and adds it to the list once for
   every place where it binds, if it passes the checks there or must be used
   (PRIMER_PICK_ANYWAY=1). primer is written from 5' to 3', also for a right
   primer. *extreme as in pick_primer_range(). Returns 1 if the list is empty,
   otherwise 0. */
static int
add_one_primer(const char *primer, int *extreme, oligo_array *oligo,
               const p3_global_settings *pa,
               const seq_args *sa,
               const dpal_arg_holder *dpal_arg_to_use,
               const thal_arg_holder *thal_arg_to_use,
               p3retval *retval) {
  /* Variables for the loop */
  int i, j;
  int n;
  int intl_rev_comp;
  int binds_elsewhere = 0; /* 1 if not only at the forced position */

  /* Array to store one primer sequences in */
  char oligo_seq[MAX_PRIMER_LENGTH+1] , test_oligo[MAX_PRIMER_LENGTH+1];

  /* Struct to store the primer parameters in */
  primer_rec &h = retval->checked_oligo;
  memset(&h, 0, sizeof(primer_rec));

  /* Copy *primer into test_oligo */
  test_oligo[0] = '\0';
  if (oligo->type != OT_RIGHT) {
    strncat(test_oligo, primer, MAX_PRIMER_LENGTH);
  } else {
    p3_reverse_complement(primer, test_oligo);
  }

  /* With PRIMER_INTERNAL_REV_COMP_G_RICH an internal oligo may be given
     as the reverse complement of the template, as Primer3 prints it.
     It is then printed reversed again, so the output shows the oligo
     as it was given. */
  intl_rev_comp = 0;
  if (oligo->type == OT_INTL && pa->rev_comp_internal_oligo_g_c > 0
      && !oligo_in_sequence(sa->trimmed_seq, test_oligo)) {
    p3_reverse_complement(primer, test_oligo);
    intl_rev_comp = 1;
  }
  /* Unrecognized bases count as N, as in trimmed_seq */
  dna_to_upper(test_oligo, 0);

  n = strlen(sa->trimmed_seq);

  /* This time we already know the size of the primer */
  j = strlen(primer);

  /* Loop over the whole sequence */
  for(i = strlen(sa->trimmed_seq); i >= 0; i--) {
    oligo_seq[0] = '\0';

    /* Set the length of the primer */
    h.length = j;

    /* Figure out positions for forward primers */
    if (oligo->type != OT_RIGHT) {
      /* Skip the primer if it is bigger than the sequence left */
      if(i-j < -1) continue;

      /* Set the start of the primer */
      h.start = i - j +1;
      h.rev_comp = intl_rev_comp;

      /* Put the real primer sequence in oligo_seq */
      _pr_substr(sa->trimmed_seq, h.start, j, oligo_seq);
    }
    /* Figure out positions for reverse primers */
    else {
      /* Skip the primer if it is bigger than the sequence left */
      if(i+j>n) continue;

      /* Set the start of the primer */
      h.start=i+j-1;
      h.rev_comp = 1;

      /* The template strand; the primer is its reverse complement */
      _pr_substr(sa->trimmed_seq,  i, j, oligo_seq);
    }

    /* Compare the primer with the sequence */
    if (strcmp_nocase(test_oligo, oligo_seq))
      continue;

    /* With PRIMER_PICK_ANYWAY=1 use this oligo even if it fails a check */
    h.must_use = (1 && pa->pick_anyway);

    h.overlaps = 0;

    /* Add it to the considered statistics */
    oligo->expl.considered++;

    /* Calculate all the primer parameters */
    calc_and_check_oligo_features(pa, &h, oligo->type, dpal_arg_to_use, thal_arg_to_use,
                                  sa, &oligo->expl, retval, oligo_seq);

    /* If primer has to be used or is OK */
    if (OK_OR_MUST_USE(&h)) {
      /* Calculate the penalty */
      h.quality = p_obj_fn(pa, &h, oligo->type);
      /* Save the primer in the array */
      add_oligo_to_oligo_array(oligo, &h);
      if (!is_at_forced_position(&h, oligo->type, sa)) {
        binds_elsewhere = 1;
      }
      /* Update the most extreme primer variable */
      if ((h.start < *extreme) && (oligo->type != OT_RIGHT))
        *extreme = h.start;
      /* Update the most extreme primer variable */
      if ((h.start > *extreme) && (oligo->type == OT_RIGHT))
        *extreme = h.start;
    } else {
      /* Free memory used by this primer. */
      free_primer_repeat_sim_score(&h);
    }
  } /* i: Loop over the sequence */

  /* Set ok only now, see pick_primer_range() */
  oligo->expl.ok = oligo->num_elem;

  if (oligo->num_elem == 0) return 1;
  else {
    if (oligo->num_elem > 1) {
      pr_append_new_chunk(&retval->warnings, 
                          "More than one position in template for input oligo ");
      pr_append(&retval->warnings, primer);
    }
    if (binds_elsewhere && oligo->type == OT_LEFT) {
      pr_append_new_chunk(&retval->warnings,
                          "Forced position of the left primer has no effect: SEQUENCE_PRIMER binds elsewhere");
    } else if (binds_elsewhere) {
      pr_append_new_chunk(&retval->warnings,
                          "Forced position of the right primer has no effect: SEQUENCE_PRIMER_REVCOMP binds elsewhere");
    }
    return 0; /* Success */
  }
}

/* Adds the oligo with the 5' end at start and the given length to the list,
   if it passes the checks or must be used (PRIMER_PICK_ANYWAY=1). start is
   0-based in trimmed_seq, for a right primer it is the rightmost base.
   *extreme as in pick_primer_range(). Returns 0 if the oligo was added,
   otherwise 1, also if it does not fit into the sequence. */
static int
add_one_primer_by_position(int start, int length, int *extreme, oligo_array *oligo,
                           const p3_global_settings *pa,
                           const seq_args *sa,
                           const dpal_arg_holder *dpal_arg_to_use,
                           const thal_arg_holder *thal_arg_to_use,
                           p3retval *retval) {
  /* Variables for the loop */
  int i;
  int n, found_primer;

  /* Array to store one primer sequences in */
  char oligo_seq[MAX_PRIMER_LENGTH+1];

  /* Struct to store the primer parameters in */
  primer_rec &h = retval->checked_oligo;
  memset(&h, 0, sizeof(primer_rec));

  /* Return 1 for no primer found */
  found_primer = 1;

  n = strlen(sa->trimmed_seq);

  /* Just to be sure */
  if (length < 1 || length > MAX_PRIMER_LENGTH) {
    return 1;
  }
  if (oligo->type == OT_LEFT && sa->overhang_left
      && length + strlen(sa->overhang_left) > THAL_MAX_ALIGN) {
    return 1;
  }
  if (oligo->type == OT_RIGHT && sa->overhang_right
      && length + strlen(sa->overhang_right) > THAL_MAX_ALIGN) {
    return 1;
  }
  if (start < 0) {
    return 1;
  }
  if (start >= n) {
    return 1;
  }
  if (oligo->type != OT_RIGHT) {
    if ((start + length) > n) {
      return 1;
    }
  } else {
    if ((start - length + 1) < 0) {
      return 1;
    }
  }

  oligo_seq[0] = '\0';

  /* Set the length of the primer */
  h.length = length;

  /* Figure out positions for forward primers */
  if (oligo->type != OT_RIGHT) {
    /* Set the start of the primer */
    h.start = start;
    h.rev_comp = 0;

    /* Put the real primer sequence in oligo_seq */
    _pr_substr(sa->trimmed_seq, h.start, length, oligo_seq);
  }
  /* Figure out positions for reverse primers */
  else {
    i = start - length + 1;
    /* Set the start of the primer */
    h.start = start;
    h.rev_comp = 1;

    /* The template strand; the primer is its reverse complement */
    _pr_substr(sa->trimmed_seq, i, length, oligo_seq);
  }

  /* With PRIMER_PICK_ANYWAY=1 use this oligo even if it fails a check */
  h.must_use = (1 && pa->pick_anyway);

  h.overlaps = 0;

  /* Add it to the considered statistics */
  oligo->expl.considered++;

  /* Calculate all the primer parameters */
  calc_and_check_oligo_features(pa, &h, oligo->type, dpal_arg_to_use, thal_arg_to_use,
                                sa, &oligo->expl, retval, oligo_seq);

  /* If primer has to be used or is OK */
  if (OK_OR_MUST_USE(&h)) {
    /* Calculate the penalty */
      h.quality = p_obj_fn(pa, &h, oligo->type);
      /* Save the primer in the array */
      add_oligo_to_oligo_array(oligo, &h);
      found_primer = 0;
      /* Update the most extreme primer variable */
      if (( h.start < *extreme) &&
          (oligo->type != OT_RIGHT))
        *extreme =  h.start;
      /* Update the most extreme primer variable */
      if (( h.start > *extreme) &&
          (oligo->type == OT_RIGHT))
        *extreme =  h.start;
  } else {
    /* Free memory used by this primer. */
    free_primer_repeat_sim_score(&h);
  }
  /* Set ok only now, see pick_primer_range() */
  oligo->expl.ok = oligo->num_elem;

  /* return 0 for success */
  return found_primer;
}

/* Adds the primers whose 5' end lies at start and whose 3' end lies at end,
   if they pass the checks. One of the two can be PR_NULL_FORCE_POSITION: then
   all lengths from PRIMER_MIN_SIZE to PRIMER_MAX_SIZE are tried. The
   positions are 0-based in trimmed_seq; for a right primer start is the
   larger one. Returns 0 if a primer was added, otherwise 1. */
static int
pick_primers_by_position(const int start, const int end, int *extreme,
                         oligo_array *oligo, const p3_global_settings *pa,
                         const seq_args *sa,
                         const dpal_arg_holder *dpal_arg_to_use,
                         const thal_arg_holder *thal_arg_to_use,
                         p3retval *retval)
{
  int found_primer, length, j, new_start;
  found_primer = 1;

  if(start != PR_NULL_FORCE_POSITION && end != PR_NULL_FORCE_POSITION) {
    if (oligo->type != OT_RIGHT) {
      length = end - start + 1;
    } else {
      length = start - end + 1;
    }

    found_primer = add_one_primer_by_position(start, length, extreme, oligo,
                                              pa, sa, dpal_arg_to_use, thal_arg_to_use, retval);
    return found_primer;
  } else if (start != PR_NULL_FORCE_POSITION) {
    /* Loop over possible primer lengths, from min to max */
    found_primer = 1;
    for (j = pa->p_args.min_size; j <= pa->p_args.max_size; j++) {
      if (add_one_primer_by_position(start, j, extreme, oligo, pa, sa,
                                     dpal_arg_to_use, thal_arg_to_use,
                                     retval) == 0) {
        found_primer = 0;
      }
    }
    return found_primer;
  } else if (end != PR_NULL_FORCE_POSITION) {
    /* Loop over possible primer lengths, from min to max */
    found_primer = 1;
    for (j = pa->p_args.min_size; j <= pa->p_args.max_size; j++) {
      if (oligo->type != OT_RIGHT) {
        new_start = end - j + 1;
      } else {
        new_start = end + j - 1;
      }
      if (add_one_primer_by_position(new_start, j, extreme, oligo, pa, sa,
                                     dpal_arg_to_use, thal_arg_to_use,
                                     retval) == 0) {
        found_primer = 0;
      }
    }
    return found_primer;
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
   cheap checks first. The caller sets start, length, rev_comp and must_use of
   the oligo. input_oligo_seq is the piece of trimmed_seq that it covers, so
   for a right primer the reverse complement of the primer.

   A violated limit sets a bit in problems, raises a counter in stats and ends
   the function: the values that come later are not valid then, and the order
   of the checks decides what the statistics show. The function only goes on
   after template mispriming and, with must_use (PRIMER_PICK_ANYWAY=1), after
   every violation.

   Alignments run here only if every oligo needs their value: if lists are
   returned or written, with must_use or if p_obj_fn() has a weight for it.
   Otherwise the value stays ALIGN_SCORE_UNDEF (repeat_sim.score: NULL), and
   the pair search does the check. The caller frees repeat_sim.score if it
   does not keep the oligo. */
static void
calc_and_check_oligo_features(const p3_global_settings *pa,
                              primer_rec *h,
                              oligo_type otype,
                              const dpal_arg_holder *dpal_arg_to_use,
                              const thal_arg_holder *thal_arg_to_use,
                              const seq_args *sa,
                              oligo_stats *stats,
                              p3retval *retval,

                              /* This is 5'->3' on the template sequence: */
                              const char *input_oligo_seq
                              )
{
  int i, j, k, for_i, gc_count, overhang_len;
  tm_ret tm_calc;  /* structure with Tm and bound (primer fraction) */
  int three_prime_pos; /* position of 3' base of oligo */
  oligo_type l = otype;
  int must_use = h->must_use;
  int three_conditions 
    = (must_use || pa->file_flag || retval->output_type == primer_list);
  const thal_args *thal_args_for_template_mispriming 
    = use_end_for_th_template_mispriming 
    ? thal_arg_to_use->end1
    : thal_arg_to_use->any;

  char s1_rev[MAX_PRIMER_LENGTH+1];
  const char *oligo_seq;
  const char *revc_oligo_seq;
  char oligo_seq_overhang[THAL_MAX_ALIGN+1];
  char revc_oligo_seq_overhang[THAL_MAX_ALIGN+1];
  const char *p_oligo_seq_overhang;
  const char *p_revc_oligo_seq_overhang;

  const args_for_one_oligo_or_primer *po_args;
  oligo_pair op = {0};

  /* Initialize slots in h */
  initialize_op(h);
  h->overlaps = 0;

  /* Set repeat_sim to NULL as indicator that the repeat_sim
     struct is not initialized. */
  h->repeat_sim.score = NULL;

  /* Set all struct to NULL, will be calculated later */
  h->self_any_struct = NULL;
  h->self_end_struct = NULL;
  h->hairpin_struct = NULL;
  h->template_mispriming_struct = NULL;
  h->template_mispriming_r_struct = NULL;

  h->gc_content = h->num_ns = 0;
  h->overlaps_overlap_position = 0;
  h->template_mispriming = h->template_mispriming_r = ALIGN_SCORE_UNDEF;
  h->template_mispriming_ok = 0;
   
  PROGRAM_CHECK(OT_LEFT == l || OT_RIGHT == l || OT_INTL == l);
   
  p3_reverse_complement(input_oligo_seq, s1_rev);
  /* Check the sequence that is printed: right primers and internal
     oligos reversed by PRIMER_INTERNAL_REV_COMP_G_RICH are the reverse
     complement of the template. */
  if (OT_RIGHT == l || (OT_INTL == l && h->rev_comp)) {
    oligo_seq = s1_rev;
    revc_oligo_seq = input_oligo_seq;
  } else {
    oligo_seq = input_oligo_seq;
    revc_oligo_seq = s1_rev;
  }

  if (OT_INTL == l) {
    po_args = &pa->o_args;
  } else {
    po_args = &pa->p_args;
  }

  /* Set j and k, and sanity check */
  if (OT_LEFT == otype || OT_INTL == otype) {
    j = h->start;
    three_prime_pos = k = j+h->length-1;
  }  else {
    three_prime_pos = j = h->start-h->length+1;
    k = h->start;
  }
  /* The 3' end of a reversed internal oligo is its leftmost base */
  if (OT_INTL == otype && h->rev_comp) {
    three_prime_pos = j;
  }
  PROGRAM_CHECK(k >= 0);
  PROGRAM_CHECK(k < TRIMMED_SEQ_LEN(sa));

  /* h->start and start_codon_pos are relative to the included region,
     the stop codon positions are positions in the full sequence. */
  if ((otype == OT_LEFT) && !PR_START_CODON_POS_IS_NULL(sa)
      /* Make sure the primer would amplify at least part of
         the ORF. */
      && (0 != (h->start - sa->start_codon_pos) % 3
          || h->start + sa->incl_s <= retval->upstream_stop_codon
          || (retval->stop_codon_pos != -1
              && h->start + sa->incl_s >= retval->stop_codon_pos))) {
    stats->no_orf++;
    op_set_does_not_amplify_orf(h);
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
      || (pa->mask_template == 1 && l != OT_INTL)) {
    char *sequence_check = sa->trimmed_orig_seq;
    if (pa->mask_template == 1) {
       if (l == OT_LEFT) sequence_check = sa->trimmed_masked_seq;
       else if (l == OT_RIGHT) sequence_check = sa->trimmed_masked_seq_r;
    }                          
    if (is_lowercase_masked(three_prime_pos,
                            sequence_check,
                            h, stats)) {
      if (!must_use) return;
    }
  }
  /* end T. Koressaar's changes */

  /* edited by A. Untergasser for forcing sequence use */
  if ((po_args->must_match_five_prime != NULL) ||
      (po_args->must_match_three_prime != NULL)) {
    if (primer_must_match(pa, h, stats, oligo_seq,
                          po_args->must_match_three_prime,
                          po_args->must_match_five_prime)) {
      op_set_must_match_err(h);
      if (!must_use) {
        return;
      }
    }
  }
  /* end A. Untergasser's changes */

  gc_and_n_content(j, k-j+1, sa->trimmed_seq, h);

  if (h->num_ns > po_args->num_ns_accepted) {
    op_set_too_many_ns(h);
    stats->ns++;
    if (!must_use) return;
  }

  /* Upstream error checking has ensured that we use non-default position
     penalties only when there is 0 or 1 target. */
  PROGRAM_CHECK(sa->tar2.count <= 1 || _PR_DEFAULT_POSITION_PENALTIES(pa));

  /* Position penalty. Sequencing primers have none, they may lie in the
     target. By default a primer must not touch a target. With
     PRIMER_INSIDE_PENALTY or PRIMER_OUTSIDE_PENALTY the distance to the only
     target counts. An infinite penalty means that the primer overlaps a
     target without permission or lies on its wrong side; both are counted as
     "overlap target". */
  if (pa->primer_task == pick_sequencing_primers) {
    h->position_penalty = 0.0;
  } else if (l != OT_INTL
             && _PR_DEFAULT_POSITION_PENALTIES(pa)
             && oligo_overlaps_interval(j, k-j+1, sa->tar2.pairs, sa->tar2.count)) {
    h->position_penalty = 0.0;
    bf_set_infinite_pos_penalty(h,1);
    bf_set_overlaps_target(h,1);
  } else if (l != OT_INTL && !_PR_DEFAULT_POSITION_PENALTIES(pa)
             && 1 == sa->tar2.count) {
    compute_position_penalty(pa, sa, h, l);
    if (bf_get_infinite_pos_penalty(h)) {
        bf_set_overlaps_target(h,1);
    }
  } else {
    h->position_penalty = 0.0;
    bf_set_infinite_pos_penalty(h,0);
  }

  if (!PR_START_CODON_POS_IS_NULL(sa)) {
    /* The distances below replace an infinite penalty */
    bf_set_infinite_pos_penalty(h,0);
    if (OT_LEFT == l) {
      if (sa->start_codon_pos > h->start)
        h->position_penalty
          = (sa->start_codon_pos - h->start) * OUTSIDE_START_WT;
      else
        h->position_penalty
          = (h->start - sa->start_codon_pos) * INSIDE_START_WT;
    } else if (OT_RIGHT == l) {

      /* stop_codon_pos is a position in the full sequence and points
         to the first base of the stop codon. The penalty is 0 when the
         5' end of the right primer is on the last base of the stop
         codon, so that the product includes the whole stop codon. */
      int stop_pos = retval->stop_codon_pos - sa->incl_s + 2;
      if (-1 == retval->stop_codon_pos) {
        h->position_penalty = (TRIMMED_SEQ_LEN(sa) - h->start - 1) * INSIDE_STOP_WT;
      } else if (stop_pos < h->start) {
        h->position_penalty
          = (h->start - stop_pos) * OUTSIDE_STOP_WT;
      } else {
        h->position_penalty
          = (stop_pos - h->start) * INSIDE_STOP_WT;
      }
    }
  }

  /* TO DO Simplify logic here */
  if (l != OT_INTL
      && oligo_overlaps_interval(j, k-j+1, sa->excl2.pairs, sa->excl2.count))
    bf_set_overlaps_excl_region(h,1);

  if (l == OT_INTL
      && oligo_overlaps_interval(j, k-j+1, sa->excl_internal2.pairs,
                                              sa->excl_internal2.count))
    bf_set_overlaps_excl_region(h,1);

  if(l != OT_INTL && bf_get_overlaps_target(h)) {
    op_set_overlaps_target(h);
    stats->target++;
    if (!must_use) return;
  }

  if(bf_get_overlaps_excl_region(h)){
    op_set_overlaps_excluded_region(h);
    stats->excluded++;
    if (!must_use) return;
  }

  /* Check if the oligo is included in any ok region */
  if ((l == OT_LEFT) && (sa->ok_regions.count > 0) && (!sa->ok_regions.any_left)) {
    int included = 0;
    for (i=0; i<sa->ok_regions.count; i++) {
      if ((j >= sa->ok_regions.left_pairs[i][0]) && 
          (k <= sa->ok_regions.left_pairs[i][0] + sa->ok_regions.left_pairs[i][1] - 1)) {
        included = 1;
        break;
      }
    }
    if (!included) {
      op_set_not_in_any_ok_region(h);
      stats->not_in_any_left_ok_region++;
      if (!must_use) return;
    }
  }
  if ((l == OT_RIGHT) && (sa->ok_regions.count > 0) && (!sa->ok_regions.any_right)) {
    int included = 0;
    for (i=0; i<sa->ok_regions.count; i++) {
      if ((j >= sa->ok_regions.right_pairs[i][0]) && 
          (k <= sa->ok_regions.right_pairs[i][0] + sa->ok_regions.right_pairs[i][1] - 1)) {
        included = 1;
        break;
      }
    }
    if (!included) {
      op_set_not_in_any_ok_region(h);
      stats->not_in_any_right_ok_region++;
      if (!must_use) return;
    }
  }

  if (h->gc_content < po_args->min_gc) {
    op_set_low_gc_content(h);
    stats->gc++;
    if (!must_use) return;
  } else if (h->gc_content > po_args->max_gc) {
    op_set_high_gc_content(h);
    stats->gc++;
    if (!must_use) return;
  }

  if (OT_LEFT == l || OT_RIGHT == l) {
    /* gc_clamp is applicable only to primers (as opposed
       to primers and hybridization oligos). */
    for (i = 0; i < pa->gc_clamp; i++) {
      /* We want to look at the 3' end of the oligo being
         assessed, so we look in the 5' end of its reverse-complement */
      if (revc_oligo_seq[i] != 'G' && revc_oligo_seq[i] != 'C') {
        op_set_no_gc_clamp(h);
        stats->gc_clamp++;
        if (!must_use) return; else break;
      }
    }
  }

  if (pa->max_end_gc < 5 
      && (OT_LEFT == l || OT_RIGHT == l)) {
    /* The CGs are only counted in the END of primers (as opposed
       to primers and hybridization oligos). */
    gc_count=0;
    for (i = 0; i < 5; i++) {
      /* We want to look at the 3' end of the oligo being
         assessed, so we look in the 5' end of its reverse-complement */
      if (revc_oligo_seq[i] == 'G' || revc_oligo_seq[i] == 'C') {
        gc_count++;
      }
    }
    if (gc_count > pa->max_end_gc) {
      op_set_too_many_gc_at_end(h);
      stats->gc_end_high++;
      if (!must_use) return;
    }
  }

  if (!sequence_quality_is_ok(pa, h, l, sa, j, k,
                              stats, po_args)
      && !must_use) return;

  if(_pr_violates_poly_x(oligo_seq, po_args->max_poly_x)) {
    op_set_high_poly_x(h);
    stats->poly_x++;
    if (!must_use) return;
  }

  tm_calc  /* Oligo/primer melting temperature */
    = seqtm(oligo_seq,
            po_args->dna_conc,
            po_args->salt_conc,
            po_args->divalent_conc,
            po_args->dntp_conc,
            po_args->dmso_conc,
            po_args->dmso_fact,
            po_args->formamide_conc,
            MAX_NN_TM_LENGTH,
            pa->tm_santalucia,
            pa->salt_corrections,
            pa->annealing_temp);
  h->temp = tm_calc.Tm;
  h->bound = tm_calc.bound;

  if (h->temp < po_args->min_tm) {
    op_set_low_tm(h);
    stats->temp_min++;
    if (!must_use) return;
  }

  if (h->temp > po_args->max_tm) {
    op_set_high_tm(h);
    stats->temp_max++;
    if (!must_use) return;
  }

  if (pa->annealing_temp > 0.0) {
    if (h->bound < po_args->min_bound) {
      op_set_low_bound(h);
      stats->bound_min++;
      if (!must_use) return;
    }

    if (h->bound > po_args->max_bound) {
      op_set_high_bound(h);
      stats->bound_max++;
      if (!must_use) return;
    }
  }

  /* End stability is applicable only to primers
     (not to oligos) */
  if (OT_LEFT == l || OT_RIGHT == l) {
    if ((h->end_stability = end_oligodg(oligo_seq, 5,
                                        pa->tm_santalucia))
        > pa->max_end_stability) {
      /* Must not be called on a hybridization probe / internal oligo: */
      op_set_high_end_stability(h);
      stats->stability++;
      if (!must_use) return;
    }
  }
  /* Only the structures are calculated with the overhang of the user, all
     other checks use the part that binds to the template. characterize_pair()
     and complete_oligo_checks() build the same sequences. */
  p_oligo_seq_overhang = oligo_seq;
  p_revc_oligo_seq_overhang = revc_oligo_seq;
  if (OT_LEFT == l) {
    if (NULL != sa->overhang_left) {
      overhang_len = strlen(sa->overhang_left);
      strcpy(oligo_seq_overhang, sa->overhang_left);
      strcpy(oligo_seq_overhang + overhang_len, oligo_seq);
      p3_reverse_complement(oligo_seq_overhang, revc_oligo_seq_overhang);
      p_oligo_seq_overhang = oligo_seq_overhang;
      p_revc_oligo_seq_overhang = revc_oligo_seq_overhang;
    }
  }
  if (OT_RIGHT == l) {
    if (NULL != sa->overhang_right) {
      overhang_len = strlen(sa->overhang_right);
      strcpy(oligo_seq_overhang, sa->overhang_right);
      strcpy(oligo_seq_overhang + overhang_len, oligo_seq);
      p3_reverse_complement(oligo_seq_overhang, revc_oligo_seq_overhang);
      p_oligo_seq_overhang = oligo_seq_overhang;
      p_revc_oligo_seq_overhang = revc_oligo_seq_overhang;
    }
  }

  if ((must_use
      || pa->file_flag
      || retval->output_type == primer_list
      || po_args->weights.compl_any
      || po_args->weights.compl_end)
      && pa->thermodynamic_oligo_alignment==0) {

    oligo_compl(h, po_args,
                stats, dpal_arg_to_use,
                p_oligo_seq_overhang, p_revc_oligo_seq_overhang);

    if ((!(p3_ol_is_uninitialized(h))) && !must_use) {
      return;
    }
  } else {
    /* Thermodynamic approach, for primers and internal oligos */
    if ((must_use
       || pa->file_flag
       || retval->output_type == primer_list
       || po_args->weights.compl_any_th
       || po_args->weights.compl_end_th)
       && pa->thermodynamic_oligo_alignment==1) {
      oligo_compl_thermod(h, po_args,
                          stats, thal_arg_to_use,
                          p_oligo_seq_overhang, p_oligo_seq_overhang);
      if ((!(p3_ol_is_uninitialized(h))) && !must_use) {
        return;
      }
    } else  {
      h->self_any = h->self_end  = ALIGN_SCORE_UNDEF;
    }
  }

  if ((three_conditions
       || po_args->weights.hairpin_th)
       && pa->thermodynamic_oligo_alignment==1) {
    oligo_hairpin(h, po_args,
                  stats, thal_arg_to_use,
                  p_oligo_seq_overhang);
    if ((!(p3_ol_is_uninitialized(h))) && !must_use) {
      return;
    }
  } else   {
    /* This will get calculated later if necessary, in characterize_pair() or
       choose_internal_oligo(). */
    h->hairpin_th = ALIGN_SCORE_UNDEF;
  }
   /* end of thermod. approach */

  if (three_conditions || po_args->weights.repeat_sim) {
    oligo_repeat_library_mispriming(h, pa, sa, l, stats,
                                    dpal_arg_to_use, &retval->glob_err);
  }


  if (!OK_OR_MUST_USE(h)) return;

  if (three_conditions
      || 
      ( /* Do we need template mispriming for the penalty function? */
       (OT_RIGHT == l || OT_LEFT == l)
       && 
       (
        (pa->p_args.weights.template_mispriming && !pa->thermodynamic_template_alignment)
        ||
        (pa->p_args.weights.template_mispriming_th && pa->thermodynamic_template_alignment)
        )
       )
      ) {
    if (OK_OR_MUST_USE(h)) {
      oligo_template_mispriming(h, pa, sa, l, stats,
                                dpal_arg_to_use->local_end,
                                thal_args_for_template_mispriming);
    }
  }

  /* The length is checked late: only a given oligo, or one with both ends
     forced, can have a wrong one. */
  if (h->length > po_args->max_size ) {
    op_set_too_long(h);
    stats->size_max ++;
    if (!must_use) return;
  }

  if (h->length < po_args->min_size ) {
    op_set_too_short(h);
    stats->size_min ++;
    if (!must_use) return;
  }
  
  /* A junction lies between base J and base J + 1 of trimmed_seq, J being the
     value in the list. An oligo overlaps it if at least
     min_5_prime_overlap_of_junction of its bases lie on the 5' side and
     min_3_prime_overlap_of_junction on the 3' side. A primer without an
     overlap is not rejected here, because one primer of the pair is enough,
     see choose_pair_or_triple(); an internal oligo is. */
  for (for_i=0; for_i < sa->primer_overlap_junctions_count; for_i++) {
    if (OT_LEFT == l 
        && ((h->start + pa->p_args.min_5_prime_overlap_of_junction - 1)
            <= sa->primer_overlap_junctions[for_i])
        && ((h->start + h->length - pa->p_args.min_3_prime_overlap_of_junction))
        > sa->primer_overlap_junctions[for_i]) {
      h->overlaps_overlap_position = 1;
      /* no need to continue checking for more overlaps */
      break;
    }
    if (OT_RIGHT == l
        && ((h->start - h->length + pa->p_args.min_3_prime_overlap_of_junction)
            <= sa->primer_overlap_junctions[for_i])
        && ((h->start - pa->p_args.min_5_prime_overlap_of_junction + 1))
        > sa->primer_overlap_junctions[for_i]) {
      h->overlaps_overlap_position = 1;
      /* no need to continue checking for more overlaps */
      break;
    }
  }
  if ((OT_INTL == l) && (sa->intl_overlap_junctions_count > 0)) {
    int min_left = pa->o_args.min_5_prime_overlap_of_junction;
    int min_right = pa->o_args.min_3_prime_overlap_of_junction;
    /* An oligo printed as reverse complement has its 5' end on the right */
    if (h->rev_comp) {
      min_left = pa->o_args.min_3_prime_overlap_of_junction;
      min_right = pa->o_args.min_5_prime_overlap_of_junction;
    }
    for (for_i=0; for_i < sa->intl_overlap_junctions_count; for_i++) {
      if (((h->start + min_left - 1)
                 <= sa->intl_overlap_junctions[for_i])
          && ((h->start + h->length - min_right))
          > sa->intl_overlap_junctions[for_i]) {
        h->overlaps_overlap_position = 1;
        /* no need to continue checking for more overlaps */
        break;
      }
    }
    if (!h->overlaps_overlap_position) {
      stats->does_not_overlap_a_required_point ++;
      op_set_does_not_overlap_junction(h);
      if (!must_use) {
        return;
      }
    }
  }
  /* Calculate failure rate */
  /* Added by M. Lepamets */
  /* It stays 0 with an N in the window: like the masker, count no k-mer
     across an N (string_to_word() would read it as a G) */
   h->failure_rate = 0.0;
   if (pa->mask_template && h->length >= pa->mp.window_size
       && strspn(oligo_seq + h->length - pa->mp.window_size, "ACGT")
          == (size_t) pa->mp.window_size) {
     op.fwd = string_to_word (oligo_seq, h->length, pa->mp.window_size);
     op.rev = op.fwd; /* not used in this calculation */
     calculate_scores (&op, &pa->mp, pa->mp.window_size);
     h->failure_rate = op.score_fwd;
   }
  /* Mark h as checked to the end: p3_ol_is_ok() and the
     PRIMER_..._PROBLEMS output read this bit */
  op_set_completely_written(h);

} /* calc_and_check_oligo_features */
#undef OUTSIDE_START_WT
#undef INSIDE_START_WT
#undef INSIDE_STOP_WT
#undef OUTSIDE_STOP_WT

/* Calculate the minimum sequence quality and the minimum sequence
   quality of the 3' end of a primer or oligo.  Set h->seq_quality
   and h->seq_end_quality with these values.  Return 1 (== ok)
   if sa->quality is undefined.  Otherwise, return 1 (ok)
   if h->seq_quality and h->seq_end_quality are within
   range, or else return 0.
*/
static int
sequence_quality_is_ok(const p3_global_settings *pa,
                       primer_rec *h,
                       oligo_type l,
                       const seq_args *sa,
                       int j, int k,
                       oligo_stats *global_oligo_stats,
                       const args_for_one_oligo_or_primer *po_args) {
  int i, min_q, min_q_end, m, q;
  int  retval = 1;

  if (NULL == sa->quality) {
    h->seq_end_quality = h->seq_quality = pa->quality_range_max;
    return 1;
  }

  q = pa->quality_range_max;

  /* The 3' end of an internal oligo that is printed as its reverse
     complement is its leftmost base, as for a right primer */
  if (OT_LEFT == l || (OT_INTL == l && !h->rev_comp)) {

    for(i = k-4; i <= k; i++) {
      if(i < j) continue;
      m = sa->quality[i + sa->incl_s];
      if (m < q) q = m;
    }
    min_q_end = q;

    for(i = j; i<=k-5; i++) {
      m = sa->quality[i + sa->incl_s];
      if (m < q) q = m;
    }
    min_q = q;

  } else if (OT_RIGHT == l || OT_INTL == l) {
    for(i = j; i < j+5; i++) {
      if(i > k) break;
      m = sa->quality[i + sa->incl_s];
      if (m < q) q = m;
    }
    min_q_end = q;

    for(i = j+5; i <= k; i++) {
      m = sa->quality[i + sa->incl_s];
      if (m < q) q = m;
    }
    min_q = q;
  } else {
    PROGRAM_ERROR("unknown oligo type");
  }

  h->seq_quality = min_q;
  h->seq_end_quality = min_q_end;

  if (h->seq_quality < po_args->min_quality) {
    op_set_low_sequence_quality(h);
    global_oligo_stats->seq_quality++;
    retval = 0;
    if (!h->must_use) {
      return retval;
    }
  }

  if (OT_LEFT == l || OT_RIGHT == l) {
    if (h->seq_end_quality < po_args->min_end_quality) {
      op_set_low_end_sequence_quality(h);
      /* Both limits share one count */
      if (retval != 0) {
        global_oligo_stats->seq_quality++;
      }
      retval = 0;
    }
  }
  return retval;
}

/*
 * Set h->gc_content to the GC % of the 'len' bases starting at 'start' in
 * 'sequence' (excluding 'N's).  Set h->num_ns to the number of 'N's in that
 * subsequence.
 */
static void
gc_and_n_content(int start, int len,
                 const char *sequence,
                 primer_rec *h)
{
  const char* p = &sequence[start];
  const char* stop = p + len;
  int num_gc = 0, num_gcat = 0, num_n = 0;
  while (p < stop) {
    if ('N' == *p)
      num_n++;
    else {
      num_gcat++;
      if ('C' == *p || 'G' == *p) num_gc++;
    }
    p++;
  }
  h->num_ns = num_n;
  if (0 == num_gcat) h->gc_content= 0.0;
  else h->gc_content = 100.0 * ((double)num_gc)/num_gcat;
}

/*
 * Return 1 if more G than C are in sequence.
 */
static int
more_g_as_c_test(int start, int len,
                 const char *sequence)
{
  const char* p = &sequence[start];
  const char* stop = p + len;
  int num_g = 0, num_c = 0;
  while (p < stop) {
    if ('C' == *p) num_c++;
    if ('G' == *p) num_g++;
    p++;
  }
  if (num_g > num_c) return 1;
  else return 0;
}

/* Returns 1 if the oligo shares a base with one of the intervals, each given
   as start and length, otherwise 0. start is the leftmost base of the oligo,
   also for a right primer. */
static int
oligo_overlaps_interval(int start,
                        int len,
                        const interval_array_t intervals,
                        int num_intervals)
{
    int i;
    int last = start + len - 1;
    for (i = 0; i < num_intervals; i++)
        if (!(last < intervals[i][0]
              || start > (intervals[i][0] + intervals[i][1] - 1)))
            return 1;
    return 0;
}

/* Returns the penalty of one oligo, the weighted sum of its deviations from
   the optimum; 0 is ideal. Every value with a weight must be calculated
   before: calc_and_check_oligo_features() tests the same weights to decide
   which alignments it runs, so keep both in step. */
static double
p_obj_fn(const p3_global_settings *pa,
         primer_rec *h,
         int  j) {
  double sum;

  sum = 0;
  if (j == OT_LEFT || j == OT_RIGHT) {
      if(pa->p_args.weights.temp_gt && h->temp > pa->p_args.opt_tm)
           sum += pa->p_args.weights.temp_gt * (h->temp - pa->p_args.opt_tm);
      if (pa->p_args.weights.temp_lt && h->temp < pa->p_args.opt_tm)
           sum += pa->p_args.weights.temp_lt * (pa->p_args.opt_tm - h->temp);

      if (pa->annealing_temp > 0.0) {
        if(pa->p_args.weights.bound_gt && h->bound > pa->p_args.opt_bound)
             sum += pa->p_args.weights.bound_gt * (h->bound - pa->p_args.opt_bound);
        if (pa->p_args.weights.bound_lt && h->bound < pa->p_args.opt_bound)
             sum += pa->p_args.weights.bound_lt * (pa->p_args.opt_bound - h->bound);
      }

      /* A negative PRIMER_OPT_GC_PERCENT sets no optimum: the GC
         weights are ignored then. */
      if (pa->p_args.opt_gc_content >= 0) {
        if (pa->p_args.weights.gc_content_gt && h->gc_content > pa->p_args.opt_gc_content) {
          sum += pa->p_args.weights.gc_content_gt
            * (h->gc_content - pa->p_args.opt_gc_content);
        }
        if (pa->p_args.weights.gc_content_lt && h->gc_content < pa->p_args.opt_gc_content) {
          sum += pa->p_args.weights.gc_content_lt
            * (pa->p_args.opt_gc_content - h->gc_content);
        }
      }

      if (pa->p_args.weights.length_lt && h->length < pa->p_args.opt_size)
           sum += pa->p_args.weights.length_lt * (pa->p_args.opt_size - h->length);
      if (pa->p_args.weights.length_gt && h->length > pa->p_args.opt_size)
           sum += pa->p_args.weights.length_gt * (h->length - pa->p_args.opt_size);
      
      /* edited by M. Lepamets */
      if (pa->p_args.weights.failure_rate) {
           sum += pa->p_args.weights.failure_rate * h->failure_rate;
      }     

      /* BEGIN: secondary structures */
      if (pa->thermodynamic_oligo_alignment==0) {

        if (pa->p_args.weights.compl_any)
           sum += pa->p_args.weights.compl_any * h->self_any;
        if (pa->p_args.weights.compl_end)
           sum += pa->p_args.weights.compl_end * h->self_end;

      } else if (pa->thermodynamic_oligo_alignment==1) {

        /* A structure costs more the closer its Tm t comes to the Tm of the
           oligo. With limit = h->temp - temp_cutoff (5 C, no tag sets it) the
           weight is multiplied by
             t - limit + 1        if t >= limit: 1 more per degree
             1 / (limit - t + 1)  if t <  limit: falls from 1 towards 0
           All terms with values of thal() have this form, also those of the
           internal oligo below and those in obj_fn(). */
        if (pa->p_args.weights.compl_any_th) {
          if ((h->temp - pa->p_args.weights.temp_cutoff) <= h->self_any)
            sum += pa->p_args.weights.compl_any_th 
              * (h->self_any - (h->temp - pa->p_args.weights.temp_cutoff - 1.0));
          else
            sum += pa->p_args.weights.compl_any_th 
              * (1/(h->temp - pa->p_args.weights.temp_cutoff + 1.0 - h->self_any));
        }
     
        if (pa->p_args.weights.compl_end_th) {
          if ((h->temp - pa->p_args.weights.temp_cutoff) <= h->self_end)
            sum += pa->p_args.weights.compl_end_th 
              * (h->self_end - (h->temp - pa->p_args.weights.temp_cutoff - 1.0));
          else
            sum += pa->p_args.weights.compl_end_th 
              * (1/(h->temp - pa->p_args.weights.temp_cutoff + 1.0 - h->self_end));
        }
     
        if (pa->p_args.weights.hairpin_th) {
          if ((h->temp - pa->p_args.weights.temp_cutoff) <= h->hairpin_th)
            sum += pa->p_args.weights.hairpin_th 
              * (h->hairpin_th - (h->temp - pa->p_args.weights.temp_cutoff - 1.0));
          else
            sum += pa->p_args.weights.hairpin_th 
              * (1/(h->temp - pa->p_args.weights.temp_cutoff + 1.0 - h->hairpin_th));
        }

      } else {
        PROGRAM_ERROR("illegal value for thermodynamic_oligo_alignment");
      }
       /* END: secondary structures */
     
      if (pa->p_args.weights.num_ns)
           sum += pa->p_args.weights.num_ns * h->num_ns;
      /* Without a mispriming library no score is computed
         (repeat_sim.score stays NULL), and the weight has no effect */
      if (pa->p_args.weights.repeat_sim && h->repeat_sim.score != NULL) {
        sum += pa->p_args.weights.repeat_sim
          * h->repeat_sim.score[h->repeat_sim.max];
      }
      /* An infinite penalty is possible here if the client supplied
         'pick_anyway' and the primer overlaps the target. */
      if (!bf_get_infinite_pos_penalty(h)) {
        if(pa->p_args.weights.pos_penalty)
          sum += pa->p_args.weights.pos_penalty * h->position_penalty;
      }
      if(pa->p_args.weights.end_stability)
           sum += pa->p_args.weights.end_stability * h->end_stability;

      if(pa->p_args.weights.seq_quality)
           sum += pa->p_args.weights.seq_quality *
             (pa->quality_range_max - h->seq_quality);

      /* Minimum quality of the 3' pentamer */
      if (pa->p_args.weights.end_quality) {
        sum += pa->p_args.weights.end_quality *
          (pa->quality_range_max - h->seq_end_quality);
      }

      if (pa->p_args.weights.template_mispriming && pa->thermodynamic_template_alignment==0) {
        PROGRAM_CHECK(oligo_max_template_mispriming(h) != ALIGN_SCORE_UNDEF);
        sum += pa->p_args.weights.template_mispriming *
          oligo_max_template_mispriming(h);
      }
                                            
      if (pa->p_args.weights.template_mispriming_th && pa->thermodynamic_template_alignment==1) {

        PROGRAM_CHECK(oligo_max_template_mispriming_thermod(h) != ALIGN_SCORE_UNDEF);

        if((h->temp - pa->p_args.weights.temp_cutoff) <= oligo_max_template_mispriming_thermod(h))
          sum += pa->p_args.weights.template_mispriming_th * 
            (oligo_max_template_mispriming_thermod(h) - (h->temp - pa->p_args.weights.temp_cutoff - 1.0));
        if((h->temp - pa->p_args.weights.temp_cutoff) > oligo_max_template_mispriming_thermod(h))
          sum += pa->p_args.weights.template_mispriming_th *
            (1/(h->temp - pa->p_args.weights.temp_cutoff + 1.0 - oligo_max_template_mispriming_thermod(h)));
      }
      return sum;
  } else if (j == OT_INTL) {
      if(pa->o_args.weights.temp_gt && h->temp > pa->o_args.opt_tm)
         sum += pa->o_args.weights.temp_gt * (h->temp - pa->o_args.opt_tm);
      if(pa->o_args.weights.temp_lt && h->temp < pa->o_args.opt_tm)
         sum += pa->o_args.weights.temp_lt * (pa->o_args.opt_tm - h->temp);

      /* h->bound is only computed with an annealing temperature;
         otherwise it holds OLIGOTM_ERROR. */
      if (pa->annealing_temp > 0.0) {
        if (pa->o_args.weights.bound_gt && h->bound > pa->o_args.opt_bound) {
          sum += pa->o_args.weights.bound_gt * (h->bound - pa->o_args.opt_bound);
        }
        if (pa->o_args.weights.bound_lt && h->bound < pa->o_args.opt_bound) {
          sum += pa->o_args.weights.bound_lt * (pa->o_args.opt_bound - h->bound);
        }
      }

      /* A negative PRIMER_INTERNAL_OPT_GC_PERCENT sets no optimum:
         the GC weights are ignored then. */
      if (pa->o_args.opt_gc_content >= 0) {
        if (pa->o_args.weights.gc_content_gt && h->gc_content > pa->o_args.opt_gc_content) {
          sum += pa->o_args.weights.gc_content_gt
            * (h->gc_content - pa->o_args.opt_gc_content);
        }
        if (pa->o_args.weights.gc_content_lt && h->gc_content < pa->o_args.opt_gc_content) {
          sum += pa->o_args.weights.gc_content_lt
            * (pa->o_args.opt_gc_content - h->gc_content);
        }
      }

      if(pa->o_args.weights.length_lt && h->length < pa->o_args.opt_size)
         sum += pa->o_args.weights.length_lt * (pa->o_args.opt_size - h->length);
      if(pa->o_args.weights.length_gt && h->length  > pa->o_args.opt_size)
         sum += pa->o_args.weights.length_gt * (h->length - pa->o_args.opt_size);
      if(pa->o_args.weights.compl_any && pa->thermodynamic_oligo_alignment==0)
         sum += pa->o_args.weights.compl_any * h->self_any;
      if(pa->o_args.weights.compl_end && pa->thermodynamic_oligo_alignment==0)
         sum += pa->o_args.weights.compl_end * h->self_end;

      /* begin thermodynamical approach */
      if (pa->thermodynamic_oligo_alignment==1) {

        if (pa->o_args.weights.compl_any_th) {
          if ((h->temp - pa->o_args.weights.temp_cutoff) <= h->self_any)
            sum += 
              pa->o_args.weights.compl_any_th 
              * (h->self_any - (h->temp - pa->o_args.weights.temp_cutoff - 1.0));
          else 
            sum += 
              pa->o_args.weights.compl_any_th 
              * (1/(h->temp - pa->o_args.weights.temp_cutoff + 1.0 - h->self_any));
        }

        if (pa->o_args.weights.compl_end_th) {
          if ((h->temp - pa->o_args.weights.temp_cutoff) <= h->self_end) 
            sum += 
              pa->o_args.weights.compl_end_th 
              * (h->self_end - (h->temp - pa->o_args.weights.temp_cutoff - 1.0));
          else
            sum += 
              pa->o_args.weights.compl_end_th 
              * (1/(h->temp - pa->o_args.weights.temp_cutoff + 1.0 - h->self_end));
        }
     
        if (pa->o_args.weights.hairpin_th) {
          if ((h->temp - pa->o_args.weights.temp_cutoff) <= h->hairpin_th) 
            sum += pa->o_args.weights.hairpin_th * (h->hairpin_th - (h->temp - pa->o_args.weights.temp_cutoff - 1.0));
          else
            sum += pa->o_args.weights.hairpin_th * (1/(h->temp - pa->o_args.weights.temp_cutoff + 1.0 - h->hairpin_th));
        }
      }
      /* end thermodynamical approach */

      if(pa->o_args.weights.num_ns)
         sum += pa->o_args.weights.num_ns * h->num_ns;
      /* Without a mishyb library no score is computed
         (repeat_sim.score stays NULL), and the weight has no effect */
      if (pa->o_args.weights.repeat_sim && h->repeat_sim.score != NULL) {
        sum += pa->o_args.weights.repeat_sim
          * h->repeat_sim.score[h->repeat_sim.max];
      }

      /* Internal oligos have no 3' end quality term:
         PRIMER_INTERNAL_WT_END_QUAL has no effect */
      if(pa->o_args.weights.seq_quality)
         sum += pa->o_args.weights.seq_quality *
                     (pa->quality_range_max - h->seq_quality);

      return sum;
  } else {
    PROGRAM_ERROR("unknown oligo type");
  }
}

/* Return max of h->template_mispriming and h->template_mispriming_r (max
   template mispriming on either strand). */
double 
oligo_max_template_mispriming(const primer_rec *h) {
   return h->template_mispriming > h->template_mispriming_r ?
     h->template_mispriming : h->template_mispriming_r;
}

/* The same: with thermodynamic_template_alignment=1 the two values are Tm in
   C instead of scores of dpal */
double 
oligo_max_template_mispriming_thermod(const primer_rec *h) {
   return h->template_mispriming > h->template_mispriming_r ?
     h->template_mispriming : h->template_mispriming_r;
}

/* Return the structure that belongs to the larger value */
char *
oligo_max_template_mispriming_struct(const primer_rec *h) {
   return h->template_mispriming > h->template_mispriming_r ?
     h->template_mispriming_struct : h->template_mispriming_r_struct;
}


/* Sort a given primer array by penalty */
static void
sort_primer_array(oligo_array *oligo)
{
  qsort(&oligo->oligo[0], oligo->num_elem, sizeof(*oligo->oligo),
        primer_rec_comp);
}

/* Compare function for sorting primer records. */
static int
primer_rec_comp(const void *x1, const void *x2)
{
  const primer_rec *a1 = (const primer_rec *) x1;
  const primer_rec *a2 = (const primer_rec *) x2;

  if(a1->quality < a2->quality) return -1;
  if (a1->quality > a2->quality) return 1;

  /*
   * We want primer_rec_comp to always return a non-0 result, because
   * different implementations of qsort differ in how they treat "equal"
   * elements, making it difficult to compare test output on different
   * systems.
   */
  if(a1->start > a2->start) return -1;
  if(a1->start < a2->start) return 1;
  if(a1->length < a2->length) return -1;
  return 1;
}

/* Compare two pairs: -1 if the first is better, 1 if the second is, 0 if they
   are the same. Penalties closer than PAIR_QUALITY_EPSILON count as equal;
   then positions and lengths decide. Because of this tolerance the order is
   not transitive: do not use it with qsort(). */
static int
compare_primer_pair(const void *x1, const void *x2)
{
  const primer_pair *a1 = (const primer_pair *) x1;
  const primer_pair *a2 = (const primer_pair *) x2;
  const double epsilon = PAIR_QUALITY_EPSILON;
  int y1, y2;

  if ((a1->pair_quality + epsilon) < a2->pair_quality) return -1;
  if (a1->pair_quality > (a2->pair_quality + epsilon)) return 1;

  /*
   * The following statements ensure that we get a stable order that
   * is the same on all systems.
   */

  y1 = a1->left->start;
  y2 = a2->left->start;
  if (y1 > y2) return -1; /* prefer left primers to the right. */
  if (y1 < y2) return 1;

  y1 = a1->right->start;
  y2 = a2->right->start;
  if (y1 < y2) return -1; /* prefer right primers to the left. */
  if (y1 > y2) return 1;

  y1 = a1->left->length;
  y2 = a2->left->length;
  if (y1 < y2) return -1; /* prefer shorter primers. */
  if (y1 > y2) return 1;

  y1 = a1->right->length;
  y2 = a2->right->length;
  if (y1 < y2) return -1; /* prefer shorter primers. */
  if (y1 > y2) return 1;

  return 0;
}

/*
 * Begin with the pair of left primer m and right primer n: initialize *ppair
 * and run the checks that cost almost nothing, because they need no
 * alignment. Returns PAIR_OK if the pair passed them or must be used;
 * PAIR_FAILED otherwise. characterize_pair() does the rest.
 */
static int
check_pair_position_and_tm(p3retval *retval,
                           const p3_global_settings *pa,
                           const seq_args *sa,
                           int m, int n,
                           primer_pair *ppair,
                           int update_stats) {
  pair_stats *pair_expl = &retval->best_pairs.expl;
  int must_use = 0;
  double min_oligo_tm;
  int i;
  tm_ret tm_calc;  /* structure with Tm and bound (primer fraction) */

  memset(ppair, 0, sizeof(*ppair));

  ppair->left = &retval->fwd.oligo[m];
  ppair->right = &retval->rev.oligo[n];
  ppair->product_size = retval->rev.oligo[n].start - retval->fwd.oligo[m].start+1;

  ppair->target = 0;
  ppair->compl_any = ppair->compl_end = 0;

  ppair->compl_any_struct = NULL;
  ppair->compl_end_struct = NULL;

  if (update_stats) { 
    pair_expl->considered++;
  }

  if (pa->primer_task == check_primers) {
    must_use = 1;
  }

  /* Primers in reversed order cannot be analyzed as a pair, even if
     the caller specified them (check_primers or must_use). The same
     applies to primers that run past each other: no product contains
     both, the calculated one would be shorter than a primer. Primers on
     the same bases only bind to each other. */
  if (ppair->product_size < 1
      || ppair->product_size < ppair->left->length
      || ppair->product_size < ppair->right->length
      || (ppair->product_size == ppair->left->length
          && ppair->product_size == ppair->right->length)) {
    if (update_stats) {
      pair_expl->reversed++;
    }
    return PAIR_FAILED;
  }

  /* We must use the pair if the caller specified
     both the left and the right primer. */
  if (ppair->left->must_use != 0 &&
      ppair->right->must_use != 0) {
    must_use = 1;
  }

  ppair->must_use = must_use;

  if (sa->tar2.count > 0) {
    if (pair_spans_target(ppair, sa)) {
      ppair->target = 1;
    } else {
      ppair->target = -1;
      if (update_stats) { pair_expl->target++; }
      if (!must_use) return PAIR_FAILED;
    }
  }

  /* ============================================================= */

  /* Check that the pair is included in one of the specified ok regions */
  if ((sa->ok_regions.count > 0) && (!sa->ok_regions.any_pair)) {
    int included = 0;
    int l_start = ppair->left->start, l_end = ppair->left->start + ppair->left->length - 1;
    int r_start = ppair->right->start - ppair->right->length + 1, r_end = ppair->right->start;
    for (i=0; i<sa->ok_regions.count; i++) {
      if (sa->ok_regions.left_pairs[i][0] == -1
          && sa->ok_regions.left_pairs[i][1] == -1) {
        /* any left primer, check right primer */
        if ((r_start >= sa->ok_regions.right_pairs[i][0]) &&
            (r_end <= sa->ok_regions.right_pairs[i][0] + sa->ok_regions.right_pairs[i][1] - 1)) {
          included = 1;
          break;
        }
      } else if (sa->ok_regions.right_pairs[i][0] == -1
                 && sa->ok_regions.right_pairs[i][1] == -1) {
        /* any right primer, check the left primer */
        if ((l_start >= sa->ok_regions.left_pairs[i][0]) && 
            (l_end <= sa->ok_regions.left_pairs[i][0] + sa->ok_regions.left_pairs[i][1] - 1)) {
          included = 1;
          break;
        }
      } else {
        /* check both primers */
        if ((l_start >= sa->ok_regions.left_pairs[i][0]) && 
            (l_end <= sa->ok_regions.left_pairs[i][0] + sa->ok_regions.left_pairs[i][1] - 1) &&
            (r_start >= sa->ok_regions.right_pairs[i][0]) &&
            (r_end <= sa->ok_regions.right_pairs[i][0] + sa->ok_regions.right_pairs[i][1] - 1)) {
          included = 1;
          break;
        }  
      }
    }
    if (!included) {
      if (update_stats) { pair_expl->not_in_any_ok_region++; }
      if (!must_use) return PAIR_FAILED;
    }
  }

  /* ============================================================= */
  /* Compute product Tm and related parameters; check constraints. */

  tm_calc
    = long_seq_tm(sa->trimmed_seq, ppair->left->start,
                  ppair->right->start - ppair->left->start + 1,
                  /* TO DO -- skewed, it would be better to not use p_args elements here */
                  pa->p_args.salt_conc,
                  pa->p_args.divalent_conc,
                  pa->p_args.dntp_conc,
                  pa->p_args.dmso_conc,
                  pa->p_args.dmso_fact,
                  pa->p_args.formamide_conc);
  ppair->product_tm = tm_calc.Tm;

  PROGRAM_CHECK(ppair->product_tm != OLIGOTM_ERROR);

  /* t_opt_a: optimal annealing temperature, equation (i) in Rychlik et al.
     (1990), Nucleic Acids Res 18:6409-12 */
  min_oligo_tm
    = ppair->left->temp > ppair->right->temp ? ppair->right->temp : ppair->left->temp;
  ppair->product_tm_oligo_tm_diff = ppair->product_tm - min_oligo_tm;
  ppair->t_opt_a  = 0.3 * min_oligo_tm + 0.7 * ppair->product_tm - 14.9;

  if (pa->product_min_tm > PR_DEFAULT_PRODUCT_MIN_TM
      && ppair->product_tm < pa->product_min_tm) {
    if (update_stats) { pair_expl->low_tm++; }
    if (!must_use) return PAIR_FAILED;
  }

  if (pa->product_max_tm < PR_DEFAULT_PRODUCT_MAX_TM
      && ppair->product_tm > pa->product_max_tm) {
    if (update_stats) { pair_expl->high_tm++; }
    if (!must_use) return PAIR_FAILED;
  }

  ppair->diff_tm = fabs(retval->fwd.oligo[m].temp - retval->rev.oligo[n].temp);
  if (ppair->diff_tm > pa->max_diff_tm) {
    if (update_stats) { pair_expl->temp_diff++; }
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
 * various elements of *ppair, and also calculates some key EXPENSIVE
 * parameters for individual primers if they have not been set yet.
 */
static int
characterize_pair(p3retval *retval,
                  const p3_global_settings *pa,
                  const seq_args *sa,
                  int m, int n, int int_num,
                  primer_pair *ppair,
                  const dpal_arg_holder *dpal_arg_to_use,
                  const thal_arg_holder *thal_arg_to_use,
                  int update_stats) {
  char s1[THAL_MAX_ALIGN+1], s2[THAL_MAX_ALIGN+1],
    s1_rev[THAL_MAX_ALIGN+1], s2_rev[THAL_MAX_ALIGN+1];
  double compl_end;
  pair_stats *pair_expl = &retval->best_pairs.expl;
  int must_use = ppair->must_use;
  int newly_checked;  /* a mispriming check ran in this call */
  int overhang_len;
  const thal_args *thal_args_for_template_mispriming
    = use_end_for_th_template_mispriming
    ? thal_arg_to_use->end1
    : thal_arg_to_use->any;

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

  /* s1 is the left primer and s2_rev the right primer, both 5' to 3' with
     their overhangs; s1_rev and s2 are their reverse complements. So s2 reads
     like the template at the site of the right primer. */
  if (NULL != sa->overhang_left) {
    overhang_len = strlen(sa->overhang_left);
    strcpy(s1, sa->overhang_left);
    _pr_shift_substr(sa->trimmed_seq,
                     retval->fwd.oligo[m].start,
                     retval->fwd.oligo[m].length,
                     overhang_len,
                     s1);
  } else {
    _pr_substr(sa->trimmed_seq,
               retval->fwd.oligo[m].start,
               retval->fwd.oligo[m].length,
               s1);
  }
  _pr_substr(sa->trimmed_seq,
             retval->rev.oligo[n].start - retval->rev.oligo[n].length + 1,
             retval->rev.oligo[n].length,
             s2);
  if (NULL != sa->overhang_right) {
    overhang_len = strlen(sa->overhang_right);
    _pr_shift_substr(sa->overhang_right_rv, 0, overhang_len, retval->rev.oligo[n].length, s2);
  }
  p3_reverse_complement(s1, s1_rev);
  p3_reverse_complement(s2, s2_rev);

  if (retval->fwd.oligo[m].self_any == ALIGN_SCORE_UNDEF
      && pa->thermodynamic_oligo_alignment==0) {
    /* We have not yet computed the 'self_any' parameter,
       which is an estimate of self primer-dimer and secondary
       structure propensity. */
    oligo_compl(&retval->fwd.oligo[m], &pa->p_args,
                &retval->fwd.expl, dpal_arg_to_use, s1, s1_rev);

    if (!OK_OR_MUST_USE(&retval->fwd.oligo[m])) {
      pair_expl->considered--;
      return PAIR_FAILED;
    }
  }
   /* Thermodynamic approach, fwd-primer */
   if (retval->fwd.oligo[m].self_any == ALIGN_SCORE_UNDEF 
       && pa->thermodynamic_oligo_alignment==1) {
      oligo_compl_thermod(&retval->fwd.oligo[m], &pa->p_args,
                          &retval->fwd.expl, thal_arg_to_use, s1, s1);
      
      if (!OK_OR_MUST_USE(&retval->fwd.oligo[m])) {
         pair_expl->considered--;
         return PAIR_FAILED;
      }
   }   
   if (retval->fwd.oligo[m].hairpin_th == ALIGN_SCORE_UNDEF 
       && pa->thermodynamic_oligo_alignment==1) {
      oligo_hairpin(&retval->fwd.oligo[m], &pa->p_args,
                          &retval->fwd.expl, thal_arg_to_use, s1);
      if (!OK_OR_MUST_USE(&retval->fwd.oligo[m])) {
         pair_expl->considered--;
         return PAIR_FAILED;
      }
   }
   
   /* End of thermodynamic approach */
   
  if (retval->rev.oligo[n].self_any == ALIGN_SCORE_UNDEF && pa->thermodynamic_oligo_alignment==0) {
    oligo_compl(&retval->rev.oligo[n], &pa->p_args,
                &retval->rev.expl, dpal_arg_to_use, s2_rev, s2);

    if (!OK_OR_MUST_USE(&retval->rev.oligo[n])) {
      pair_expl->considered--;
      return PAIR_FAILED;
    }
  }
   /* Thermodynamic approach */
   if (retval->rev.oligo[n].self_any == ALIGN_SCORE_UNDEF && pa->thermodynamic_oligo_alignment==1) {
      oligo_compl_thermod(&retval->rev.oligo[n], &pa->p_args,
                          &retval->rev.expl, thal_arg_to_use, s2_rev, s2_rev);
      
      if (!OK_OR_MUST_USE(&retval->rev.oligo[n])) {
         pair_expl->considered--;
         return PAIR_FAILED;
      }  
   }
   if (retval->rev.oligo[n].hairpin_th == ALIGN_SCORE_UNDEF && pa->thermodynamic_oligo_alignment==1) {
      oligo_hairpin(&retval->rev.oligo[n], &pa->p_args,
                    &retval->rev.expl, thal_arg_to_use, s2_rev);
      if (!OK_OR_MUST_USE(&retval->rev.oligo[n])) {
         pair_expl->considered--;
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
  if (retval->fwd.oligo[m].repeat_sim.score == NULL) {
    /* We have not yet checked the oligo against the repeat library. */
    oligo_repeat_library_mispriming(&retval->fwd.oligo[m], pa, sa, OT_LEFT,
                                    &retval->fwd.expl,dpal_arg_to_use, &retval->glob_err);
    newly_checked = 1;
  }
  if (OK_OR_MUST_USE(&retval->fwd.oligo[m])
      && retval->fwd.oligo[m].template_mispriming == ALIGN_SCORE_UNDEF) {
    oligo_template_mispriming(&retval->fwd.oligo[m], pa, sa, OT_LEFT,
                              &retval->fwd.expl,
                              dpal_arg_to_use->local_end,
                              thal_args_for_template_mispriming);
    if (retval->fwd.oligo[m].template_mispriming != ALIGN_SCORE_UNDEF) {
      newly_checked = 1;
    }
  }
  if (newly_checked && !OK_OR_MUST_USE(&retval->fwd.oligo[m])) {
    pair_expl->considered--;
    return PAIR_FAILED;
  }

  newly_checked = 0;
  if (retval->rev.oligo[n].repeat_sim.score == NULL) {
    oligo_repeat_library_mispriming(&retval->rev.oligo[n], pa, sa, OT_RIGHT,
                                    &retval->rev.expl, dpal_arg_to_use, &retval->glob_err);
    newly_checked = 1;
  }
  if (OK_OR_MUST_USE(&retval->rev.oligo[n])
      && retval->rev.oligo[n].template_mispriming == ALIGN_SCORE_UNDEF) {
    oligo_template_mispriming(&retval->rev.oligo[n], pa, sa, OT_RIGHT,
                              &retval->rev.expl,
                              dpal_arg_to_use->local_end,
                              thal_args_for_template_mispriming);
    if (retval->rev.oligo[n].template_mispriming != ALIGN_SCORE_UNDEF) {
      newly_checked = 1;
    }
  }
  if (newly_checked && !OK_OR_MUST_USE(&retval->rev.oligo[n])) {
    pair_expl->considered--;
    return PAIR_FAILED;
  }
   
  /* End of mispriming of _individual_ primers to template and
     to repeat libraries. */
  /* ============================================================= */


  /* ============================================================= */
  /* The pair limits for library and template mispriming only add
     values of the single primers, which are known here. Check them
     before the expensive pair alignments below. */
  if ((ppair->repeat_sim = pair_repeat_sim(ppair, pa))
      > pa->pair_repeat_compl) {
    if (update_stats) { pair_expl->repeat_sim++; }
    if (!must_use) return PAIR_FAILED;
  }
  /* ============================================================= */


  /* ============================================================= */
  /* Calculate _pair_ mispriming, if necessary. */
 
   if (pa->thermodynamic_template_alignment == 0) {
     if (!_pr_need_pair_template_mispriming(pa))
        ppair->template_mispriming = ALIGN_SCORE_UNDEF;
     else {
        PROGRAM_CHECK(ppair->left->template_mispriming != ALIGN_SCORE_UNDEF);
        PROGRAM_CHECK(ppair->left->template_mispriming_r != ALIGN_SCORE_UNDEF);
        PROGRAM_CHECK(ppair->right->template_mispriming != ALIGN_SCORE_UNDEF);
        PROGRAM_CHECK(ppair->right->template_mispriming_r != ALIGN_SCORE_UNDEF);
        /* Only primers on opposite strands can give a product: both
           on the strand they bind at their own site (template_mispriming),
           or both on the other strand (template_mispriming_r). */
        ppair->template_mispriming =
           ppair->left->template_mispriming + ppair->right->template_mispriming;
        if ((ppair->left->template_mispriming_r + ppair->right->template_mispriming_r)
             > ppair->template_mispriming) {
           ppair->template_mispriming
           = ppair->left->template_mispriming_r + ppair->right->template_mispriming_r;
        }

        if (pa->pair_max_template_mispriming >= 0.0
             && ppair->template_mispriming > pa->pair_max_template_mispriming) {
            if (update_stats) { pair_expl->template_mispriming++; }
            if (!must_use) return PAIR_FAILED;
        }
     }
   } else { /* thermodynamic approach */
     if (!_pr_need_pair_template_mispriming_thermod(pa))
       ppair->template_mispriming = ALIGN_SCORE_UNDEF;
     else {
       PROGRAM_CHECK(ppair->left->template_mispriming != ALIGN_SCORE_UNDEF);
       PROGRAM_CHECK(ppair->left->template_mispriming_r != ALIGN_SCORE_UNDEF);
       PROGRAM_CHECK(ppair->right->template_mispriming != ALIGN_SCORE_UNDEF);
       PROGRAM_CHECK(ppair->right->template_mispriming_r != ALIGN_SCORE_UNDEF);
       /* Only primers on opposite strands can give a product, see the
          dpal branch above */
       ppair->template_mispriming =
           ppair->left->template_mispriming + ppair->right->template_mispriming;
       if ((ppair->left->template_mispriming_r + ppair->right->template_mispriming_r)
             > ppair->template_mispriming) {
           ppair->template_mispriming
           = ppair->left->template_mispriming_r + ppair->right->template_mispriming_r;
       }

       if (pa->pair_max_template_mispriming_th >= 0.0
           && ppair->template_mispriming > pa->pair_max_template_mispriming_th) {
            if (update_stats) {
               pair_expl->template_mispriming++;
            }
            if (!must_use) return PAIR_FAILED;
       }
     }
   }
      
   /* End of calculating _pair_ mispriming if necessary. */
   /* ============================================================= */


  /* ============================================================= */
  /*
   * Similarity between s1 and s2 is equivalent to complementarity between
   * s2's complement and s1.  (Both s1 and s2 are taken from the same strand.)
   */
   if(pa->thermodynamic_oligo_alignment==0) {
      ppair->compl_any = align(s1, s2, dpal_arg_to_use->local);
      if (ppair->compl_any > pa->pair_compl_any) {
         if (update_stats) { pair_expl->compl_any++; }
         if (!must_use) return PAIR_FAILED;
      }

      ppair->compl_end = align(s1, s2, dpal_arg_to_use->end);
      if (ppair->compl_end > pa->pair_compl_end) {
         if (update_stats) { pair_expl->compl_end++; }
         if (!must_use) return PAIR_FAILED;
      }
   } else {
      /* thermodynamical approach */
      ppair->compl_any = align_thermod(s1, s2_rev, thal_arg_to_use->any);
      if (ppair->compl_any > pa->pair_compl_any_th) {
         if (update_stats) {
            pair_expl->compl_any++;
         }
         if (!must_use) return PAIR_FAILED;
      }
      ppair->compl_end = align_thermod(s1, s2_rev, thal_arg_to_use->end1);
      compl_end        = align_thermod(s1, s2_rev, thal_arg_to_use->end2);
      if (ppair->compl_end < compl_end) {
         ppair->compl_end = compl_end;
      }
      if (ppair->compl_end > pa->pair_compl_end_th) {
         if (update_stats) {
            pair_expl->compl_end++;
         }
         if (!must_use) return PAIR_FAILED;
      }
   }

  /* The alignment above ends at the 3' end of the left primer, this one at
     the 3' end of the right primer. The higher score counts, as with end1 and
     end2 in the thermodynamic branch. */
  if (pa->thermodynamic_oligo_alignment==0 && (compl_end = align(s2_rev, s1_rev, dpal_arg_to_use->end))
      > ppair->compl_end) {
    /* A pair that is used anyway was already counted above. */
    if (compl_end > pa->pair_compl_end
        && ppair->compl_end <= pa->pair_compl_end) {
      if (update_stats) { pair_expl->compl_end++; }
      if (!must_use) return PAIR_FAILED;
    }
    ppair->compl_end = compl_end;
  }

  return PAIR_OK;
} /* characterize_pair */


/* Set h->position_penalty of a primer from the distance of its 3' end to the
   target: outside_penalty for each base between them, or inside_penalty for
   each base from the near end of the target to the 3' end. The penalty is
   marked as infinite (and is 0) if the 3' end lies beyond the target, or
   inside it without PRIMER_INSIDE_PENALTY. Reads only the first target: call
   it for records with exactly one. */
static void
compute_position_penalty(const p3_global_settings *pa,
                         const seq_args *sa,
                         primer_rec *h,
                         oligo_type o_type)
{
  int three_prime_base;
  int inside_flag = 0;
  int target_begin, target_end;

  target_begin = sa->tar2.pairs[0][0];
  target_end = target_begin + sa->tar2.pairs[0][1] - 1;

  three_prime_base = OT_LEFT == o_type
    ? h->start + h->length - 1 : h->start - h->length + 1;
  bf_set_infinite_pos_penalty(h,1);
  h->position_penalty = 0.0;

  if (OT_LEFT == o_type) {
    if (three_prime_base <= target_end) {
      bf_set_infinite_pos_penalty(h,0);
      if (three_prime_base < target_begin)
        h->position_penalty = target_begin - three_prime_base - 1;
      else {
        h->position_penalty = three_prime_base - target_begin + 1;
        inside_flag = 1;
      }
    }
  } else { /* OT_RIGHT == o_type */
    if (three_prime_base >= target_begin) {
      bf_set_infinite_pos_penalty(h,0);
      if (three_prime_base > target_end) {
        h->position_penalty = three_prime_base - target_end - 1;
      } else {
        h->position_penalty = target_end - three_prime_base + 1;
        inside_flag = 1;
      }
    }
  }
  if (!inside_flag) {
    h->position_penalty *= pa->outside_penalty;
  } else if (pa->inside_penalty == PR_INFINITE_POSITION_PENALTY) {
    /* Overlap with the target is not allowed */
    h->position_penalty = 0.0;
    bf_set_infinite_pos_penalty(h,1);
  } else {
    h->position_penalty *= pa->inside_penalty;
  }
}

/* Return 1 if the pair spans one of the targets in sa->tar2, otherwise 0. The
   3' ends decide, for the right primer its leftmost base: neither may lie
   beyond the far end of the target, so a primer may overlap the target. The
   3' end of the left primer must lie left of that of the right one. */
static int
pair_spans_target(const primer_pair *pair, const seq_args *sa)
{
  int i;
  int last_of_left = pair->left->start + pair->left->length - 1;
  int first_of_right = pair->right->start - pair->right->length + 1;
  int target_first, target_last;
  for (i = 0; i < sa->tar2.count; i++) {
    target_first = sa->tar2.pairs[i][0];
    target_last = target_first + sa->tar2.pairs[i][1] - 1;
    if (last_of_left <= target_last
        && first_of_right >= target_first
        && last_of_left < first_of_right)
      return 1;
  }
  return 0;
}

/* Return the penalty of a pair, the weighted sum of its deviations from the
   optimum. The fields called quality are penalties, too: smaller is better.
   The pair must have passed characterize_pair(), and ppair->intl must be set
   if an internal oligo is picked. No term may be negative: the pair search
   stops when the penalties of the primers alone are too high. */
static double
obj_fn(const p3_global_settings *pa, primer_pair *ppair)
{
  double sum;
  double lower_tm;

  sum = 0.0;
  lower_tm = ppair->right->temp;
  if(ppair->left->temp < ppair->right->temp) lower_tm = ppair->left->temp;
     
  if(pa->pr_pair_weights.primer_quality)
    sum += pa->pr_pair_weights.primer_quality * (ppair->left->quality + ppair->right->quality);

  if(pa->pr_pair_weights.io_quality && pa->pick_right_primer
     && pa->pick_left_primer && pa->pick_internal_oligo)
    sum += pa->pr_pair_weights.io_quality * ppair->intl->quality;

  if(pa->pr_pair_weights.diff_tm)
    sum += pa->pr_pair_weights.diff_tm * ppair->diff_tm;

  if (pa->thermodynamic_oligo_alignment==0) {
    if (pa->pr_pair_weights.compl_any)
      sum += pa->pr_pair_weights.compl_any * ppair->compl_any;
    if (pa->pr_pair_weights.compl_end)
      sum += pa->pr_pair_weights.compl_end * ppair->compl_end;
  } else if (pa->thermodynamic_oligo_alignment==1) {

    /* The same formula as in p_obj_fn(), with the lower Tm of the two
       primers */
    if (pa->pr_pair_weights.compl_any_th && ((lower_tm - pa->pr_pair_weights.temp_cutoff) <= ppair->compl_any))
      sum += pa->pr_pair_weights.compl_any_th * (ppair->compl_any - (lower_tm - pa->pr_pair_weights.temp_cutoff - 1.0));
    if (pa->pr_pair_weights.compl_any_th && ((lower_tm - pa->pr_pair_weights.temp_cutoff) > ppair->compl_any))
      sum += pa->pr_pair_weights.compl_any_th * (1/(lower_tm - pa->pr_pair_weights.temp_cutoff + 1.0 - ppair->compl_any));
   
    if (pa->pr_pair_weights.compl_end_th && ((lower_tm - pa->pr_pair_weights.temp_cutoff) <= ppair->compl_end))
      sum += pa->pr_pair_weights.compl_end_th * (ppair->compl_end - (lower_tm - pa->pr_pair_weights.temp_cutoff - 1.0));
    if (pa->pr_pair_weights.compl_end_th && ((lower_tm - pa->pr_pair_weights.temp_cutoff) > ppair->compl_end))
      sum += pa->pr_pair_weights.compl_end_th * (1/(lower_tm - pa->pr_pair_weights.temp_cutoff + 1.0 - ppair->compl_end));
  } else {
    PROGRAM_ERROR("illegal value for thermodynamic_oligo_alignment");
  }

  /* A negative PRIMER_PRODUCT_OPT_TM sets no optimum: the product Tm
     weights are ignored then. */
  if (pa->product_opt_tm >= 0) {
    if (pa->pr_pair_weights.product_tm_lt && ppair->product_tm < pa->product_opt_tm) {
      sum += pa->pr_pair_weights.product_tm_lt *
        (pa->product_opt_tm - ppair->product_tm);
    }

    if (pa->pr_pair_weights.product_tm_gt && ppair->product_tm > pa->product_opt_tm) {
      sum += pa->pr_pair_weights.product_tm_gt *
        (ppair->product_tm - pa->product_opt_tm);
    }
  }

  /* A PRIMER_PRODUCT_OPT_SIZE of 0 or below means that there is no
     optimum product size: the size weights are not used then. */
  if (pa->product_opt_size > 0) {
    if (pa->pr_pair_weights.product_size_lt &&
        ppair->product_size < pa->product_opt_size) {
      sum += pa->pr_pair_weights.product_size_lt *
        (pa->product_opt_size - ppair->product_size);
    }

    if (pa->pr_pair_weights.product_size_gt &&
        ppair->product_size > pa->product_opt_size) {
      sum += pa->pr_pair_weights.product_size_gt *
        (ppair->product_size - pa->product_opt_size);
    }
  }

  if(pa->pr_pair_weights.repeat_sim)
    sum += pa->pr_pair_weights.repeat_sim * ppair->repeat_sim;

  if (pa->pr_pair_weights.template_mispriming && pa->thermodynamic_template_alignment==0) {
    PROGRAM_CHECK(ppair->template_mispriming >= 0.0);
    sum += pa->pr_pair_weights.template_mispriming * ppair->template_mispriming;
  }
  if (pa->pr_pair_weights.template_mispriming_th && pa->thermodynamic_template_alignment==1) {
      PROGRAM_CHECK(ppair->template_mispriming >= 0.0);
      if((lower_tm - pa->pr_pair_weights.temp_cutoff) <= ppair->template_mispriming)
        sum += pa->pr_pair_weights.template_mispriming_th * 
        (ppair->template_mispriming - (lower_tm - pa->pr_pair_weights.temp_cutoff - 1.0));
      if((lower_tm - pa->pr_pair_weights.temp_cutoff) > ppair->template_mispriming)
        sum += pa->pr_pair_weights.template_mispriming_th *
        (1/(lower_tm - pa->pr_pair_weights.temp_cutoff + 1.0 - ppair->template_mispriming));
   }
   PROGRAM_CHECK(sum >= 0.0);
   return sum;
}

/* End choose_primers() if dpal() failed: out of memory, or a program error,
   because every other failure is a bug in the call, such as a NULL sequence.
   Illegal characters are no failure: set_dpal_args() turns that check off. */
static void
check_dpal_result(const dpal_results *r)
{
  if (r->score == DPAL_ERROR_SCORE) {
    if (errno == ENOMEM) {
      longjmp(_jmp_buf, 1);
    }
    program_error(r->msg);
  }
}

/* Return the score of the best alignment of s1 and s2 by dpal, 1 per matching
   base and never below 0. dpal looks for similar bases: to ask whether two
   oligos bind to each other, pass the reverse complement of one of them. An
   error ends choose_primers(), see check_dpal_result(). */
static double
align(const char *s1,
      const char *s2,
      const dpal_args *a) {
   dpal_results r;
  dpal((const unsigned char *) s1, (const unsigned char *) s2, a, DPM_FAST, &r);
  check_dpal_result(&r);
  return ((r.score < 0.0) ? 0.0 : r.score / PR_ALIGN_SCORE_PRECISION);
}

/* Replace *loc by a copy of new_string and free the old string. Returns 1 if
   memory runs out; then *loc is NULL. */
static int
_set_string(char **loc, const char *new_string) {
  if (*loc) {
    free(*loc);
  }
  if (!(*loc = (char *) malloc(strlen(new_string) + 1)))
    return 1; /* ENOMEM */
  strcpy(*loc, new_string);
  return 0;
}

/* Return the melting temperature in C, never below 0, of the most stable
   structure of s1 and s2 by thal(). thal() looks for complementary bases:
   unlike for align(), pass both oligos as they are, 5' to 3', and for a
   hairpin the same one twice. An error ends choose_primers(), see
   handle_thal_error(). */
static double
align_thermod(const char *s1,
              const char *s2,
              const thal_args *a) 
{  
   thal_results r;
   thal((const unsigned char *) s1, (const unsigned char *) s2, a, THL_FAST, &r);
   if (r.temp == THAL_ERROR_SCORE) {
     handle_thal_error(&r);
   }
   /* Extreme thermodynamic parameters can give a Tm that is NaN or
      infinite: an error of this record */
   if (!isfinite(r.temp)) {
     snprintf(r.msg, sizeof(r.msg), "Thermodynamic alignment gave no "
              "finite melting temperature; check the thermodynamic "
              "parameters");
     errno = 0; /* not out of memory, see handle_thal_error() */
     handle_thal_error(&r);
   }
   return ((r.temp < 0.0) ? 0.0 : (double) (r.temp));
}

/* Called when thal() returned THAL_ERROR_SCORE or a Tm that is not finite.
   Does not return: jumps back to choose_primers(), which reports out of
   memory or, for any other error, a per sequence error with the message
   in r. */
static void
handle_thal_error(const thal_results *r)
{
  if (errno == ENOMEM) {
    longjmp(_jmp_buf, 1);
  }
  /* Save the error string */
  if (!_set_string(&thermodynamic_alignment_length_error_msg, r->msg)) {
    thermodynamic_alignment_length_error = 1;
  }
  longjmp(_jmp_buf, 1);
}

/* Free the secondary structure strings for selected primers */
void
destroy_secondary_structures(const p3_global_settings *pa,
                             p3retval *retval) {
  /* Number of oligos or pairs that are printed */
  int num_print;
  if (pa == NULL || retval == NULL) {
    return;
  }

  /* Do we have a list of primers or pairs? */
  if (retval->output_type == primer_list) {
    /* For Primer Lists: Figure out how many primers are in
     * the array that can be printed. If more than needed,
     * set it to the number requested. */

    /* Get how many primers should be max. printed */
    num_print = pa->num_return;
    if (num_print > retval->fwd.num_elem) {
      num_print = retval->fwd.num_elem;
    }
    for (int i = 0 ; i < num_print ; i++) {
      destroy_primer_sec_struct(&retval->fwd.oligo[i]);
    }
    num_print = pa->num_return;
    if (num_print > retval->rev.num_elem) {
      num_print = retval->rev.num_elem;
    }
    for (int i = 0 ; i < num_print ; i++) {
      destroy_primer_sec_struct(&retval->rev.oligo[i]);
    }
    num_print = pa->num_return;
    if (num_print > retval->intl.num_elem) {
      num_print = retval->intl.num_elem;
    }
    for (int i = 0 ; i < num_print ; i++) {
      destroy_primer_sec_struct(&retval->intl.oligo[i]);
    }
  } else {
    /* Get how many pairs are printed */
    num_print = retval->best_pairs.num_pairs;
    for (int i = 0 ; i < num_print ; i++) {
      destroy_primer_sec_struct(retval->best_pairs.pairs[i].left);
      destroy_primer_sec_struct(retval->best_pairs.pairs[i].right);
      destroy_pair_sec_struct(&retval->best_pairs.pairs[i]);
      if (retval->intl.num_elem > 0) {
        destroy_primer_sec_struct(retval->best_pairs.pairs[i].intl);
      }
    }
  }
}

static void
destroy_primer_sec_struct(primer_rec *p_rec) {
  if (NULL == p_rec) return;
  if (p_rec->self_any_struct != NULL) {
    free(p_rec->self_any_struct);
    p_rec->self_any_struct = NULL;
  }
  if (p_rec->self_end_struct != NULL) {
    free(p_rec->self_end_struct);
    p_rec->self_end_struct = NULL;
  }
  if (p_rec->hairpin_struct != NULL) {
    free(p_rec->hairpin_struct);
    p_rec->hairpin_struct = NULL;
  }
  if (p_rec->template_mispriming_struct != NULL) {
    free(p_rec->template_mispriming_struct);
    p_rec->template_mispriming_struct = NULL;
  }
  if (p_rec->template_mispriming_r_struct != NULL) {
    free(p_rec->template_mispriming_r_struct);
    p_rec->template_mispriming_r_struct = NULL;
  }
}

static void
destroy_pair_sec_struct(primer_pair *ppair) {
  if (NULL == ppair) return;
  if (ppair->compl_any_struct != NULL) {
    free(ppair->compl_any_struct);
    ppair->compl_any_struct = NULL;
  }
  if (ppair->compl_end_struct != NULL) {
    free(ppair->compl_end_struct);
    ppair->compl_end_struct = NULL;
  }
}

/* Store a drawing: *base takes over inp, which is malloc'ed or NULL, and
   frees the drawing that it held before. */
static void
save_overwrite_sec_struct(char **base, char *inp) {
  if (*base != NULL) {
    free(*base);
  }
  *base = inp;
}

/* For thermodynamic template mispriming of a left or right primer:
   the oligo as it is aligned (oseq), the template strand that contains
   the oligo's own site (target, with the site at
   [*site_first, *site_last]) and the other strand (target_r).
   first and last are the oligo's positions in sa->trimmed_seq.
   Used for the score and for the structure, so that both look at
   the same sequences. */
static void
thermod_template_targets(const seq_args *sa, oligo_type l,
                         int first, int last,
                         const char *s, const char *s_r,
                         const char **oseq, char **target, char **target_r,
                         int *site_first, int *site_last)
{
  int seqlen = strlen(sa->upcased_seq);

  *site_first = sa->incl_s + first;
  *site_last = sa->incl_s + last;
  if (l == OT_RIGHT) {
    *oseq = s_r;
    *target = sa->upcased_seq;
    *target_r = sa->upcased_seq_r;
  } else {
    *oseq = s;
    *target = sa->upcased_seq_r;
    *target_r = sa->upcased_seq;
    /* Positions in the reverse complement count from the other end. */
    int tmp = (seqlen - *site_last) - 1;
    *site_last = (seqlen - *site_first) - 1;
    *site_first = tmp;
  }
}

/* thal() on the first len bases of seq */
static void
thal_on_part(const char *oseq, const char *seq, int len,
             const thal_args *a, thal_mode tmode, thal_results *r)
{
  char *part = (char *) pr_safe_malloc(len + 1);
  memcpy(part, seq, len);
  part[len] = '\0';
  r->sec_struct = NULL;
  thal((const unsigned char *) oseq, (const unsigned char *) part, a, tmode, r);
  free(part);
}

/* Structure of the best thermodynamic alignment of oseq to the first
   len bases of part. *temp receives the score of the whole part, as
   align_thermod() computes it, but without setting negative values to
   0. Returns NULL if there is no structure.
   A drawing of the whole part would be as long as the template, so
   only the region around the binding site is drawn: one oligo length
   plus one loop on either side of it at first, widened until it gives
   the same score as the whole part. The caller frees the string. */
static char *
template_part_struct_th(const char *oseq, const char *part, int len,
                        const thal_args *a, double *temp)
{
  thal_results r;
  int center, margin, from, to;

  *temp = -DBL_MAX;
  if (len <= 0) return NULL;
  thal_on_part(oseq, part, len, a, THL_FAST, &r);
  if (r.temp == THAL_ERROR_SCORE) {
    handle_thal_error(&r);
  }
  if (r.align_end_2 < 1) {
    return NULL;
  }
  *temp = r.temp;

  /* thal reads the second sequence from its 3' end, so align_end_2
     counts from the end: the terminal base pair is at len - align_end_2 */
  center = len - r.align_end_2;
  for (margin = (int) strlen(oseq) + a->maxLoop; ; margin *= 2) {
    from = (center - margin > 0) ? center - margin : 0;
    to = (center + margin + 1 < len) ? center + margin + 1 : len;
    thal_on_part(oseq, part + from, to - from, a, THL_STRUCT, &r);
    if (r.temp == THAL_ERROR_SCORE) {
      free(r.sec_struct);
      handle_thal_error(&r);
    }
    if (fabs(r.temp - *temp) < 1e-6 || (from == 0 && to == len))
      return r.sec_struct;
    free(r.sec_struct);
  }
}

/* Fill template_mispriming_struct and template_mispriming_r_struct of
   a left or right primer. Like the other structures, only for values
   above 0 (align_thermod() reports a negative Tm as 0). */
static void
recalc_template_mispriming_struct_th(primer_rec *h, oligo_type l,
                                     const seq_args *sa,
                                     const thal_args *a)
{
  char s[MAX_PRIMER_LENGTH+1], s_r[MAX_PRIMER_LENGTH+1];
  const char *oseq;
  char *target, *target_r, *st3;
  int first, last, site_first, site_last, seqlen;
  double t5, t3;

  oligo_compute_sequence_and_reverse(h, sa, l, &first, &last, s, s_r);
  thermod_template_targets(sa, l, first, last, s, s_r, &oseq, &target,
                           &target_r, &site_first, &site_last);
  seqlen = strlen(target);

  if (h->template_mispriming > 0.0) {
    /* check the template 5' and 3' around the oligo's binding site. h
       owns the first structure at once: if memory runs out for the second
       one, it is not lost. */
    save_overwrite_sec_struct(&h->template_mispriming_struct,
                              template_part_struct_th(oseq, target,
                                                      site_first, a, &t5));
    st3 = template_part_struct_th(oseq, target + site_last + 1,
                                  seqlen - site_last - 1, a, &t3);
    if (t5 > t3) {
      free(st3);
    } else {
      save_overwrite_sec_struct(&h->template_mispriming_struct, st3);
    }
  }
  if (h->template_mispriming_r > 0.0)
    save_overwrite_sec_struct(&h->template_mispriming_r_struct,
                              template_part_struct_th(oseq, target_r, 
                                                      seqlen, a, &t5));
}

/* Calculate the secondary structures for selected primers */
static void
recalc_secondary_structures(const p3_global_settings *pa,
                            const seq_args *sa,
                            const dpal_arg_holder *dpal_arg_to_use,
                            const thal_arg_holder *thal_arg_to_use,
                            const thal_arg_holder *thal_oligo_arg_to_use,
                            p3retval *retval) {
  /* Number of oligos or pairs that are printed */
  int num_print;

  /* Do we have a list of primers or pairs? */
  if (retval->output_type == primer_list) {
    /* For Primer Lists: Figure out how many primers are in
     * the array that can be printed. If more than needed,
     * set it to the number requested. */

    /* Get how many primers should be max. printed */
    num_print = pa->num_return;
    if (num_print > retval->fwd.num_elem) {
      num_print = retval->fwd.num_elem;
    }
    for (int i = 0 ; i < num_print ; i++) {
      recalc_primer_sec_struct(&retval->fwd.oligo[i],0,pa,sa,dpal_arg_to_use,thal_arg_to_use);
    }
    num_print = pa->num_return;
    if (num_print > retval->rev.num_elem) {
      num_print = retval->rev.num_elem;
    }
    for (int i = 0 ; i < num_print ; i++) {
      recalc_primer_sec_struct(&retval->rev.oligo[i],1,pa,sa,dpal_arg_to_use,thal_arg_to_use);
    }
    num_print = pa->num_return;
    if (num_print > retval->intl.num_elem) {
      num_print = retval->intl.num_elem;
    }
    for (int i = 0 ; i < num_print ; i++) {
      recalc_primer_sec_struct(&retval->intl.oligo[i],2,pa,sa,dpal_arg_to_use,thal_oligo_arg_to_use);
    }
  } else {
    /* Get how many pairs are printed */
    num_print = retval->best_pairs.num_pairs;
    for (int i = 0 ; i < num_print ; i++) {
      recalc_primer_sec_struct(retval->best_pairs.pairs[i].left,0,pa,sa,dpal_arg_to_use,thal_arg_to_use);
      recalc_primer_sec_struct(retval->best_pairs.pairs[i].right,1,pa,sa,dpal_arg_to_use,thal_arg_to_use);
      recalc_pair_sec_struct(&retval->best_pairs.pairs[i],pa,sa,dpal_arg_to_use,thal_arg_to_use);
      if (retval->intl.num_elem > 0) {
        recalc_primer_sec_struct(retval->best_pairs.pairs[i].intl,2,pa,sa,dpal_arg_to_use,thal_oligo_arg_to_use);
      }
    }
  }
}

/* Draw the structures of an oligo for the _STRUCT tags, if their value is
   above 0: dimers with itself, hairpin and, for primers, template mispriming.
   For dimers and hairpin the value of the drawing replaces the one of the
   search, so a difference between them shows up in the output. */
static void
recalc_primer_sec_struct(primer_rec *p_rec,
                         const int primer_type, /* left 0, right 1, intl 2 */
                         const p3_global_settings *pa,
                         const seq_args *sa,
                         const dpal_arg_holder *dpal_arg_to_use,
                         const thal_arg_holder *thal_arg_to_use) {
  char s1[THAL_MAX_ALIGN+1], s1_rev[THAL_MAX_ALIGN+1];
  int overhang_len;
  /* s1 is the oligo as it is printed, 5' to 3', a primer with its overhang;
     s1_rev is its reverse complement */
  if (primer_type == 0) {  /*left */
    if (NULL != sa->overhang_left) {
      overhang_len = strlen(sa->overhang_left);
      strcpy(s1, sa->overhang_left);
      _pr_shift_substr(sa->trimmed_seq, p_rec->start, p_rec->length,
                       overhang_len, s1);
    } else {
      _pr_substr(sa->trimmed_seq, p_rec->start, p_rec->length, s1);
    }
    p3_reverse_complement(s1, s1_rev);
  } else if (primer_type == 2) {  /* intl */
    /* s1 is the printed oligo: PRIMER_INTERNAL_REV_COMP_G_RICH may
       print the reverse complement of the template */
    if (p_rec->rev_comp) {
      _pr_substr(sa->trimmed_seq, p_rec->start, p_rec->length, s1_rev);
      p3_reverse_complement(s1_rev, s1);
    } else {
      _pr_substr(sa->trimmed_seq, p_rec->start, p_rec->length, s1);
      p3_reverse_complement(s1, s1_rev);
    }
  } else {  /* right */
    _pr_substr(sa->trimmed_seq, p_rec->start - p_rec->length + 1,
                 p_rec->length, s1_rev);

    if (NULL != sa->overhang_right) {
      overhang_len = strlen(sa->overhang_right);
      _pr_shift_substr(sa->overhang_right_rv, 0, overhang_len, p_rec->length, s1_rev);
    }
    p3_reverse_complement(s1_rev, s1);
  }
  
  if (pa->thermodynamic_oligo_alignment==0) {
    dpal_results any, end;
    if (p_rec->self_any > 0.0) {
      dpal((const unsigned char *) s1, (const unsigned char *) s1_rev, 
           dpal_arg_to_use->local, DPM_STRUCT, &any);
      check_dpal_result(&any);
      p_rec->self_any = any.score / PR_ALIGN_SCORE_PRECISION;
      save_overwrite_sec_struct(&p_rec->self_any_struct, any.sec_struct);
    }
    if (p_rec->self_end > 0.0) {
      dpal((const unsigned char *) s1, (const unsigned char *) s1_rev, 
           dpal_arg_to_use->end, DPM_STRUCT, &end);
      check_dpal_result(&end);
      p_rec->self_end = end.score / PR_ALIGN_SCORE_PRECISION;
      save_overwrite_sec_struct(&p_rec->self_end_struct, end.sec_struct);
    }
  }
  /* Thermodynamic approach */
  if (pa->thermodynamic_oligo_alignment==1) {
    thal_results any, end, hair;
    if (p_rec->self_any > 0.0 ) {
      thal((const unsigned char *) s1, (const unsigned char *) s1, 
           thal_arg_to_use->any, THL_STRUCT, &any);
      if (any.temp == THAL_ERROR_SCORE) {
        handle_thal_error(&any);
      }
      p_rec->self_any = any.temp;
      save_overwrite_sec_struct(&p_rec->self_any_struct, any.sec_struct);
    }
    if (p_rec->self_end > 0.0) {
      thal((const unsigned char *) s1, (const unsigned char *) s1, 
           thal_arg_to_use->end1, THL_STRUCT, &end);
      if (end.temp == THAL_ERROR_SCORE) {
        handle_thal_error(&end);
      }
      p_rec->self_end = end.temp;
      save_overwrite_sec_struct(&p_rec->self_end_struct, end.sec_struct);
    }
    if (p_rec->hairpin_th > 0.0 ) {
      thal((const unsigned char *) s1, (const unsigned char *) s1, 
            thal_arg_to_use->hairpin_th, THL_STRUCT, &hair);
      if (hair.temp == THAL_ERROR_SCORE) {
        handle_thal_error(&hair);
      }
      p_rec->hairpin_th = hair.temp;
      save_overwrite_sec_struct(&p_rec->hairpin_struct, hair.sec_struct);
    }
  }
  /* Template mispriming, thermodynamic approach; primers only */
  if (pa->thermodynamic_template_alignment == 1 && primer_type != 2
      && p_rec->template_mispriming != ALIGN_SCORE_UNDEF) {
    recalc_template_mispriming_struct_th(p_rec,
                                         primer_type == 0 ? OT_LEFT : OT_RIGHT, sa,
                                         use_end_for_th_template_mispriming
                                         ? thal_arg_to_use->end1
                                         : thal_arg_to_use->any);
  }
}

/* Draw the dimers of the two primers of a pair for the _STRUCT tags, if their
   value is above 0, and store the value of the drawing as well. The
   alignments are those of characterize_pair(); change both together. */
static void
recalc_pair_sec_struct(primer_pair *ppair,
                       const p3_global_settings *pa,
                       const seq_args *sa,
                       const dpal_arg_holder *dpal_arg_to_use,
                       const thal_arg_holder *thal_arg_to_use) {
  char s1[THAL_MAX_ALIGN+1], s1_rev[THAL_MAX_ALIGN+1];
  char s2[THAL_MAX_ALIGN+1], s2_rev[THAL_MAX_ALIGN+1];
  int overhang_len;

  /* The same sequences as in characterize_pair() */
  if (NULL != sa->overhang_left) {
    overhang_len = strlen(sa->overhang_left);
    strcpy(s1, sa->overhang_left);
    _pr_shift_substr(sa->trimmed_seq,
                     ppair->left->start,
                     ppair->left->length,
                     overhang_len,
                     s1);
  } else {
    _pr_substr(sa->trimmed_seq,
               ppair->left->start,
               ppair->left->length,
               s1);
  }
  _pr_substr(sa->trimmed_seq,
             ppair->right->start - ppair->right->length + 1,
             ppair->right->length,
             s2);
  if (NULL != sa->overhang_right) {
    overhang_len = strlen(sa->overhang_right);
    _pr_shift_substr(sa->overhang_right_rv, 0, overhang_len, ppair->right->length, s2);
  }
  p3_reverse_complement(s1, s1_rev);
  p3_reverse_complement(s2, s2_rev);

  if(pa->thermodynamic_oligo_alignment==0) {
    dpal_results any, end, end2;
    end2.sec_struct = NULL;
    if (ppair->compl_any > 0.0) {
      dpal((const unsigned char *) s1, (const unsigned char *) s2, dpal_arg_to_use->local, DPM_STRUCT, &any);
      check_dpal_result(&any);
      ppair->compl_any = any.score / PR_ALIGN_SCORE_PRECISION;
      save_overwrite_sec_struct(&ppair->compl_any_struct, any.sec_struct);
    }
    if (ppair->compl_end > 0.0) {
      dpal((const unsigned char *) s1, (const unsigned char *) s2, dpal_arg_to_use->end, DPM_STRUCT, &end);
      check_dpal_result(&end);
      ppair->compl_end = end.score / PR_ALIGN_SCORE_PRECISION;
      save_overwrite_sec_struct(&ppair->compl_end_struct, end.sec_struct);
      dpal((const unsigned char *) s2_rev, (const unsigned char *) s1_rev, dpal_arg_to_use->end, DPM_STRUCT, &end2);
      check_dpal_result(&end2);
      if (end2.score / PR_ALIGN_SCORE_PRECISION > ppair->compl_end){
        ppair->compl_end = end2.score / PR_ALIGN_SCORE_PRECISION;
        save_overwrite_sec_struct(&ppair->compl_end_struct, end2.sec_struct);
      } else {
        if (end2.sec_struct != NULL) {
          free(end2.sec_struct);
          end2.sec_struct = NULL;
        }
      }
    }
  } else {
    /* thermodynamical approach */
    thal_results any, end1, end2;
    any.sec_struct = NULL;
    end1.sec_struct = NULL;
    end2.sec_struct = NULL;
    if (ppair->compl_any > 0.0) {
      thal((const unsigned char *) s1, (const unsigned char *) s2_rev, thal_arg_to_use->any, THL_STRUCT, &any);
      if (any.temp == THAL_ERROR_SCORE) {
        handle_thal_error(&any);
      }
      ppair->compl_any = any.temp;
      save_overwrite_sec_struct(&ppair->compl_any_struct, any.sec_struct);
    }
    if (ppair->compl_end > 0.0) {
      thal((const unsigned char *) s1, (const unsigned char *) s2_rev, thal_arg_to_use->end1, THL_STRUCT, &end1);
      if (end1.temp == THAL_ERROR_SCORE) {
        handle_thal_error(&end1);
      }
      ppair->compl_end = end1.temp;
      save_overwrite_sec_struct(&ppair->compl_end_struct, end1.sec_struct);
      thal((const unsigned char *) s1, (const unsigned char *) s2_rev, thal_arg_to_use->end2, THL_STRUCT, &end2);
      if (end2.temp == THAL_ERROR_SCORE) {
        handle_thal_error(&end2);
      }
      if (ppair->compl_end < end2.temp) {
        ppair->compl_end = end2.temp;
        save_overwrite_sec_struct(&ppair->compl_end_struct, end2.sec_struct);
      } else {
        if (end2.sec_struct != NULL) {
          free(end2.sec_struct);
          end2.sec_struct = NULL;
        }
      }
    }
  }
}


/* Return 1 if sa->sequence has length bases from start (0-based) on,
   otherwise 0 */
static int
is_in_sequence(const seq_args *sa, int start, int length)
{
  if (NULL == sa->sequence) {
    return 0;
  }
  return start >= 0 && start <= (int) strlen(sa->sequence) - length;
}

/* See libprimer3.h for the next five functions. Each has its own static
   buffer. */
char *
pr_oligo_overhang_sequence(const seq_args *sa,
    const primer_rec *oligo)
{
  static P3_THREAD_LOCAL char s[THAL_MAX_ALIGN+1];
  int overhang_len;
  if (NULL == sa || NULL == oligo
      || !is_in_sequence(sa, sa->incl_s + oligo->start, oligo->length)) {
    return NULL;
  }
  if (NULL != sa->overhang_left) {
    overhang_len = strlen(sa->overhang_left);
    _pr_substr(sa->overhang_left, 0, overhang_len, s);
  } else {
    overhang_len = 0;
  }
  _pr_shift_substr(sa->sequence, sa->incl_s + oligo->start,
                   oligo->length, overhang_len, s);
  return &s[0];
}


char *
pr_oligo_sequence(const seq_args *sa,
    const primer_rec *oligo)
{
  static P3_THREAD_LOCAL char s[THAL_MAX_ALIGN+1];
  if (NULL == sa || NULL == oligo
      || !is_in_sequence(sa, sa->incl_s + oligo->start, oligo->length)) {
    return NULL;
  }
  _pr_substr(sa->sequence, sa->incl_s + oligo->start, oligo->length, s);
  return &s[0];
}

char *
pr_oligo_rev_c_overhang_sequence(const seq_args *sa,
    const primer_rec *o)
{
  static P3_THREAD_LOCAL char s[THAL_MAX_ALIGN+1], s1[THAL_MAX_ALIGN+1];
  int start, overhang_len;
  if (NULL == sa || NULL == o) {
    return NULL;
  }
  start = sa->incl_s + o->start - o->length + 1;
  if (!is_in_sequence(sa, start, o->length)) {
    return NULL;
  }
  _pr_substr(sa->sequence, start, o->length, s);
  p3_reverse_complement(s,s1);
  if (NULL != sa->overhang_right) {
    overhang_len = strlen(sa->overhang_right);
    _pr_substr(sa->overhang_right, 0, overhang_len, s);
  } else {
    overhang_len = 0;
  }
  _pr_shift_substr(s1, 0, o->length, overhang_len, s);
  return &s[0];
}

char *
pr_oligo_rev_c_sequence(const seq_args *sa,
    const primer_rec *o)
{
  static P3_THREAD_LOCAL char s[THAL_MAX_ALIGN+1], s1[THAL_MAX_ALIGN+1];
  int start;
  if (NULL == sa || NULL == o) {
    return NULL;
  }
  start = sa->incl_s + o->start - o->length + 1;
  if (!is_in_sequence(sa, start, o->length)) {
    return NULL;
  }
  _pr_substr(sa->sequence, start, o->length, s);
  p3_reverse_complement(s,s1);
  return &s1[0];
}

char *
pr_internal_rev_c_sequence(const seq_args *sa,
    const primer_rec *o)
{
  static P3_THREAD_LOCAL char s[THAL_MAX_ALIGN+1], s1[THAL_MAX_ALIGN+1];
  if (NULL == sa || NULL == o
      || !is_in_sequence(sa, sa->incl_s + o->start, o->length)) {
    return NULL;
  }
  _pr_substr(sa->sequence, sa->incl_s + o->start, o->length, s);
  p3_reverse_complement(s,s1);
  return &s1[0];
}

/* Compute the dimer of an oligo with itself by dpal: set h->self_any and
   h->self_end (scores) and check the limits. If self_any is above its limit,
   self_end is not computed, unless must_use is set. oligo_seq is the oligo
   with its overhang, 5' to 3', revc_oligo_seq its reverse complement. */
static void
oligo_compl(primer_rec *h,
              const args_for_one_oligo_or_primer *po_args,
              oligo_stats *ostats,
              const dpal_arg_holder *dpal_arg_to_use,
              const char *oligo_seq,
              const char *revc_oligo_seq)
{
   h->self_any = align(oligo_seq, revc_oligo_seq, dpal_arg_to_use->local);
   if (h->self_any > po_args->max_self_any) {
      op_set_high_self_any(h);
      ostats->compl_any++;
      /* Matters only for a check that runs after the list is complete, in the
         pair search or in complete_oligo_stats(). While a list is being
         filled, ok gets its value at the end. */
      ostats->ok--;
      if (!h->must_use) return;
   }
   
   h->self_end = align(oligo_seq, revc_oligo_seq, dpal_arg_to_use->end);
   if (h->self_end > po_args->max_self_end) {
      op_set_high_self_end(h);
      ostats->compl_end++;
      ostats->ok--;
      if (!h->must_use) return;
   }
}

/* The same by thal(); the values are melting temperatures in C. thal() needs
   no reverse complement: pass the oligo itself twice. */
static void
oligo_compl_thermod(primer_rec *h,
                    const args_for_one_oligo_or_primer *po_args,
                    oligo_stats *ostats,
                    const thal_arg_holder *thal_arg_to_use,
                    const char *oligo_seq,
                    const char *revc_oligo_seq)
{
   h->self_any = align_thermod(oligo_seq, revc_oligo_seq, thal_arg_to_use->any);
   if(h->self_any > po_args->max_self_any_th) { 
      op_set_high_self_any(h);
      ostats->compl_any++;
      ostats->ok--;
      if (!h->must_use) return;
   }  
   h->self_end = align_thermod(oligo_seq, revc_oligo_seq, thal_arg_to_use->end1);  
   if(h->self_end > po_args->max_self_end_th){  
      op_set_high_self_end(h);
      ostats->compl_end++;
      ostats->ok--;
      if (!h->must_use) return;
   }   
}

/* The same for the hairpin of an oligo: sets h->hairpin_th (Tm in C) */
static void 
oligo_hairpin(primer_rec *h,
              const args_for_one_oligo_or_primer *po_args,
              oligo_stats *ostats,
              const thal_arg_holder *thal_arg_to_use,
              const char *oligo_seq)
{
   h->hairpin_th = align_thermod(oligo_seq, oligo_seq, thal_arg_to_use->hairpin_th);
   if(h->hairpin_th > po_args->max_hairpin_th) {
      op_set_high_hairpin_th(h);
      ostats->hairpin_th++;
      ostats->ok--;
      return;
   }
}

/* Find the best binding of a left or right primer outside its own site in the
   template by dpal, set h->template_mispriming and template_mispriming_r
   (scores) and check the limit. first and last are the leftmost and rightmost
   base of the primer, 0-based in trimmed_seq; s is the template there and s_r
   its reverse complement, so a right primer is s_r. */
static void
primer_mispriming_to_template(primer_rec *h,
                              const p3_global_settings *pa,
                              const seq_args *sa,
                              oligo_type l,
                              oligo_stats *ostats,
                              int first,
                              int last,
                              const char *s,
                              const char *s_r,
                              const dpal_args *align_args
                              )
{
  const char *oseq;
  char *target, *target_r;
  int tmp, seqlen;
  int debug = 0;
  int first_untrimmed, last_untrimmed;
                  /* The site of the oligo in target, 0-based in the full
                     sequence; for a right primer in upcased_seq_r. */

  char   tmp_char;
  double tmp_score;

  seqlen = strlen(sa->upcased_seq);
  first_untrimmed = sa->incl_s + first;
  last_untrimmed = sa->incl_s + last;

  /* dpal looks for similar bases: target is the strand that reads like the
     primer. thermod_template_targets() has to choose the other one, because
     thal() looks for complementary bases. In both cases template_mispriming
     stands for the strand that the primer binds at its own site. */
  if (l == OT_LEFT) {
    oseq = &s[0];
    target = &sa->upcased_seq[0];
    target_r = &sa->upcased_seq_r[0];
  } else {  /* l == OT_RIGHT */
    if (debug)
      fprintf(stderr, "first_untrimmed = %d, last_untrimmed = %d\n",
              first_untrimmed, last_untrimmed);
    oseq = &s_r[0];
    target = &sa->upcased_seq_r[0];
    target_r = &sa->upcased_seq[0];
    /* We need to adjust first_untrimmed and last_untrimmed so that
       they are correct in the reverse-complemented
       sequence.
    */
    tmp = (seqlen - last_untrimmed) - 1;
    last_untrimmed  = (seqlen - first_untrimmed) - 1;
    first_untrimmed = tmp;
  }

  /* 1. Align to the template 5' of the oligo. The end mark is written into
     upcased_seq or upcased_seq_r of sa, so the base must be put back. */
  tmp_char = target[first_untrimmed];
  target[first_untrimmed] = '\0';

  tmp_score = align(oseq, target, align_args);

  if (debug) {
    if (l == OT_LEFT) fprintf(stderr, "\n************ OLIGO = LEFT\n");
    else fprintf(stderr,              "\n************ OLIGO = RIGHT\n");
    fprintf(stderr, "first_untrimmed = %d, last_untrimmed = %d,first = %d, last = %d\n",
            first_untrimmed, last_untrimmed, first, last);

    fprintf(stderr, "5' of oligo: Score %f aligning %s against %s\n\n", tmp_score,
            oseq, target);
  }

  target[first_untrimmed] = tmp_char;

  /* 2. Align to the template 3' of the oligo. */
  h->template_mispriming
    = align(oseq, &target[0] + last_untrimmed + 1, align_args);

  if (debug)
    fprintf(stderr, "3' of oligo Score %f aligning %s against %s\n\n",
            h->template_mispriming, oseq, &target[0] + last_untrimmed + 1);

  /* 3. Take the max of 1. and 2. */
  if (tmp_score > h->template_mispriming)
    h->template_mispriming = tmp_score;

  /* 4. Align to the other strand, where the primer has no own site. */
  h->template_mispriming_r
    = align(oseq, target_r, align_args);

  if (debug)
    fprintf(stderr, "other strand Score %f aligning %s against %s\n\n",
            h->template_mispriming_r, oseq, target_r);

  if (pa->p_args.max_template_mispriming >= 0) {
    if (oligo_max_template_mispriming(h)
        > pa->p_args.max_template_mispriming) {
      op_set_high_similarity_to_multiple_template_sites(h);
      if (OT_LEFT == l || OT_RIGHT == l ) {
        ostats->template_mispriming++;
        ostats->ok--;
      } else {
        PROGRAM_ERROR("unknown oligo type");
      }
    } else {
      /* This oligo is ok, mark it so we do not do this check again. */
      h->template_mispriming_ok = 1;
    }
  }
}

/* The same by thal(); the values are melting temperatures in C. */
static void
primer_mispriming_to_template_thermod(primer_rec *h,
                                      const p3_global_settings *pa,
                                      const seq_args *sa,
                                      oligo_type l,
                                      oligo_stats *ostats,
                                      int first,
                                      int last,
                                      const char *s,
                                      const char *s_r,
                                      const thal_args *align_args)
{   
   const char *oseq;
   char *target, *target_r;
   int debug = 0;
   int first_untrimmed, last_untrimmed;
   /* The site of the oligo in target, 0-based in the full sequence */

   char   tmp_char;
   double  tmp_score;
   
   thermod_template_targets(sa, l, first, last, s, s_r, &oseq, &target,
                            &target_r, &first_untrimmed, &last_untrimmed);
   
   /* 1. Align to target before the site of the primer. */
   tmp_char = target[first_untrimmed];
   target[first_untrimmed] = '\0';
   
   tmp_score = align_thermod(oseq, target, align_args);
     
   if (debug) {
        if (l == OT_LEFT) fprintf(stdout, "\n************ OLIGO = LEFT\n");
        else fprintf(stdout,              "\n************ OLIGO = RIGHT\n");
        fprintf(stdout, "first_untrimmed = %d, last_untrimmed = %d, first = %d, last = %d\n",
                first_untrimmed, last_untrimmed, first, last);
        
        fprintf(stdout, "5' of oligo: Score %f aligning %s against %s\n\n", tmp_score,
                oseq, target);
   }
   target[first_untrimmed] = tmp_char;
   
   /* 2. Align to target after the site. */
   h->template_mispriming
     = align_thermod(oseq, &target[0] + last_untrimmed + 1, align_args);
   
   if (debug)
     fprintf(stdout, "3' of oligo Score %f aligning %s against %s\n\n",
             h->template_mispriming, oseq, &target[0] + last_untrimmed + 1);
   
   /* 3. Take the max of 1. and 2. */
   if (tmp_score > h->template_mispriming)
     h->template_mispriming = tmp_score;
   
   /* 4. Align to the other strand, where the primer has no own site. */
   h->template_mispriming_r
     = align_thermod(oseq, target_r, align_args);
   
   if (debug)
     fprintf(stdout,
             "In primer_mispriming_to_template_thermod\n"
             " other strand Score %f aligning %s against %s\n\n",
             h->template_mispriming_r, oseq, target_r);

   if (pa->p_args.max_template_mispriming_th >= 0) {
     if (oligo_max_template_mispriming_thermod(h)
         > pa->p_args.max_template_mispriming_th) {
       op_set_high_similarity_to_multiple_template_sites(h);
       if (OT_LEFT == l || OT_RIGHT == l ) {
         ostats->template_mispriming++;
         ostats->ok--;
       } else {
         PROGRAM_ERROR("unknown oligo type");
       }
     } else {
       /* This oligo is ok, mark it so we do not do this check again. */
       h->template_mispriming_ok = 1;
     }
   }
}

/* Get the place of an oligo in the template: *first and *last are its
   leftmost and rightmost base, 0-based in trimmed_seq, s is the template
   there and s_r the reverse complement. So a left primer is s, a right primer
   s_r and an internal oligo s, or s_r with rev_comp; all without overhang. s
   and s_r need MAX_PRIMER_LENGTH + 1 bytes. */
static void
oligo_compute_sequence_and_reverse(primer_rec *h,
                                   const seq_args *sa,
                                   oligo_type l,  
                                   int *first, int *last,
                                   char *s, char *s_r)
{
  *first =  (OT_LEFT == l || OT_INTL == l)
    ? h->start
    : h->start - h->length + 1;
  *last  =  (OT_LEFT == l || OT_INTL == l)
    ? h->start + h->length - 1
    : h->start;

  _pr_substr(sa->trimmed_seq, *first, h->length, s);
  p3_reverse_complement(s, s_r);
}

/* Compare an oligo with every sequence of its library by dpal and check the
   limit. h->repeat_sim.score gets one score per sequence, multiplied by the
   weight of the sequence; max and min are the indexes of the highest and the
   lowest one. score is allocated here and freed by
   free_primer_repeat_sim_score(); without a library it stays NULL. After a
   score above the limit the others stay undefined, unless must_use is set. */
static void
oligo_repeat_library_mispriming(primer_rec *h,
                                const p3_global_settings *pa,
                                const seq_args *sa,
                                oligo_type l,
                                oligo_stats *ostats,
                                const dpal_arg_holder *dpal_arg_to_use,
                                pr_append_str *error)
{
  char
    s[MAX_PRIMER_LENGTH+1],     /* Template at the site of the oligo */
    s_r[MAX_PRIMER_LENGTH+1];   /* Its reverse complement */

  double w;
  const seq_lib *lib;
  int i;
  int first, last; /* Indexes of first and last bases of the oligo in
                     sa->trimmed_seq, that is, WITHIN THE INCLUDED
                     REGION. */
  double   min, max;
  double max_lib_compl;

  /* First, check the oligo against the repeat library. */
  if (OT_INTL == l) {
    lib = pa->o_args.repeat_lib;
    max_lib_compl = pa->o_args.max_repeat_compl;
  } else {
    lib = pa->p_args.repeat_lib;
    max_lib_compl = pa->p_args.max_repeat_compl;
  }

  oligo_compute_sequence_and_reverse(h, sa, l, &first, &last, s, s_r);

  /*
   * Calculate maximum similarity to sequences from user defined repeat
   * library. Compare it with maximum allowed repeat similarity.
   */

  if (seq_lib_num_seq(lib) > 0) {
    /* Library exists and is non-empty. */

    h->repeat_sim.score =
      (double *) pr_safe_malloc(lib->seq_num * sizeof(double));
    h->repeat_sim.max = h->repeat_sim.min = 0;
    max = min = 0.0;
    h->repeat_sim.name = lib->names[0];

    /* The library holds each sequence twice, as given and as its reverse
       complement. Left primers and internal oligos are compared with seqs[i],
       right primers with the opposite strand of the same entry. So two high
       scores with the same i mean that the pair could amplify this sequence,
       see pair_repeat_sim(). */
    for (i = 0; i < lib->seq_num; i++) {
      if (OT_LEFT == l)
        w = lib->weight[i] *
          align(s, lib->seqs[i],
                (pa->lib_ambiguity_codes_consensus
                 ? dpal_arg_to_use->local_end_ambig
                 : dpal_arg_to_use->local_end));

      else if (OT_INTL == l)
        w = lib->weight[i] *
          align(s, lib->seqs[i],
                (pa->lib_ambiguity_codes_consensus
                 ? dpal_arg_to_use->local_ambig
                 : dpal_arg_to_use->local));

      else
        w = lib->weight[i] *
          align(s_r, lib->rev_compl_seqs[i],
                (pa->lib_ambiguity_codes_consensus
                 ? dpal_arg_to_use->local_end_ambig
                 : dpal_arg_to_use->local_end));

      if (w > SHRT_MAX || w < SHRT_MIN) {
        /* Cannot happen with the weights that p3_seq_lib.c accepts (up to
           100): a score is at most MAX_PRIMER_LENGTH */
        pr_append_new_chunk( error,
         "Out of range error occurred calculating match to repeat library");
        return;
      }
      h->repeat_sim.score[i] = w;
      if(w > max){
        max = w;
        h->repeat_sim.max = i;
        h->repeat_sim.name = lib->names[i];
      }
      if (i == 0 || w < min) {
        min = w;
        h->repeat_sim.min = i;
      }

      if (w > max_lib_compl) {
        op_set_high_similarity_to_non_template_seq(h);
        ostats->repeat_score++;
        ostats->ok--;
        if (!h->must_use) return;
      } /* if w > max_lib_compl */
    } /* for */
  } /* if library exists and is non-empty */
  /* End of checking against the repeat library */  
}

/* Compute the template mispriming of a left or right primer by dpal or, with
   thermodynamic_template_alignment=1, by thal(), and check the limit. The
   values stay ALIGN_SCORE_UNDEF for an internal oligo, and if no limit or
   weight needs them. */
static void
oligo_template_mispriming(primer_rec *h,
                          const p3_global_settings *pa,
                          const seq_args *sa,
                          oligo_type l,
                          oligo_stats *ostats,
                          const dpal_args *d_align_args,
                          const thal_args *t_align_args)
{
  char
    s[MAX_PRIMER_LENGTH+1],     /* Template at the site of the oligo */
    s_r[MAX_PRIMER_LENGTH+1];   /* Its reverse complement */

  int first, last; /* Indexes of first and last bases of the oligo in
                     sa->trimmed_seq, that is, WITHIN THE INCLUDED
                     REGION. */
  
  /* Check if we already did this and the oligo was ok. */
  if (h->template_mispriming_ok) {
    return;
  }

  oligo_compute_sequence_and_reverse(h, sa, l, &first, &last, s, s_r);

  /* Calculate maximum similarity to ectopic sites in the template. */
  if (l == OT_RIGHT || l == OT_LEFT) {
    if (pa->thermodynamic_template_alignment == 0 && _pr_need_template_mispriming(pa))
      primer_mispriming_to_template(h, pa, sa, l,
                                    ostats, first,
                                    last, s, s_r, d_align_args);
    if (pa->thermodynamic_template_alignment == 1 && _pr_need_template_mispriming_thermod(pa))
      primer_mispriming_to_template_thermod(h, pa, sa, l,
                                            ostats, first,
                                            last, s, s_r, t_align_args);
  }
}

/* Return the highest sum of the library scores of both primers for the same
   sequence, or 0 without a library, and point ppair->rep_name to the name of
   that sequence. Both primers must have their scores already, see
   oligo_repeat_library_mispriming(). */
static double
pair_repeat_sim(primer_pair *ppair,
                const p3_global_settings *pa) {
  int i, n;
  double max, w;
  primer_rec *fw, *rev;

  fw = ppair->left;
  rev = ppair->right;

  max = 0.0;
  n = seq_lib_num_seq(pa->p_args.repeat_lib);
  if (n == 0) {
    return 0.0;
  }
  ppair->rep_name =  pa->p_args.repeat_lib->names[0] ;
  for (i = 0; i < n; i++) {
    w = fw->repeat_sim.score[i] + rev->repeat_sim.score[i];
    if (w > max) {
      max = w;
      ppair->rep_name =  pa->p_args.repeat_lib->names[i] ;
    }
  }
  return max;
}

/* Set the two stop codons in the reading frame of sa->start_codon_pos, which
   must be set: stop_codon_pos is the first one to the right of the start
   codon, upstream_stop_codon the first one to the left. Only the included
   region is searched, but both are 0-based in the full sequence, unlike the
   positions of the oligos; -1 if there is none. Only stop_codon_pos is
   printed (PRIMER_STOP_CODON_POSITION). */
static void
set_retval_both_stop_codons(const seq_args *sa, p3retval *retval) {
  retval->upstream_stop_codon = find_stop_codon(sa->trimmed_seq,
                                                sa->start_codon_pos, -1);
  if (retval->upstream_stop_codon != -1) {
    retval->upstream_stop_codon += sa->incl_s;
  }
  retval->stop_codon_pos = find_stop_codon(sa->trimmed_seq,
                                             sa->start_codon_pos,  1);
  if (retval->stop_codon_pos != -1) {
    retval->stop_codon_pos += sa->incl_s;
  }
}

/*
 * 's' is the sequence in which to find the stop codon.
 * 'start' is the position of a start codon.
 *
 * There are two modes depending on 'direction'.
 *
 * If direction is 1:
 *
 * Return the index of the first stop codon to the right of
 * 'start' in 's' (in same frame).
 * If there is no such stop codon return -1.
 *
 * If direction is -1:
 *
 * If 'start' is negative then return -1.
 * Otherwise return the index of the first stop codon to the left of
 * 'start'.
 * If there is no such stop codon return -1.
 *
 * Note: we don't insist that the start codon be ATG, since in some
 * cases the caller will not have the full sequence in 's', nor even
 * know the position of the start codon relative to s.
 */
static int
find_stop_codon(const char* s,
                int start,
                int direction) {
  const char *p, *q;
  int increment = 3 * direction;
  int len = strlen(s);

  if (len < 3)
    return -1;  /* no codon fits */
  PROGRAM_CHECK(start <= (len - 3));

  if (start < 0) {
    if (direction == 1) {
      start = ((start % 3) + 3) % 3;   /* same reading frame, >= 0 */
    } else {
      return -1;
    }
  }

  for (p = &s[start];
       p >= &s[0]
         && *p
         && *(p + 1)
         && *(p + 2);
       p += increment) {
    if ('T' != *p && 't' != *p) continue;
    q = p + 1;
    if ('A' == *q || 'a' == *q) {
      q++;
      if  ('G' == *q || 'g' == *q || 'A' == *q || 'a' == *q)
        return p - &s[0];
    } else if ('G' == *q || 'g' == *q) {
      q++;
      if ('A' == *q || 'a' == *q)
        return p - &s[0];
    }
  }
  return -1;
}

int
strcmp_nocase(const char *s1, const char *s2)
{
  static P3_THREAD_LOCAL char M[UCHAR_MAX + 1];
  static P3_THREAD_LOCAL int f = 0;
  int i;
  const char *p, *q;

  if(f != 1){
    for(i = 0; i <= UCHAR_MAX; i++) M[i] = i;
    i = 'a'; M[i] = 'A'; i = 'b'; M[i] = 'B'; i = 'c'; M[i] = 'C';
    i = 'A'; M[i] = 'a'; i = 'B'; M[i] = 'b'; i = 'C'; M[i] = 'c';
    i = 'd'; M[i] = 'D'; i = 'e'; M[i] = 'E'; i = 'f'; M[i] = 'F';
    i = 'D'; M[i] = 'd'; i = 'E'; M[i] = 'e'; i = 'F'; M[i] = 'f';
    i = 'g'; M[i] = 'G'; i = 'h'; M[i] = 'H'; i = 'i'; M[i] = 'I';
    i = 'G'; M[i] = 'g'; i = 'H'; M[i] = 'h'; i = 'I'; M[i] = 'i';
    i = 'k'; M[i] = 'K'; i = 'l'; M[i] = 'L'; i = 'm'; M[i] = 'M';
    i = 'K'; M[i] = 'k'; i = 'L'; M[i] = 'l'; i = 'M'; M[i] = 'm';
    i = 'n'; M[i] = 'N'; i = 'o'; M[i] = 'O'; i = 'p'; M[i] = 'P';
    i = 'N'; M[i] = 'n'; i = 'O'; M[i] = 'o'; i = 'P'; M[i] = 'p';
    i = 'q'; M[i] = 'Q'; i = 'r'; M[i] = 'R'; i = 's'; M[i] = 'S';
    i = 'Q'; M[i] = 'q'; i = 'R'; M[i] = 'r'; i = 'S'; M[i] = 's';
    i = 't'; M[i] = 'T'; i = 'u'; M[i] = 'U'; i = 'v'; M[i] = 'V';
    i = 'T'; M[i] = 't'; i = 'U'; M[i] = 'u'; i = 'V'; M[i] = 'v';
    i = 'w'; M[i] = 'W'; i = 'x'; M[i] = 'X'; i = 'y'; M[i] = 'Y';
    i = 'W'; M[i] = 'w'; i = 'X'; M[i] = 'x'; i = 'Y'; M[i] = 'y';
    i = 'z'; M[i] = 'Z'; i = 'Z'; M[i] = 'z'; i = 'j'; M[i] = 'J';
    i = 'J'; M[i] = 'j';
    f = 1;
  }

  if(s1 == NULL || s2 == NULL) return 1;
  if(strlen(s1) != strlen(s2)) return 1;
  p = s1; q = s2;
  while(*p != '\0' && *p != '\n' && *q != '\0' && *q != '\n'){
    /* char may be signed; bytes from 0x80 must not give a negative index */
    i = (unsigned char) *p;
    if(*p == *q || M[i] == *q ) {p++; q++; continue;}

    return 1;
  }
  return 0;
}

static void
free_repeat_sim_score(p3retval *state)
{
  int i;

  free_primer_repeat_sim_score(&state->checked_oligo);
  free_primer_repeat_sim_score(&state->best_checked_oligo);

  for (i = 0; i < state->fwd.num_elem; i++) {
    if (state->fwd.oligo[i].repeat_sim.score != NULL) {
      free(state->fwd.oligo[i].repeat_sim.score);
      state->fwd.oligo[i].repeat_sim.score = NULL;
    }
  }

  for (i = 0; i < state->rev.num_elem; i++) {
    if (state->rev.oligo[i].repeat_sim.score != NULL) {
      free(state->rev.oligo[i].repeat_sim.score);
      state->rev.oligo[i].repeat_sim.score = NULL;
    }
  }

  for (i = 0; i < state->intl.num_elem; i++) {
    if (state->intl.oligo[i].repeat_sim.score != NULL) {
      free(state->intl.oligo[i].repeat_sim.score);
      state->intl.oligo[i].repeat_sim.score = NULL;
    }
  }
}

static void
free_primer_repeat_sim_score(primer_rec *h) 
{ 
  if (h->repeat_sim.score != NULL) { 
    free(h->repeat_sim.score); 
    h->repeat_sim.score = NULL;
  } 
}

/* If the base at position is a lower-case a, c, g or t, set the problem in h,
   count it and return 1; otherwise return 0. position is the 3' end of the
   oligo, 0-based in sequence, a copy of the included region that keeps the
   case (trimmed_orig_seq or a masked one).
   Edited by T. Koressaar for lowercase masking.
   Function created/Added by Eric Reppo, July 9, 2002 */
static int
is_lowercase_masked(int position,
                    const char *sequence,
                    primer_rec *h,
                    oligo_stats *global_oligo_stats)
{
  const char* p = &sequence[position];
  if ('a' == *p || 'c' == *p ||'g' == *p || 't' == *p) {
    op_set_overlaps_masked_sequence(h);
    global_oligo_stats->gmasked++;
    return 1;
  }
  return 0;
}

/* Return 1 if an oligo does not match the patterns for its first or last
   five bases, otherwise 0. Counts the failure; the caller sets the problem.
   A pattern is five IUPAC codes, or NULL if there is none.
   Edited by A. Untergasser */
static int
primer_must_match(const p3_global_settings *pa, primer_rec *h, oligo_stats *global_oligo_stats,
                  /* The oligo itself, 5' to 3', also for a right primer: */
                  const char *input_oligo_seq, char *match_three_prime, char *match_five_prime)
{
  const char *seq;
  char *test;
  int length = h->length - 5;
  if (match_five_prime != NULL) {
    seq = input_oligo_seq;
    test = match_five_prime;
    for (int i = 0; i < 5; i++) {
      if (!compare_nucleotides(*seq, *test)) {
        global_oligo_stats->must_match_fail++;
        return 1;
      }
      seq++;
      test++;
    }
  }
  if (match_three_prime != NULL) {
    seq = input_oligo_seq;
    test = match_three_prime;
    seq = seq + length;
    for (int i = 0; i < 5; i++) {
      if (!compare_nucleotides(*seq, *test)) {
        global_oligo_stats->must_match_fail++;
        return 1;
      }
      seq++;
      test++;
                }
  }
  return 0;
}

/* Return 1 if base a (A, C, G, T or N) is one of the bases that the IUPAC
   code b stands for, otherwise 0. N on either side matches everything. */
static int compare_nucleotides(const char a, const char b) 
{
  char x = a;
  char y = b;
  /* Convert to uppercase */
  if(a >= 'a' && a <= 'z'){
    x = ('A' + a - 'a');
  }
  if(b >= 'a' && b <= 'z'){
    y = ('A' + b - 'a');
  }
  
  if ( x == y ) {
    return 1;
  }
  if (( x == 'N') || (y == 'N')) {
    return 1;
  }
  if (x == 'A') {
    if ((y == 'R') || (y == 'W') || (y == 'M') ||
        (y == 'H') || (y == 'D') || (y == 'V')){
      return 1;
    }
  }
  if (x == 'G') {
    if ((y == 'R') || (y == 'S') || (y == 'K') ||
        (y == 'B') || (y == 'D') || (y == 'V')){
      return 1;
    }
  }
  if (x == 'C') {
    if ((y == 'Y') || (y == 'S') || (y == 'M') ||
        (y == 'B') || (y == 'H') || (y == 'V')){
      return 1;
    }
  }
  if (x == 'T') {
    if ((y == 'Y') || (y == 'W') || (y == 'K') ||
        (y == 'B') || (y == 'H') || (y == 'D')){
      return 1;
    }
  }
  return 0;
}

/* Return 1 if test is not a pattern of exactly five IUPAC codes, otherwise
   0. */
static int test_must_match_parameters(char *test) 
{
  int i = 0;
  char x;
  while (*test != '\0') {
    /* First to UPPER letters */
    if ((*test >= 'a') && (*test <= 'z')){
      x = ('A' + (*test) - 'a');
    } else {
      x = *test;
    }
    /* Second check that it is in Range A-Z */
    if ((x < 'A') || (x > 'Z')){
      return 1;
    }
    /* Check it is NACTGRYWSMKBHDV */
    if ((x == 'N') ||
        (x == 'A') || (x == 'C') ||
        (x == 'T') || (x == 'G') ||
        (x == 'R') || (x == 'Y') ||
        (x == 'W') || (x == 'S') ||
        (x == 'M') || (x == 'K') ||
        (x == 'B') || (x == 'H') ||
        (x == 'D') || (x == 'V')){
      test++;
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

/* Put substring of seq starting at n with length m into s. */
void
_pr_substr(const char *seq, int n, int m, char *s)
{
  int i;
  for(i=n;i<n+m;i++)s[i-n]=seq[i];
  s[m]='\0';
}

/* Put substring of seq starting at n with length m into s from p on. */
void
_pr_shift_substr(const char *seq, int n, int m, int p, char *s)
{
  int i;
  for(i=n;i<n+m;i++)s[p+i-n]=seq[i];
  s[p+m]='\0';
}

/* Reverse and complement the sequence seq and put the result in s.
   WARNING: It is up to the caller to ensure that s points to enough
   space. */
void
p3_reverse_complement(const char *seq, char *s)
{
  const char *p = seq;
  char *q = s;

  while (*p != '\0') p++;
  p--;
  while (p >= seq) {
    switch (*p)
      {
      case 'A': *q='T'; break;
      case 'C': *q='G'; break;
      case 'G': *q='C'; break;
      case 'T': *q='A'; break;

      case 'B': *q='V'; break;
      case 'D': *q='H'; break;
      case 'H': *q='D'; break;
      case 'V': *q='B'; break;
      case 'R': *q='Y'; break;
      case 'Y': *q='R'; break;
      case 'K': *q='M'; break;
      case 'M': *q='K'; break;
      case 'S': *q='S'; break;
      case 'W': *q='W'; break;

      case 'N': *q='N'; break;

      case 'a': *q='t'; break;
      case 'c': *q='g'; break;
      case 'g': *q='c'; break;
      case 't': *q='a'; break;

      case 'b': *q='v'; break;
      case 'd': *q='h'; break;
      case 'h': *q='d'; break;
      case 'v': *q='b'; break;
      case 'r': *q='y'; break;
      case 'y': *q='r'; break;
      case 'k': *q='m'; break;
      case 'm': *q='k'; break;
      case 's': *q='s'; break;
      case 'w': *q='w'; break;

      case 'n': *q='n'; break;

      default:  *q='N'; break;
      }
    p--; q++;
  }
  *q = '\0';
}

/* 1 if the primers need this value, also if only the pair has a limit or
   weight: characterize_pair() adds the values of both primers. A negative
   limit means no limit. The _thermod functions are for
   thermodynamic_template_alignment=1. */
int
_pr_need_template_mispriming(const p3_global_settings *pa) {
  return
    pa->p_args.max_template_mispriming >= 0
    || pa->p_args.weights.template_mispriming > 0.0
    || _pr_need_pair_template_mispriming(pa);
}
int
_pr_need_template_mispriming_thermod(const p3_global_settings *pa) {
     return
       pa->p_args.max_template_mispriming_th >= 0
       || pa->p_args.weights.template_mispriming_th > 0.0
       || _pr_need_pair_template_mispriming_thermod(pa);
  }

int
_pr_need_pair_template_mispriming(const p3_global_settings *pa)
{
  return
    pa->pair_max_template_mispriming >= 0
    || pa->pr_pair_weights.template_mispriming > 0.0;
}

int
_pr_need_pair_template_mispriming_thermod(const p3_global_settings *pa)
{   
   return
     pa->pair_max_template_mispriming_th >= 0
     || pa->pr_pair_weights.template_mispriming_th > 0.0;
}

/* Upcase a DNA string, s, in place.  If ambiguity_code_ok is false,
   then the characters acgtnACGTN are 'recognized' and upcased.  If
   ambiguity_code_ok is true, then the IUB/IUPAC ambiguity codes are
   also 'recognized' and upcased.

   Change any unrecognized letters in *s to 'N'

   Return the first unrecognized letter, if
   any, that is seen. Otherwise return '\0'. */
static char
dna_to_upper(char * s, int ambiguity_code_ok)
{
  char *p = s;
  int unrecognized_base = '\0';
  while (*p) {
    switch (*p) {
      case 'a': case 'A': *p='A'; break;
      case 'c': case 'C': *p='C'; break;
      case 'g': case 'G': *p='G'; break;
      case 't': case 'T': *p='T'; break;
      case 'n': case 'N': *p='N'; break;
      default:
        if (ambiguity_code_ok) {
          switch (*p) {
          case 'r': case 'R': *p = 'R'; break;
          case 'y': case 'Y': *p = 'Y'; break;
          case 'm': case 'M': *p = 'M'; break;
          case 'w': case 'W': *p = 'W'; break;
          case 's': case 'S': *p = 'S'; break;
          case 'k': case 'K': *p = 'K'; break;
          case 'd': case 'D': *p = 'D'; break;
          case 'h': case 'H': *p = 'H'; break;
          case 'v': case 'V': *p = 'V'; break;
          case 'b': case 'B': *p = 'B'; break;
          default:
            if (!unrecognized_base) unrecognized_base = *p;
            *p = 'N';
            break;
          }
        } else {
          if (!unrecognized_base) unrecognized_base = *p;
          *p = 'N';
        }
        break;
      }
    p++;
  }
  return unrecognized_base;
}

/* Returns 1 if a given primer or internal oligo is part of seq,
   otherwise 0. Case is ignored, and unrecognized bases count as N in
   both, as in trimmed_seq. */
static int
oligo_in_sequence(const char *seq, const char *oligo)
{
  char *seq_copy, *oligo_copy;
  size_t seq_size;
  int found = 0;

  if (seq == NULL || oligo == NULL) {
    return 0;
  }
  /* One block for both copies: if memory runs out, none is left over */
  seq_size = strlen(seq) + 1;
  seq_copy = (char *) pr_safe_malloc(seq_size + strlen(oligo) + 1);
  oligo_copy = seq_copy + seq_size;
  strcpy(seq_copy, seq);
  dna_to_upper(seq_copy, 0);
  strcpy(oligo_copy, oligo);
  dna_to_upper(oligo_copy, 0);
  if (strstr(seq_copy, oligo_copy) != NULL) {
    found = 1;
  }
  free(seq_copy);
  return found;
}

#define CHECK  if (r > bsize || r < 0) return "Internal error, not enough space for \"explain\" string";  bufp += r; bsize -= r
#define SP_AND_CHECK(FMT, VAL) { r = snprintf(bufp, bsize, FMT, VAL); CHECK; }
#define IF_SP_AND_CHECK(FMT, VAL) { if (VAL) { SP_AND_CHECK(FMT, VAL) } }
/* The next two functions return the counters as text for the ..._EXPLAIN
   tags, such as "considered 5, low tm 3, ok 2"; a counter of 0 is left out,
   except considered and ok. The text is in static storage. */
static const char *
p3_pair_explain_string(const pair_stats *pair_expl)
{
  /* WARNING WARNING WARNING

  Static, fixed-size buffer.  If you add more calls to SP_AND_CHECK or
  IF_SP_AND_CHECK, you need to make sure the buffer cannot overflow.
  */

  static P3_THREAD_LOCAL char buf[10000];
  char *bufp = buf;
  size_t bsize = 10000;
  size_t r;

  SP_AND_CHECK("considered %lld", pair_expl->considered)
  IF_SP_AND_CHECK(", no target %lld", pair_expl->target)
  IF_SP_AND_CHECK(", unacceptable product size %lld", pair_expl->product)
  IF_SP_AND_CHECK(", low product Tm %lld", pair_expl->low_tm)
  IF_SP_AND_CHECK(", high product Tm %lld", pair_expl->high_tm)
  IF_SP_AND_CHECK(", tm diff too large %lld",pair_expl->temp_diff)
  IF_SP_AND_CHECK(", high any compl %lld", pair_expl->compl_any)
  IF_SP_AND_CHECK(", high end compl %lld", pair_expl->compl_end)
  IF_SP_AND_CHECK(", no internal oligo %lld", pair_expl->internal)
  IF_SP_AND_CHECK(", high mispriming library similarity %lld",
                  pair_expl->repeat_sim)
  IF_SP_AND_CHECK(", no overlap of required point %lld",
                  pair_expl->does_not_overlap_a_required_point)
  IF_SP_AND_CHECK(", primer in pair overlaps a primer in a better pair %lld",
                  pair_expl->overlaps_oligo_in_better_pair)
  IF_SP_AND_CHECK(", high template mispriming score %lld",
                  pair_expl->template_mispriming)
  IF_SP_AND_CHECK(", not in any ok region %lld",
                  pair_expl->not_in_any_ok_region);
  IF_SP_AND_CHECK(", left primer to right of right primer %lld",
                  pair_expl->reversed);

  SP_AND_CHECK(", ok %lld", pair_expl->ok)

  return buf;
}

static const char *
p3_oligo_explain_string(const oligo_stats *stat)
{
  /* WARNING WARNING WARNING

  Static, fixed-size buffer.  If you add more calls to SP_AND_CHECK or
  IF_SP_AND_CHECK, you need to make sure the buffer cannot overflow.
  */

  static P3_THREAD_LOCAL char buf[10000];
  char *bufp = buf;
  size_t bsize = 10000;
  size_t r;

  IF_SP_AND_CHECK("sequencing locations %d, ", stat->sequencing_location)
  SP_AND_CHECK("considered %d", stat->considered)
  IF_SP_AND_CHECK(", too short %d", stat->size_min)
  IF_SP_AND_CHECK(", too long %d", stat->size_max)
  IF_SP_AND_CHECK(", would not amplify any of the ORF %d", stat->no_orf)
  IF_SP_AND_CHECK(", too many Ns %d", stat->ns)
  IF_SP_AND_CHECK(", overlap target %d", stat->target)
  IF_SP_AND_CHECK(", overlap excluded region %d", stat->excluded)
  IF_SP_AND_CHECK(", GC content failed %d", stat->gc)
  IF_SP_AND_CHECK(", GC clamp failed %d", stat->gc_clamp)
  IF_SP_AND_CHECK(", high GC content at 3' end %d", stat->gc_end_high)
  IF_SP_AND_CHECK(", low tm %d", stat->temp_min)
  IF_SP_AND_CHECK(", high tm %d", stat->temp_max)
  IF_SP_AND_CHECK(", low fraction bound %d", stat->bound_min)
  IF_SP_AND_CHECK(", high fraction bound %d", stat->bound_max)
  IF_SP_AND_CHECK(", high any compl %d", stat->compl_any)
  IF_SP_AND_CHECK(", high end compl %d", stat->compl_end)
  IF_SP_AND_CHECK(", high hairpin stability %d", stat->hairpin_th)
  IF_SP_AND_CHECK(", high repeat similarity %d", stat->repeat_score)
  IF_SP_AND_CHECK(", long poly-x seq %d", stat->poly_x)
  IF_SP_AND_CHECK(", low sequence quality %d", stat->seq_quality)
  IF_SP_AND_CHECK(", high 3' stability %d", stat->stability)
  IF_SP_AND_CHECK(", high template mispriming score %d",
                  stat->template_mispriming)
  IF_SP_AND_CHECK(", lowercase masking of 3' end %d",stat->gmasked)
  IF_SP_AND_CHECK(", failed must_match requirements %d",stat->must_match_fail)
  IF_SP_AND_CHECK(", not in any ok left region %d", 
                  stat->not_in_any_left_ok_region)
  IF_SP_AND_CHECK(", not in any ok right region %d", 
                  stat->not_in_any_right_ok_region)
  IF_SP_AND_CHECK(", no overlap of required point %d",
                  stat->does_not_overlap_a_required_point)
  SP_AND_CHECK(", ok %d", stat->ok)
  return buf;
}
#undef CHECK
#undef SP_AND_CHECK
#undef IF_SP_AND_CHECK

const char *
p3_get_oligo_array_explain_string(const oligo_array *oligo_array)
{
  return p3_oligo_explain_string(&oligo_array->expl);
}

const char *
p3_get_pair_array_explain_string(const pair_array_t *pair_array)
{
  return p3_pair_explain_string(&pair_array->expl);
}

const char *
libprimer3_release(void) 
{
  return "libprimer3 release " P3_RELEASE;
}

const char *
primer3_copyright(void) 
{
  return primer3_copyright_char_star;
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
init_pr_append_str(pr_append_str *s) 
{
  s->data = NULL;
  s->storage_size = 0;
  s->out_of_memory = 0;
}

const char *
pr_append_str_chars(const pr_append_str *x) 
{
  return x->data;
}

pr_append_str *
create_pr_append_str() 
{
  /* We cannot use pr_safe_malloc here
     because this function will be called outside
     of the setjmp(....) */
  pr_append_str *ret;

  ret = (pr_append_str *) malloc(sizeof(pr_append_str));
  if (NULL == ret) return NULL;
  init_pr_append_str(ret);
  return ret;
}

void
destroy_pr_append_str_data(pr_append_str *str) 
{
  if (NULL == str) return;
  free(str->data);
  str->data = NULL;
}

void
destroy_pr_append_str(pr_append_str *str) 
{
  if (str == NULL) return;
  destroy_pr_append_str_data(str);
  free(str);
}

int
pr_append_external(pr_append_str *x,  const char *s) 
{
  size_t xlen, slen, new_size;
  char *new_data;

  if (NULL == x) {
    return 1;
  }
  if (NULL == s) {
    return 0; /* Nothing to append */
  }

  if (NULL == x->data) {
    x->storage_size = 24;
    x->data = (char *) malloc(x->storage_size);
    if (NULL == x->data) {
      x->out_of_memory = 1;
      return 1;
    }
    *x->data = '\0';
  }
  xlen = strlen(x->data);
  slen = strlen(s);
  if (xlen + slen + 1 > x->storage_size) {
    new_size = x->storage_size + 2 * (slen + 1);
    new_data = (char *) realloc(x->data, new_size);
    if (NULL == new_data) {
      x->out_of_memory = 1; /* The text so far stays valid */
      return 1;
    }
    x->data = new_data;
    x->storage_size = new_size;
  }
  strcpy(x->data + xlen, s);
  return 0;
}

static void
pr_append_new_chunk(pr_append_str *x, const char *s)
{
  if (NULL == s) return;
  pr_append_w_sep(x, "; ", s);
}

int
pr_append_new_chunk_external(pr_append_str *x, const char *s)
{
  return(pr_append_w_sep_external(x, "; ", s));
}

int
pr_append_w_sep_external(pr_append_str *x,
                         const char *sep,
                         const char *s)
{
  if (NULL == s) {
    return 0; /* Nothing to append */
  }
  if (pr_is_empty(x)) {
    return(pr_append_external(x, s));
  } else {
    return(pr_append_external(x, sep)
           || pr_append_external(x, s));
  }
}

void
pr_set_empty(pr_append_str *x)
{
  if (NULL == x) {
    return;
  }
  if (NULL != x->data) *x->data = '\0';
  x->out_of_memory = 0;
}

int
pr_is_empty( const pr_append_str *x)
{
  return  NULL == x || NULL == x->data || '\0' == *x->data;
}

static void
pr_append_w_sep(pr_append_str *x,
                const char *sep,
                const char *s)
{
  if (pr_append_w_sep_external(x, sep, s)) longjmp(_jmp_buf, 1);
}

static void
pr_append(pr_append_str *x,
                 const char *s)
{
  if (pr_append_external(x, s)) longjmp(_jmp_buf, 1);
}

/* ============================================================ */
/* END internal and external functions for pr_append_str        */
/* ============================================================ */


/* =========================================================== */
/* Malloc and realloc wrappers that longjmp() on failure       */
/* =========================================================== */
static void *
pr_safe_malloc(size_t x)
{
  void *r = malloc(x);
  if (NULL == r) longjmp(_jmp_buf, 1);
  return r;
}

static void *
pr_safe_realloc(void *p, size_t x)
{
  void *r = realloc(p, x);
  if (NULL == r) longjmp(_jmp_buf, 1);
  return r;
}

/* =========================================================== */
/* End of malloc/realloc wrappers.                             */
/* =========================================================== */


/* ============================================================ */
/* START functions which check and modify the input             */
/* ============================================================ */

/* Limit v to the int range. Used where input positions are shifted:
   a position outside the int range is outside the sequence anyway, and
   the following checks report it. */
static int
clamp_to_int(long long v)
{
  if (v > INT_MAX) {
    return INT_MAX;
  }
  if (v < INT_MIN) {
    return INT_MIN;
  }
  return (int) v;
}

/* Makes a forced position (SEQUENCE_FORCE_*) 0-based and relative to
   the included region, which starts at the 0-based incl_s and has
   incl_l bases. A position that is not set stays
   PR_NULL_FORCE_POSITION. Returns 1 if the position is outside of the
   included region; *pos is then not changed. Computed in long long, so
   that values near the int limits do not overflow. */
static int
shift_force_position(int *pos, int first_base_index, int incl_s, int incl_l)
{
  long long rel;

  if (*pos == PR_NULL_FORCE_POSITION) {
    return 0;
  }
  rel = (long long) *pos - first_base_index - incl_s;
  if (rel < 0 || rel >= incl_l) {
    return 1;
  }
  *pos = (int) rel;
  return 0;
}

/* Warns if the position given with a SEQUENCE_FORCE_* tag is not used */
static void
warn_if_position_unused(const char *tag, int given, int used,
                        const char *reason, pr_append_str *warning)
{
  if (given != PR_NULL_FORCE_POSITION && given != used) {
    pr_append_new_chunk(warning, tag);
    pr_append(warning, " has no effect ");
    pr_append(warning, reason);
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
                 pr_append_str *nonfatal_err,
                 pr_append_str *warning)
{
  int seq_len, overhang_len;
  const int first_base_index = p3_get_first_base_index(pa, sa);

  /* Checked here, before any position is converted.
     PRIMER_FIRST_BASE_INDEX should be 0 or 1. SEQUENCE_FIRST_BASE_INDEX
     overrides it for this record, but only if it is 0 or 1. Without
     SEQUENCE_FIRST_BASE_INDEX another value of PRIMER_FIRST_BASE_INDEX
     applies as SEQUENCE_FIRST_BASE_INDEX, with a warning. */
  if (sa->first_base_index == PR_FIRST_BASE_INDEX_NOT_SET) {
    if (pa->first_base_index != 0 && pa->first_base_index != 1) {
      pr_append_new_chunk(warning,
                          "PRIMER_FIRST_BASE_INDEX not 0 or 1, used as SEQUENCE_FIRST_BASE_INDEX");
    }
  } else if (sa->first_base_index <= PR_NULL_FORCE_POSITION) {
    pr_append_new_chunk(nonfatal_err, "Value too small at tag SEQUENCE_FIRST_BASE_INDEX");
    return;
  } else if (sa->first_base_index > PR_MAX_FIRST_BASE_INDEX) {
    pr_append_new_chunk(nonfatal_err, "Value too large at tag SEQUENCE_FIRST_BASE_INDEX");
    return;
  } else if (pa->first_base_index != 0 && pa->first_base_index != 1) {
    pr_append_new_chunk(nonfatal_err,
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
      && sa->right_input == NULL && sa->internal_input == NULL) {
    pr_append_new_chunk(nonfatal_err, "No primers provided");
    return;
  }
  if (pa->primer_task == pick_sequencing_primers && sa->incl_l != -1) {
    pr_append_new_chunk(nonfatal_err,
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
      pr_append_new_chunk(nonfatal_err, "No primers provided");
    } else {
      pr_append_new_chunk(nonfatal_err, "Missing SEQUENCE_TEMPLATE tag");
    }
    return;
  }

  /* Upper-case the overhangs before the reverse complement is copied:
     dpal cannot align lowercase letters. Illegal letters stay letters
     and are reported by _pr_data_control(). */
  if (NULL != sa->overhang_left) {
    for (char *c = sa->overhang_left; *c; c++)
      *c = (char) toupper((unsigned char) *c);
  }
  if (NULL != sa->overhang_right) {
    for (char *c = sa->overhang_right; *c; c++)
      *c = (char) toupper((unsigned char) *c);
  }

  /* Calculate once for all the reverse complement of the overhang_right */
  if (NULL != sa->overhang_right) {
    overhang_len = strlen(sa->overhang_right);
    sa->overhang_right_rv = (char *) pr_safe_malloc(overhang_len + 1);
    memset(sa->overhang_right_rv, '\0', overhang_len + 1);
    p3_reverse_complement(sa->overhang_right, sa->overhang_right_rv);
  }

  /* Positions and lengths are int */
  if (strlen(sa->sequence) >= INT_MAX) {
    pr_append_new_chunk(nonfatal_err, "SEQUENCE_TEMPLATE is too long");
    return;
  }
  seq_len = strlen(sa->sequence);

  /* The tasks below change the positions. Like the input, all positions still
     count from first_base_index. */
  int given_left_start = sa->force_left_start;
  int given_left_end = sa->force_left_end;
  int given_right_start = sa->force_right_start;
  int given_right_end = sa->force_right_end;

  /* For pick_cloning_primers set the forced positions */
  if (pa->primer_task == pick_cloning_primers
      && seq_len > 0 && sa->incl_l != 0) {
    if(sa->incl_l == -1) {
      sa->force_left_start = first_base_index;
      sa->force_right_start
        = clamp_to_int((long long) seq_len + first_base_index - 1);
    } else {
      sa->force_left_start = sa->incl_s;
      sa->force_right_start
        = clamp_to_int((long long) sa->incl_s + sa->incl_l - 1);
    }
  }

  /* For pick_discriminative_primers set the forced positions */
  if (pa->primer_task == pick_discriminative_primers) {
    /* The 3' ends lie next to the target: the base before it and the base
       after it */
    if (sa->tar2.count != 1) {
      pr_append_new_chunk(nonfatal_err,
                          "Task pick_discriminative_primers requires exactly one SEQUENCE_TARGET");
    }
    sa->force_left_end = clamp_to_int((long long) sa->tar2.pairs[0][0] - 1);
    sa->force_right_end
      = clamp_to_int((long long) sa->tar2.pairs[0][0] + sa->tar2.pairs[0][1]);
  }

  /* The positions are only used for a primer that is picked, or that is
     given to check_primers. Otherwise drop them: they must not cause an
     error, for example if the target lies at the end of the template. */
  int use_left = 0;
  int use_right = 0;
  const char *left_reason = "with this PRIMER_TASK";
  const char *right_reason = "with this PRIMER_TASK";
  if (pa->primer_task == check_primers) {
    use_left = (sa->left_input != NULL);
    use_right = (sa->right_input != NULL);
  } else if (pa->primer_task != pick_primer_list
             && pa->primer_task != pick_sequencing_primers) {
    use_left = pa->pick_left_primer;
    use_right = pa->pick_right_primer;
    if (!use_left) {
      left_reason = "without PRIMER_PICK_LEFT_PRIMER=1";
    }
    if (!use_right) {
      right_reason = "without PRIMER_PICK_RIGHT_PRIMER=1";
    }
  }
  if (!use_left) {
    sa->force_left_start = PR_NULL_FORCE_POSITION;
    sa->force_left_end = PR_NULL_FORCE_POSITION;
  }
  if (!use_right) {
    sa->force_right_start = PR_NULL_FORCE_POSITION;
    sa->force_right_end = PR_NULL_FORCE_POSITION;
  }
  warn_if_position_unused("SEQUENCE_FORCE_LEFT_START", given_left_start,
                          sa->force_left_start, left_reason, warning);
  warn_if_position_unused("SEQUENCE_FORCE_LEFT_END", given_left_end,
                          sa->force_left_end, left_reason, warning);
  warn_if_position_unused("SEQUENCE_FORCE_RIGHT_START", given_right_start,
                          sa->force_right_start, right_reason, warning);
  warn_if_position_unused("SEQUENCE_FORCE_RIGHT_END", given_right_end,
                          sa->force_right_end, right_reason, warning);

  /* If no included region is specified,
   * use the whole sequence as included region */
  if (sa->incl_l == -1) {
    sa->incl_l = seq_len;
    sa->incl_s = first_base_index;
  }

  /* Generate at least one target */
  if (pa->primer_task == pick_sequencing_primers && sa->tar2.count == 0) {
    sa->tar2.pairs[0][0] = first_base_index;
    sa->tar2.pairs[0][1] = seq_len;
    sa->tar2.count = 1;
  }

  /* From here on incl_s is 0-based. start_codon_pos is now 0-based in the
     full sequence; _check_and_adjust_intervals() makes it relative to the
     included region. If it is not set, PR_DEFAULT_START_CODON_POS is shifted
     as well, but stays in the range of PR_START_CODON_POS_IS_NULL(). */
  sa->incl_s = clamp_to_int((long long) sa->incl_s - first_base_index);
  sa->start_codon_pos
    = clamp_to_int((long long) sa->start_codon_pos - first_base_index);

  /* Make the forced positions 0-based and relative to the included
     region. If the region itself is invalid, _pr_data_control()
     reports that. pick_discriminative_primers derives the two end
     positions from SEQUENCE_TARGET. */
  if (sa->incl_s > -1 && sa->incl_l > -1
      && sa->incl_s <= seq_len
      && sa->incl_l <= seq_len - sa->incl_s) {
    int discr = (pa->primer_task == pick_discriminative_primers);
    /* Without exactly one target the error above is enough */
    int skip_ends = discr && sa->tar2.count != 1;
    if (shift_force_position(&sa->force_left_start, first_base_index,
                             sa->incl_s, sa->incl_l)) {
      pr_append_new_chunk(nonfatal_err,
                          "SEQUENCE_FORCE_LEFT_START outside of SEQUENCE_INCLUDED_REGION");
    }
    if (shift_force_position(&sa->force_left_end, first_base_index,
                             sa->incl_s, sa->incl_l)
        && !skip_ends) {
      if (discr) {
        pr_append_new_chunk(nonfatal_err,
                            "No room for a left primer between the start of SEQUENCE_INCLUDED_REGION and SEQUENCE_TARGET");
      } else {
        pr_append_new_chunk(nonfatal_err,
                            "SEQUENCE_FORCE_LEFT_END outside of SEQUENCE_INCLUDED_REGION");
      }
    }
    if (shift_force_position(&sa->force_right_start, first_base_index,
                             sa->incl_s, sa->incl_l)) {
      pr_append_new_chunk(nonfatal_err,
                          "SEQUENCE_FORCE_RIGHT_START outside of SEQUENCE_INCLUDED_REGION");
    }
    if (shift_force_position(&sa->force_right_end, first_base_index,
                             sa->incl_s, sa->incl_l)
        && !skip_ends) {
      if (discr) {
        pr_append_new_chunk(nonfatal_err,
                            "No room for a right primer between SEQUENCE_TARGET and the end of SEQUENCE_INCLUDED_REGION");
      } else {
        pr_append_new_chunk(nonfatal_err,
                            "SEQUENCE_FORCE_RIGHT_END outside of SEQUENCE_INCLUDED_REGION");
      }
    }
  }

  if (sa->incl_s > -1 && sa->incl_l > -1
      && sa->incl_s <= seq_len
      && sa->incl_l <= seq_len - sa->incl_s) {
    /* Copies included region into trimmed_seq */
    sa->trimmed_seq = (char *) pr_safe_malloc(sa->incl_l + 1);
    _pr_substr(sa->sequence, sa->incl_s, sa->incl_l, sa->trimmed_seq);

    /* Copies included region into trimmed_orig_seq */
    /* edited by T. Koressaar for lowercase masking */
    sa->trimmed_orig_seq = (char *) pr_safe_malloc(sa->incl_l + 1);
    _pr_substr(sa->sequence, sa->incl_s, sa->incl_l, sa->trimmed_orig_seq);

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
       mp.mdir = both_separately;
       if (pa->pick_right_primer == 0) mp.mdir = fwd;
       else if (pa->pick_left_primer == 0) mp.mdir = rev;

       /* The masker leaves lowercase bases of its input lowercase, and
          lowercase means masked. Bases that are lowercase in the
          template count as masked only with PRIMER_LOWERCASE_MASKING=1,
          so without it the masker gets an upper-case copy. */
       char *seq_to_mask = sa->trimmed_orig_seq;
       char *upcased_copy = NULL;
       if (pa->lowercase_masking != 1) {
          upcased_copy = (char *) pr_safe_malloc(sa->incl_l + 1);
          for (int n = 0; n <= sa->incl_l; n++) {
             upcased_copy[n] = (char) toupper((unsigned char) sa->trimmed_orig_seq[n]);
          }
          seq_to_mask = upcased_copy;
       }
       input_seq = create_input_sequence_from_string (seq_to_mask, nonfatal_err);
       output_seq =  create_output_sequence ((unsigned long long) sa->incl_l, mp.mdir, nonfatal_err);
       if (input_seq == NULL || output_seq == NULL) {
         delete_input_sequence (input_seq);
         delete_output_sequence (output_seq);
         free(upcased_copy);
         longjmp(_jmp_buf, 1);   /* out of memory, as in pr_safe_malloc() */
       }

       read_and_mask_sequence (input_seq, output_seq, &mp, nonfatal_err, 0);
       /* read_and_mask_sequence() returns no code: a lack of memory shows
          only in the text of its message. Keep it in step with masker.c. */
       if (nonfatal_err->data != NULL
           && strstr(nonfatal_err->data, "Memory allocation") != NULL) {
         delete_input_sequence (input_seq);
         delete_output_sequence (output_seq);
         free(upcased_copy);
         longjmp(_jmp_buf, 1);
       }
       /* sa takes the masked sequences over; delete_output_sequence()
          must not free them */
       if (mp.mdir == fwd) {
          sa->trimmed_masked_seq = output_seq->sequence;
       } else if (mp.mdir == rev) {
          sa->trimmed_masked_seq_r = output_seq->sequence;
       } else {
          sa->trimmed_masked_seq = output_seq->sequence_fwd;
          sa->trimmed_masked_seq_r = output_seq->sequence_rev;
       }
       output_seq->sequence = NULL;
       output_seq->sequence_fwd = NULL;
       output_seq->sequence_rev = NULL;
       delete_input_sequence (input_seq);
       delete_output_sequence (output_seq);
       free(upcased_copy);
       /* The masked sequences are indexed like trimmed_seq, so they must
          have its length. After an error in read_and_mask_sequence() a
          wrong length is only its consequence. */
       if (((sa->trimmed_masked_seq
             && strlen(sa->trimmed_masked_seq) != (size_t) sa->incl_l)
            || (sa->trimmed_masked_seq_r
                && strlen(sa->trimmed_masked_seq_r) != (size_t) sa->incl_l))
           && pr_is_empty(nonfatal_err)) {
          pr_append_new_chunk(nonfatal_err,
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

    /* Copies the reverse complement of the whole sequence into upcased_seq_r */
    sa->upcased_seq_r = (char *) pr_safe_malloc(strlen(sa->sequence) + 1);
    p3_reverse_complement(sa->upcased_seq, sa->upcased_seq_r);
  }

  if (_check_and_adjust_intervals(sa,
                                  seq_len,
                                  first_base_index,
                                  nonfatal_err, warning)) {
    return;
  }

  if (_check_and_adjust_overlap_pos(sa,
                                    sa->primer_overlap_junctions,
                                    &sa->primer_overlap_junctions_count,
                                    "SEQUENCE_OVERLAP_JUNCTION_LIST",
                                    seq_len,
                                    first_base_index,
                                    nonfatal_err, warning)) {
    return;
  }

  if (_check_and_adjust_overlap_pos(sa,
                                    sa->intl_overlap_junctions,
                                    &sa->intl_overlap_junctions_count,
                                    "SEQUENCE_INTERNAL_OVERLAP_JUNCTION_LIST",
                                    seq_len,
                                    first_base_index,
                                    nonfatal_err, warning)) {
    return;
  }

  /* The report prints the regions as given, not the narrowed ones */
  sa->ok_regions_given = sa->ok_regions;

  /* Update ok regions, if non empty. Only for primer pairs: primer lists
     have no product size. An invalid included region (trimmed_seq not
     set) is reported by _pr_data_control(). */
  if (sa->ok_regions.count > 0 && sa->trimmed_seq != NULL
      && pa->pick_left_primer && pa->pick_right_primer
      && pa->primer_task != pick_primer_list
      && pa->primer_task != pick_sequencing_primers) {
    _optimize_ok_regions_list(pa, sa, warning);
  }

}

/*
 * This function uses the max/min product size info and the max/min
 * oligo length in order to reduce the ranges of the ok regions. On
 * some inputs this improves speed dramatically.
 */
static void
_optimize_ok_regions_list(const p3_global_settings *pa,
                          seq_args *sa,
                          pr_append_str *warning)
{
  char buffer[255];
  /* We do this only if we enabled the optimization and
   * the primers were NOT specified. */
  if (!OPTIMIZE_OK_REGIONS || (sa->left_input) || (sa->right_input)) {
    return;
  }

  /* If any pair is allowed, no point in doing this */
  if (sa->ok_regions.any_pair) {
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

  int pmin = INT_MAX;
  int pmax = 0;
  int omin = pa->p_args.min_size;
  int omax = pa->p_args.max_size;

  /* The sizes are validated only later in _pr_data_control(); with
     invalid values the sums below could overflow */
  if (omin < 1 || omax < 1 || omin > MAX_PRIMER_LENGTH || omax > MAX_PRIMER_LENGTH) {
    return;
  }

  /* With PRIMER_PICK_ANYWAY=1 a primer given by two forced positions can
     be shorter than omin or longer than omax. The sums below do not hold
     for it, so the regions are not narrowed then. */
  long long left_size = omin;
  long long right_size = omin;
  if (sa->force_left_start != PR_NULL_FORCE_POSITION
      && sa->force_left_end != PR_NULL_FORCE_POSITION) {
    left_size = (long long) sa->force_left_end - sa->force_left_start + 1;
  }
  if (sa->force_right_start != PR_NULL_FORCE_POSITION
      && sa->force_right_end != PR_NULL_FORCE_POSITION) {
    right_size = (long long) sa->force_right_start - sa->force_right_end + 1;
  }
  if (left_size < omin || left_size > omax
      || right_size < omin || right_size > omax) {
    return;
  }

  /* Determine min/max product size */
  for (int i=0; i<pa->num_intervals; i++) {
    if (pa->pr_min[i] < pmin) { pmin = pa->pr_min[i]; }
    if (pa->pr_max[i] > pmax) { pmax = pa->pr_max[i]; }
  }
  /* No range or a negative or too large size is reported by
     _pr_data_control() */
  if (pa->num_intervals < 1 || pmin < 0 || pmax > PR_MAX_PRODUCT_SIZE) {
    return;
  }

  /* The regions are relative to the included region: its last position */
  int last = (int) strlen(sa->trimmed_seq) - 1;

  /* Update each region */
  for (int i=0; i<sa->ok_regions.count; i++) {
    int ls = -1, le = -1, rs = -1, re = -1;
    int new_ls = -1, new_le = -1, new_rs = -1, new_re = -1;
    /* An empty field is stored as -1,-1. A real region can start or
       end at -1 (relative to the included region), so the flags and
       not the values tell whether a side is known. */
    int have_l = !(sa->ok_regions.left_pairs[i][0] == -1
                   && sa->ok_regions.left_pairs[i][1] == -1);
    int have_r = !(sa->ok_regions.right_pairs[i][0] == -1
                   && sa->ok_regions.right_pairs[i][1] == -1);
    if (have_l) {
      ls = sa->ok_regions.left_pairs[i][0];
      le = sa->ok_regions.left_pairs[i][0]
        + sa->ok_regions.left_pairs[i][1] - 1;
    }
    if (have_r) {
      rs = sa->ok_regions.right_pairs[i][0];
      re = sa->ok_regions.right_pairs[i][0]
        + sa->ok_regions.right_pairs[i][1] - 1;
    }
    /* Compute new right region based on left range and min/max values
       of product size and oligo length */
    if (have_l) {
      new_rs = ls + pmin - omax - 1; /* -1 just to be safe */
      new_re = le - omin + pmax + 1; /* +1 just to be safe */
      /* Move the start only if at least omin bases remain before the end: a
         region that is too large only costs time. re < omin is also true for
         an empty field (re is -1). */
      if ((!have_r || (new_rs > rs)) && ((new_rs < re - omin) || (re < omin))) { rs = new_rs; }
      if ((!have_r || (new_re < re)) && (rs < new_re)) { re = new_re; }
      if (rs < 0) { rs = 0; }
      if (re > last) { re = last; }
      have_r = 1;
    }
    /* Compute new left region based on right range and min/max values
       of product size and oligo length */
    if (have_r) {
      new_ls = rs + omin - pmax - 1; /* -1 just to be safe */
      new_le = re - pmin + omax + 1; /* +1 just to be safe */
      /* The same for the left region */
      if ((!have_l || (new_ls > ls)) && ((new_ls < le - omin) || (le < omin))) { ls = new_ls; }
      if ((!have_l || (new_le < le)) && (ls < new_le)) { le = new_le; }
      if (ls < 0) { ls = 0; }
      if (le > last) { le = last; }
    }

    /* The largest possible product, from ls to re, has re - ls + 1
       bases; it must be at least pmin long */
    if ((pmax > rs - le) && (pmin <= re - ls + 1)) {
      sa->ok_regions.left_pairs[i][0] = ls;
      sa->ok_regions.left_pairs[i][1] = le - ls + 1;
      sa->ok_regions.right_pairs[i][0] = rs;
      sa->ok_regions.right_pairs[i][1] = re - rs + 1;
    } else {
      /* Print the starts in input coordinates. An empty field
         (-1,-1) is printed as it is. */
      int delta_bp = sa->incl_s + p3_get_first_base_index(pa, sa);
      int out_left = sa->ok_regions.left_pairs[i][0];
      int out_right = sa->ok_regions.right_pairs[i][0];
      if (!(sa->ok_regions.left_pairs[i][0] == -1
            && sa->ok_regions.left_pairs[i][1] == -1)) {
        out_left += delta_bp;
      }
      if (!(sa->ok_regions.right_pairs[i][0] == -1
            && sa->ok_regions.right_pairs[i][1] == -1)) {
        out_right += delta_bp;
      }
      snprintf(buffer, 255, "SEQUENCE_PRIMER_PAIR_OK_REGION_LIST[%d,%d,%d,%d] does not allow products of %d-%dbp", \
               out_left, \
               sa->ok_regions.left_pairs[i][1], \
               out_right, \
               sa->ok_regions.right_pairs[i][1], \
               pmin, \
               pmax);
      /* No primer fits into one base, so this entry allows no pair any
         more */
      sa->ok_regions.left_pairs[i][1] = 1;
      sa->ok_regions.right_pairs[i][1] = 1;
      pr_append_new_chunk(warning, buffer);
    }
  }
  /* any_left and any_right not true anymore */
  sa->ok_regions.any_left = 0;
  sa->ok_regions.any_right = 0;
}

/* Build a template for check_primers without SEQUENCE_TEMPLATE and store it
   in sa->sequence: left primer, Ns, internal oligo, Ns, reverse complement of
   the right primer, filled up to the wanted product size. Without any oligo
   sa->sequence stays NULL. Always returns 0. */

static int
fake_a_sequence(seq_args *sa, const p3_global_settings *pa)
{
  long long product_size;
  int ns_to_fill;
  int ns_to_fill_first, ns_to_fill_second;
  size_t left_len = 0, right_len = 0, intl_len = 0;
  size_t given;
  char *p;

  /* Length of each given oligo, 0 if it was not given */
  if (sa->left_input) {
    left_len = strlen(sa->left_input);
  }
  if (sa->right_input) {
    right_len = strlen(sa->right_input);
  }
  if (sa->internal_input) {
    intl_len = strlen(sa->internal_input);
  }
  given = left_len + right_len + intl_len;

  /* Without any primer there is nothing to build;
     _adjust_seq_args() then reports "No primers provided". */
  if (given == 0) {
    return 0;
  }

  /* Determine the product size: the optimum if it is above 0,
     otherwise the middle of the first product size range. */
  if (pa->product_opt_size < 1) {
    product_size = ((long long) pa->pr_min[0] + pa->pr_max[0]) / 2;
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
  ns_to_fill = (int) product_size - (int) given;
  if (ns_to_fill < 0) {
    ns_to_fill = 0;
  }
  ns_to_fill_first = ns_to_fill / 2;
  ns_to_fill_second = ns_to_fill - ns_to_fill_first;

  /* Allocate exactly what is written below */
  sa->sequence = (char *) pr_safe_malloc(given + ns_to_fill + 1);
  p = sa->sequence;
  if (sa->left_input){
    memcpy(p, sa->left_input, left_len);
    p += left_len;
  }
  memset(p, 'N', ns_to_fill_first);
  p += ns_to_fill_first;
  if (sa->internal_input){
    memcpy(p, sa->internal_input, intl_len);
    p += intl_len;
  }
  memset(p, 'N', ns_to_fill_second);
  p += ns_to_fill_second;
  if (sa->right_input){
    p3_reverse_complement(sa->right_input, p);
    p += right_len;
  }
  *p = '\0';
  return 0;
}

/* Penalties must not be negative: the pair search stops at a penalty
   of 0 and cuts the search with bounds that assume that no term
   lowers the penalty. A negative weight would also reward a deviation
   from the optimum. Every weight of p_obj_fn() and obj_fn() needs an
   entry here. Appends one error per bad weight to glob_err and returns 1
   if there is any. */
static int
check_weights(const p3_global_settings *pa, pr_append_str *glob_err)
{
  const struct { const char *tag; double value; } weights[] = {
    { "PRIMER_WT_TM_GT",                       pa->p_args.weights.temp_gt },
    { "PRIMER_WT_TM_LT",                       pa->p_args.weights.temp_lt },
    { "PRIMER_WT_BOUND_GT",                    pa->p_args.weights.bound_gt },
    { "PRIMER_WT_BOUND_LT",                    pa->p_args.weights.bound_lt },
    { "PRIMER_WT_GC_PERCENT_GT",               pa->p_args.weights.gc_content_gt },
    { "PRIMER_WT_GC_PERCENT_LT",               pa->p_args.weights.gc_content_lt },
    { "PRIMER_WT_SIZE_LT",                     pa->p_args.weights.length_lt },
    { "PRIMER_WT_SIZE_GT",                     pa->p_args.weights.length_gt },
    { "PRIMER_WT_SELF_ANY",                    pa->p_args.weights.compl_any },
    { "PRIMER_WT_SELF_END",                    pa->p_args.weights.compl_end },
    { "PRIMER_WT_SELF_ANY_TH",                 pa->p_args.weights.compl_any_th },
    { "PRIMER_WT_SELF_END_TH",                 pa->p_args.weights.compl_end_th },
    { "PRIMER_WT_HAIRPIN_TH",                  pa->p_args.weights.hairpin_th },
    { "PRIMER_WT_NUM_NS",                      pa->p_args.weights.num_ns },
    { "PRIMER_WT_LIBRARY_MISPRIMING",          pa->p_args.weights.repeat_sim },
    { "PRIMER_WT_SEQ_QUAL",                    pa->p_args.weights.seq_quality },
    { "PRIMER_WT_END_QUAL",                    pa->p_args.weights.end_quality },
    { "PRIMER_WT_POS_PENALTY",                 pa->p_args.weights.pos_penalty },
    { "PRIMER_WT_END_STABILITY",               pa->p_args.weights.end_stability },
    { "PRIMER_WT_TEMPLATE_MISPRIMING",         pa->p_args.weights.template_mispriming },
    { "PRIMER_WT_TEMPLATE_MISPRIMING_TH",      pa->p_args.weights.template_mispriming_th },
    { "PRIMER_WT_MASK_FAILURE_RATE",           pa->p_args.weights.failure_rate },
    { "PRIMER_INTERNAL_WT_TM_GT",              pa->o_args.weights.temp_gt },
    { "PRIMER_INTERNAL_WT_TM_LT",              pa->o_args.weights.temp_lt },
    { "PRIMER_INTERNAL_WT_BOUND_GT",           pa->o_args.weights.bound_gt },
    { "PRIMER_INTERNAL_WT_BOUND_LT",           pa->o_args.weights.bound_lt },
    { "PRIMER_INTERNAL_WT_GC_PERCENT_GT",      pa->o_args.weights.gc_content_gt },
    { "PRIMER_INTERNAL_WT_GC_PERCENT_LT",      pa->o_args.weights.gc_content_lt },
    { "PRIMER_INTERNAL_WT_SIZE_LT",            pa->o_args.weights.length_lt },
    { "PRIMER_INTERNAL_WT_SIZE_GT",            pa->o_args.weights.length_gt },
    { "PRIMER_INTERNAL_WT_SELF_ANY",           pa->o_args.weights.compl_any },
    { "PRIMER_INTERNAL_WT_SELF_END",           pa->o_args.weights.compl_end },
    { "PRIMER_INTERNAL_WT_SELF_ANY_TH",        pa->o_args.weights.compl_any_th },
    { "PRIMER_INTERNAL_WT_SELF_END_TH",        pa->o_args.weights.compl_end_th },
    { "PRIMER_INTERNAL_WT_HAIRPIN_TH",         pa->o_args.weights.hairpin_th },
    { "PRIMER_INTERNAL_WT_NUM_NS",             pa->o_args.weights.num_ns },
    { "PRIMER_INTERNAL_WT_LIBRARY_MISHYB",     pa->o_args.weights.repeat_sim },
    { "PRIMER_INTERNAL_WT_SEQ_QUAL",           pa->o_args.weights.seq_quality },
    { "PRIMER_INTERNAL_WT_END_QUAL",           pa->o_args.weights.end_quality },
    { "PRIMER_PAIR_WT_PR_PENALTY",             pa->pr_pair_weights.primer_quality },
    { "PRIMER_PAIR_WT_IO_PENALTY",             pa->pr_pair_weights.io_quality },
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

  for (i = 0; i < (int) (sizeof(weights) / sizeof(weights[0])); i++) {
    if (!isfinite(weights[i].value) || weights[i].value < 0.0) {
      pr_append_new_chunk(glob_err, weights[i].tag);
      pr_append(glob_err, " must be >= 0");
      bad_weight = 1;
    } else if (weights[i].value > MAX_PENALTY_WEIGHT) {
      pr_append_new_chunk(glob_err, weights[i].tag);
      pr_append(glob_err, " must be <= ");
      pr_append(glob_err, MACRO_VALUE_AS_STRING(MAX_PENALTY_WEIGHT));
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
  const struct { const char *tag; double value; int min; int max; } values[] = {
    { "PRIMER_MIN_TM",             pa->p_args.min_tm,    -200, 200 },
    { "PRIMER_OPT_TM",             pa->p_args.opt_tm,    -200, 200 },
    { "PRIMER_MAX_TM",             pa->p_args.max_tm,    -200, 200 },
    { "PRIMER_INTERNAL_MIN_TM",    pa->o_args.min_tm,    -200, 200 },
    { "PRIMER_INTERNAL_OPT_TM",    pa->o_args.opt_tm,    -200, 200 },
    { "PRIMER_INTERNAL_MAX_TM",    pa->o_args.max_tm,    -200, 200 },
    { "PRIMER_MIN_BOUND",          pa->p_args.min_bound,  -10, 110 },
    { "PRIMER_OPT_BOUND",          pa->p_args.opt_bound,  -10, 110 },
    { "PRIMER_MAX_BOUND",          pa->p_args.max_bound,  -10, 110 },
    { "PRIMER_INTERNAL_MIN_BOUND", pa->o_args.min_bound,  -10, 110 },
    { "PRIMER_INTERNAL_OPT_BOUND", pa->o_args.opt_bound,  -10, 110 },
    { "PRIMER_INTERNAL_MAX_BOUND", pa->o_args.max_bound,  -10, 110 },
  };
  char message[80];
  int i;
  int bad_value = 0;

  for (i = 0; i < (int) (sizeof(values) / sizeof(values[0])); i++) {
    if (!(values[i].value >= values[i].min
          && values[i].value <= values[i].max)) {
      snprintf(message, sizeof(message), "%s must be between %d and %d",
               values[i].tag, values[i].min, values[i].max);
      pr_append_new_chunk(glob_err, message);
      bad_value = 1;
    }
  }
  return bad_value;
}

/* Checks the letters of a given primer or internal oligo (NULL if there
   is none). As in the template, letters other than A, C, G, T and N count
   as N with PRIMER_LIBERAL_BASE=1 and give a warning; with 0 they are an
   error. Returns 1 on error, otherwise 0. */
static int
check_given_oligo_bases(const p3_global_settings *pa,
                        const char *oligo,
                        const char *tag,
                        pr_append_str *nonfatal_err,
                        pr_append_str *warning)
{
  if (oligo == NULL || strspn(oligo, "ACGTNacgtn") == strlen(oligo)) {
    return 0;
  }
  if (pa->liberal_base) {
    pr_append_new_chunk(warning, "Unrecognized base in ");
    pr_append(warning, tag);
    return 0;
  }
  pr_append_new_chunk(nonfatal_err, "Unrecognized base in ");
  pr_append(nonfatal_err, tag);
  return 1;
}

/* Set *lowest and *highest to the lowest and highest value that
   end_oligodg() gives for the last five bases of a primer of A, C, G
   and T with the Tm method tm_method (for SantaLucia 0.86 and 6.86, for
   Breslauer 4.60 and 13.40). The values follow from the
   nearest-neighbor tables; they are computed once and again only when
   the method changes. tm_method must be a valid tm_method_type. */
static void
end_stability_range(int tm_method, double *lowest, double *highest)
{
  static P3_THREAD_LOCAL int cached_method = -1;
  static P3_THREAD_LOCAL double low = 0.0;
  static P3_THREAD_LOCAL double high = 0.0;
  static const char bases[] = "ACGT";
  char s[6];
  double dg;
  int i, k;

  if (tm_method != cached_method) {
    s[5] = '\0';
    for (i = 0; i < 1024; i++) {
      for (k = 0; k < 5; k++) {
        s[k] = bases[(i >> (2 * (4 - k))) & 3];
      }
      dg = end_oligodg(s, 5, tm_method);
      if (i == 0 || dg < low) {
        low = dg;
      }
      if (i == 0 || dg > high) {
        high = dg;
      }
    }
    cached_method = tm_method;
  }
  *lowest = low;
  *highest = high;
}

/* Check the settings and the record, after _adjust_seq_args(). Returns 1 if
   there is an error, otherwise 0. Errors of the settings go to glob_err,
   which is fatal, errors of this record to nonfatal_err. Also upper-cases
   trimmed_seq and turns its unknown bases into N, although sa is const. */
int
_pr_data_control(const p3_global_settings *pa,
                 const seq_args *sa,
                 pr_append_str *glob_err,
                 pr_append_str *nonfatal_err,
                 pr_append_str *warning)
{
  static P3_THREAD_LOCAL char s1[MAX_PRIMER_LENGTH+1];
  int i, pr_min, seq_len, overhang_left_len, overhang_right_len;
  char offending_char = '\0';
  overhang_left_len = 0;
  overhang_right_len = 0;

  seq_len = strlen(sa->sequence);

  /* An empty primer or probe would be evaluated as an oligo of length 0 */
  if (sa->left_input && sa->left_input[0] == '\0') {
    pr_append_new_chunk(nonfatal_err, "Empty SEQUENCE_PRIMER");
    return 1;
  }
  if (sa->right_input && sa->right_input[0] == '\0') {
    pr_append_new_chunk(nonfatal_err, "Empty SEQUENCE_PRIMER_REVCOMP");
    return 1;
  }
  if (sa->internal_input && sa->internal_input[0] == '\0') {
    pr_append_new_chunk(nonfatal_err, "Empty SEQUENCE_INTERNAL_OLIGO");
    return 1;
  }

  /* If sequence quality is provided, is it as long as the sequence? */
  if (sa->n_quality !=0 && sa->n_quality != seq_len)
    pr_append_new_chunk(nonfatal_err,
                        "Error in sequence quality data");

  if ((pa->min_left_three_prime_distance < -1) ||
      (pa->min_internal_three_prime_distance < -1) ||
      (pa->min_right_three_prime_distance < -1)) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE, PRIMER_INTERNAL_MIN_THREE_PRIME_DISTANCE "
                        "and PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE must be >= -1");
    return 1;
  }

  if ((pa->p_args.min_quality != 0 || pa->p_args.min_end_quality != 0
       || pa->o_args.min_quality != 0)
      && sa->n_quality == 0) {
    pr_append_new_chunk(nonfatal_err, "Sequence quality data missing");
  }

  /* PR_NULL_FORCE_POSITION marks an unset forced position, so it must
     not be a valid position */
  if (pa->first_base_index <= PR_NULL_FORCE_POSITION) {
    pr_append_new_chunk(glob_err, "Value too small at tag PRIMER_FIRST_BASE_INDEX");
    return 1;
  }

  if (pa->p_args.max_template_mispriming > SHRT_MAX && pa->thermodynamic_template_alignment == 0) {
    pr_append_new_chunk(glob_err, "Value too large at tag PRIMER_MAX_TEMPLATE_MISPRIMING");
    return 1;
  }

  if (pa->pair_max_template_mispriming > SHRT_MAX && pa->thermodynamic_template_alignment == 0) {
    pr_append_new_chunk(glob_err, "Value too large at tag PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING");
    return 1;
  }

  /* The library is always aligned with dpal, so these limits apply
     regardless of thermodynamic_oligo_alignment */
  if (pa->p_args.max_repeat_compl > SHRT_MAX) {
    pr_append_new_chunk(glob_err, "Value too large at tag PRIMER_MAX_LIBRARY_MISPRIMING");
    return 1;
  }
  if (pa->p_args.max_repeat_compl < 0) {
    pr_append_new_chunk(glob_err, "Value too small at tag PRIMER_MAX_LIBRARY_MISPRIMING");
    return 1;
  }

  if (pa->o_args.max_repeat_compl > SHRT_MAX) {
    pr_append_new_chunk(glob_err, "Value too large at tag PRIMER_INTERNAL_MAX_LIBRARY_MISHYB");
    return 1;
  }
  if (pa->o_args.max_repeat_compl < 0) {
    pr_append_new_chunk(glob_err, "Value too small at tag PRIMER_INTERNAL_MAX_LIBRARY_MISHYB");
    return 1;
  }

  if (pa->pair_repeat_compl > SHRT_MAX) {
    pr_append_new_chunk(glob_err, "Value too large at tag PRIMER_PAIR_MAX_LIBRARY_MISPRIMING");
    return 1;
  }
  if (pa->pair_repeat_compl < 0) {
    pr_append_new_chunk(glob_err, "Value too small at tag PRIMER_PAIR_MAX_LIBRARY_MISPRIMING");
    return 1;
  }
  if (pa->max_diff_tm < 0) {
    pr_append_new_chunk(glob_err, "Value too small at tag PRIMER_PAIR_MAX_DIFF_TM");
    return 1;
  }

  if (pa->o_args.max_template_mispriming >= 0 && pa->thermodynamic_template_alignment==0)
    pr_append_new_chunk(glob_err,
                        "PRIMER_INTERNAL_MAX_TEMPLATE_MISHYB is not supported");
  if (pa->o_args.max_template_mispriming_th >= 0 && pa->thermodynamic_template_alignment==1)
    pr_append_new_chunk(glob_err,
                        "PRIMER_INTERNAL_MAX_TEMPLATE_MISHYB_TH is not supported");
  if (pa->p_args.min_size < MIN_PRIMER_LENGTH) {
    pr_append_new_chunk(glob_err, "PRIMER_MIN_SIZE must be >= ");
    pr_append(glob_err, MACRO_VALUE_AS_STRING(MIN_PRIMER_LENGTH));
  }

  if (pa->o_args.min_size < MIN_PRIMER_LENGTH) {
    pr_append_new_chunk(glob_err, "PRIMER_INTERNAL_MIN_SIZE must be >= ");
    pr_append(glob_err, MACRO_VALUE_AS_STRING(MIN_PRIMER_LENGTH));
  }

  if ((pa->pick_left_primer != 0 && pa->pick_left_primer != 1)
      || (pa->pick_right_primer != 0 && pa->pick_right_primer != 1)
      || (pa->pick_internal_oligo != 0 && pa->pick_internal_oligo != 1)) {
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
    pr_append(glob_err, MACRO_VALUE_AS_STRING(MAX_PENALTY_WEIGHT));
  }
  if (!isfinite(pa->inside_penalty)
      || (pa->inside_penalty < 0.0
          && pa->inside_penalty != PR_INFINITE_POSITION_PENALTY)) {
    pr_append_new_chunk(glob_err, "PRIMER_INSIDE_PENALTY must be >= 0 or -1");
  } else if (pa->inside_penalty > MAX_PENALTY_WEIGHT) {
    pr_append_new_chunk(glob_err, "PRIMER_INSIDE_PENALTY must be <= ");
    pr_append(glob_err, MACRO_VALUE_AS_STRING(MAX_PENALTY_WEIGHT));
  }

  if (pa->p_args.max_size > MAX_PRIMER_LENGTH) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_MAX_SIZE exceeds built-in maximum of ");
    pr_append(glob_err, MACRO_VALUE_AS_STRING(MAX_PRIMER_LENGTH));
    return 1;
  }

  if (pa->p_args.opt_size > pa->p_args.max_size) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_OPT_SIZE > PRIMER_MAX_SIZE");
    return 1;
  }

  if (pa->p_args.opt_size < pa->p_args.min_size) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_OPT_SIZE < PRIMER_MIN_SIZE");
    return 1;
  }

  if (pa->o_args.max_size > MAX_PRIMER_LENGTH) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_INTERNAL_MAX_SIZE exceeds built-in maximum of ");
    pr_append(glob_err, MACRO_VALUE_AS_STRING(MAX_PRIMER_LENGTH));
    return 1;
  }

  if (pa->o_args.opt_size > pa->o_args.max_size) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_INTERNAL_OPT_SIZE > PRIMER_INTERNAL_MAX_SIZE");
    return 1;
  }

  if (pa->o_args.opt_size < pa->o_args.min_size) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_INTERNAL_OPT_SIZE < PRIMER_INTERNAL_MIN_SIZE");
    return 1;
  }

  /* A GC clamp can not be bigger than the primer */
  if (pa->gc_clamp > pa->p_args.min_size) {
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
  if (0 == pa->num_intervals) {
    pr_append_new_chunk( glob_err,
                         "Empty value for PRIMER_PRODUCT_SIZE_RANGE");
    return 1;
  }
  for (i = 0; i < pa->num_intervals; i++) {
    if (pa->pr_min[i] > pa->pr_max[i] || pa->pr_min[i] < 0) {
      pr_append_new_chunk(glob_err,
                          "Illegal element in PRIMER_PRODUCT_SIZE_RANGE");
      return 1;
    }
    if (pa->pr_max[i] > PR_MAX_PRODUCT_SIZE) {
      pr_append_new_chunk(glob_err, "Value too large at tag PRIMER_PRODUCT_SIZE_RANGE (maximum "
                          MACRO_VALUE_AS_STRING(PR_MAX_PRODUCT_SIZE) ")");
      return 1;
    }
  }
  if (pa->product_opt_size > PR_MAX_PRODUCT_SIZE) {
    pr_append_new_chunk(glob_err, "Value too large at tag PRIMER_PRODUCT_OPT_SIZE (maximum "
                        MACRO_VALUE_AS_STRING(PR_MAX_PRODUCT_SIZE) ")");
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

  pr_min = INT_MAX;
  /* Check if the primer is bigger than the product */
  for(i=0;i<pa->num_intervals;i++)
    if(pa->pr_min[i]<pr_min) pr_min=pa->pr_min[i];

  if (pa->p_args.max_size > pr_min) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_MAX_SIZE > min PRIMER_PRODUCT_SIZE_RANGE");
    return 1;
  }

  if ((pa->pick_internal_oligo == 1 )
      && pa->o_args.max_size > pr_min) {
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

  if ((pa->p_args.must_match_five_prime != NULL) && (strlen(pa->p_args.must_match_five_prime) != 5)) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_MUST_MATCH_FIVE_PRIME must have 5 characters");
    return 1;
  }
  if ((pa->p_args.must_match_three_prime != NULL) && (strlen(pa->p_args.must_match_three_prime) != 5)) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_MUST_MATCH_THREE_PRIME must have 5 characters");
    return 1;
  }
  if ((pa->o_args.must_match_five_prime != NULL) && (strlen(pa->o_args.must_match_five_prime) != 5)) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_INTERNAL_MUST_MATCH_FIVE_PRIME must have 5 characters");
    return 1;
  }
  if ((pa->o_args.must_match_three_prime != NULL) && (strlen(pa->o_args.must_match_three_prime) != 5)) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_INTERNAL_MUST_MATCH_THREE_PRIME must have 5 characters");
    return 1;
  }

  if (sa->incl_l >= INT_MAX) {
    pr_append_new_chunk(nonfatal_err, "Value for SEQUENCE_INCLUDED_REGION too large");
    return 1;
  }

  /* Same condition as in _adjust_seq_args(), which creates trimmed_seq only
     for a valid region. The checks below use trimmed_seq. */
  if (sa->incl_s < 0 || sa->incl_l < 0
      || (long long) sa->incl_s + sa->incl_l > seq_len) {
    pr_append_new_chunk(nonfatal_err, "Illegal value for SEQUENCE_INCLUDED_REGION");
    return 1;
  }

  /* A sequencing primer has no product, but must fit in the template */
  if (pa->primer_task == pick_sequencing_primers
      && sa->incl_l < pa->p_args.min_size) {
    pr_append_new_chunk(nonfatal_err,
                        "SEQUENCE_TEMPLATE length < PRIMER_MIN_SIZE");
    return 1;
  }

  /* The product must fit in the included region */
  if (sa->incl_l < pr_min && pa->pick_left_primer == 1
      && pa->pick_right_primer == 1) {
    if (pa->primer_task == check_primers) {
      pr_append_new_chunk(warning,
                          "SEQUENCE_INCLUDED_REGION length < min PRIMER_PRODUCT_SIZE_RANGE");
    } else if (pa->primer_task != pick_primer_list
               && pa->primer_task != pick_sequencing_primers) {
      pr_append_new_chunk(nonfatal_err,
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
      pr_append_new_chunk(nonfatal_err,
                          "Cannot accept both SEQUENCE_START_CODON_POSITION and non-default ");
      pr_append(nonfatal_err,
                "arguments for PRIMER_INSIDE_PENALTY or PRIMER_OUTSIDE_PENALTY");
    }
    /* _adjust_seq_args() has already made start_codon_pos relative to the
       included region, so compare with incl_l and add incl_s back when
       looking at the full sequence. */
    if (sa->start_codon_pos > sa->incl_l - 3) {
      pr_append_new_chunk(nonfatal_err,
                          "Start codon position not contained in SEQUENCE_INCLUDED_REGION");
      return 1;
    } else {
      if (sa->start_codon_seq[0] == 'X') {
        pr_append_new_chunk(nonfatal_err,
                            "No codon provided in SEQUENCE_START_CODON_SEQUENCE");
        return 1;
      }
      /* Left of the included region the codon only sets the reading
         frame, but it is compared if the template contains it */
      if (sa->incl_s + sa->start_codon_pos >= 0) {
        const char *codon = sa->sequence + sa->incl_s + sa->start_codon_pos;
        if (((char) toupper((unsigned char) codon[0]) != sa->start_codon_seq[0])
            || ((char) toupper((unsigned char) codon[1]) != sa->start_codon_seq[1])
            || ((char) toupper((unsigned char) codon[2]) != sa->start_codon_seq[2])) {
          pr_append_new_chunk(nonfatal_err,
                              "No start codon at SEQUENCE_START_CODON_POSITION");
          return 1;
        }
      }
    }
  }

  if (NULL != sa->quality) {
    if(pa->p_args.min_quality != 0 && pa->p_args.min_quality < pa->quality_range_min) {
      pr_append_new_chunk(glob_err,
                          "PRIMER_MIN_QUALITY < PRIMER_QUALITY_RANGE_MIN");
      return 1;
    }
    if (pa->p_args.min_quality != 0 && pa->p_args.min_quality > pa->quality_range_max) {
      pr_append_new_chunk(glob_err,
                          "PRIMER_MIN_QUALITY > PRIMER_QUALITY_RANGE_MAX");
      return 1;
    }
    if (pa->p_args.min_end_quality != 0 && pa->p_args.min_end_quality < pa->quality_range_min) {
      pr_append_new_chunk(glob_err,
                          "PRIMER_MIN_END_QUALITY < PRIMER_QUALITY_RANGE_MIN");
      return 1;
    }
    if (pa->p_args.min_end_quality != 0 && pa->p_args.min_end_quality > pa->quality_range_max) {
      pr_append_new_chunk(glob_err,
                          "PRIMER_MIN_END_QUALITY > PRIMER_QUALITY_RANGE_MAX");
      return 1;
    }
    if (pa->o_args.min_quality != 0 && pa->o_args.min_quality <pa->quality_range_min) {
      pr_append_new_chunk(glob_err,
                          "PRIMER_INTERNAL_MIN_QUALITY < PRIMER_QUALITY_RANGE_MIN");
      return 1;
    }
    if (pa->o_args.min_quality != 0 && pa->o_args.min_quality > pa->quality_range_max) {
      pr_append_new_chunk(glob_err,
                          "PRIMER_INTERNAL_MIN_QUALITY > PRIMER_QUALITY_RANGE_MAX");
      return 1;
    }
    for(i=0; i < sa->n_quality; i++) {
      if(sa->quality[i] < pa->quality_range_min ||
         sa->quality[i] > pa->quality_range_max) {
        pr_append_new_chunk(nonfatal_err,
                            "Sequence quality score out of range");
        return 1;
      }
    }
  }
  else {
    /* Without SEQUENCE_QUALITY every oligo gets the highest quality
       (sequence_quality_is_ok()), so the quality weights add nothing */
    if (pa->p_args.weights.seq_quality) {
      pr_append_new_chunk(warning,
                          "PRIMER_WT_SEQ_QUAL has no effect without SEQUENCE_QUALITY");
    }
    if (pa->o_args.weights.seq_quality) {
      pr_append_new_chunk(warning,
                          "PRIMER_INTERNAL_WT_SEQ_QUAL has no effect without SEQUENCE_QUALITY");
    }
    if (pa->p_args.weights.end_quality) {
      pr_append_new_chunk(warning,
                          "PRIMER_WT_END_QUAL has no effect without SEQUENCE_QUALITY");
    }
  }

  /* Checked before the template, which was made from these oligos if
     there is no SEQUENCE_TEMPLATE */
  if (check_given_oligo_bases(pa, sa->left_input,
                              "SEQUENCE_PRIMER", nonfatal_err, warning)
      || check_given_oligo_bases(pa, sa->right_input,
                                 "SEQUENCE_PRIMER_REVCOMP",
                                 nonfatal_err, warning)
      || check_given_oligo_bases(pa, sa->internal_input,
                                 "SEQUENCE_INTERNAL_OLIGO",
                                 nonfatal_err, warning)) {
    return 1;
  }

  if ((offending_char = dna_to_upper(sa->trimmed_seq, 0))) {
    if (pa->liberal_base) {
      pr_append_new_chunk(warning,
                          "Unrecognized base in input sequence");
    } else {
      pr_append_new_chunk(nonfatal_err,
                          "Unrecognized base in input sequence");
      return 1;
    }
  }

  if (NULL != sa->overhang_left) {
    overhang_left_len = strlen(sa->overhang_left);
    if ((unsigned) pa->p_args.max_size  + overhang_left_len > THAL_MAX_ALIGN) {
      pr_append_new_chunk(nonfatal_err,
           "PRIMER_MAX_SIZE + SEQUENCE_OVERHANG_LEFT exceeds built-in maximum of ");
      pr_append(nonfatal_err, MACRO_VALUE_AS_STRING(THAL_MAX_ALIGN));
      return 1;
    }
    if ((offending_char = dna_to_upper(sa->overhang_left, 0))) {
      pr_append_new_chunk(nonfatal_err, "Unrecognized base in left overhang");
      return 1;
    }
  }

  if (NULL != sa->overhang_right) {
    overhang_right_len = strlen(sa->overhang_right);
    if ((unsigned) pa->p_args.max_size + overhang_right_len > THAL_MAX_ALIGN) {
      pr_append_new_chunk(nonfatal_err,
           "PRIMER_MAX_SIZE + SEQUENCE_OVERHANG_RIGHT exceeds built-in maximum of ");
      pr_append(nonfatal_err, MACRO_VALUE_AS_STRING(THAL_MAX_ALIGN));
      return 1;
    }
    if ((offending_char = dna_to_upper(sa->overhang_right, 0))) {
      pr_append_new_chunk(nonfatal_err, "Unrecognized base in right overhang");
      return 1;
    }
  }

  if (check_tm_and_bound(pa, glob_err)) {
    return 1;
  }

  if (pa->p_args.opt_tm < pa->p_args.min_tm
      || pa->p_args.opt_tm > pa->p_args.max_tm) {
    pr_append_new_chunk(glob_err,
                        "Optimum primer Tm lower than minimum or higher than maximum");
    return 1;
  }

  if (pa->o_args.opt_tm < pa->o_args.min_tm
      || pa->o_args.opt_tm > pa->o_args.max_tm) {
    pr_append_new_chunk(glob_err,
                        "Optimum internal oligo Tm lower than minimum or higher than maximum");
    return 1;
  }

  if (pa->p_args.opt_bound < pa->p_args.min_bound
      || pa->p_args.opt_bound > pa->p_args.max_bound) {
    pr_append_new_chunk(glob_err,
                        "Optimum primer fraction binding lower than minimum or higher than maximum");
    return 1;
  }

  if (pa->o_args.opt_bound < pa->o_args.min_bound
      || pa->o_args.opt_bound > pa->o_args.max_bound) {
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
  if ((int) pa->tm_santalucia < (int) breslauer_auto
      || (int) pa->tm_santalucia > (int) santalucia_2004) {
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
    end_stability_range(pa->tm_santalucia, &lowest_end_stability,
                        &highest_end_stability);
    if (pa->max_end_stability >= highest_end_stability) {
      pr_append_new_chunk(warning,
                          "PRIMER_MAX_END_STABILITY too high for "
                          "PRIMER_TM_FORMULA, no effect");
    } else if (pa->max_end_stability < lowest_end_stability) {
      pr_append_new_chunk(warning,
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

  if (pa->p_args.min_gc > pa->p_args.max_gc
      || pa->p_args.min_gc < 0
      || pa->p_args.max_gc > 100) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_MAX_GC and PRIMER_MIN_GC");
    return 1;
  }

  if (pa->o_args.min_gc > pa->o_args.max_gc
      || pa->o_args.min_gc < 0
      || pa->o_args.max_gc > 100) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_INTERNAL_MAX_GC and PRIMER_INTERNAL_MIN_GC");
    return 1;
  }
  /* No lower limit: a negative value sets no optimum */
  if (pa->p_args.opt_gc_content > 100) {
    pr_append_new_chunk(glob_err, "PRIMER_OPT_GC_PERCENT must be <= 100");
    return 1;
  }
  if (pa->o_args.opt_gc_content > 100) {
    pr_append_new_chunk(glob_err,
                        "PRIMER_INTERNAL_OPT_GC_PERCENT must be <= 100");
    return 1;
  }
  if (pa->p_args.num_ns_accepted < 0) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_MAX_NS_ACCEPTED");
    return 1;
  }
  if (pa->o_args.num_ns_accepted < 0){
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_INTERNAL_MAX_NS_ACCEPTED");
    return 1;
  }
  if (pa->p_args.max_self_any < 0 || pa->p_args.max_self_any > SHRT_MAX
      || pa->p_args.max_self_end < 0 || pa->p_args.max_self_end > SHRT_MAX
      || pa->pair_compl_any < 0 || pa->pair_compl_any > SHRT_MAX 
      || pa->pair_compl_end < 0 || pa->pair_compl_end > SHRT_MAX) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for primer complementarity restrictions");
    return 1;
  }
  
  if (pa->p_args.max_self_any_th < 0
      || pa->p_args.max_self_end_th < 0 || pa->p_args.max_hairpin_th < 0
      || pa->pair_compl_any_th < 0 || pa->pair_compl_end_th < 0) {
     pr_append_new_chunk(glob_err,
                         "Illegal value for primer complementarity restrictions (thermod. approach)");
     return 1;
  }
   
  if( pa->o_args.max_self_any < 0 || pa->o_args.max_self_any > SHRT_MAX
      || pa->o_args.max_self_end < 0 || pa->o_args.max_self_end > SHRT_MAX) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for internal oligo complementarity restrictions");
    return 1;
  }
  
  if( pa->o_args.max_self_any_th < 0
      || pa->o_args.max_self_end_th < 0 || pa->o_args.max_hairpin_th < 0) {
     pr_append_new_chunk(glob_err,
                         "Illegal value for internal oligo complementarity restrictions");
     return 1;
  }
   
  /* The salt corrections take the logarithm of the concentration in
     mol/l, so a value that is 0 after the division is no salt. The
     negated tests down to formamide also reject NaN, which a program
     that uses the library can set. */
  if (!(pa->p_args.salt_conc / 1000.0 > 0) || !(pa->p_args.dna_conc > 0)) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for primer salt or dna concentration");
    return 1;
  }

  if (!(pa->p_args.dntp_conc >= 0)
      || !(pa->p_args.divalent_conc >= 0)) { /* added by T.Koressaar */
    pr_append_new_chunk(glob_err, "Illegal value for primer divalent salt or dNTP concentration");
    return 1;
  }

  if (!(pa->o_args.salt_conc / 1000.0 > 0) || !(pa->o_args.dna_conc > 0)) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for internal oligo salt or dna concentration");
    return 1;
  }

  if (!(pa->o_args.dntp_conc >= 0)
      || !(pa->o_args.divalent_conc >= 0)) { /* added by T.Koressaar */
    pr_append_new_chunk(glob_err,
                        "Illegal value for internal oligo divalent salt or dNTP concentration");
    return 1;
  }

  /* Negative values would reverse the DMSO and formamide corrections
     and raise the Tm */
  if (!(pa->p_args.dmso_conc >= 0.0 && pa->p_args.dmso_conc <= 100.0)
      || !(pa->p_args.dmso_fact >= 0.0
           && pa->p_args.dmso_fact <= PR_MAX_DMSO_FACTOR)
      || !(pa->p_args.formamide_conc >= 0.0
           && pa->p_args.formamide_conc <= PR_MAX_FORMAMIDE_CONC)) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for primer DMSO or formamide concentration "
                        "or DMSO factor");
    return 1;
  }

  if (!(pa->o_args.dmso_conc >= 0.0 && pa->o_args.dmso_conc <= 100.0)
      || !(pa->o_args.dmso_fact >= 0.0
           && pa->o_args.dmso_fact <= PR_MAX_DMSO_FACTOR)
      || !(pa->o_args.formamide_conc >= 0.0
           && pa->o_args.formamide_conc <= PR_MAX_FORMAMIDE_CONC)) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for internal oligo DMSO or formamide concentration "
                        "or DMSO factor");
    return 1;
  }

  /* Internal oligos and primers are usually in the same reaction;
     different salt conditions give Tm values that do not fit together */
  if (pa->pick_internal_oligo
      && (pa->pick_left_primer || pa->pick_right_primer)) {
    char salt_diff[300];
    salt_diff[0] = '\0';
    if (pa->o_args.salt_conc != pa->p_args.salt_conc) {
      strcat(salt_diff, " PRIMER_INTERNAL_SALT_MONOVALENT");
    }
    if (pa->o_args.divalent_conc != pa->p_args.divalent_conc) {
      strcat(salt_diff, " PRIMER_INTERNAL_SALT_DIVALENT");
    }
    if (pa->o_args.dntp_conc != pa->p_args.dntp_conc) {
      strcat(salt_diff, " PRIMER_INTERNAL_DNTP_CONC");
    }
    if (salt_diff[0] != '\0') {
      char buffer[sizeof(salt_diff) + 120];
      snprintf(buffer, sizeof(buffer),
               "Internal oligo and primers are calculated for different "
               "salt conditions; differs from the primer value:%s",
               salt_diff);
      pr_append_new_chunk(warning, buffer);
    }

    char additive_diff[150];
    additive_diff[0] = '\0';
    if (pa->o_args.dmso_conc != pa->p_args.dmso_conc) {
      strcat(additive_diff, " PRIMER_INTERNAL_DMSO_CONC");
    }
    if (pa->o_args.dmso_fact != pa->p_args.dmso_fact) {
      strcat(additive_diff, " PRIMER_INTERNAL_DMSO_FACTOR");
    }
    if (pa->o_args.formamide_conc != pa->p_args.formamide_conc) {
      strcat(additive_diff, " PRIMER_INTERNAL_FORMAMIDE_CONC");
    }
    if (additive_diff[0] != '\0') {
      char buffer[sizeof(additive_diff) + 120];
      snprintf(buffer, sizeof(buffer),
               "Internal oligo and primers are calculated for different "
               "DMSO or formamide settings; differs from the primer value:%s",
               additive_diff);
      pr_append_new_chunk(warning, buffer);
    }
  }

  if (!_PR_DEFAULT_POSITION_PENALTIES(pa) && sa->tar2.count > 1) {
    pr_append_new_chunk(nonfatal_err,
                        "Non-default inside penalty or outside penalty ");
    pr_append(nonfatal_err,
              "is valid only when number of targets <= 1");
  }
  if (!_PR_DEFAULT_POSITION_PENALTIES(pa) && 0 == sa->tar2.count) {
    pr_append_new_chunk(warning,
                        "Non-default inside penalty or outside penalty ");
    pr_append(warning,
              "has no effect when number of targets is 0");
  }
  /* check_primers uses the given primers without these flags */
  if (pa->primer_task != check_primers) {
    if (pa->pick_left_primer != 1 && sa->left_input) {
      pr_append_new_chunk(warning,
                          "SEQUENCE_PRIMER has no effect without PRIMER_PICK_LEFT_PRIMER=1");
    }
    if (pa->pick_right_primer != 1 && sa->right_input) {
      pr_append_new_chunk(warning,
                          "SEQUENCE_PRIMER_REVCOMP has no effect without PRIMER_PICK_RIGHT_PRIMER=1");
    }
  }
  if (pa->pick_internal_oligo != 1 && sa->internal_input) {
    pr_append_new_chunk(nonfatal_err,
                        "Not specified to pick internal oligos");
    pr_append(nonfatal_err,
              " but a specific internal oligo is provided");
  }
  if (sa->internal_input) {
    if (strlen(sa->internal_input) > MAX_PRIMER_LENGTH) {
      pr_append_new_chunk(nonfatal_err,
                          "Specified internal oligo exceeds built-in maximum of ");
      pr_append(nonfatal_err, MACRO_VALUE_AS_STRING(MAX_PRIMER_LENGTH));
      return 1;
    }
    if (strlen(sa->internal_input) > (unsigned) pa->o_args.max_size)
      pr_append_new_chunk(warning,
                          "Specified internal oligo > PRIMER_INTERNAL_MAX_SIZE");

    if (strlen(sa->internal_input) < MIN_PRIMER_LENGTH) {
      pr_append_new_chunk(nonfatal_err,
                          "Specified internal oligo shorter than ");
      pr_append(nonfatal_err, MACRO_VALUE_AS_STRING(MIN_PRIMER_LENGTH));
    } else if (strlen(sa->internal_input) < (unsigned) pa->o_args.min_size) {
      pr_append_new_chunk(warning,
                          "Specified internal oligo < PRIMER_INTERNAL_MIN_SIZE");
    }

    /* PRIMER_INTERNAL_NO_5_PRIME_G filters only the search; a specified
       oligo is used, but gets a warning. It is printed as given, so its
       first base is its 5' end. */
    if (pa->no_internal_oligo_5_G > 0
        && toupper((unsigned char) sa->internal_input[0]) == 'G') {
      pr_append_new_chunk(warning,
                          "Specified internal oligo has a G at the 5' end");
    }

    /* With PRIMER_INTERNAL_REV_COMP_G_RICH the oligo may also be given
       as the reverse complement, see add_one_primer() */
    char intl_rc[MAX_PRIMER_LENGTH + 1];
    int rc_ok = pa->rev_comp_internal_oligo_g_c > 0;
    p3_reverse_complement(sa->internal_input, intl_rc);
    if (!oligo_in_sequence(sa->sequence, sa->internal_input)
        && !(rc_ok && oligo_in_sequence(sa->sequence, intl_rc))) {
      pr_append_new_chunk(nonfatal_err,
                          "Specified internal oligo not in sequence");
    } else if (!oligo_in_sequence(sa->trimmed_seq, sa->internal_input)
               && !(rc_ok && oligo_in_sequence(sa->trimmed_seq, intl_rc))) {
      pr_append_new_chunk(nonfatal_err,
                          "Specified internal oligo not in Included Region");
    }
  }
  if (sa->left_input) {
    if (strlen(sa->left_input) > MAX_PRIMER_LENGTH) {
      pr_append_new_chunk(nonfatal_err,
                          "Specified left primer exceeds built-in maximum of ");
      pr_append(nonfatal_err, MACRO_VALUE_AS_STRING(MAX_PRIMER_LENGTH));
      return 1;
    }
    if (strlen(sa->left_input) + overhang_left_len > THAL_MAX_ALIGN) {
      pr_append_new_chunk(nonfatal_err,
                          "Specified left primer + overhang exceeds built-in maximum of ");
      pr_append(nonfatal_err, MACRO_VALUE_AS_STRING(THAL_MAX_ALIGN));
      return 1;
    }
    if (strlen(sa->left_input) > (unsigned) pa->p_args.max_size)
      pr_append_new_chunk(warning,
                          "Specified left primer > PRIMER_MAX_SIZE");
    if (strlen(sa->left_input) < MIN_PRIMER_LENGTH) {
      pr_append_new_chunk(nonfatal_err,
                          "Specified left primer shorter than ");
      pr_append(nonfatal_err, MACRO_VALUE_AS_STRING(MIN_PRIMER_LENGTH));
    } else if (strlen(sa->left_input) < (unsigned) pa->p_args.min_size) {
      pr_append_new_chunk(warning,
                          "Specified left primer < PRIMER_MIN_SIZE");
    }
    if (!oligo_in_sequence(sa->sequence, sa->left_input)) {
      pr_append_new_chunk(nonfatal_err,
                          "Specified left primer not in sequence");
    } else if (!oligo_in_sequence(sa->trimmed_seq, sa->left_input)) {
      pr_append_new_chunk(nonfatal_err,
                          "Specified left primer not in Included Region");
    }
  }
  if (sa->right_input) {
    if (strlen(sa->right_input) > MAX_PRIMER_LENGTH) {
      pr_append_new_chunk(nonfatal_err,
                          "Specified right primer exceeds built-in maximum of ");
      pr_append(nonfatal_err, MACRO_VALUE_AS_STRING(MAX_PRIMER_LENGTH));
      return 1;
    }
    if (strlen(sa->right_input) + overhang_right_len > THAL_MAX_ALIGN) {
      pr_append_new_chunk(nonfatal_err,
                          "Specified right primer + overhang exceeds built-in maximum of ");
      pr_append(nonfatal_err, MACRO_VALUE_AS_STRING(THAL_MAX_ALIGN));
      return 1;
    }
    if (strlen(sa->right_input) < MIN_PRIMER_LENGTH) {
      pr_append_new_chunk(nonfatal_err,
                          "Specified right primer shorter than ");
      pr_append(nonfatal_err, MACRO_VALUE_AS_STRING(MIN_PRIMER_LENGTH));
    } else if (strlen(sa->right_input) < (unsigned) pa->p_args.min_size) {
      pr_append_new_chunk(warning,
                          "Specified right primer < PRIMER_MIN_SIZE");
    }
    if (strlen(sa->right_input) > (unsigned) pa->p_args.max_size)
      pr_append_new_chunk(warning,
                          "Specified right primer > PRIMER_MAX_SIZE");
    p3_reverse_complement(sa->right_input,s1);
    if (!oligo_in_sequence(sa->sequence, s1)) {
      pr_append_new_chunk(nonfatal_err,
                          "Specified right primer not in sequence");
    } else if (!oligo_in_sequence(sa->trimmed_seq, s1)) {
      pr_append_new_chunk(nonfatal_err,
                          "Specified right primer not in Included Region");
    } else if (sa->left_input) {
      if (strcmp_nocase(sa->left_input, s1) == 0) {
        pr_append_new_chunk(nonfatal_err,
                          "Specified left and right primer are reverse complementary");
      }
      if (strcmp_nocase(sa->left_input, sa->right_input) == 0) {
        pr_append_new_chunk(warning,
                          "Specified left and right primer are identical");
      }
    }
  }

  /* Only pairs are checked for the junctions, see
     choose_pair_or_triple() */
  if (sa->primer_overlap_junctions_count > 0
      && (!pa->pick_left_primer || !pa->pick_right_primer
          || pa->primer_task == pick_primer_list
          || pa->primer_task == pick_sequencing_primers)) {
    pr_append_new_chunk(warning,
                        "SEQUENCE_OVERLAP_JUNCTION_LIST has no effect when no primer pairs are picked");
  }

  /* make_complete_primer_lists() and pick_sequencing_primer_list() do
     not use given oligos */
  if (pa->primer_task == pick_primer_list
      || pa->primer_task == pick_sequencing_primers) {
    if (sa->left_input != NULL || sa->right_input != NULL
        || sa->internal_input != NULL) {
      pr_append_new_chunk(warning,
                          "SEQUENCE_PRIMER, SEQUENCE_PRIMER_REVCOMP and SEQUENCE_INTERNAL_OLIGO have no effect with this PRIMER_TASK");
    }
  }

  /* Weights that cannot have an effect are allowed. A negative
     PRIMER_OPT_GC_PERCENT, PRIMER_INTERNAL_OPT_GC_PERCENT or
     PRIMER_PRODUCT_OPT_TM, and a PRIMER_PRODUCT_OPT_SIZE of 0 or
     below, set no optimum (the default): p_obj_fn() and obj_fn() then
     ignore their weights without a warning. A weight that needs
     internal oligos or a library that is missing gives a warning. */
  if ((pa->pick_internal_oligo != 1) &&
      (pa->pr_pair_weights.io_quality)) {
    pr_append_new_chunk(warning,
                        "PRIMER_PAIR_WT_IO_PENALTY has no effect when no internal oligo is picked");
  }

  /* As for any other lack of memory, choose_primers() returns NULL */
  if (pa->p_args.repeat_lib_out_of_memory
      || pa->o_args.repeat_lib_out_of_memory) {
    errno = ENOMEM;
    longjmp(_jmp_buf, 1);
  }
  /* A library that could not be read completely; primer3_core reports
     this already when it reads the record */
  if (pa->p_args.repeat_lib != NULL
      && pa->p_args.repeat_lib->error.data != NULL) {
    pr_append_new_chunk(glob_err, pa->p_args.repeat_lib->error.data);
    return 1;
  }
  if (pa->o_args.repeat_lib != NULL
      && pa->o_args.repeat_lib->error.data != NULL) {
    pr_append_new_chunk(glob_err, pa->o_args.repeat_lib->error.data);
    return 1;
  }
  /* p3_end_record() adds the reverse complements */
  if ((pa->p_args.repeat_lib != NULL
       && pa->p_args.repeat_lib->rev_compl_seqs == NULL)
      || (pa->o_args.repeat_lib != NULL
          && pa->o_args.repeat_lib->rev_compl_seqs == NULL)) {
    pr_append_new_chunk(glob_err,
                        "p3_end_record() missing after p3_init_library()");
    return 1;
  }

  if (pa->p_args.weights.repeat_sim && (!seq_lib_num_seq(pa->p_args.repeat_lib))) {
    pr_append_new_chunk(warning,
                        "PRIMER_WT_LIBRARY_MISPRIMING has no effect without PRIMER_MISPRIMING_LIBRARY");
  }

  if (pa->o_args.weights.repeat_sim && (!seq_lib_num_seq(pa->o_args.repeat_lib))) {
    pr_append_new_chunk(warning,
                        "PRIMER_INTERNAL_WT_LIBRARY_MISHYB has no effect without PRIMER_INTERNAL_MISHYB_LIBRARY");
  }

  if (pa->pr_pair_weights.repeat_sim && (!(seq_lib_num_seq(pa->p_args.repeat_lib)))) {
    pr_append_new_chunk(warning,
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
    pr_append_new_chunk(nonfatal_err,
                        "SEQUENCE_FORCE_LEFT_START > SEQUENCE_FORCE_LEFT_END");
    return 1;
  }

  if((sa->force_right_end != PR_NULL_FORCE_POSITION) && (sa->force_right_start != PR_NULL_FORCE_POSITION)
     && (sa->force_right_end > sa->force_right_start)) {
    pr_append_new_chunk(nonfatal_err,
                        "SEQUENCE_FORCE_RIGHT_END > SEQUENCE_FORCE_RIGHT_START");
    return 1;
  }

  /* Both on the same bases, see the same check of given primers */
  if (sa->force_left_start != PR_NULL_FORCE_POSITION
      && sa->force_left_end != PR_NULL_FORCE_POSITION
      && sa->force_left_start == sa->force_right_end
      && sa->force_left_end == sa->force_right_start) {
    pr_append_new_chunk(nonfatal_err,
                        "Forced left and right primer are reverse complementary");
    return 1;
  }

  /* With both ends forced the primer length is taken from the
     positions, not limited by PRIMER_MIN_SIZE or PRIMER_MAX_SIZE; the
     primer must have at least MIN_PRIMER_LENGTH bases, and the primer
     and the primer with its overhang must fit the oligo buffers. */
  if ((sa->force_left_start != PR_NULL_FORCE_POSITION) && (sa->force_left_end != PR_NULL_FORCE_POSITION)) {
    if (sa->force_left_end - sa->force_left_start + 1 < MIN_PRIMER_LENGTH) {
      pr_append_new_chunk(nonfatal_err,
                          "Forced left primer shorter than ");
      pr_append(nonfatal_err, MACRO_VALUE_AS_STRING(MIN_PRIMER_LENGTH));
      return 1;
    }
    if (sa->force_left_end - sa->force_left_start >= MAX_PRIMER_LENGTH) {
      pr_append_new_chunk(nonfatal_err,
                          "Forced left primer longer than ");
      pr_append(nonfatal_err, MACRO_VALUE_AS_STRING(MAX_PRIMER_LENGTH));
      return 1;
    }
    if (sa->force_left_end - sa->force_left_start + 1
        + overhang_left_len > THAL_MAX_ALIGN) {
      pr_append_new_chunk(nonfatal_err,
                          "Forced left primer + overhang longer than ");
      pr_append(nonfatal_err, MACRO_VALUE_AS_STRING(THAL_MAX_ALIGN));
      return 1;
    }
  }

  if ((sa->force_right_start != PR_NULL_FORCE_POSITION) && (sa->force_right_end != PR_NULL_FORCE_POSITION)) {
    if (sa->force_right_start - sa->force_right_end + 1 < MIN_PRIMER_LENGTH) {
      pr_append_new_chunk(nonfatal_err,
                          "Forced right primer shorter than ");
      pr_append(nonfatal_err, MACRO_VALUE_AS_STRING(MIN_PRIMER_LENGTH));
      return 1;
    }
    if (sa->force_right_start - sa->force_right_end >= MAX_PRIMER_LENGTH) {
      pr_append_new_chunk(nonfatal_err,
                          "Forced right primer longer than ");
      pr_append(nonfatal_err, MACRO_VALUE_AS_STRING(MAX_PRIMER_LENGTH));
      return 1;
    }
    if (sa->force_right_start - sa->force_right_end + 1
        + overhang_right_len > THAL_MAX_ALIGN) {
      pr_append_new_chunk(nonfatal_err,
                          "Forced right primer + overhang longer than ");
      pr_append(nonfatal_err, MACRO_VALUE_AS_STRING(THAL_MAX_ALIGN));
      return 1;
    }
  }

  if (pa->p_args.min_5_prime_overlap_of_junction < 1) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_MIN_5_PRIME_OVERLAP_OF_JUNCTION");
    return 1;
  }

  if (pa->p_args.min_3_prime_overlap_of_junction < 1) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_MIN_3_PRIME_OVERLAP_OF_JUNCTION");
    return 1;
  }

  if ((sa->primer_overlap_junctions_count > 0) &&
      (pa->p_args.min_5_prime_overlap_of_junction > (pa->p_args.max_size / 2))) {
    pr_append_new_chunk(nonfatal_err,
                        "PRIMER_MIN_5_PRIME_OVERLAP_OF_JUNCTION > PRIMER_MAX_SIZE / 2");
    return 1;
  }

  if ((sa->primer_overlap_junctions_count > 0) &&
      (pa->p_args.min_3_prime_overlap_of_junction > (pa->p_args.max_size / 2))) {
    pr_append_new_chunk(nonfatal_err,
                        "PRIMER_MIN_3_PRIME_OVERLAP_OF_JUNCTION > PRIMER_MAX_SIZE / 2");
    return 1;
  }
  
  if (pa->o_args.min_5_prime_overlap_of_junction < 1) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_INTERNAL_MIN_5_PRIME_OVERLAP_OF_JUNCTION");
    return 1;
  }

  if (pa->o_args.min_3_prime_overlap_of_junction < 1) {
    pr_append_new_chunk(glob_err,
                        "Illegal value for PRIMER_INTERNAL_MIN_3_PRIME_OVERLAP_OF_JUNCTION");
    return 1;
  }

  if ((sa->intl_overlap_junctions_count > 0) &&
      (pa->o_args.min_5_prime_overlap_of_junction > (pa->o_args.max_size / 2))) {
    pr_append_new_chunk(nonfatal_err,
                        "PRIMER_INTERNAL_MIN_5_PRIME_OVERLAP_OF_JUNCTION > PRIMER_INTERNAL_MAX_SIZE / 2");
    return 1;
  }

  if ((sa->intl_overlap_junctions_count > 0) &&
      (pa->o_args.min_3_prime_overlap_of_junction > (pa->o_args.max_size / 2))) {
    pr_append_new_chunk(nonfatal_err,
                        "PRIMER_INTERNAL_MIN_3_PRIME_OVERLAP_OF_JUNCTION > PRIMER_INTERNAL_MAX_SIZE / 2");
    return 1;
  }

  if (pa->p_args.divalent_conc > 0.0 && pa->p_args.dntp_conc <= 0.0) {
    pr_append_new_chunk(warning,
                        "PRIMER_SALT_DIVALENT > 0.0 "
                        "but PRIMER_DNTP_CONC <= 0.0; "
                        "use reasonable value for PRIMER_DNTP_CONC");
  }

  if (pa->pick_internal_oligo
      && pa->o_args.divalent_conc > 0.0 && pa->o_args.dntp_conc <= 0.0) {
    pr_append_new_chunk(warning,
                        "PRIMER_INTERNAL_SALT_DIVALENT > 0.0 "
                        "but PRIMER_INTERNAL_DNTP_CONC <= 0.0; "
                        "use reasonable value for PRIMER_INTERNAL_DNTP_CONC");
  }

  if ((pa->p_args.must_match_five_prime != NULL) &&
      (test_must_match_parameters(pa->p_args.must_match_five_prime))) {
    pr_append_new_chunk(glob_err,
                        "Illegal values for PRIMER_MUST_MATCH_FIVE_PRIME");
    return 1;
  }

  if ((pa->p_args.must_match_three_prime != NULL) &&
      (test_must_match_parameters(pa->p_args.must_match_three_prime))) {
    pr_append_new_chunk(glob_err,
                        "Illegal values for PRIMER_MUST_MATCH_THREE_PRIME");
    return 1;
  }
  
  if ((pa->o_args.must_match_five_prime != NULL) &&
      (test_must_match_parameters(pa->o_args.must_match_five_prime))) {
    pr_append_new_chunk(glob_err,
                        "Illegal values for PRIMER_INTERNAL_MUST_MATCH_FIVE_PRIME");
    return 1;
  }
  
  if ((pa->o_args.must_match_three_prime != NULL) &&
      (test_must_match_parameters(pa->o_args.must_match_three_prime))) {
    pr_append_new_chunk(glob_err,
                        "Illegal values for PRIMER_INTERNAL_MUST_MATCH_THREE_PRIME");
    return 1;
  }
  
  return (NULL == nonfatal_err->data && NULL == glob_err->data) ? 0 : 1;
} /* _pr_data_control */

/* Make the overlap junctions of one tag relative to the included region. list
   holds *count positions: before the call they count from first_index, after
   it they are indexes in trimmed_seq. seq_len is the length of the whole
   template. A junction outside of the included region stays in the list,
   negative or beyond incl_l; it only gives a warning. Returns 1 after an
   error in nonfatal_err, otherwise 0. */
static int
_check_and_adjust_overlap_pos(seq_args *sa,
                              int *list,
                              int *count, 
                              const char *tag,
                              int seq_len,
                              int first_index,
                              pr_append_str *nonfatal_err,
                              pr_append_str *warning) {
  int i;
  int outside_warning_issued = 0;
  char buffer[255];

  if (*count == 0) {
    return 0;
  }

  for (i = 0; i < *count; i++) {
    /* Subtract first_index from the "must overlap" positions */
    list[i] = clamp_to_int((long long) list[i] - first_index);

    if (list[i] >= seq_len) {
      snprintf(buffer, 255, "%s beyond end of sequence", tag);
      pr_append_new_chunk(nonfatal_err, buffer);
      return 1;
    }

    if (list[i] < 0) {
      snprintf(buffer, 255, "Negative %s position", tag);
      pr_append_new_chunk(nonfatal_err, buffer);
      return 1;
    }

    /* Make the junctions relative to the included region. */
    list[i] = clamp_to_int((long long) list[i] - sa->incl_s);

    /* A junction outside of the included region gives only a warning. */
    if (list[i] < 0 
        || list[i] >= sa->incl_l) {
      if (!outside_warning_issued) {
        snprintf(buffer, 255, "%s outside of SEQUENCE_INCLUDED_REGION", tag);
        pr_append_new_chunk(warning, buffer);
        outside_warning_issued = 1;
      }
    }
  }

  return 0;
}

/*
 * Takes an upper case oligo sequence and a maximum allowed number of
 * identical consecutive base pairs. Returns 0 if a run of more than
 * max_poly_x base pairs is not possible for seq and 1 otherwise.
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
_pr_violates_poly_x(const char *seq, int max_poly_x) {
  int i;
  int run = 0;      /* length of the current run, Ns included */
  int n_tail = 0;   /* Ns at the end of the current run */
  char base = 'N';  /* base of the current run, 'N' while only Ns */

  if (max_poly_x < 1) {
    return 0;
  }
  for (i = 0; seq[i] != '\0'; i++) {
    if (seq[i] == 'N') {
      run++;
      n_tail++;
    } else if (seq[i] == base || base == 'N') {
      base = seq[i];
      run++;
      n_tail = 0;
    } else {
      /* A new base: the Ns just before it may be this base, too */
      base = seq[i];
      run = n_tail + 1;
      n_tail = 0;
    }
    if (run > max_poly_x) {
      return 1;
    }
  }
  return 0;
}

/* Make the targets, the excluded regions, the ok regions and the start codon
   relative to the included region, so that they are indexes in trimmed_seq.
   incl_s and start_codon_pos must already be 0-based in the whole template
   (see _adjust_seq_args()); the intervals still count from first_index.
   Returns 1 after an error in nonfatal_err, otherwise 0. */
static int
_check_and_adjust_intervals(seq_args *sa,
                            int seq_len,
                            int first_index,
                            pr_append_str * nonfatal_err,
                            pr_append_str *warning) {
  /* The left and the right OK regions give each warning only once */
  int ok_region_warned = 0;
  int ok_region_before_warned = 0;

  if (_check_and_adjust_1_interval("SEQUENCE_TARGET",
                                   sa->tar2.count, 
                                   sa->tar2.pairs,
                                   seq_len,
                                   first_index,
                                   nonfatal_err, sa, warning, 0, NULL, NULL)
      == 1) return 1;
  sa->start_codon_pos = clamp_to_int((long long) sa->start_codon_pos - sa->incl_s);

  if (_check_and_adjust_1_interval("SEQUENCE_EXCLUDED_REGION",
                                   sa->excl2.count, sa->excl2.pairs,
                                   seq_len, first_index, 
                                   nonfatal_err, sa, warning, 0, NULL, NULL)
      == 1) return 1;

  if (_check_and_adjust_1_interval("SEQUENCE_INTERNAL_EXCLUDED_REGION",
                                   sa->excl_internal2.count,
                                   sa->excl_internal2.pairs,
                                   seq_len,
                                   first_index,
                                   nonfatal_err, sa, warning, 0, NULL, NULL)
      == 1) return 1;
  if (_check_and_adjust_1_interval("SEQUENCE_PRIMER_PAIR_OK_REGION_LIST",
                                   sa->ok_regions.count, 
                                   sa->ok_regions.left_pairs,
                                   seq_len,
                                   first_index,
                                   nonfatal_err, sa, warning, 1,
                                   &ok_region_warned,
                                   &ok_region_before_warned)
      == 1) return 1;
  if (_check_and_adjust_1_interval("SEQUENCE_PRIMER_PAIR_OK_REGION_LIST",
                                   sa->ok_regions.count, 
                                   sa->ok_regions.right_pairs,
                                   seq_len,
                                   first_index,
                                   nonfatal_err, sa, warning, 1,
                                   &ok_region_warned,
                                   &ok_region_before_warned)
      == 1) return 1;
  return 0;
}

/*
 * Make the intervals (start and length) of one tag relative to the included
 * region. The starts count from first_index before the call; after it they
 * are indexes in trimmed_seq. A part before the sequence is cut off. An
 * interval that leaves the included region is not cut, so its start can be
 * negative. Both give a warning.
 * With empty_allowed, -1,-1 is an empty region and is not changed.
 * outside_warned and before_warned remember these warnings, so that several
 * calls for one tag do not repeat them; NULL if there is only one call.
 * Returns 1 after an error in err, otherwise 0.
 */
static int
_check_and_adjust_1_interval(const char *tag_name,
                             int num_intervals,
                             interval_array_t intervals,
                             int seq_len,
                             int first_index,
                             pr_append_str *err,
                             seq_args *sa,
                             pr_append_str *warning,
                             int empty_allowed,
                             int *outside_warned,
                             int *before_warned)
{
  int i;
  int warned = 0;
  int warned_before = 0;

  /* NULL: the tag is checked with this call only */
  if (outside_warned == NULL) {
    outside_warned = &warned;
  }
  if (before_warned == NULL) {
    before_warned = &warned_before;
  }

  /* Subtract the first_index from the start positions in the interval
     array */
  for (i = 0; i < num_intervals; i++) {
    if (empty_allowed && (intervals[i][0] == -1) && (intervals[i][1] == -1))
      continue;
    /* A region is empty if its length is -1; the start may be -1 with
       a negative first_index */
    if (empty_allowed && (intervals[i][0] != -1) && (intervals[i][1] == -1)) {
      pr_append_new_chunk(err, tag_name);
      pr_append(err, " illegal interval");
      return 1;
    }
    intervals[i][0] = clamp_to_int((long long) intervals[i][0] - first_index);
    if (intervals[i][0] < 0) {
      /* A negative length is reported below */
      if (intervals[i][1] >= 0) {
        if ((long long) intervals[i][0] + intervals[i][1] <= 0) {
          pr_append_new_chunk(err, tag_name);
          pr_append(err, " before start of sequence");
          return 1;
        }
        if (!*before_warned) {
          pr_append_new_chunk(warning, tag_name);
          pr_append(warning, " starts before the sequence");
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
    if ((long long) intervals[i][0] + intervals[i][1] > seq_len) {
      pr_append_new_chunk(err, tag_name);
      pr_append(err, " beyond end of sequence");
      return 1;
    }
    /* Cause the interval start to be relative to the included region. */
    intervals[i][0] = clamp_to_int((long long) intervals[i][0] - sa->incl_s);
    /* Check that intervals are within the included region. */
    if (intervals[i][0] < 0
        || (long long) intervals[i][0] + intervals[i][1] > sa->incl_l) {
      if (!*outside_warned) {
        pr_append_new_chunk(warning, tag_name);
        pr_append(warning,
                  " outside of SEQUENCE_INCLUDED_REGION");
        *outside_warned = 1;
      }
    }
    if (intervals[i][1] < 0) {
      pr_append_new_chunk(err, "Negative ");
      pr_append(err, tag_name);
      pr_append(err, " length");
      return 1;
    }
  }
  return 0;
} /* _check_and_adjust_1_interval */

/* ============================================================ */
/* END functions that check and modify the input                */
/* ============================================================ */

/* ============================================================ */
/* BEGIN create primer files functions                          */
/* ============================================================ */

/* Open a file for p3_print_oligo_lists(). Returns NULL on error; err holds
   the message then, or none if memory ran out. */
static FILE *
open_list_file(const char *name, pr_append_str *err)
{
  FILE *fh = fopen(name, "w");

  if (NULL == fh && errno != ENOMEM) {
    if (!pr_append_new_chunk_external(err, "Unable to open file ")
        && !pr_append_external(err, name)) {
      pr_append_external(err, " for writing");
    }
  }
  return fh;
}

/* 
   Creates up to three files, the names of which are based on the
   argument 'file_name'.  One file is a table of forward primers, one
   a table of reverse primers, and one a table of internal
   hybridization oligos, depending on what the caller to
   choose_primers() requested (in the 'pa' argument).  Returns 0 on
   success, 1 on error.  If a file cannot be opened or written, a
   message is appended to err; an error without a message is out of
   memory (errno is ENOMEM). Used to implement P3_FILE_FLAG=1.
 */
int
p3_print_oligo_lists(const p3retval *retval,
                     const seq_args *sa,
                     const p3_global_settings *pa,
                     pr_append_str *err,
                     const char *file_name)
{
  /* The index of the first base of the sequence */
  int   first_base_index = p3_get_first_base_index(pa, sa);
  int   ret;
  /* Start building up a filename */
  char *file;
  FILE *fh;

  if (setjmp(_jmp_buf) != 0) {
    /* Only a safeguard: at present no function called here uses longjmp(). */
    return 1;
  }

  /* The lists need all values of every oligo; choose_primers() computes
     them only with file_flag set or when it returns lists. */
  if (!pa->file_flag && retval->output_type != primer_list) {
    pr_append_new_chunk_external(err,
        "p3_print_oligo_lists() needs file_flag set before choose_primers()");
    return 1;
  }
  if (file_name == NULL) {
    pr_append_new_chunk_external(err, "No file name for the oligo lists");
    return 1;
  }
  file = (char *) malloc(strlen(file_name) + 5);
  if (NULL == file) return 1; /* ENOMEM */

  /* Check if the left primers have to be printed */
  if( pa->pick_left_primer ) {
    /* Create the file name and open file*/
    strcpy(file, file_name);
    strcat(file, ".for");
    if (!(fh = open_list_file(file, err))) {
      free(file);
      return 1;
    }

    /* Print the content to the file */
    ret = 
      p3_print_one_oligo_list(sa, retval->fwd.num_elem,
                              retval->fwd.oligo, OT_LEFT,
                              first_base_index, NULL != pa->p_args.repeat_lib, 
                              fh,pa->thermodynamic_oligo_alignment);
    /* A short list can fail only when the buffer is written in fclose() */
    if (fclose(fh) != 0) {
      ret = 1;
    }
    if (ret) {
      if (!pr_append_new_chunk_external(err, "Unable to write file ")) {
        pr_append_external(err, file);
      }
      free(file);
      return 1;
    }
  }

  /* Check if the right primers have to be printed */
  if (pa->pick_right_primer) {
    strcpy(file, file_name);
    strcat(file, ".rev");
    if (!(fh = open_list_file(file, err))) {
      free(file);
      return 1;
    }
    /* Print the content to the file */
    ret = p3_print_one_oligo_list(sa, retval->rev.num_elem,
                                  retval->rev.oligo, OT_RIGHT,
                                  first_base_index, NULL != pa->p_args.repeat_lib, 
                                  fh, pa->thermodynamic_oligo_alignment);

    /* A short list can fail only when the buffer is written in fclose() */
    if (fclose(fh) != 0) {
      ret = 1;
    }
    if (ret) {
      if (!pr_append_new_chunk_external(err, "Unable to write file ")) {
        pr_append_external(err, file);
      }
      free(file);
      return 1;
    }
  }

  /* Check if the internal oligos have to be printed */
  if (pa->pick_internal_oligo) {
    /* If pairs are picked, choose_primers() does not sort them. Sort a
       copy, because the pairs point to the oligos. */
    oligo_array sorted = retval->intl;
    size_t size = sorted.num_elem * sizeof(primer_rec);
    sorted.oligo = (primer_rec *) malloc(size + 1);
    if (sorted.oligo == NULL) {
      free(file);
      return 1; /* ENOMEM */
    }
    memcpy(sorted.oligo, retval->intl.oligo, size);
    sort_primer_array(&sorted);

    /* Create the file name and open file*/
    strcpy(file, file_name);
    strcat(file, ".int");
    if (!(fh = open_list_file(file, err))) {
      free(sorted.oligo);
      free(file);
      return 1;
    }
    /* Print the content to the file */
    ret = p3_print_one_oligo_list(sa, sorted.num_elem,
                                  sorted.oligo, OT_INTL,
                                  first_base_index, 
                                  NULL != pa->o_args.repeat_lib, 
                                  fh, pa->thermodynamic_oligo_alignment);
    free(sorted.oligo);
    /* A short list can fail only when the buffer is written in fclose() */
    if (fclose(fh) != 0) {
      ret = 1;
    }
    if (ret) {
      if (!pr_append_new_chunk_external(err, "Unable to write file ")) {
        pr_append_external(err, file);
      }
      free(file);
      return 1;
    }
  }
  free(file);
  return 0;
}

/* Print out the content of one primer array */
/* Return 1 on error, otherwise 0. */
int
p3_print_one_oligo_list(const seq_args *sa,
                        int n,
                        const primer_rec *oligo_arr,
                        const oligo_type o_type,
                        const int first_base_index,
                        const int print_lib_sim,
                        FILE  *fh,
                        const int thermodynamic_oligo_alignment)
{
  int i;

  /* Print out the header for the table */
  if (print_list_header(fh, o_type, first_base_index, print_lib_sim, thermodynamic_oligo_alignment))
    return 1; /* error */
  /* Iterate over the array */
  for (i = 0; i < n; i++) {
    /* Print each single oligo */
    if (print_oligo(fh, sa, i, &oligo_arr[i], o_type,
                    first_base_index, print_lib_sim, thermodynamic_oligo_alignment))
      return 1; /* error */
  }
  return 0; /* success */
}

/* Print the three header lines of a list file. The columns must fit the
   formats in print_oligo(). Returns 1 on error, otherwise 0. */
static int
print_list_header(FILE *fh,
                  oligo_type type,
                  int first_base_index,
                  int print_lib_sim,
                  int thermodynamic_oligo_alignment)
{
  int ret;
  ret = fprintf(fh, "ACCEPTABLE %s\n",
                OT_LEFT == type ? "LEFT PRIMERS"
                : OT_RIGHT == type ? "RIGHT PRIMERS" : "INTERNAL OLIGOS");
  if (ret < 0) return 1;

  ret = fprintf(fh, "                               %4d-based     ",
                first_base_index);
  if (ret < 0) return 1;

   if(thermodynamic_oligo_alignment)
     ret = fprintf(fh, "#                self   self hair-");
   else 
     ret = fprintf(fh, "#               self  self");
   if (ret < 0) return 1;
   if (print_lib_sim)
     ret = fprintf(fh, "   lib");
   if (ret < 0) return 1;
   ret = fprintf(fh, "  qual-\n");
   if (ret < 0) return 1;
   
   ret = fprintf(fh, "   # sequence                       start ln  ");
   if (ret < 0) return 1;
   
   ret = fprintf(fh, "N   GC%%     Tm");
   if (ret < 0) return 1;
   if(thermodynamic_oligo_alignment)
     ret = fprintf(fh, " any_th end_th   pin");
   else 
     ret = fprintf(fh, "   any   end");
   if (ret < 0) return 1;
   if (print_lib_sim)
     ret = fprintf(fh, "   sim   lity\n");
   else
     ret = fprintf(fh, "   lity\n");
   
  if (ret < 0) return 1;
  return 0;
}

/* Print the line of one oligo in a list file; index is its number there. The
   columns must fit print_list_header(). Returns 1 on error, otherwise 0. */
static int
print_oligo(FILE *fh,
            const seq_args *sa,
            int index,
            const primer_rec *h,
            oligo_type type,
            int first_base_index,
            int print_lib_sim,
            int thermodynamical_approach)
{
  int ret;

  /* WARNING, *p points to static storage that is overwritten on next
     call to the pr_oligo_*sequence functions. The oligos are printed
     as in the Boulder-IO output: primers with their overhangs and
     internal oligos reversed by PRIMER_INTERNAL_REV_COMP_G_RICH as
     the reverse complement. */
  char *p;
  if (OT_LEFT == type) {
    p = pr_oligo_overhang_sequence(sa, h);
  } else if (OT_RIGHT == type) {
    p = pr_oligo_rev_c_overhang_sequence(sa, h);
  } else if (h->rev_comp > 0) {
    p = pr_internal_rev_c_sequence(sa, h);
  } else {
    p = pr_oligo_sequence(sa, h);
  }
  if (NULL == p) {
    return 1; /* The oligo does not lie in the sequence */
  }

  ret = fprintf(fh,
                "%4d %-30s %5d %2d %2d %5.2f %5.3f %5.2f %5.2f", 
                index, p, h->start+sa->incl_s + first_base_index,
                h->length,
                h->num_ns, h->gc_content, h->temp,
                h->self_any,
                h->self_end);
  if (ret < 0) return 1;

  if (1==thermodynamical_approach) {
    ret = fprintf(fh, " %5.2f", h->hairpin_th);
    if (ret < 0) return 1;
  }

  if (ret < 0) return 1;
  if (print_lib_sim) {
    if (NULL != h->repeat_sim.score) {
      ret = fprintf(fh, " %5.2f",
                    h->repeat_sim.score[h->repeat_sim.max]);
    } else {
      ret = fprintf(fh, " %5s", "");
    }
    if (ret < 0) return 1;
  }
  ret = fprintf(fh, " %6.3f\n", h->quality);
  if (ret < 0) return 1;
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
skip_byte_order_mark(char *line)
{
  if (!strncmp(line, "\xEF\xBB\xBF", 3)) {
    return line + 3;
  }
  return line;
}

/* Read a line of any length from file.  Return a pointer to static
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
p3_read_line(FILE *file)
{
  static P3_THREAD_LOCAL size_t ssz;
  static P3_THREAD_LOCAL char *s = NULL;

  size_t remaining_size, new_ssz;
  char *p, *n;
  int err;

  if (NULL == s) {
    s = (char *) malloc(INIT_BUF_SIZE);
    if (NULL == s) {
      errno = ENOMEM;
      return NULL;
    }
    ssz = INIT_BUF_SIZE;
  }
  p = s;
  remaining_size = ssz;
  while (1) {
    errno = 0;
    if (fgets(p, (int) remaining_size, file) == NULL) {
      if (ferror(file)) {
        err = errno;
        if (0 == err) {
          err = EIO;
        }
        goto release_buffer;
      }
      /* End of file. */
      if (p == s) {
        err = 0;
        goto release_buffer;
      }
      return skip_byte_order_mark(s); /* Last line without a newline */
    }
    if ((n = strchr(p, '\n')) != NULL) {
      *n = '\0';
      /* Compare with s, not p: the '\r' of a Windows line end can be
         the last character of the previous piece, with the '\n' alone
         in this one. */
      if ((n > s) && (*(n - 1) == '\r')) {
        *(n - 1) = '\0';
      }
      return skip_byte_order_mark(s);
    }

    /* fgets() stops at a newline, at the end of the file or when the
       buffer is full. If none of these happened, it read a NUL byte,
       and strchr() did not see the rest of the line. */
    if (strlen(p) < remaining_size - 1) {
      if (feof(file)) {
        return skip_byte_order_mark(s); /* Last line without a newline */
      }
      err = EILSEQ;
      goto release_buffer;
    }

    /* The buffer is full, but we did not get the whole line. */
    if (ssz >= (size_t) INT_MAX) {
      err = EOVERFLOW;
      goto release_buffer;
    }
    if (ssz >= INT_MAX / 2) {
      new_ssz = INT_MAX;
    } else {
      new_ssz = ssz * 2;
    }
    n = (char *) realloc(s, new_ssz);
    if (NULL == n) {
      err = ENOMEM;
      goto release_buffer;
    }
    p = n + ssz - 1; /* The terminating NUL of what was read so far */
    s = n;
    ssz = new_ssz;
    remaining_size = ssz - (p - s);
  }

 release_buffer:
  free(s);
  s = NULL;
  ssz = 0;
  errno = err;
  return NULL;
}

/* ============================================================ */
/* END p3_read_line                                             */
/* ============================================================ */

/* ============================================================ */
/* BEGIN 'get' functions for seq_args                           */
/* ============================================================ */

const interval_array_t2 *
p3_get_sa_tar2(const seq_args *sargs) {
  return &sargs->tar2 ;
}

const interval_array_t2 *
p3_get_sa_excl2(const seq_args *sargs) {
  return &sargs->excl2 ;
}

const interval_array_t2 *
p3_get_sa_excl_internal2(const seq_args *sargs) {
  return &sargs->excl_internal2 ;
}

const interval_array_t4 *
p3_get_sa_ok_regions(const seq_args *sargs)
{
  return &sargs->ok_regions;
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
p3_get_sa_n_quality(seq_args *sargs) {
  return sargs->n_quality ;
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
p3_set_sa_internal_input(seq_args *sargs, const char *s) {
 return _set_string(&sargs->internal_input, s);
}

void
p3_set_sa_incl_s(seq_args *sargs, int incl_s) {
  sargs->incl_s = incl_s;
}

void
p3_set_sa_incl_l(seq_args *sargs, int incl_l) {
  sargs->incl_l = incl_l;
}

/* Also drops the buffer: without quality values quality must be NULL,
   sequence_quality_is_ok() tests it and not n_quality. */
void 
p3_set_sa_empty_quality(seq_args *sargs) {
  free(sargs->quality);
  sargs->quality = NULL;
  sargs->quality_storage_size = 0;
  sargs->n_quality = 0;
}

/* Called from read_boulder.c, outside of the setjmp() in
   choose_primers(), so no pr_safe_malloc() or pr_safe_realloc(). */
int
p3_sa_add_to_quality_array(seq_args *sargs, int quality) {
  int n = sargs->n_quality;
  int *q;
  if (sargs->quality_storage_size == 0) {
    q = (int *) malloc(sizeof(*sargs->quality) * 3000);
    if (NULL == q) {
      return 1;
    }
    sargs->quality = q;
    sargs->quality_storage_size = 3000;
  }
  if (n > sargs->quality_storage_size - 1) {
    q = (int *) realloc(sargs->quality,
                        sizeof(*sargs->quality)
                        * sargs->quality_storage_size * 2);
    if (NULL == q) {
      return 1;
    }
    sargs->quality = q;
    sargs->quality_storage_size *= 2;
  }
  sargs->quality[n] = quality;
  sargs->n_quality++;
  return 0;
}

int
p3_sa_add_to_overlap_junctions_array(seq_args *sargs, int overlap)
{
  int c = sargs->primer_overlap_junctions_count;
  if (c >= PR_MAX_INTERVAL_ARRAY) return 1;
  sargs->primer_overlap_junctions[sargs->primer_overlap_junctions_count++] = overlap;
  return 0;
}

int
p3_sa_add_to_intl_overlap_junctions_array(seq_args *sargs, int overlap)
{
  int c = sargs->intl_overlap_junctions_count;
  if (c >= PR_MAX_INTERVAL_ARRAY) return 1;
  sargs->intl_overlap_junctions[sargs->intl_overlap_junctions_count++] = overlap;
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
p3_get_first_base_index(const p3_global_settings *pa, const seq_args *sargs) {
  if (sargs->first_base_index != PR_FIRST_BASE_INDEX_NOT_SET) {
    return sargs->first_base_index;
  }
  return pa->first_base_index;
}

int
p3_add_to_sa_tar2(seq_args *sargs, int n1, int n2) {
  return p3_add_to_interval_array(&sargs->tar2, n1, n2);
}

int
p3_add_to_sa_excl2(seq_args *sargs, int n1, int n2) {
  return p3_add_to_interval_array(&sargs->excl2, n1, n2);
}

int
p3_add_to_sa_excl_internal2(seq_args *sargs, int n1, int n2) {
  return p3_add_to_interval_array(&sargs->excl_internal2, n1, n2);
}

int
p3_add_to_sa_ok_regions(seq_args *sargs, int l1, int l2, int r1, int r2)
{
  return p3_add_to_2_interval_array(&sargs->ok_regions, l1, l2, r1, r2);
}

/* ============================================================ */
/* END 'set' functions for seq_args                             */
/* ============================================================ */

/* ============================================================ */
/* BEGIN 'get' functions for p3_global_settings                 */
/* ============================================================ */

args_for_one_oligo_or_primer *
p3_get_gs_p_args(p3_global_settings * p) {
  return &p->p_args;
}

args_for_one_oligo_or_primer *
p3_get_gs_o_args(p3_global_settings * p) {
  return &p->o_args;
}

/* ============================================================ */
/* END 'get' functions for p3_global_settings                   */
/* ============================================================ */


/* ============================================================ */
/* BEGIN 'set' functions for p3_global_settings                 */
/* ============================================================ */

void
p3_set_gs_prmin (p3_global_settings * p , int val, int i) {
  /* pr_min has PR_MAX_INTERVAL_ARRAY entries */
  if (i < 0 || i >= PR_MAX_INTERVAL_ARRAY) {
    return;
  }
  p->pr_min[i] = val ;
}

void
p3_set_gs_prmax (p3_global_settings * p , int val, int i) {
  /* pr_max has PR_MAX_INTERVAL_ARRAY entries */
  if (i < 0 || i >= PR_MAX_INTERVAL_ARRAY) {
    return;
  }
  p->pr_max[i] = val ;
}

void
p3_set_gs_primer_opt_size(p3_global_settings * p , int val) {
  p->p_args.opt_size = val ;
}

void
p3_set_gs_primer_min_size(p3_global_settings * p , int val) {
  p->p_args.min_size = val ;
}

void
p3_set_gs_primer_max_size(p3_global_settings * p , int val) {
  p->p_args.max_size = val ;
}

void
p3_set_gs_primer_max_poly_x(p3_global_settings * p , int val) {
  p->p_args.max_poly_x = val;

}

void
p3_set_gs_primer_opt_tm(p3_global_settings * p , double d) {
  p->p_args.opt_tm = d ;
}

void
p3_set_gs_primer_opt_gc_percent(p3_global_settings * p , double d) {
  p->p_args.opt_gc_content = d ;
}

void
p3_set_gs_primer_min_tm(p3_global_settings * p , double d) {
  p->p_args.min_tm = d ;
}
void
p3_set_gs_primer_max_tm(p3_global_settings * p , double d) {
  p->p_args.max_tm = d;
}

void
p3_set_gs_primer_opt_bound(p3_global_settings * p , double d) {
  p->p_args.opt_bound = d ;
}

void
p3_set_gs_primer_min_bound(p3_global_settings * p , double d) {
  p->p_args.min_bound = d ;
}
void
p3_set_gs_primer_max_bound(p3_global_settings * p , double d) {
  p->p_args.max_bound = d;
}

void
p3_set_gs_primer_max_diff_tm(p3_global_settings * p , double val) {
  p->max_diff_tm = val;
}

void
p3_set_gs_primer_tm_santalucia(p3_global_settings * p,
                               tm_method_type val) {
  p->tm_santalucia = val ;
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
  p->p_args.min_gc = val ;
}

void
p3_set_gs_primer_max_gc(p3_global_settings * p , double val) {
   p->p_args.max_gc = val ;
}

void
p3_set_gs_primer_salt_conc(p3_global_settings * p , double val) {
  p->p_args.salt_conc = val ;
}

void
p3_set_gs_primer_divalent_conc(p3_global_settings * p , double val)
{
 p->p_args.divalent_conc = val;
}

void
p3_set_gs_primer_dntp_conc(p3_global_settings * p , double val)
{
  p->p_args.dntp_conc = val ;
}

void
p3_set_gs_primer_dna_conc(p3_global_settings * p , double val)
{
  p->p_args.dna_conc = val ;
}

void
p3_set_gs_primer_dmso_conc(p3_global_settings * p , double val)
{
  p->p_args.dmso_conc = val ;
}

void
p3_set_gs_primer_dmso_fact(p3_global_settings * p , double val)
{
  p->p_args.dmso_fact = val ;
}

void
p3_set_gs_primer_formamide_conc(p3_global_settings * p , double val)
{
  p->p_args.formamide_conc = val ;
}

void
p3_set_gs_primer_num_ns_accepted(p3_global_settings * p , int val)
{
  p->p_args.num_ns_accepted = val ;
}

void
p3_set_gs_primer_product_opt_size(p3_global_settings * p , int val)
{
  p->product_opt_size = val ;
}

void
p3_set_gs_primer_self_any(p3_global_settings * p , double val)
{
  p->p_args.max_self_any = val;
}

void
p3_set_gs_primer_self_any_th(p3_global_settings * p , double val)
{
  p->p_args.max_self_any_th = val;
}

void
p3_set_gs_primer_self_end(p3_global_settings * p , double val)
{
  p->p_args.max_self_end = val;
}

void
p3_set_gs_primer_self_end_th(p3_global_settings * p , double val)
{
   p->p_args.max_self_end_th = val;
}

void
p3_set_gs_primer_hairpin_th(p3_global_settings * p , double val) {
   p->p_args.max_hairpin_th = val;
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
  p->p_args.min_quality = val ;
}

void
p3_set_gs_primer_min_end_quality(p3_global_settings * p , int val) {
  p->p_args.min_end_quality = val ;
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
    pa->pick_internal_oligo = 0;
  } else if (!strcmp_nocase(task_tmp, "pick_pcr_primers_and_hyb_probe")) {
    pa->primer_task = generic;
    pa->pick_left_primer = 1;
    pa->pick_right_primer = 1;
    pa->pick_internal_oligo = 1;
  } else if (!strcmp_nocase(task_tmp, "pick_left_only")) {
    pa->primer_task = generic;
    pa->pick_left_primer = 1;
    pa->pick_right_primer = 0;
    pa->pick_internal_oligo = 0;
  } else if (!strcmp_nocase(task_tmp, "pick_right_only")) {
    pa->primer_task = generic;
    pa->pick_left_primer = 0;
    pa->pick_right_primer = 1;
    pa->pick_internal_oligo = 0;
  } else if (!strcmp_nocase(task_tmp, "pick_hyb_probe_only")) {
    pa->primer_task = generic;
    pa->pick_left_primer = 0;
    pa->pick_right_primer = 0;
    pa->pick_internal_oligo = 1;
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
  p->pick_internal_oligo = pick_internal_oligo;
}

void
p3_set_gs_primer_pick_left_primer(p3_global_settings * p , int pick_left_primer) {
  p->pick_left_primer = pick_left_primer;
}

void
p3_set_gs_primer_internal_oligo_opt_size(p3_global_settings * p , int val) {
  p->o_args.opt_size = val ;
}

void
p3_set_gs_primer_internal_oligo_max_size(p3_global_settings * p , int val) {
  p->o_args.max_size = val ;
}

void
p3_set_gs_primer_internal_oligo_min_size(p3_global_settings * p , int val) {
  p->o_args.min_size = val ;
}

void
p3_set_gs_primer_internal_oligo_max_poly_x(p3_global_settings * p , int val) {
  p->o_args.max_poly_x = val ;
}

void
p3_set_gs_primer_internal_oligo_opt_tm(p3_global_settings * p , double val) {
  p->o_args.opt_tm = val ;
}

void
p3_set_gs_primer_internal_oligo_opt_gc_percent(p3_global_settings * p , double val) {
  p->o_args.opt_gc_content = val ;
}

void
p3_set_gs_primer_internal_oligo_max_tm(p3_global_settings * p , double val) {
  p->o_args.max_tm = val ;
}

void
p3_set_gs_primer_internal_oligo_min_tm(p3_global_settings * p , double val) {
  p->o_args.min_tm = val ;
}

void
p3_set_gs_primer_internal_oligo_opt_bound(p3_global_settings * p , double val) {
  p->o_args.opt_bound = val ;
}

void
p3_set_gs_primer_internal_oligo_max_bound(p3_global_settings * p , double val) {
  p->o_args.max_bound = val ;
}

void
p3_set_gs_primer_internal_oligo_min_bound(p3_global_settings * p , double val) {
  p->o_args.min_bound = val ;
}

void
p3_set_gs_primer_internal_oligo_min_gc(p3_global_settings * p , double val) {
  p->o_args.min_gc = val ;
}

void
p3_set_gs_primer_internal_oligo_max_gc(p3_global_settings * p , double val) {
  p->o_args.max_gc = val ;
}

void
p3_set_gs_primer_internal_oligo_salt_conc(p3_global_settings * p , double val) {
  p->o_args.salt_conc = val ;
}

void
p3_set_gs_primer_internal_oligo_divalent_conc(p3_global_settings * p , double val) {
  p->o_args.divalent_conc = val ;
}

void
p3_set_gs_primer_internal_oligo_dntp_conc(p3_global_settings * p , double val) {
  p->o_args.dntp_conc = val ;
}

void
p3_set_gs_primer_internal_oligo_dna_conc(p3_global_settings * p , double val) {
  p->o_args.dna_conc = val ;
}

void
p3_set_gs_primer_internal_oligo_dmso_conc(p3_global_settings * p , double val) {
  p->o_args.dmso_conc = val ;
}

void
p3_set_gs_primer_internal_oligo_dmso_fact(p3_global_settings * p , double val) {
  p->o_args.dmso_fact = val ;
}

void
p3_set_gs_primer_internal_oligo_formamide_conc(p3_global_settings * p , double val) {
  p->o_args.formamide_conc = val ;
}

void
p3_set_gs_primer_internal_oligo_num_ns(p3_global_settings * p , int val) {
  p->o_args.num_ns_accepted = val ;
}

void
p3_set_gs_primer_internal_oligo_min_quality(p3_global_settings * p , int val) {
  p->o_args.min_quality = val ;
}

void
p3_set_gs_primer_internal_oligo_self_any(p3_global_settings * p , double val) {
  p->o_args.max_self_any = val;
}

void
p3_set_gs_primer_internal_oligo_self_any_th(p3_global_settings * p , double val) {   
  p->o_args.max_self_any_th = val;
}

void
p3_set_gs_primer_internal_oligo_self_end(p3_global_settings * p , double val) {
  p->o_args.max_self_end = val;
}

void
p3_set_gs_primer_internal_oligo_self_end_th(p3_global_settings * p , double val) {  
   p->o_args.max_self_end_th = val;
}

void
p3_set_gs_primer_internal_oligo_hairpin_th(p3_global_settings * p , double val) {
      p->o_args.max_hairpin_th = val;
}


void
p3_set_gs_primer_max_mispriming(p3_global_settings * p , double val) {
  p->p_args.max_repeat_compl = val;
}

void
p3_set_gs_primer_internal_oligo_max_mishyb(p3_global_settings * p , double val) {
  p->o_args.max_repeat_compl = val;
}

void
p3_set_gs_primer_pair_max_mispriming(p3_global_settings * p , double val) {
  p->pair_repeat_compl = val;
}

void
p3_set_gs_primer_max_template_mispriming(p3_global_settings * p , double val) {
  p->p_args.max_template_mispriming = val;
}

void
p3_set_gs_primer_max_template_mispriming_th(p3_global_settings * p , double val) {  
  p->p_args.max_template_mispriming_th = val;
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
 * library is NULL on ENOMEM, and repeat_lib_out_of_memory is set.  On
 * other errors the library is only partly read and
 * repeat_lib->error.data is set.  choose_primers() returns both errors.
 */
void
p3_set_gs_primer_mispriming_library(p3_global_settings * p , char * path) {
  destroy_seq_lib(p->p_args.repeat_lib);
  p->p_args.repeat_lib = NULL;
  p->p_args.repeat_lib_out_of_memory = 0;
  if (NULL != path && '\0' != *path) {
    p->p_args.repeat_lib = read_and_create_seq_lib(path, "mispriming library");
    if (NULL == p->p_args.repeat_lib) {
      p->p_args.repeat_lib_out_of_memory = 1;
    }
  }
}

/* See p3_set_gs_primer_mispriming_library() */
void
p3_set_gs_primer_internal_oligo_mishyb_library(p3_global_settings * p , char * path) {
  destroy_seq_lib(p->o_args.repeat_lib);
  p->o_args.repeat_lib = NULL;
  p->o_args.repeat_lib_out_of_memory = 0;
  if (NULL != path && '\0' != *path) {
    p->o_args.repeat_lib = read_and_create_seq_lib(path, "internal oligo mishyb library");
    if (NULL == p->o_args.repeat_lib) {
      p->o_args.repeat_lib_out_of_memory = 1;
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
  p->p_args.weights.temp_gt = val ;
}

void
p3_set_gs_primer_wt_tm_lt(p3_global_settings * p , double val) {
  p->p_args.weights.temp_lt = val ;
}

void
p3_set_gs_primer_wt_bound_gt(p3_global_settings * p , double val) {
  p->p_args.weights.bound_gt = val ;
}

void
p3_set_gs_primer_wt_bound_lt(p3_global_settings * p , double val) {
  p->p_args.weights.bound_lt = val ;
}

void
p3_set_gs_primer_wt_gc_percent_gt(p3_global_settings * p , double val) {
  p->p_args.weights.gc_content_gt = val ;
}

void
p3_set_gs_primer_wt_gc_percent_lt(p3_global_settings * p , double val) {
  p->p_args.weights.gc_content_lt = val ;
}

void
p3_set_gs_primer_wt_size_lt(p3_global_settings * p , double val) {
  p->p_args.weights.length_lt = val ;
}

void
p3_set_gs_primer_wt_size_gt(p3_global_settings * p , double val) {
  p->p_args.weights.length_gt = val ;
}

void
p3_set_gs_primer_wt_compl_any(p3_global_settings * p , double val) {
  p->p_args.weights.compl_any = val ;
}

void
p3_set_gs_primer_wt_compl_any_th(p3_global_settings * p , double val) {   
   p->p_args.weights.compl_any_th = val ;
}

void
p3_set_gs_primer_wt_compl_end(p3_global_settings * p , double val) {
  p->p_args.weights.compl_end = val ;
}

void
p3_set_gs_primer_wt_compl_end_th(p3_global_settings * p , double val) {   
     p->p_args.weights.compl_end_th = val ;
}

void
p3_set_gs_primer_wt_hairpin_th(p3_global_settings * p , double val) {
   p->p_args.weights.hairpin_th = val ;
}

void
p3_set_gs_primer_wt_num_ns(p3_global_settings * p , double val) {
  p->p_args.weights.num_ns = val ;
}

void
p3_set_gs_primer_wt_rep_sim(p3_global_settings * p , double val) {
  p->p_args.weights.repeat_sim = val ;
}

void
p3_set_gs_primer_wt_seq_qual(p3_global_settings * p , double val) {
  p->p_args.weights.seq_quality = val ;
}

void
p3_set_gs_primer_wt_end_qual(p3_global_settings * p , double val) {
  p->p_args.weights.end_quality = val ;
}

void
p3_set_gs_primer_wt_pos_penalty(p3_global_settings * p , double val){
  p->p_args.weights.pos_penalty = val ;
}

void
p3_set_gs_primer_wt_end_stability(p3_global_settings * p , double val) {
  p->p_args.weights.end_stability = val ;
}

void
p3_set_gs_primer_wt_template_mispriming(p3_global_settings * p , double val) {
  p->p_args.weights.template_mispriming = val ;
}

void
p3_set_gs_primer_wt_template_mispriming_th(p3_global_settings * p , double val) {   
     p->p_args.weights.template_mispriming_th = val ;
}

void
p3_set_gs_primer_io_wt_tm_gt(p3_global_settings * p , double val) {
  p->o_args.weights.temp_gt = val ;
}

void
p3_set_gs_primer_io_wt_tm_lt(p3_global_settings * p , double val){
  p->o_args.weights.temp_lt = val ;
}

void
p3_set_gs_primer_io_wt_bound_gt(p3_global_settings * p , double val) {
  p->o_args.weights.bound_gt = val ;
}

void
p3_set_gs_primer_io_wt_bound_lt(p3_global_settings * p , double val){
  p->o_args.weights.bound_lt = val ;
}

void
p3_set_gs_primer_io_wt_gc_percent_gt(p3_global_settings * p , double val) {
  p->o_args.weights.gc_content_gt = val ;
}

void
p3_set_gs_primer_io_wt_gc_percent_lt(p3_global_settings * p , double val) {
  p->o_args.weights.gc_content_lt = val ;

}

void
p3_set_gs_primer_io_wt_size_lt(p3_global_settings * p , double val) {
  p->o_args.weights.length_lt = val ;
}

void
p3_set_gs_primer_io_wt_size_gt(p3_global_settings * p , double val) {
  p->o_args.weights.length_gt = val ;
}

void
p3_set_gs_primer_io_wt_wt_compl_any(p3_global_settings * p , double val) {
  p->o_args.weights.compl_any = val ;
}

void
p3_set_gs_primer_io_wt_wt_compl_any_th(p3_global_settings * p , double val) {
     p->o_args.weights.compl_any_th = val ;
}

void
p3_set_gs_primer_io_wt_compl_end(p3_global_settings * p , double val) {
  p->o_args.weights.compl_end = val ;
}

void
p3_set_gs_primer_io_wt_compl_end_th(p3_global_settings * p , double val) {
     p->o_args.weights.compl_end_th = val ;
}

void
p3_set_gs_primer_io_wt_hairpin_th(p3_global_settings * p , double val) {   
   p->o_args.weights.hairpin_th = val ;
}

void
p3_set_gs_primer_io_wt_num_ns(p3_global_settings * p , double val) {
  p->o_args.weights.num_ns = val ;
}

void
p3_set_gs_primer_io_wt_rep_sim(p3_global_settings * p , double val) {
  p->o_args.weights.repeat_sim = val ;
}

void
p3_set_gs_primer_io_wt_seq_qual(p3_global_settings * p , double val) {
  p->o_args.weights.seq_quality = val ;
}

void
p3_set_gs_primer_io_wt_end_qual(p3_global_settings * p , double val) {
  p->o_args.weights.end_quality = val ;
}

void
p3_set_gs_primer_pair_wt_pr_penalty(p3_global_settings * p , double val) {
  p->pr_pair_weights.primer_quality = val ;
}

void
p3_set_gs_primer_pair_wt_io_penalty(p3_global_settings * p , double val) {
  p->pr_pair_weights.io_quality = val ;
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
  p->pair_repeat_compl = pair_repeat_compl;
}

void
p3_set_gs_pair_compl_any(p3_global_settings * p , double pair_compl_any)
{
  p->pair_compl_any = pair_compl_any;
}

void
p3_set_gs_pair_compl_any_th(p3_global_settings * p , double pair_compl_any_th) 
{
  p->pair_compl_any_th = pair_compl_any_th;
}

void
p3_set_gs_pair_compl_end(p3_global_settings * p , double  pair_compl_end)
{
  p->pair_compl_end = pair_compl_end;
}

void
p3_set_gs_pair_compl_end_th(p3_global_settings * p , double  pair_compl_end_th) 
{   
  p->pair_compl_end_th = pair_compl_end_th;
}

void
p3_set_gs_min_left_three_prime_distance(p3_global_settings *p, int min_distance) 
{
  p->min_left_three_prime_distance = min_distance;
}

void
p3_set_gs_min_internal_three_prime_distance(p3_global_settings *p, int min_distance)
{
  p->min_internal_three_prime_distance = min_distance;
}

void
p3_set_gs_min_right_three_prime_distance(p3_global_settings *p, int min_distance) 
{
  p->min_right_three_prime_distance = min_distance;
}

void 
p3_set_gs_min_5_prime_overlap_of_junction(p3_global_settings *p, int min_5_prime)
{
  p->p_args.min_5_prime_overlap_of_junction = min_5_prime;
}

void 
p3_set_gs_min_3_prime_overlap_of_junction(p3_global_settings *p, int min_3_prime)
{
  p->p_args.min_3_prime_overlap_of_junction = min_3_prime;
}

void
p3_set_gs_min_5_internal_overlap_of_junction(p3_global_settings *p, int min_5_prime)
{
  p->o_args.min_5_prime_overlap_of_junction = min_5_prime;
}

void
p3_set_gs_min_3_internal_overlap_of_junction(p3_global_settings *p, int min_3_prime)
{
  p->o_args.min_3_prime_overlap_of_junction = min_3_prime;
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
p3_empty_gs_product_size_range(p3_global_settings *pgs) {
  pgs->num_intervals = 0;
}

int
p3_add_to_gs_product_size_range(p3_global_settings *pgs,
                                int n1, int n2) {
  if (pgs->num_intervals >= PR_MAX_INTERVAL_ARRAY)
    return 1;
  pgs->pr_min[pgs->num_intervals]  = n1;
  pgs->pr_max[pgs->num_intervals]  = n2;
  pgs->num_intervals++;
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
  oligo->problems.prob = 0UL;  /* 0UL is the unsigned long zero */
}

/* The bits of oligo_problems.prob.
 * A problem sets its OP_... bit and OP_PARTIALLY_WRITTEN.
 * calc_and_check_oligo_features() stops at the first problem, unless the
 * oligo must be used, and sets OP_COMPLETELY_WRITTEN at its end. An oligo
 * without problems has only this bit; the pair search can still add a
 * problem later.
 * The BF_... bits are no problems, but notes for later steps of
 * calc_and_check_oligo_features() and for p_obj_fn(). */

#define OP_PARTIALLY_WRITTEN                   (1UL <<  0)
#define OP_COMPLETELY_WRITTEN                  (1UL <<  1)
#define BF_OVERLAPS_TARGET                     (1UL <<  2)
#define BF_OVERLAPS_EXCL_REGION                (1UL <<  3)
#define BF_INFINITE_POSITION_PENALTY           (1UL <<  4)
#define OP_HIGH_BOUND                          (1UL <<  5)
#define OP_LOW_BOUND                           (1UL <<  6)
#define OP_NOT_IN_ANY_OK_REGION                (1UL <<  7)
#define OP_TOO_MANY_NS                         (1UL <<  8) /* 3prime problem*/
#define OP_OVERLAPS_TARGET                     (1UL <<  9) /* 3prime problem*/
#define OP_HIGH_GC_CONTENT                     (1UL << 10)
#define OP_LOW_GC_CONTENT                      (1UL << 11)
#define OP_HIGH_TM                             (1UL << 12)
#define OP_LOW_TM                              (1UL << 13)
#define OP_OVERLAPS_EXCL_REGION                (1UL << 14) /* 3prime problem*/
#define OP_HIGH_SELF_ANY                       (1UL << 15) /* 3prime problem*/
#define OP_HIGH_SELF_END                       (1UL << 16)
#define OP_NO_GC_CLAMP                         (1UL << 17) /* 3prime problem*/
#define OP_HIGH_END_STABILITY                  (1UL << 18) /* 3prime problem*/
#define OP_HIGH_POLY_X                         (1UL << 19) /* 3prime problem*/
#define OP_LOW_SEQUENCE_QUALITY                (1UL << 20) /* 3prime problem*/
#define OP_LOW_END_SEQUENCE_QUALITY            (1UL << 21) /* 3prime problem*/
#define OP_HIGH_SIM_TO_NON_TEMPLATE_SEQ        (1UL << 22) /* 3prime problem*/
#define OP_HIGH_SIM_TO_MULTI_TEMPLATE_SITES    (1UL << 23)
#define OP_OVERLAPS_MASKED_SEQ                 (1UL << 24)
#define OP_TOO_LONG                            (1UL << 25) /* 3prime problem*/
#define OP_TOO_SHORT                           (1UL << 26)
#define OP_DOES_NOT_AMPLIFY_ORF                (1UL << 27)
#define OP_TOO_MANY_GC_AT_END                  (1UL << 28) /* 3prime problem*/
#define OP_HIGH_HAIRPIN                        (1UL << 29)
#define OP_MUST_MATCH_ERR                      (1UL << 30)
#define OP_DOES_NOT_OVERLAP_JUNCTION           (1UL << 31)

/* No bit is free: unsigned long has only 32 bits on Windows and in
   WebAssembly. More bits need a wider type for oligo_problems.prob. */

/* all bits 1 except bits 0 to 4 */
/* (~0UL) ^ 31UL = 1111 1111  1111 1111  1111 1111  1110 0000 */
static unsigned long int any_problem = (~0UL) ^ 31UL;
/* The problems marked "3prime problem" above: every longer oligo with the
   same 3' sequence has them, too. A new mark must also go into this number.
   310297344UL = 0001 0010  0111 1110  1100 0011  0000 0000 */
static unsigned long int five_prime_problem = 310297344UL;

int
p3_ol_is_uninitialized(const primer_rec *oligo) {
  return (oligo->problems.prob == 0UL);
}

int
p3_ol_is_ok(const primer_rec *oligo) {
  return (oligo->problems.prob & OP_COMPLETELY_WRITTEN) != 0;
}
 
/* 
   Return 1 iff the argument 'oligo' has any problems -- i.e.
   violations of design constraints.
 */
int
p3_ol_has_any_problem(const primer_rec *oligo) {
  return (oligo->problems.prob & any_problem) != 0;
}

/* Return 1 if every longer oligo with the same 3' sequence would have a
   problem of this one, too. The loops over the lengths stop then. */
static int
any_5_prime_ol_extension_has_problem(const primer_rec *oligo,
                                     const p3_global_settings *pa,
                                     const seq_args *sa,
                                     oligo_type type) {
  unsigned long int mask = five_prime_problem;
  if (pa->thermodynamic_oligo_alignment == 1
      || (type == OT_LEFT && sa->overhang_left != NULL)
      || (type == OT_RIGHT && sa->overhang_right != NULL)) {
    /* The Tm of a self dimer is not monotone in the oligo length, and
       with PRIMER_INTERNAL_REV_COMP_G_RICH a longer internal oligo may
       be printed in the other orientation. With an overhang the base
       that a longer primer adds lies between the overhang and the rest
       of the primer. So a longer oligo with the same 3' sequence can be
       legal. */
    mask &= ~OP_HIGH_SELF_ANY;
  }
  return (oligo->problems.prob & mask) != 0;
}

/*  
    Return a string that details the problems in 'oligo', i.e. the
    constraints that 'oligo' violates.  WARNING: Returns a pointer to
    static storage, which is over-written on next call.
 */
#define ADD_OP_STR(COND, STR) if (prob & COND) { tmp = STR; strcpy(next, tmp); next += strlen(tmp); }
const char *
p3_get_ol_problem_string(const primer_rec *oligo) {
  static P3_THREAD_LOCAL char output[4096*2];  /* WARNING, make sure all error strings
                                  concatenated will not overflow this
                                  buffer. */
  char *next = output;
  const char *tmp;
  unsigned long int prob = oligo->problems.prob;
  output[0] = '\0';

  if (
      (prob & OP_PARTIALLY_WRITTEN)
      &&
      !(prob & OP_COMPLETELY_WRITTEN)
      ) {
    tmp = " Not completely checked;";
    strcpy(next, tmp);
    next += strlen(tmp);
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
    ADD_OP_STR(OP_OVERLAPS_EXCL_REGION,
               " Overlaps an excluded region;")
    ADD_OP_STR(OP_NOT_IN_ANY_OK_REGION,
               " Not in any ok region;")
    ADD_OP_STR(OP_HIGH_SELF_ANY,
               " Similarity to self too high;")
    ADD_OP_STR(OP_HIGH_SELF_END,
               " Similarity to 3' end of self too high;")
    ADD_OP_STR(OP_HIGH_HAIRPIN,
               " Hairpin stability too high;")
    ADD_OP_STR(OP_NO_GC_CLAMP,
               " No 3' GC clamp;")
    ADD_OP_STR(OP_TOO_MANY_GC_AT_END,
               " Too many GCs at 3' end;")
    ADD_OP_STR(OP_HIGH_END_STABILITY,
               " 3' end too stable (delta-G too high);")
    ADD_OP_STR(OP_HIGH_POLY_X,
               " Contains too-long poly nucleotide tract;")
    ADD_OP_STR(OP_LOW_SEQUENCE_QUALITY,
               " Template sequence quality too low;")
    ADD_OP_STR(OP_LOW_END_SEQUENCE_QUALITY,
               " Template sequence quality at 3' end too low;")
    ADD_OP_STR(OP_HIGH_SIM_TO_NON_TEMPLATE_SEQ,
               " Similarity to non-template sequence too high;")
    ADD_OP_STR(OP_HIGH_SIM_TO_MULTI_TEMPLATE_SITES,
               " Similarity to multiple sites in template;")
    ADD_OP_STR(OP_OVERLAPS_MASKED_SEQ,
               " 3' base overlaps masked sequence;")
    ADD_OP_STR(OP_TOO_LONG,
               " Too long;")
    ADD_OP_STR(OP_TOO_SHORT,
               " Too short;")
    ADD_OP_STR(OP_DOES_NOT_AMPLIFY_ORF,
               " Would not amplify an open reading frame;")
    ADD_OP_STR(OP_MUST_MATCH_ERR,
               " Failed must_match requirements;")
    ADD_OP_STR(OP_DOES_NOT_OVERLAP_JUNCTION,
               " Does not overlap a required point;")
  }
  return output;
}
#undef ADD_OP_STR

static void 
bf_set_overlaps_target(primer_rec *oligo, int val){
  if (val == 0) {
    oligo->problems.prob |= BF_OVERLAPS_TARGET;
    oligo->problems.prob ^= BF_OVERLAPS_TARGET;  
  } else {
    oligo->problems.prob |= BF_OVERLAPS_TARGET;
  }
}

static int
bf_get_overlaps_target(const primer_rec *oligo) {
  return (oligo->problems.prob & BF_OVERLAPS_TARGET) != 0;
}

static void 
bf_set_overlaps_excl_region(primer_rec *oligo, int val){
  if (val == 0) {
    oligo->problems.prob |= BF_OVERLAPS_EXCL_REGION;
    oligo->problems.prob ^= BF_OVERLAPS_EXCL_REGION;  
  } else {
    oligo->problems.prob |= BF_OVERLAPS_EXCL_REGION;
  }
}

static int
bf_get_overlaps_excl_region(const primer_rec *oligo) {
  return (oligo->problems.prob & BF_OVERLAPS_EXCL_REGION) != 0;
}

static void 
bf_set_infinite_pos_penalty(primer_rec *oligo, int val){
  if (val == 0) {
    oligo->problems.prob |= BF_INFINITE_POSITION_PENALTY;
    oligo->problems.prob ^= BF_INFINITE_POSITION_PENALTY;  
  } else {
    oligo->problems.prob |= BF_INFINITE_POSITION_PENALTY;
  }
}

static int
bf_get_infinite_pos_penalty(const primer_rec *oligo) {
  return (oligo->problems.prob & BF_INFINITE_POSITION_PENALTY) != 0;
}

static void
op_set_does_not_amplify_orf(primer_rec *oligo) {
  oligo->problems.prob |= OP_DOES_NOT_AMPLIFY_ORF;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_completely_written(primer_rec *oligo) {
  oligo->problems.prob |= OP_COMPLETELY_WRITTEN;
}

static void
op_set_must_match_err(primer_rec *oligo) {
  oligo->problems.prob |= OP_MUST_MATCH_ERR;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_does_not_overlap_junction(primer_rec *oligo) {
  oligo->problems.prob |= OP_DOES_NOT_OVERLAP_JUNCTION;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_too_many_ns(primer_rec *oligo) {
  oligo->problems.prob |= OP_TOO_MANY_NS;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_overlaps_target(primer_rec *oligo) {
  oligo->problems.prob |= OP_OVERLAPS_TARGET;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_high_gc_content(primer_rec *oligo) {
  oligo->problems.prob |= OP_HIGH_GC_CONTENT;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_low_gc_content(primer_rec *oligo) {
  oligo->problems.prob |= OP_LOW_GC_CONTENT;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_high_tm(primer_rec *oligo) {
  oligo->problems.prob |= OP_HIGH_TM;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_low_tm(primer_rec *oligo) {
  oligo->problems.prob |= OP_LOW_TM;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_high_bound(primer_rec *oligo) {
  oligo->problems.prob |= OP_HIGH_BOUND;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_low_bound(primer_rec *oligo) {
  oligo->problems.prob |= OP_LOW_BOUND;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_overlaps_excluded_region(primer_rec *oligo) {
  oligo->problems.prob |= OP_OVERLAPS_EXCL_REGION;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_not_in_any_ok_region(primer_rec *oligo) {
  oligo->problems.prob |= OP_NOT_IN_ANY_OK_REGION;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_high_self_any(primer_rec *oligo) {
  oligo->problems.prob |= OP_HIGH_SELF_ANY;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_high_self_end(primer_rec *oligo) {
  oligo->problems.prob |= OP_HIGH_SELF_END;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_high_hairpin_th(primer_rec *oligo) {
   oligo->problems.prob |= OP_HIGH_HAIRPIN;
   oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_no_gc_clamp(primer_rec *oligo) {
  oligo->problems.prob |= OP_NO_GC_CLAMP;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_too_many_gc_at_end(primer_rec *oligo) {
  oligo->problems.prob |= OP_TOO_MANY_GC_AT_END;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

/* Must not be called on a hybridization probe / internal oligo */
static void
op_set_high_end_stability(primer_rec *oligo) {
  oligo->problems.prob |= OP_HIGH_END_STABILITY;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_high_poly_x(primer_rec *oligo) {
  oligo->problems.prob |= OP_HIGH_POLY_X;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_low_sequence_quality(primer_rec *oligo) {
  oligo->problems.prob |= OP_LOW_SEQUENCE_QUALITY;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_low_end_sequence_quality(primer_rec *oligo) {
  oligo->problems.prob |= OP_LOW_END_SEQUENCE_QUALITY;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_high_similarity_to_non_template_seq(primer_rec *oligo) {
  oligo->problems.prob |= OP_HIGH_SIM_TO_NON_TEMPLATE_SEQ;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_high_similarity_to_multiple_template_sites(primer_rec *oligo) {
  oligo->problems.prob |= OP_HIGH_SIM_TO_MULTI_TEMPLATE_SITES;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}
   
static void
op_set_overlaps_masked_sequence(primer_rec *oligo) {
  oligo->problems.prob |= OP_OVERLAPS_MASKED_SEQ;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_too_long(primer_rec *oligo) {
  oligo->problems.prob |= OP_TOO_LONG;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
}

static void
op_set_too_short(primer_rec *oligo) {
  oligo->problems.prob |= OP_TOO_SHORT;
  oligo->problems.prob |= OP_PARTIALLY_WRITTEN;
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
  pr_append_str warning;
  int err = 0;

  if (NULL == retval || NULL == pa) {
    errno = 0;
    return NULL;
  }

  init_pr_append_str(&warning);

  /* Without a calculation the libraries were not used */
  if (!retval->tag_error && seq_lib_warning_data(pa->p_args.repeat_lib)) {
    err = err || pr_append_new_chunk_external(&warning,
                   seq_lib_warning_data(pa->p_args.repeat_lib));
  }

  if (!retval->tag_error && seq_lib_warning_data(pa->o_args.repeat_lib)) {
    err = err || pr_append_new_chunk_external(&warning,
                   seq_lib_warning_data(pa->o_args.repeat_lib));
    err = err || pr_append_external(&warning, " (for internal oligo)");
  }

  if (!pr_is_empty(&retval->warnings)) {
    err = err || pr_append_new_chunk_external(&warning,
                                              retval->warnings.data);
  }

  if (err) {
    free(warning.data);
    errno = ENOMEM;
    return NULL;
  }
  if (pr_is_empty(&warning)) {
    free(warning.data);
    errno = 0;
    return NULL;
  }
  return warning.data;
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
_null_to_empty(const char *s)
{
  if (s == NULL) {
    return "";
  }
  return s;
}

/* Return the file name of a mispriming library, "" without a library. */
static const char *
_lib_file_name(const seq_lib *lib)
{
  if (lib == NULL) {
    return "";
  }
  return _null_to_empty(lib->repeat_file);
}

/* Print the intervals as start,length like in the input. */
static void
_print_intervals(const char *name, const interval_array_t2 *intervals)
{
  int i;

  if (intervals->count > 0) {
    printf("%s_count %i\n", name, intervals->count);
    printf("%s_list [\n", name);
    for (i = 0; i < intervals->count; i++) {
      printf("   %i,%i\n", intervals->pairs[i][0], intervals->pairs[i][1]);
    }
    printf("]\n");
  }
}

void 
p3_print_args(const p3_global_settings *p, seq_args *s)
{
  int i;

  if (p != NULL) {
    printf("=============\n");
    printf("BEGIN GLOBAL ARGS\n") ;
    printf("  primer_task %i\n", p->primer_task);
    printf("  pick_left_primer %i\n", p->pick_left_primer);
    printf("  pick_right_primer %i\n", p->pick_right_primer);
    printf("  pick_internal_oligo %i\n", p->pick_internal_oligo);
    printf("  rev_comp_internal_oligo_g_c %i\n", p->rev_comp_internal_oligo_g_c);
    printf("  no_internal_oligo_5_G %i\n", p->no_internal_oligo_5_G);
    printf("  file_flag %i\n", p->file_flag) ;
    printf("  explain_flag %i\n", p->explain_flag);
    printf("  first_base_index %i\n", p->first_base_index);
    printf("  liberal_base %i\n", p->liberal_base );
    printf("  num_return %i\n", p->num_return) ;
    printf("  pick_anyway %i\n", p->pick_anyway);
    printf("  lib_ambiguity_codes_consensus %i\n",
           p->lib_ambiguity_codes_consensus) ;
    printf("  quality_range_min %i\n", p->quality_range_min) ;
    printf("  quality_range_max %i\n", p->quality_range_max) ;

    printf("  tm_santalucia %i\n", p->tm_santalucia) ;
    printf("  salt_corrections %i\n", p->salt_corrections) ;
    printf("  annealing_temp %f\n", p->annealing_temp) ;
    printf("  max_end_stability %f\n", p->max_end_stability) ;
    printf("  gc_clamp %i\n", p->gc_clamp) ;
    printf("  max_end_gc %i\n", p->max_end_gc);
    printf("  lowercase_masking %i\n", p->lowercase_masking) ;
    printf("  thermodynamic_oligo_alignment %i\n", p->thermodynamic_oligo_alignment);
    printf("  thermodynamic_template_alignment %i\n", p->thermodynamic_template_alignment);
    /* The path of loaded parameters is not stored */
    printf("  thermodynamic_parameters loaded %i\n",
           p->thermodynamic_parameters.stack_ds != NULL);
    printf("  show_secondary_structure_alignment %i\n",
           p->show_secondary_structure_alignment);
    printf("  sequencing lead %i spacing %i interval %i accuracy %i\n",
           p->sequencing.lead, p->sequencing.spacing,
           p->sequencing.interval, p->sequencing.accuracy);
    printf("  outside_penalty %f\n", p->outside_penalty) ;
    printf("  inside_penalty %f\n", p->inside_penalty) ;
    printf("  number of product size ranges: %d\n", p->num_intervals);
    printf("  product size ranges:\n");
    for (i = 0; i < p->num_intervals; i++) {
      printf("  %d - %d \n", p->pr_min[i], p->pr_max[i]);
    }
    printf("  product_opt_size %i\n", p->product_opt_size) ;
    printf("  product_max_tm %f\n", p->product_max_tm) ;
    printf("  product_min_tm %f\n", p->product_min_tm) ;
    printf("  product_opt_tm %f\n", p->product_opt_tm) ;
    printf("  pair_max_template_mispriming %f\n", p->pair_max_template_mispriming) ;
    printf("  pair_max_template_mispriming_th %f\n", p->pair_max_template_mispriming_th) ;
    printf("  pair_repeat_compl %f\n", p->pair_repeat_compl) ;
    printf("  pair_compl_any %f\n", p->pair_compl_any) ;
    printf("  pair_compl_end %f\n", p->pair_compl_end) ;
    printf("  pair_compl_any_th %f\n", p->pair_compl_any_th) ;
    printf("  pair_compl_end_th %f\n", p->pair_compl_end_th) ;
    printf("  max_diff_tm %f\n", p->max_diff_tm);
     
    printf("  min_left_three_prime_distance %i\n", p->min_left_three_prime_distance) ;
    printf("  min_internal_three_prime_distance %i\n", p->min_internal_three_prime_distance) ;
    printf("  min_right_three_prime_distance %i\n", p->min_right_three_prime_distance) ;
    printf("  min_5_prime_overlap_of_junction %i\n", p->p_args.min_5_prime_overlap_of_junction);
    printf("  min_3_prime_overlap_of_junction %i\n", p->p_args.min_3_prime_overlap_of_junction);
    printf("  min_5_internal_overlap_of_junction %i\n", p->o_args.min_5_prime_overlap_of_junction);
    printf("  min_3_internal_overlap_of_junction %i\n", p->o_args.min_3_prime_overlap_of_junction);
    printf("  mask_template %i\n", p->mask_template);
    printf("  failure_rate %f\n", p->mp.failure_rate);
    printf("  nucl_masked_in_5p_direction %i\n", p->mp.nucl_masked_in_5p_direction);
    printf("  nucl_masked_in_3p_direction %i\n", p->mp.nucl_masked_in_3p_direction);
    printf("  list_prefix %s\n", p->mp.list_prefix);
    printf("  dump %i\n", p->dump);

    printf("  begin pr_pair_weights\n") ;
    printf("    primer_quality %f\n", p->pr_pair_weights.primer_quality) ;
    printf("    io_quality %f\n", p->pr_pair_weights.io_quality) ;
    printf("    diff_tm %f\n", p->pr_pair_weights.diff_tm) ;
    printf("    compl_any %f\n", p->pr_pair_weights.compl_any) ;
    printf("    compl_end %f\n", p->pr_pair_weights.compl_end) ;
    printf("    compl_any_th %f\n", p->pr_pair_weights.compl_any_th) ;
    printf("    compl_end_th %f\n", p->pr_pair_weights.compl_end_th) ;
    printf("    temp_cutoff %f\n", p->pr_pair_weights.temp_cutoff);
    printf("    product_tm_lt %f\n", p->pr_pair_weights.product_tm_lt) ;
    printf("    product_tm_gt %f\n", p->pr_pair_weights.product_tm_gt) ;
    printf("    product_size_lt %f\n", p->pr_pair_weights.product_size_lt) ;
    printf("    product_size_gt %f\n", p->pr_pair_weights.product_size_gt) ;
    printf("    repeat_sim %f\n", p->pr_pair_weights.repeat_sim) ;
    printf("    template_mispriming %f\n", p->pr_pair_weights.template_mispriming) ;
    printf("    template_mispriming_th %f\n", p->pr_pair_weights.template_mispriming_th) ;
    printf("  end pair_weights\n") ;


    printf("\n\n");
    printf("=============\n");
    printf("BEGIN primer_args\n");
    printf("begin oligo_weights\n");
    printf("temp_gt %f\n", p->p_args.weights.temp_gt) ;
    printf("temp_lt %f\n", p->p_args.weights.temp_lt) ;
    printf("bound_gt %f\n", p->p_args.weights.bound_gt) ;
    printf("bound_lt %f\n", p->p_args.weights.bound_lt) ;
    printf("gc_content_gt %f\n", p->p_args.weights.gc_content_gt) ;
    printf("gc_content_lt %f\n", p->p_args.weights.gc_content_lt) ;
    printf("compl_any %f\n", p->p_args.weights.compl_any) ;
    printf("compl_end %f\n", p->p_args.weights.compl_end) ;
    printf("compl_any_th %f\n", p->p_args.weights.compl_any_th) ;
    printf("compl_end_th %f\n", p->p_args.weights.compl_end_th) ;
    printf("hairpin %f\n", p->p_args.weights.hairpin_th) ;
    printf("temp_cutoff %f\n", p->p_args.weights.temp_cutoff);
    printf("repeat_sim %f\n", p->p_args.weights.repeat_sim) ;
    printf("length_lt %f\n", p->p_args.weights.length_lt) ;
    printf("length_gt %f\n", p->p_args.weights.length_gt) ;
    printf("seq_quality %f\n", p->p_args.weights.seq_quality) ;
    printf("end_quality %f\n", p->p_args.weights.end_quality) ;
    printf("pos_penalty %f\n", p->p_args.weights.pos_penalty) ;
    printf("end_stability %f\n", p->p_args.weights.end_stability) ;
    printf("num_ns %f\n", p->p_args.weights.num_ns) ;
    printf("template_mispriming %f\n", p->p_args.weights.template_mispriming) ;
    printf("template_mispriming_th %f\n", p->p_args.weights.template_mispriming_th) ;
    printf("failure_rate %f\n", p->p_args.weights.failure_rate) ;
    printf("end oligo_weights\n") ;

    printf("repeat_lib %s\n", _lib_file_name(p->p_args.repeat_lib));
    printf("opt_tm %f\n", p->p_args.opt_tm) ;
    printf("min_tm %f\n", p->p_args.min_tm) ;
    printf("max_tm %f\n", p->p_args.max_tm) ;
    printf("opt_bound %f\n", p->p_args.opt_bound) ;
    printf("min_bound %f\n", p->p_args.min_bound) ;
    printf("max_bound %f\n", p->p_args.max_bound) ;
    printf("opt_gc_content %f\n", p->p_args.opt_gc_content) ;
    printf("max_gc %f\n", p->p_args.max_gc) ;
    printf("min_gc %f\n", p->p_args.min_gc) ;
    printf("salt_conc %f\n", p->p_args.salt_conc);
    printf("divalent_conc %f\n", p->p_args.divalent_conc) ;
    printf("dntp_conc %f\n", p->p_args.dntp_conc) ;
    printf("dna_conc %f\n", p->p_args.dna_conc) ;
    printf("dmso_conc %f\n", p->p_args.dmso_conc) ;
    printf("dmso_fact %f\n", p->p_args.dmso_fact) ;
    printf("formamide_conc %f\n", p->p_args.formamide_conc) ;
    printf("num_ns_accepted %i\n", p->p_args.num_ns_accepted) ;
    printf("opt_size %i\n", p->p_args.opt_size) ;
    printf("min_size %i\n", p->p_args.min_size) ;
    printf("max_size %i\n", p->p_args.max_size) ;
    printf("max_poly_x %i\n", p->p_args.max_poly_x) ;
    printf("min_end_quality %i\n", p->p_args.min_end_quality) ;
    printf("min_quality %i\n", p->p_args.min_quality) ;
    printf("max_self_any %f\n", p->p_args.max_self_any) ;
    printf("max_self_end %f\n", p->p_args.max_self_end) ;
    printf("max_self_any_th %f\n", p->p_args.max_self_any_th) ;
    printf("max_self_end_th %f\n", p->p_args.max_self_end_th) ;
    printf("max_hairpin %f\n", p->p_args.max_hairpin_th) ;
    printf("max_repeat_compl %f\n", p->p_args.max_repeat_compl) ;
    printf("max_template_mispriming %f\n", p->p_args.max_template_mispriming) ;
    printf("max_template_mispriming_th %f\n", p->p_args.max_template_mispriming_th) ;
    printf("must_match_five_prime %s\n",
           _null_to_empty(p->p_args.must_match_five_prime));
    printf("must_match_three_prime %s\n",
           _null_to_empty(p->p_args.must_match_three_prime));
    printf("end primer args\n") ;

    printf("begin internal oligo args (p->o_args.)\n") ;

    printf("  begin internal oligo_weights (p->o_args.weights.)\n") ;
    printf("    temp_gt %f\n", p->o_args.weights.temp_gt) ;
    printf("    temp_lt %f\n", p->o_args.weights.temp_lt) ;
    printf("    bound_gt %f\n", p->o_args.weights.bound_gt) ;
    printf("    bound_lt %f\n", p->o_args.weights.bound_lt) ;
    printf("    gc_content_gt %f\n", p->o_args.weights.gc_content_gt) ;
    printf("    gc_content_lt %f\n", p->o_args.weights.gc_content_lt) ;
    printf("    compl_any %f\n", p->o_args.weights.compl_any) ;
    printf("    compl_end %f\n", p->o_args.weights.compl_end) ;
    printf("    compl_any_th %f\n", p->o_args.weights.compl_any_th) ;
    printf("    compl_end_th %f\n", p->o_args.weights.compl_end_th) ;
    printf("    hairpin %f\n", p->o_args.weights.hairpin_th) ;
    printf("    temp_cutoff %f\n", p->o_args.weights.temp_cutoff);
    printf("    repeat_sim %f\n", p->o_args.weights.repeat_sim) ;
    printf("    length_lt %f\n", p->o_args.weights.length_lt) ;
    printf("    length_gt %f\n", p->o_args.weights.length_gt) ;
    printf("    seq_quality %f\n", p->o_args.weights.seq_quality) ;
    printf("    end_quality %f\n", p->o_args.weights.end_quality) ;
    printf("    pos_penalty %f\n", p->o_args.weights.pos_penalty) ;
    printf("    end_stability %f\n", p->o_args.weights.end_stability) ;
    printf("    num_ns %f\n", p->o_args.weights.num_ns) ;
    printf("    template_mispriming %f\n", p->o_args.weights.template_mispriming);
    printf("    template_mispriming_th %f\n", p->o_args.weights.template_mispriming_th);
    printf("    failure_rate %f\n", p->o_args.weights.failure_rate);
    printf("  end internal oligo_weights\n") ;

    printf("  repeat_lib %s\n", _lib_file_name(p->o_args.repeat_lib));
    printf("  opt_tm %f\n", p->o_args.opt_tm) ;
    printf("  min_tm %f\n", p->o_args.min_tm) ;
    printf("  max_tm %f\n", p->o_args.max_tm) ;
    printf("  opt_bound %f\n", p->o_args.opt_bound) ;
    printf("  min_bound %f\n", p->o_args.min_bound) ;
    printf("  max_bound %f\n", p->o_args.max_bound) ;
    printf("  opt_gc_content %f\n", p->o_args.opt_gc_content) ;
    printf("  max_gc %f\n", p->o_args.max_gc) ;
    printf("  min_gc %f\n", p->o_args.min_gc) ;
    printf("  salt_conc %f\n", p->o_args.salt_conc);
    printf("  divalent_conc %f\n", p->o_args.divalent_conc) ;
    printf("  dntp_conc %f\n", p->o_args.dntp_conc) ;
    printf("  dna_conc %f\n", p->o_args.dna_conc) ;
    printf("  dmso_conc %f\n", p->o_args.dmso_conc) ;
    printf("  dmso_fact %f\n", p->o_args.dmso_fact) ;
    printf("  formamide_conc %f\n", p->o_args.formamide_conc) ;
    printf("  num_ns_accepted %i\n", p->o_args.num_ns_accepted) ;
    printf("  opt_size %i\n", p->o_args.opt_size) ;
    printf("  min_size %i\n", p->o_args.min_size) ;
    printf("  max_size %i\n", p->o_args.max_size) ;
    printf("  max_poly_x %i\n", p->o_args.max_poly_x) ;
    printf("  min_end_quality %i\n", p->o_args.min_end_quality) ;
    printf("  min_quality %i\n", p->o_args.min_quality) ;
    printf("  max_self_any %f\n", p->o_args.max_self_any) ;
    printf("  max_self_end %f\n", p->o_args.max_self_end) ;
    printf("  max_self_any_th %f\n", p->o_args.max_self_any_th);
    printf("  max_self_end_th %f\n", p->o_args.max_self_end_th);
    printf("  max_hairpin %f\n", p->o_args.max_hairpin_th);
    printf("  max_repeat_compl %f\n", p->o_args.max_repeat_compl) ;
    printf("  must_match_five_prime %s\n",
           _null_to_empty(p->o_args.must_match_five_prime));
    printf("  must_match_three_prime %s\n",
           _null_to_empty(p->o_args.must_match_three_prime));
    printf("  end internal oligo args\n");
    printf("\n");
    printf("END GLOBAL ARGS\n");
    printf("=============\n");
    printf("\n");
  }

  if (s != NULL) {
    printf("=============\n");
    printf("BEGIN SEQUENCE ARGS\n") ;
    _print_intervals("tar2", &s->tar2);
    _print_intervals("excl2", &s->excl2);
    _print_intervals("excl_internal2", &s->excl_internal2);

    if (s->ok_regions.count > 0) {
      printf("ok_regions_count %i\n", s->ok_regions.count);
      printf("ok_regions any_left %i any_right %i any_pair %i\n",
             s->ok_regions.any_left, s->ok_regions.any_right,
             s->ok_regions.any_pair);
      printf("ok_regions_list [\n");
      for (i = 0; i < s->ok_regions.count; i++) {
        printf("   %i,%i,%i,%i\n",
               s->ok_regions.left_pairs[i][0], s->ok_regions.left_pairs[i][1],
               s->ok_regions.right_pairs[i][0], s->ok_regions.right_pairs[i][1]);
      }
      printf("]\n");
    }

    if (s->primer_overlap_junctions_count > 0) {
      printf("primer_overlap_junctions_count %i\n",
             s->primer_overlap_junctions_count);
      printf("primer_overlap_junctions_list [\n");
      for (i = 0; i < s->primer_overlap_junctions_count; i++) {
        printf("   %i\n", s->primer_overlap_junctions[i]);
      }
      printf("]\n");
    }

    if (s->intl_overlap_junctions_count > 0) {
      printf("intl_overlap_junctions_count %i\n",
             s->intl_overlap_junctions_count);
      printf("intl_overlap_junctions_list [\n");
      for (i = 0; i < s->intl_overlap_junctions_count; i++) {
        printf("   %i\n", s->intl_overlap_junctions[i]);
      }
      printf("]\n");
    }

    printf("incl_s %i\n", s->incl_s) ;
    printf("incl_l %i\n", s->incl_l) ;
    printf("start_codon_pos %i\n", s->start_codon_pos) ;
    printf("start_codon_seq %s\n", s->start_codon_seq);
    printf("first_base_index %i\n", s->first_base_index) ;
    printf("n_quality %i\n", s->n_quality) ;
    /* TO DO printf("quality%i\", s->quality) ; */
    printf("quality_storage_size %i\n", s->quality_storage_size) ;
    printf("*sequence %s\n", _null_to_empty(s->sequence)) ;
    printf("*sequence_name %s\n", _null_to_empty(s->sequence_name)) ;
    printf("*trimmed_seq %s\n", _null_to_empty(s->trimmed_seq)) ;
    printf("*trimmed_orig_seq %s\n", _null_to_empty(s->trimmed_orig_seq)) ;
    printf("*trimmed_masked_seq %s\n", _null_to_empty(s->trimmed_masked_seq)) ;
    printf("*trimmed_masked_seq_r %s\n", _null_to_empty(s->trimmed_masked_seq_r)) ;
    printf("*upcased_seq %s\n", _null_to_empty(s->upcased_seq)) ;
    printf("*upcased_seq_r %s\n", _null_to_empty(s->upcased_seq_r)) ;
    printf("*left_input %s\n", _null_to_empty(s->left_input)) ;
    printf("*right_input %s\n", _null_to_empty(s->right_input)) ;
    printf("*internal_input %s\n", _null_to_empty(s->internal_input)) ;
    printf("force_left_start %i\n", s->force_left_start) ;
    printf("force_left_end %i\n", s->force_left_end) ;
    printf("force_right_start %i\n", s->force_right_start) ;
    printf("force_right_end %i\n", s->force_right_end) ;
    printf("*overhang_left %s\n", _null_to_empty(s->overhang_left));
    printf("*overhang_right %s\n", _null_to_empty(s->overhang_right));
    printf("END SEQUENCE ARGS\n") ;
    printf("=============\n");
    printf("\n");
  }
}
