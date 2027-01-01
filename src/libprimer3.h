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

#ifndef LIBPRIMER3_H
#define LIBPRIMER3_H

#include <setjmp.h>
#include <stdio.h> /* FILE */
#include <stdlib.h>
#include <limits.h> /* INT_MAX */
#include <float.h> /* DBL_MIN */

#ifdef __cplusplus
  extern "C" {
#endif

/* A value with this mark was not calculated: self_any, self_end, hairpin_th
   and template_mispriming_own in primer_rec, template_mispriming in
   primer_pair. Test for it before using them. */
#define ALIGN_SCORE_UNDEF            -DBL_MAX
     
/* Default of inside_penalty and the only negative value that is allowed
   there: no primer may overlap the target */
#define PR_INFINITE_POSITION_PENALTY -1.0
#define PR_DEFAULT_INSIDE_PENALTY     PR_INFINITE_POSITION_PENALTY
#define PR_DEFAULT_OUTSIDE_PENALTY    0.0
/* PRIMER_PRODUCT_MAX_TM of 100 or more and PRIMER_PRODUCT_MIN_TM of 0 or
   less mean no limit, so the old defaults 1000000.0 and -1000000.0 still
   work. Only a limit makes Primer3 check the product Tm and print it with
   four decimals, PRODUCT_TM_OLIGO_TM_DIFF and T_OPT_A. */
#define PR_DEFAULT_PRODUCT_MAX_TM     100.0
#define PR_DEFAULT_PRODUCT_MIN_TM     0.0

/* The force_... fields in seq_args with this value are not set. First base
   indexes must be greater, so no real position has this value. */
#define PR_NULL_FORCE_POSITION       -1000000

/* Largest PRIMER_FIRST_BASE_INDEX. Positions are read and printed as
   first base index + position in the sequence, so half of the int
   range is left for the sequence. Large values are legitimate, for
   example chromosome coordinates. */
#define PR_MAX_FIRST_BASE_INDEX      (INT_MAX / 2)

/* seq_args.first_base_index without SEQUENCE_FIRST_BASE_INDEX:
   PRIMER_FIRST_BASE_INDEX applies. Not a valid first base index,
   because those must be greater than PR_NULL_FORCE_POSITION. */
#define PR_FIRST_BASE_INDEX_NOT_SET  INT_MIN

/* Largest value in PRIMER_PRODUCT_SIZE_RANGE and PRIMER_PRODUCT_OPT_SIZE.
   Far above any PCR product; keeps sums of product sizes and positions
   in the int range and limits the template check_primers builds.
   choose_primers() reports larger values as an error. */
#define PR_MAX_PRODUCT_SIZE           100000

/* Default of PRIMER_OPT_GC_PERCENT, PRIMER_INTERNAL_OPT_GC_PERCENT,
   PRIMER_PRODUCT_OPT_SIZE and PRIMER_PRODUCT_OPT_TM: the tag is not
   set, there is no optimum, and the weights of the tag are ignored.
   Every negative value means the same, for PRIMER_PRODUCT_OPT_SIZE
   also 0. p3_set_tag() stores an empty
   PRIMER_PRODUCT_OPT_SIZE as PR_OPT_NOT_SET. */
#define PR_OPT_NOT_SET                -1

/* In seq_args.start_codon_pos every value up to PR_NULL_START_CODON_POS means
   that there is no start codon; the macro tests it. The default is lower,
   because choose_primers() subtracts the first base index (greater than
   -1000000) and incl_start from it, and the result must still mean the same. */
#define PR_NULL_START_CODON_POS       -1000000
#define PR_DEFAULT_START_CODON_POS    -2000000
#define PR_START_CODON_POS_IS_NULL(SA) ((SA)->start_codon_pos <= PR_NULL_START_CODON_POS)

/* 1 if no position penalty is set: primers must not overlap a target, and
   their distance to it does not count */
#define _PR_DEFAULT_POSITION_PENALTIES(PA) \
    (PR_DEFAULT_INSIDE_PENALTY == (PA)->inside_penalty \
     && PR_DEFAULT_OUTSIDE_PENALTY == (PA)->outside_penalty)

/* dpal() counts 100 for a matching base. Divided by this its scores are those
   of the settings and results. */
#define PR_ALIGN_SCORE_PRECISION 100.0

#define MACRO_STRING(X) #X
#define MACRO_VAL_AS_STRING(A) MACRO_STRING(A)

/* What choose_primers() does, see PRIMER_TASK in the manual */
typedef enum task {
  /* These five are only names for p3_set_gs_primer_task(), which sets generic
     and the matching pick_... flags for them. Do not store them in
     primer_task: choose_primers() treats them like generic and does not set
     the flags. */
  pick_pcr_primers               = 0,
  pick_pcr_primers_and_hyb_probe = 1,
  pick_left_only                 = 2,
  pick_right_only                = 3,
  pick_hyb_probe_only            = 4,
  generic                        = 5,
  pick_cloning_primers           = 6,
  pick_discriminative_primers    = 7,    
  pick_sequencing_primers        = 8,
  pick_primer_list               = 9,
  check_primers                  = 10,
} task;

/* Which part of p3retval holds the result: best_pairs (primer_pairs) or
   left_list, right_list and intl_list (primer_list). Pairs need
   pick_left_primer and pick_right_primer and a task other than
   pick_primer_list and pick_sequencing_primers. */
typedef enum p3_output_type {
  primer_pairs    = 0,
  primer_list     = 1,
} p3_output_type;

/* pr_append_str is an append-only string ADT. */
typedef struct pr_append_str {
  size_t storage_size;
  char *data;
  int out_of_memory;  /* 1 if memory ran out while appending, so data is
                         incomplete. pr_set_empty() sets it to 0 again. */
} pr_append_str;

#include "oligotm.h"
#include "masker.h"
#include "thal.h"
#include "dpal.h"

/*
 * Weights in the penalty of an oligo, the sum of all weights times their
 * value. ..._gt and ..._lt are multiplied by the amount above or below the
 * optimum, the two qualities by the amount below quality_range_max and ..._th
 * as described at tm_cutoff. Of x and x_th only one is used, see
 * thermodynamic_oligo_alignment and thermodynamic_template_alignment.
 * Internal oligos have no terms for seq_end_quality, end_stability,
 * failure_rate, position_penalty and template_mispriming.
 */
typedef struct oligo_weights {

  double self_any;
  double self_any_th;
  double self_end;
  double self_end_th;
  double seq_end_quality;
  double end_stability;
  double gc_content_gt;
  double gc_content_lt;
  double hairpin_th;
  double length_gt;
  double length_lt;
  double num_ns;
  double position_penalty;
  double repeat_sim;
  double seq_quality;
  double tm_cutoff;   /* Not a weight but a distance in C, which no tag sets.
                         With t the Tm of the structure and limit the Tm of
                         the oligo minus tm_cutoff, a ..._th weight is
                         multiplied by t - limit + 1 if t >= limit, otherwise
                         by 1 / (limit - t + 1). */
  double tm_gt;
  double tm_lt;
  double bound_gt;
  double bound_lt;
  double template_mispriming;
  double template_mispriming_th;
  double failure_rate;

} oligo_weights;

/* Weights in the penalty of a pair, used as in oligo_weights. primer_penalty
   is the weight of the penalties of both primers, intl_penalty that of the
   penalty of the internal oligo. */
typedef struct pair_weights {
  double primer_penalty;
  double intl_penalty;
  double diff_tm;
  double compl_any;
  double compl_any_th;
  double compl_end;
  double compl_end_th;
  double tm_cutoff;   /* As in oligo_weights, with the lower primer Tm */
  double product_tm_lt;
  double product_tm_gt;
  double product_size_lt;
  double product_size_gt;
  double repeat_sim;
  double template_mispriming;
  double template_mispriming_th;
} pair_weights;

/* For pick_sequencing_primers; all values are numbers of bases */
typedef struct sequencing_parameters {
  int lead;     /* From the 3' end of a primer to the first readable base */
  int spacing;  /* Between the 3' ends of two primers on the same strand */
  int interval; /* Between the first readable bases of a left primer and of
                   the right primer that reads the same region */
  int accuracy; /* How far the 3' end may lie from the calculated position */
} sequencing_parameters;

#include "p3_exit_codes.h"
#include "p3_seq_lib.h"

/*
 * Settings for primers (primer_args) or for internal oligos (intl_args). Units:
 * Tm and the limits ending in _th in C; bound and GC content in percent;
 * salt_conc, divalent_conc and dntp_conc in mM, dna_conc in nM, dmso_conc in
 * percent, dmso_fact in C per percent, formamide_conc in mol/l. max_self_any,
 * max_self_end, max_repeat_sim and max_template_mispriming are scores of dpal.
 * The concentrations in primer_args are also used for the Tm of the product.
 */
typedef struct args_for_one_oligo_or_primer {
  struct seq_lib *seq_lib;
  int            seq_lib_out_of_memory;    /* 1 if the memory was too small to
                                              read seq_lib */
  oligo_weights weights;
  double opt_tm;
  double min_tm;
  double max_tm;
  double opt_bound;       /* The three bounds are only used with an */
  double min_bound;       /* annealing_temp above 0 */
  double max_bound;
  double opt_gc_content;
  double max_gc_content;
  double min_gc_content;

  double salt_conc;

  double divalent_conc;
  /*
    DIVALENT_CONC and DNTP_CONC are both needed for enabling use of
    divalent cations for calculation of melting temperature of short
    and long oligos.  The formula for converting the divalent cations
    to monovalent cations is in the paper [Ahsen von N, Wittwer CT,
    Schutz E (2001) "Oligonucleotide Melting Temperatures under PCR
    Conditions: Nearest-Neighbor Corrections for Mg^2+,
    Deoxynucleotide Triphosphate, and Dimethyl Sulfoxide
    Concentrations with Comparison to Alternative Empirical
    Formulas", Clinical Chemistry 47:1956-61
    http://www.clinchem.org/cgi/content/full/47/11/1956] The defaults
    are 1.5 for DIVALENT_CONC and 0.6 for DNTP_CONC (before release
    3.0.0 both were 0.0 for internal oligos).  (New in v. 1.1.0, added
    by Maido Remm and Triinu Koressaar.)
  */

  double dntp_conc;

  double dna_conc;

  double dmso_conc;
  double dmso_fact;
  double formamide_conc;

  int    max_num_ns;
  int    opt_size;
  int    min_size;
  int    max_size;
  int    max_poly_x;      /* Longest run of the same base allowed in an oligo;
                             below 1 means no limit. */

  int    min_5_prime_overlap_of_junction;   /* The number of basepairs
                                               the primer has to
                                               overlap an overlap
                                               junction. */
  int    min_3_prime_overlap_of_junction;

  int    min_seq_end_quality;  /* For the five 3' bases, only for primers */
  int    min_seq_quality;   /* Minimum quality permitted for oligo sequence.*/

  double max_self_any;  
  double max_self_end;
  double max_self_any_th;
  double max_self_end_th;
  double max_hairpin_th;
  double max_repeat_sim;     /* 
                              * Acceptable complementarity with repeat
                              * sequences.
                              */

  /* A negative value means no limit. In intl_args they must be negative:
     internal oligos are not checked against the template. */
  double max_template_mispriming;
  double max_template_mispriming_th;

  char *must_match_five_prime;
  char *must_match_three_prime;
  /* Primers and Oligos must match this 5 prime and 3 prime sequences.
     This allows to select a set of primer pair with an identical 3' end
     to avoid primer dimers. On the 5 prime end bases quenching
     fluorochromes can be avoided. NULL means no condition. The strings must
     come from malloc(), because p3_destroy_global_settings() frees them.
     The sequence must be 5 nucleotides long and can contain the following letters:

     N Any nucleotide

     A Adenine
     G Guanine
     C Cytosine
     T Thymine

     R Purine (A or G)
     Y Pyrimidine (C or T)
     W Weak (A or T)
     S Strong (G or C)
     M Amino (A or C)
     K Keto (G or T)
     B Not A (G or C or T)
     H Not G (A or C or T)
     D Not C (A or G or T)
     V Not T (A or G or C)
  */
} args_for_one_oligo_or_primer;

/* Maxima needed for interface data structures. */
#define PR_MAX_INTERVAL_ARRAY 200 
/* 
 * Maximum number of input intervals
 * supported; used for targets, excluded
 * regions, product-size intervals, etc.
 */

/*
 * All settings (PRIMER_... tags). They are retained _across_ different input
 * records, unlike seq_args. Create them with p3_create_global_settings(),
 * which fills in the defaults.
 */
typedef struct p3_global_settings {

  /* ================================================== */
  /* Arguments that control behavior of choose_primers() */

  task   primer_task;

  int    pick_left_primer;
  int    pick_right_primer;
  int    pick_intl_oligo;

  /* For a check_primers record, reading the tags sets the three flags
     above from the oligos of the record. The flags of the user are kept
     here (if saved_pick_valid is 1) and restored for the next record. */
  int    saved_pick_valid;
  int    saved_pick_left;
  int    saved_pick_right;
  int    saved_pick_intl;

  int    revcomp_intl_g_rich;         /* Reverse internal oligos with more Gs
                                         than Cs to reduce quenching */
  int    no_intl_5_prime_g;     /* Do not pick internal oligos with a G on
                                   the 5' end to avoid quenching */

  int    file_flag;   /* Set it before choose_primers() if
                         p3_print_oligo_lists() will be called:
                         choose_primers() then computes all values of
                         every acceptable oligo.
                         TO DO, See if this can be factored out. */
  int    explain_flag; /* 1: print explain strings; 2: also complete
                          the statistics (PRIMER_EXPLAIN_FLAG). */

  int    first_base_index;  /* 
                             * The index of the first base in the input
                             * sequence.  choose_primers() subtracts it from
                             * all positions in seq_args, so they must be
                             * given with this index.  Output routines add it
                             * to the 0-based positions of the results.
                             * PRIMER_FIRST_BASE_INDEX should be 0 or 1.
                             * Another value applies as SEQUENCE_FIRST_BASE_INDEX
                             * to each record that does not set that tag,
                             * with a warning; a record that sets it ends
                             * with an error. Use p3_get_first_base_index()
                             * to get the index that applies to a record.
                             */

  int    liberal_base;   /* 
                          * If non-0 then turn characters other than
                          * [ATGCNatgcn] into N, in the template and in
                          * given primers and internal oligos.
                          */

  int    num_return; /* The number of best primer pairs to return. */

  int    pick_anyway;    /* Pick even if input primer or oligos
                            violate constraints. */

  int    lib_ambiguity_codes_consensus;
  /* If non-0, treat ambiguity codes in a mispriming/mishyb
     library as representing a consensus.  So, for example,
     S would match C or G.  N would match any nucleotide.
     It turns out that this is _not_ what one normally wants,
     since many libraries contain strings of N, which then
     match every oligo (very bad).
  */

  /* Range of the values allowed in seq_args.quality */
  int    quality_range_min;
  int    quality_range_max;

  /* ================================================== */
  /* Arguments for individual oligos and/or primers */
  args_for_one_oligo_or_primer primer_args;
  args_for_one_oligo_or_primer intl_args;

  tm_method_type tm_method;  
  /* 
     tm_method added by T.Koressaar for updated table
     thermodynamics.  Specifies details of melting temperature
     calculation.  (New in v. 1.1.0, added by Maido Remm and Triinu
     Koressaar.)
      
     A value of 1 (recommended) directs primer3 to use the table of
     thermodynamic values and the method for melting temperature
     calculation suggested in the paper [SantaLucia JR (1998) "A
     unified view of polymer, dumbbell and oligonucleotide DNA
     nearest-neighbor thermodynamics", Proc Natl Acad Sci 95:1460-65
     http://dx.doi.org/10.1073/pnas.95.4.1460].
      
     A value of 0 directs primer3 to a backward compatible calculation
     (in other words, the only calculation available in previous
     version of primer3).
      
     This backward compatible calculation uses the table of
     thermodynamic parameters in the paper [Breslauer KJ, Frank R,
     Bloecker H and Marky LA (1986) "Predicting DNA duplex stability
     from the base sequence" Proc Natl Acad Sci 83:3746-50
     http://dx.doi.org/10.1073/pnas.83.11.3746],
     and the method in the paper [Rychlik W, Spencer WJ and Rhoads
     RE (1990) "Optimization of the annealing temperature for DNA
     amplification in vitro", Nucleic Acids Res 18:6409-12
     http://www.pubmedcentral.nih.gov/articlerender.fcgi?tool=pubmed&pubmedid=2243783].

     A value of 2 directs primer3 to use the same method as 1 with the
     table of thermodynamic values in the paper [SantaLucia JR and
     Hicks D (2004) "The thermodynamics of DNA structural motifs",
     Annu Rev Biophys Biomol Struct 33:415-40
     http://dx.doi.org/10.1146/annurev.biophys.32.110601.141800].

     The default is 1.
  */

  salt_correction_type salt_corrections; 
  /* 
     salt_corrections added by T.Koressaar for salt correction for Tm
     calculation.  A value of 1 (recommended) directs primer3 to use
     the salt correction formula in the paper [SantaLucia JR (1998) "A
     unified view of polymer, dumbbell and oligonucleotide DNA
     nearest-neighbor thermodynamics", Proc Natl Acad Sci 95:1460-65
     http://dx.doi.org/10.1073/pnas.95.4.1460]

     A value of 0 directs primer3 to use the salt correction
     formula in the paper [Schildkraut, C, and Lifson, S (1965)
     "Dependence of the melting temperature of DNA on salt
     concentration", Biopolymers 3:195-208 (not available on-line)].
     This was the formula used in previous version of primer3.

     A value of 2 directs primer3 to use the salt correction formula
     in the paper [Owczarzy R, Moreira BG, You Y, Behlke MA and Walder
     JA (2008) "Predicting stability of DNA duplexes in solutions
     containing magnesium and monovalent cations", Biochemistry
     47:5336-53 http://dx.doi.org/10.1021/bi702363u] or, with little
     magnesium, the one in the paper [Owczarzy R, You Y, Moreira BG,
     Manthey JA, Huang L, Behlke MA and Walder JA (2004) "Effects of
     sodium ions on DNA duplex oligomers: Improved predictions of
     melting temperatures", Biochemistry 43:3537-54
     http://dx.doi.org/10.1021/bi034621r]; see oligotm.h.

     The default is 1.
  */

  /* ================================================== */
  /* Start of arguments applicable to primers but not
     oligos */

  double annealing_temp;
  /* The actual annealing temperature of the PCR reaction in C, also for
     internal oligos. 0 or less (the default) means that it is not given; the
     fraction bound is not calculated then. */

  double max_end_stability;
  /* The maximum value allowed for the delta
   * G of disruption for the 5 3' bases of
   * a primer.
   */

  int    max_end_gc;
  /* The maximum number of allowed G or C
   * for the 5 3' bases of a primer.
   */

  int    gc_clamp;  /* Required number of GCs at 3' end. */

  /* ================================================== */
  /* Start of arguments related to primer and/or oligo
     location in the template. */

  int lowercase_masking; 
  /* 
     lowercase_masking added by T.Koressaar. Enables design of primers
     from lowercase masked template.  A value of 1 directs primer3 to
     reject oligos whose 3' end is a lowercase base.

     This property relies on the assumption that masked features
     (e.g. repeats) can partly overlap primer, but they cannot overlap the
     3'-end of the primer.  In other words, lowercase bases at other
     positions in the primer are accepted, assuming that the masked
     features do not influence the primer performance if they do not
     overlap the 3'-end of primer.
  */

  sequencing_parameters sequencing;  /* Used to calculate the position
                                        of sequencing primers */

  double outside_penalty; /* Multiply this value times the number of NTs
                           * from the 3' end to the (unique) target to
                           * get the 'position penalty'.
                           * Meaningless if there are multiple targets
                           * or if the primer cannot be part of a pair
                           * that spans the target.
                           */

  double inside_penalty;  /* Multiply this value times the number of bases
                           * from the edge of the (unique) target to the 3' end
                           * of a primer that overlaps it to get the 'position
                           * penalty'. PR_INFINITE_POSITION_PENALTY (-1, the
                           * default): no primer may overlap the target.
                           * Meaningless if there are multiple targets
                           * or if the primer cannot be part of a pair
                           * that spans the target.
                           */

  /* ================================================== */
  /* Arguments for primer pairs and products. */

  /* Warning: Use p3_empty_gs_product_size_range and
     p3_add_to_gs_product_size_range to set these next
     three slots. */
  int    product_min_sizes[PR_MAX_INTERVAL_ARRAY]; /* Minimum product sizes. */
  int    product_max_sizes[PR_MAX_INTERVAL_ARRAY]; /* Maximum product sizes. */
  int    num_product_size_ranges;  /* 
                                    * Number of product size intervals
                                    * (i.e. number of elements in
                                    * product_min_sizes and
                                    * product_max_sizes)
                                    */

  /* See PR_OPT_NOT_SET and PR_DEFAULT_PRODUCT_MAX_TM for the values that mean
     no optimum and no limit. Tm in C. */
  int    product_opt_size;
  double product_max_tm;
  double product_min_tm;
  double product_opt_tm;
  /* Upper limits for template_mispriming, repeat_sim, compl_any and compl_end
     of a primer_pair. The ones ending in _th are Tm in C, the others scores
     of dpal. A negative pair_max_template_mispriming or ..._th means no
     limit. */
  double pair_max_template_mispriming;
  double pair_max_template_mispriming_th;
  double pair_max_repeat_sim;
  double pair_max_compl_any;
  double pair_max_compl_any_th;
  double pair_max_compl_end;
  double pair_max_compl_end_th;
   
  int thermodynamic_oligo_alignment;
  /* 
     Enables to use approach of thermodynamical alignment for dimer
     and hairpin calculations.
   
     0 = Use alignment *not* based on thermodynamics - the only dimer
     calculation approach until primer3 2.2.0.  No hairpins are
     calculated.

     1 = Use alignment based on thermodynamics. Hairpins are calculated
  */
  int thermodynamic_template_alignment;
  /* 
     Enables to use approach of thermodynamical alignment for template 
     mispriming calculations.
     0 = Use alignment *not* based on thermodynamics.
     1 = Use alignment based on thermodynamics.
  */

  struct thal_parameters thal_parameters;
  /*
     The parameter files loaded with thal_load_parameters(), see
     PRIMER_THERMODYNAMIC_PARAMETERS_PATH. thal does not read them: it
     uses the tables that get_thermodynamic_values() stored last in this
     process, at first the built-in ones (see thal.h).
  */

  int show_secondary_structure_alignment;
  /* 
     String representations of the secondary structures are calculated.
     0 = Do not calculate and show secondary structure strings.
     1 = Calculate and show secondary structure strings.
  */

  double pair_max_diff_tm; 
  /* Maximum allowed difference between the melting temperatures of
     the left and the right primer (PRIMER_PAIR_MAX_DIFF_TM). */

  pair_weights  pr_pair_weights;

  int    min_left_three_prime_distance;
  int    min_intl_three_prime_distance;
  int    min_right_three_prime_distance;
  /* Smallest distance in bases between the 3' ends of any two left (right)
     primers of the returned pairs. 0: only the same primer is not used twice.
     -1: no condition. Not applied to a side whose 3' end is given. The one
     for internal oligos is only used with intl_overlap_junctions. */
  
  int    mask_template; /* 1: mask the template with the k-mer lists in mp.
                           p3_run_record() loads them, choose_primers() does
                           not (added by M. Lepamets). */
  int    reload_kmer_lists;          /* 1 if p3_run_record() must load the
                                        k-mer lists again. */
      
  masker_parameters mp;
   /*
    a struct containing all masking parameters
   */
  int    kmer_lists_loaded; /* 1 if p3_run_record() loaded the lists in
                               mp.kmer_lists. p3_destroy_global_settings() frees
                               them then, but not the lists that a program
                               loaded itself. */
  int dump_args;  /* 1: print the fields of the global settings and seq args */
} p3_global_settings;

typedef enum oligo_type { OT_LEFT = 0, OT_RIGHT = 1, OT_INTL = 2 }
  oligo_type;

/* How similar an oligo is to the sequences of its mispriming library. */
typedef struct rep_sim {
  char *library_seq_name;  /* Name of the sequence with the highest score.
                              Points into the library in the settings: copy
                              it before that changes. */

  int min_index;    /* Index of the lowest score; Primer3 does not use it. */

  int max_index;    /* Index of the highest score, not the score itself. */

  double *scores;   /* For each sequence of the library the score of dpal
                       times its weight. NULL if the oligo was not compared
                       or there is no library. If a score is too high, the
                       oligo is rejected and the later ones are not set. */
} rep_sim;

/* What the checks of an oligo found, see p3_ol_has_any_problem() and
   p3_get_ol_problem_string() */
typedef struct oligo_problems {
  unsigned long int bits;
} oligo_problems;
     
/* One oligo. All values are for the part that binds to the template; only
   self_any, self_end and hairpin_th are calculated with the overhang. */
typedef struct primer_rec {

  rep_sim repeat_sim;
  /* Information on the best repeat library (mispriming library)
   * match for this oligo (primer), plus additional scores.
   */

  double tm;   /* Tm in C. */

  double bound; /* Percent of the primers bound at annealing_temp;
                   OLIGOTM_ERROR if that is not set. */

  double gc_content; /* In percent of the bases that are not N. */

  double position_penalty;
  /*
   * Penalty for distance from "ideal" position as specified
   * by inside_penalty and outside_penalty.
   */

  double penalty;  /* The penalty of the oligo: 0 is ideal, smaller is
                      better. */
        
  double end_stability;
  /* Delta G of disruption of the five 3' bases in kcal/mol, larger is more
     stable. 0 for internal oligos. */
        
  int    start;    /* Position of the 5'-most base within the primer
                      WITH RESPECT TO THE seq_args FIELD
                      trimmed_seq. For an internal oligo that is printed
                      as its reverse complement (is_revcomp) it is the
                      leftmost base as well, which is its 3' end. */
        
  int    seq_quality;      /* Lowest sequence quality of all bases ... */
  int    seq_end_quality;  /* ... and of the five 3' bases. Without
                              seq_args.quality both are quality_range_max. */

  /* Dimer of the oligo with itself: anywhere (self_any) or with the 3' end
     bound (self_end), and hairpin. With thermodynamic_oligo_alignment=1 they
     are Tm in C, and 0 if the Tm is below 0. Otherwise the first two are
     scores of dpal, and there is no hairpin_th. ALIGN_SCORE_UNDEF: not
     calculated. */
  double self_any;
  double self_end;
  double hairpin_th;

  /* Strongest binding of a primer to a wrong place in the template: on the
     strand that it binds at its own site (_own), and on the other strand
     (_other). Tm in C with thermodynamic_template_alignment=1, otherwise
     score of dpal. ALIGN_SCORE_UNDEF: not calculated, as for every internal
     oligo. */
  double template_mispriming_own;
  double template_mispriming_other;

  /* The structures as text, otherwise NULL. They are only drawn with
     show_secondary_structure_alignment=1, for returned oligos and for values
     above 0; those of template mispriming only with
     thermodynamic_template_alignment=1. destroy_p3retval() frees them. */
  char *self_any_struct; /* Secondary structure of self_any */

  char *self_end_struct; /* Secondary structure of self_end */

  char *hairpin_struct; /* Secondary structure of hairpin_th */

  char *template_mispriming_own_struct; /* Of template_mispriming_own */

  char *template_mispriming_other_struct; /* Of template_mispriming_other */

  char   length;   /* Number of bases without the overhang. */
  char   num_ns;   /* Number of Ns in the oligo. */
        
  char   must_use; /* Non-0 if the oligo must be used even if it is illegal. */
  char   too_close; /* Non-0 if the 3' end is too close to that of an oligo in
                       a returned pair (see min_left_three_prime_distance), so
                       that the oligo is not used any more. */
  int    is_revcomp; /* Non-0 if the oligo is reverse complemented to the
                        sequence. */
        
  oligo_problems problems;
  char   spans_junction;            /* Non-0 if the oligo spans one of the
                                       overlap junctions in seq_args. */

  char template_mispriming_ok; /* Non-0 if the oligo was checked for this already and it is ok. */
  
  double failure_rate; /* Estimated probability (0 to 1) that the PCR fails,
                          from the k-mer lists; 0 without mask_template. */
        
} primer_rec;

/* Return 1 if the checks of the oligo ran to the end. This does not mean that
   it is acceptable; for that see p3_ol_has_any_problem(). */
int p3_ol_is_completely_checked(const primer_rec *);

/*
 * A pair of primers, with an internal oligo if one is picked. left, right and
 * intl point into the lists of the p3retval; intl is NULL without an internal
 * oligo.
 */
typedef struct primer_pair {
  double penalty;       /* Penalty of the pair: 0 is ideal, smaller is
                           better. */

  double diff_tm;       /* Absolute value of the difference between melting
                         * temperatures for left and right primers. 
                         */
   
  double product_tm;    /* Tm of the product without the overhangs, in C. */

  double product_tm_oligo_tm_diff;
                        /* product_tm minus the lower Tm of both primers. */

  double t_opt_a;       /* Optimal annealing temperature in C after Rychlik et
                           al. (1990): 0.3 * the lower primer Tm
                           + 0.7 * product_tm - 14.9 */

  /* Dimer of the two primers: anywhere (compl_any) or with a 3' end bound
     (compl_end). Tm in C or score of dpal, as self_any in primer_rec. */
  double compl_any;
  double compl_end;
  
  double template_mispriming;
                        /* Maximum total mispriming score of both primers
                           to ectopic sites in the template, with the two
                           primers on opposite strands, so that they could
                           amplify a product. */

  char *compl_any_struct; /* Secondary structure of compl_any */

  char *compl_end_struct; /* Secondary structure of compl_end */

  double repeat_sim;    /* Largest sum of the scores of both primers for the
                           same sequence of the mispriming library. */
  primer_rec *left;     /* Left primer. */
  primer_rec *right;    /* Right primer. */
  primer_rec *intl;     /* Internal oligo. */

  char   must_use;      /* Non-0 if the limits for pairs do not reject it:
                           both primers must be used, or the task is
                           check_primers. */

  int    product_size;  /* In the template, without the overhangs;
                           PRIMER_PAIR_n_PRODUCT_SIZE includes them. */
  int    spans_target;  /* 
                         * 1 if there is a target between the right and left
                         * primers, -1 if there is none but there should be
                         * (forced pair), 0 if there are no targets.
                         */
  char   *library_seq_name;  /* Name of the library sequence of repeat_sim,
                                NULL without a library. Points into the library
                                in the settings: copy it before that changes. */
} primer_pair;

typedef int interval_array_t[PR_MAX_INTERVAL_ARRAY][2];

/* List of intervals, each as start and length */
typedef struct interval_array_t2 {
  int intervals[PR_MAX_INTERVAL_ARRAY][2];
  int num_intervals;
} interval_array_t2;

/* List of pairs of intervals, one for the left and one for the right primer,
   each as start and length. -1,-1 is an empty interval. */
typedef struct interval_array_t4 {
  int left_intervals[PR_MAX_INTERVAL_ARRAY][2];
  int right_intervals[PR_MAX_INTERVAL_ARRAY][2];
  int any_left;  /* set to 1 if the empty pair ",," is given for any
                    left interval */
  int any_right; /* set to 1 if the empty pair ",," is given for any
                    right interval */
  int any_pair;  /* set to 1 if both intervals are given as empty */
  int num_intervals;  /* total number of pairs */
} interval_array_t4;

int interval_array_t2_count(const interval_array_t2 *array);

/* Returns NULL if there is no pair i */
const int *
interval_array_t2_get_interval(const interval_array_t2 *array, int i);

/* How many candidates failed at which check (PRIMER_LEFT_EXPLAIN and so on).
   The checks stop at the first failure, so a candidate counts only there. A
   given primer that must be used (pick_anyway) counts at every failure. */
typedef struct oligo_stats {
  int sequencing_location; /* Number of locations for sequencing primers    */
  int considered;          /* Total number of tested oligos of given type   */
  int num_ns;              /* Number of oligos rejected because of Ns       */
  int overlaps_target;     /* Overlapping targets.                          */
  int excluded;            /* Overlapping excluded regions.                 */
  int gc_content;          /* Unacceptable GC content.                      */
  int gc_clamp;            /* Don't have required number of GCs at 3' end.  */
  int high_end_gc;         /* Too many G+Cs at the 3' end.                  */
  int low_tm;              /* Melting temperature below t_min.              */
  int high_tm;             /* Melting temperature more than t_max.          */
  int low_bound;           /* Fraction bound below min.                     */
  int high_bound;          /* Fraction bound above max.                     */
  int too_short;           /* Primer shorter than minimal size.             */
  int too_long;            /* Primer longer than maximal size.              */
  int self_any;            /* Self-complementarity too high.                */
  int self_end;            /* Self-complementarity at 3' end too high.      */
  int hairpin_th;          /* Hairpin structure too stable in
                              thermodynamical approach                      */
  int repeat_sim;          /* Complementarity with repeat sequence too high.*/
  int poly_x;              /* Long mononucleotide sequence inside.          */
  int seq_quality;         /* Low quality of bases included.                */
  int end_stability;       /* Stability of 5 3' bases too high.             */
  int no_orf;              /* Would not amplify any of the specified ORF
                             (valid for left primers only).                 */
  int template_mispriming; /* Template mispriming score too high.           */
  int ok;                  /* Number of acceptable oligos.                  */
  int masked_3_prime;      /* 3' end on a masked (lowercase) base.          */
  int must_match_fail;     /* Added by A. Untergasser, number of oligos 
                              failing must match */
  int not_in_any_left_ok_reg;    /* Oligo not included in any of the
                                    left regions given in
                                    SEQUENCE_PRIMER_PAIR_OK_REGION_LIST. */
  int not_in_any_right_ok_reg;   /* Oligo not included in any of the
                                    right regions given in
                                    SEQUENCE_PRIMER_PAIR_OK_REGION_LIST. */
  int spans_no_junction;                 /* Internal oligo spans none of the
                                            intl_overlap_junctions. */

} oligo_stats;

/* Not int: with large templates there can be billions of pairs */
typedef struct pair_stats {
  long long considered;    /* Total number of pairs or triples tested.      */
  long long product_size;  /* Pairs providing incorrect product size.       */
  long long spans_no_target;  /* Pairs without any target between primers. */
  long long diff_tm;       /* Melting temperature difference too high.      */
  long long compl_any;     /* Pairwise complementarity larger than allowed. */
  long long compl_end;     /* The same for 3' end complementarity.          */
  long long no_intl;       /* Internal oligo was not found.                 */
  long long repeat_sim;    /* Complementarity with repeat sequence too high.*/
  long long high_product_tm;  /* Product Tm too high.                      */
  long long low_product_tm;   /* Product Tm too low.                       */

  /* Sum of template mispriming scores too high.                            */
  long long template_mispriming;

  /* No primer of the pair spans one of the primer_overlap_junctions.       */
  long long spans_no_junction;

  /* 3' end of a primer too close to that of one in a better pair, see
     min_left_three_prime_distance. */
  long long too_close;

  /* The left and right oligos are not in any of the pair of regions given in
     SEQUENCE_PRIMER_PAIR_OK_REGION_LIST. */
  long long not_in_any_ok_reg;

  /* Left primer to the right of the right primer, or the two primers run
     past each other. This can occur when the primers are provided by the
     caller. */
  long long reversed;

  long long ok;            /* Number that were ok.                          */

} pair_stats;

typedef struct pair_array_t {
  int         storage_size;
  int         num_pairs;
  primer_pair *pairs;
  struct pair_stats pair_stats;
} pair_array_t;

/*
 * The input of one record. Create it with create_seq_arg(), which marks
 * everything as not given; zeros would be valid values. The strings and
 * quality must come from malloc(), because destroy_seq_args() frees them.
 *
 * All positions count from the first base index of the record, see
 * p3_get_first_base_index(). choose_primers() converts them: after it they
 * are indexes in trimmed_seq, negative to the left of the included region.
 * Only incl_start becomes an index in sequence.
 */
typedef struct seq_args {

  interval_array_t2 targets; /* The targets: targets.intervals[i][0] is the
                              * start of target i, targets.intervals[i][1] its
                              * length. */

  interval_array_t2 excluded_regs; /* Regions that no primer may overlap. */

  interval_array_t2 intl_excluded_regs;
                          /* Regions that no internal oligo may overlap. */

  interval_array_t4 ok_regs;
                          /* If there are any, the left primer must lie in
                             left_intervals[i] and the right primer in
                             right_intervals[i] of the same i. -1,-1 is an empty
                             region: this primer can lie anywhere. */

  interval_array_t4 ok_regs_given;
                          /* ok_regs before choose_primers() narrows
                             them, for the report of --format_output */

  /* Overlap junctions, for example places where two exons meet. Each value is
     the base directly to the left of the junction. One primer of every pair
     must span one of primer_overlap_junctions, every internal oligo one of
     intl_overlap_junctions, with the numbers of bases in
     min_5_prime_overlap_of_junction and min_3_prime_overlap_of_junction. */
  int primer_overlap_junctions[PR_MAX_INTERVAL_ARRAY];

  int num_primer_overlap_junctions;

  int intl_overlap_junctions[PR_MAX_INTERVAL_ARRAY];

  int num_intl_overlap_junctions;

  int incl_start;         /*
                           * The start of the included region, given with
                           * the first base index like all positions here;
                           * 0-based after choose_primers().
                           */
  int incl_length;        /* 
                           * The length of the included region, which is
                           * also the length of the trimmed_seq field.
                           * -1 means that no included region is given.
                           */
  int  start_codon_pos;   /* First base of the start codon, see
                             PR_START_CODON_POS_IS_NULL(). To the left of the
                             included region it sets only the reading frame. */
  char start_codon_seq[4];  /* Sequence of the start codon, usually ATG\0 */

  int  first_base_index;  /* SEQUENCE_FIRST_BASE_INDEX: the index of the
                           * first base of this record's sequence, or
                           * PR_FIRST_BASE_INDEX_NOT_SET; then
                           * PRIMER_FIRST_BASE_INDEX applies. If set,
                           * PRIMER_FIRST_BASE_INDEX must be 0 or 1. Not changed
                           * by choose_primers(). Use
                           * p3_get_first_base_index() to get the index
                           * that applies. */

  int  *quality;             /* One value for each base of sequence, or NULL */
  int  num_quality_vals;     /* 0 or the length of sequence */
  int  quality_storage_size; /* Amount of storage quality points to. */

  char *sequence;         /* The template sequence itself as input, not
                             trimmed, not up-cased. With check_primers it can
                             be NULL: choose_primers() then builds a template
                             from the given primers. */
  char *sequence_name;    /* An identifier for the sequence. */

  /* choose_primers() fills in these copies of the template. */
  char *trimmed_seq;      /* The included region only, _UPCASED_. Every letter
                             other than A, C, G and T is N. */

  /* Element added by T. Koressaar to support lowercase masking: */
  char *trimmed_orig_seq; /* Trimmed version of the original,
                             mixed-case sequence. */
  
  /* Added by M. Lepamets */
  char *trimmed_masked_seq_left; /* Version of the trimmed seq masked for left
                                    primers */
  char *trimmed_masked_seq_right; /* Version of the trimmed seq masked for right
                                     primers (not the reverse complement) */

  char *upcased_seq;      /* Upper case version of sequence
                             (_not_ trimmed). */

  char *upcased_seq_revcomp;  /* Upper case version of sequence, 
                                 other strand (_not_ trimmed). */

  /* Given primers and internal oligo, from 5' to 3' and without overhang; so
     right_input is the reverse complement of the template. */
  char *left_input;       /* A left primer to check or design around. */

  char *right_input;      /* A right primer to check or design around. */

  char *intl_input;       /* An internal oligo to check or design around. */
  
  /* Forced positions, PR_NULL_FORCE_POSITION if not given. start is the 5'
     end and end the 3' end, so for the right primer start is the larger
     number. */
  int force_left_start;   /* The forced 5' start left primer. */
  int force_left_end;     /* The forced 3' end left primer. */
  int force_right_start;  /* The forced 5' start right primer. */
  int force_right_end;    /* The forced 3' end right primer. */
  char *overhang_left;    /* sequence added to the 5' end of the left primer */
  char *overhang_right;   /* sequence added to the 5' end of the right primer */
  char *overhang_right_revcomp;  /* the reverse complement of *overhang_right
                                    matching the sequence */
  int used_by_choose_primers; /* Set by choose_primers(), which changes
                                 the positions in this struct; a
                                 seq_args can be used for one call
                                 only. */

} seq_args;

/* oligo_list is used to store a list of oligos or primers */
typedef struct oligo_array {

 /* Array of oligo (primer) records. */
 primer_rec *oligos;

 /* Number of initialized elements */
 int num_oligos;

 /* Storage lengths of oligos */
 int storage_size;

 /* Type of oligos in the array */
 enum oligo_type oligo_type;

 /* Primers statistics. */
 struct oligo_stats oligo_stats;

} oligo_array;

/*
 * The return value for primer3.
 * After use, free memory with destroy_p3retval().
 */
typedef struct p3retval {
        
  /* The oligos that passed the checks. With output_type primer_list they are
     the result: the first num_return of each list, sorted by penalty (for
     pick_sequencing_primers in the order of the positions). With primer_pairs
     the result is best_pairs, which points to them, so do not sort or change
     the lists. Oligos that are in no pair can then have values that were not
     calculated (ALIGN_SCORE_UNDEF) or a problem that was found late
     (p3_ol_has_any_problem()). */
  oligo_array left_list, intl_list, right_list;

  /* The pairs, best first. With several product size ranges the pairs of an
     earlier range come first, also with a higher penalty. */
  pair_array_t best_pairs;

  /* Which of the two above is the result */
  p3_output_type output_type;

  /* Messages, separated by "; ". data is NULL if there are none. */
  pr_append_str glob_err;         /* Illegal settings or a program error */
  pr_append_str per_sequence_err; /* Errors that concern only this record */
  pr_append_str warnings;         /* The result is valid nevertheless */

  /* First base of the nearest stop codon in the reading frame of
     start_codon_pos, to the right of it (stop_codon_pos) and to the left
     (upstream_stop_codon_pos). Unlike all other positions they are 0-based
     indexes in the whole sequence. -1 if there is none or no start codon is
     given. */
  int stop_codon_pos;
  int upstream_stop_codon_pos;

  int program_error;  /* 1 if glob_err holds a program error, see
                         p3_get_rv_error_code() */

  int tag_error;      /* 1 if nothing was calculated because of an error in
                         the tags, see p3_run_record() in read_boulder.h */

  /* Not a result: the oligo that is being checked and, for
     pick_sequencing_primers, the best one so far. They are not local
     variables, so that destroy_p3retval() frees their scores against the
     library if an error ends the search. */
  primer_rec checked_oligo;
  primer_rec best_checked_oligo;

} p3retval;

/* An empty result, to report an error without choose_primers(). Returns
   NULL if memory runs out. */
p3retval *create_p3retval(void);

/* Free a result: destroy_p3retval() everything, and before it, if you like,
   destroy_secondary_structures() only the structure texts. */
void destroy_secondary_structures(const p3_global_settings *pa, p3retval *retval);
void destroy_p3retval(p3retval *);

/* Frees the alignment arguments that choose_primers() keeps for its next
   call. Call it once at the end of the program, with P3_THREADS at the end of
   each thread. */
void destroy_dpal_thal_arg_holder();
       
/* get elements of p3retval */
const pair_array_t *p3_get_rv_best_pairs(const p3retval *r);
const oligo_array *p3_get_rv_left_list(const p3retval *r);
const oligo_array *p3_get_rv_intl_list(const p3retval *r);
const oligo_array *p3_get_rv_right_list(const p3retval *r);

/* Whether choose_primers() succeeded, as one of the codes in
   p3_exit_codes.h:
     P3_EXIT_OK (0)
     P3_EXIT_OUT_OF_MEMORY (2)   r is NULL
     P3_EXIT_INPUT_ERROR (4)     the message is in glob_err or
                                 per_sequence_err
     P3_EXIT_PROGRAM_ERROR (6)   a bug in Primer3; the message is in
                                 glob_err */
int p3_get_rv_error_code(const p3retval *r);

/* Return the warnings from reading the mispriming libraries in pa and from
   choose_primers(), separated by "; ". The caller frees the text. NULL if
   there are none (errno is 0) or if memory runs out (errno is ENOMEM). The
   warnings of the libraries are left out if retval->tag_error is set. */
char *p3_get_rv_and_gs_warnings(const p3retval *retval, 
                                      const p3_global_settings *pa);

/* Return the errors that do not concern only this record: illegal settings in
   pa or a bug in Primer3, see p3_get_rv_error_code(). NULL if there are none.
   destroy_p3retval() frees the text. */
const char *p3_get_rv_global_errors(const p3retval *r);

/* Return the errors that concern only this record: illegal values in sa, an
   alignment that thal() could not calculate or list files that
   p3_run_record() could not write. NULL if there are none. destroy_p3retval()
   frees the text. */
const char *p3_get_rv_per_sequence_errors(const p3retval *r);

/* Return the warnings of choose_primers(), without those of the libraries.
   NULL if there are none. destroy_p3retval() frees the text. */
const char *p3_get_rv_warnings(const p3retval *r);

p3_output_type p3_get_rv_output_type(const p3retval *r);
int            p3_get_rv_stop_codon_pos(p3retval *r);

/* We still need accessors (getters) for the elements of
   primer_rec */

/* Functions for seq_args -- create, destroy, set, set slots */
seq_args *create_seq_arg();
void destroy_seq_args(seq_args *);

/* The functions for sequence, sequence_name and the three inputs copy the
   string and free the old one. It must not be NULL. They return 0 on success
   and 1 if memory runs out. */
int p3_set_sa_sequence(seq_args *sargs, const char *sequence);
/* The same as p3_sa_add_to_quality_array(), without reporting a lack of
   memory */
void p3_set_sa_primer_sequence_quality(seq_args *sargs, int quality);
int p3_set_sa_sequence_name(seq_args *sargs, const char* sequence_name);
int p3_set_sa_left_input(seq_args *sargs, const char *left_input);
int p3_set_sa_right_input(seq_args *sargs, const char *right_input);
int p3_set_sa_intl_input(seq_args *sargs, const char *internal_input);
void p3_set_sa_empty_quality(seq_args *sargs);
/* Append the quality of the next base of the template. Returns 0 on success
   and 1 if memory runs out. */
int p3_sa_add_to_quality_array(seq_args *sa, int base_quality);
int p3_get_sa_num_quality_vals(seq_args *sargs);

/* Add the junction between the base at the given position, which counts from
   the first base index, and the next one: to the list for primer pairs or to
   the one for internal oligos. Return 0 on success and 1 if the list is
   full. */
int p3_sa_add_to_overlap_junctions_array(seq_args *, int);
int p3_sa_add_to_intl_overlap_junctions_array(seq_args *, int);

/* Add a target, a region excluded for primers or one excluded for internal
   oligos, given as start (counted from the first base index) and length.
   Return 0 on success and 1 if the list is full. */
int p3_add_to_sa_targets(seq_args *, int, int);
int p3_add_to_sa_excluded_regs(seq_args *, int, int);
int p3_add_to_sa_intl_excluded_regs(seq_args *, int, int);

/* Add a pair of regions, given as start and length of the left one and start
   and length of the right one: the left primer must lie in the first and the
   right primer in the second one. -1, -1 means that this primer can lie
   anywhere. Returns 0 on success, 1 if the list is full and 2 if only a
   length is -1. */
int p3_add_to_sa_ok_regs(seq_args *, int, int, int, int);

const interval_array_t2 *p3_get_sa_targets(const seq_args *sargs);
const interval_array_t2 *p3_get_sa_excluded_regs(const seq_args *sargs);
const interval_array_t2 *p3_get_sa_intl_excluded_regs(const seq_args *sargs);
const interval_array_t4 *p3_get_sa_ok_regs(const seq_args *sargs);

const int* p3_get_sa_overlap_junctions(const seq_args *sargs);
const int* p3_get_sa_intl_overlap_junctions(const seq_args *sargs);

/* Append start and length to one of the lists targets, excluded_regs and
   intl_excluded_regs, as p3_add_to_sa_targets() does */
int p3_add_to_interval_array(interval_array_t2 *interval_list, int interval_start, int interval_length);

/* The same for ok_regs, as p3_add_to_sa_ok_regs() does */
int p3_add_to_2_interval_array(interval_array_t4 *ok_regs, int left_reg_start, int left_reg_length, int right_reg_start, int right_reg_length);

/*
  included region
*/
void p3_set_sa_incl_start(seq_args *sargs, int incl_s);
void p3_set_sa_incl_length(seq_args *sargs, int incl_l);

void p3_set_sa_start_codon_pos(seq_args *sargs, int start_codon_pos);

/* SEQUENCE_FIRST_BASE_INDEX; PR_FIRST_BASE_INDEX_NOT_SET unsets it. */
void p3_set_sa_first_base_index(seq_args *sargs, int first_base_index);

/* The index of the first base that applies to the record in sa:
   SEQUENCE_FIRST_BASE_INDEX if it is set, otherwise
   PRIMER_FIRST_BASE_INDEX. Input positions count from it, and output
   positions are printed counting from it. */
int p3_get_first_base_index(const p3_global_settings *pa,
                            const seq_args *sa);


/* ============================================================ */
/* Functions for p3_global_settings -- create, destroy,
   set slots, get slots */
/* ============================================================ */

/* Allocate the global settings and fill in the defaults */
p3_global_settings *p3_create_global_settings();

void p3_destroy_global_settings(p3_global_settings *);

/* Set the smallest or the largest product size of range i. An i outside of
   the arrays is ignored, and num_product_size_ranges does not change; to set
   the list of ranges use p3_empty_gs_product_size_range() and
   p3_add_to_gs_product_size_range(). */
void p3_set_gs_product_min_size (p3_global_settings * p , int val, int i);
void p3_set_gs_product_max_size (p3_global_settings * p , int val, int i);
void p3_set_gs_primer_opt_size(p3_global_settings * p , int val);
void p3_set_gs_primer_min_size(p3_global_settings * p , int val);
void p3_set_gs_primer_max_size(p3_global_settings * p , int val);
void p3_set_gs_primer_max_poly_x(p3_global_settings * p , int val);
void p3_set_gs_primer_opt_tm(p3_global_settings * p , double val);
void p3_set_gs_primer_opt_gc_percent(p3_global_settings * p , double val);
void p3_set_gs_primer_min_tm(p3_global_settings * p , double val);
void p3_set_gs_primer_max_tm(p3_global_settings * p , double val);
void p3_set_gs_primer_opt_bound(p3_global_settings * p , double val);
void p3_set_gs_primer_min_bound(p3_global_settings * p , double val);
void p3_set_gs_primer_max_bound(p3_global_settings * p , double val);
void p3_set_gs_primer_max_diff_tm(p3_global_settings * p , double val);
void p3_set_gs_primer_tm_santalucia(p3_global_settings * p,
                                    tm_method_type val);
void p3_set_gs_primer_salt_corrections(p3_global_settings * p,
                                       salt_correction_type salt_corrections);
void p3_set_gs_primer_annealing_temp(p3_global_settings * p, double val);
void p3_set_gs_primer_min_gc(p3_global_settings * p , double val);
void p3_set_gs_primer_max_gc(p3_global_settings * p , double val);
void p3_set_gs_primer_salt_conc(p3_global_settings * p , double val);
void p3_set_gs_primer_divalent_conc(p3_global_settings * p , double val);
void p3_set_gs_primer_dntp_conc(p3_global_settings * p , double val);
void p3_set_gs_primer_dna_conc(p3_global_settings * p , double val);
void p3_set_gs_primer_dmso_conc(p3_global_settings * p , double val);
void p3_set_gs_primer_dmso_fact(p3_global_settings * p , double val);
void p3_set_gs_primer_formamide_conc(p3_global_settings * p , double val);
void p3_set_gs_primer_num_ns_accepted(p3_global_settings * p , int val);
void p3_set_gs_primer_product_opt_size(p3_global_settings * p , int val);
void p3_set_gs_primer_self_any(p3_global_settings * p , double val);
void p3_set_gs_primer_self_any_th(p3_global_settings * p , double val);
void p3_set_gs_primer_self_end(p3_global_settings * p , double val);
void p3_set_gs_primer_self_end_th(p3_global_settings * p , double val);
void p3_set_gs_primer_hairpin_th(p3_global_settings * p , double val);
void p3_set_gs_primer_file_flag(p3_global_settings * p , int val);
void p3_set_gs_primer_pick_anyway(p3_global_settings * p , int val);
void p3_set_gs_primer_gc_clamp(p3_global_settings * p , int val);
void p3_set_gs_primer_explain_flag(p3_global_settings * p , int val);
void p3_set_gs_primer_liberal_base(p3_global_settings * p , int val);
void p3_set_gs_primer_first_base_index(p3_global_settings * p , int val);
void p3_set_gs_primer_num_return(p3_global_settings * p , int val);
void p3_set_gs_primer_min_quality(p3_global_settings * p , int val);
void p3_set_gs_primer_min_end_quality(p3_global_settings * p , int val);
void p3_set_gs_primer_quality_range_min(p3_global_settings * p , int val);
void p3_set_gs_primer_quality_range_max(p3_global_settings * p , int val);
void p3_set_gs_primer_product_max_tm(p3_global_settings * p , double val);
void p3_set_gs_primer_product_min_tm(p3_global_settings * p , double val);
void p3_set_gs_primer_product_opt_tm(p3_global_settings * p , double val);
/* Set primer_task by its name in PRIMER_TASK; case does not matter. The five
   old names, such as pick_left_only, set generic and also the three pick_...
   flags; all other names leave the flags as they are. After "check_primers"
   set the flags for every record: 1 for each given oligo, 0 for the others
   (p3_end_record() in read_boulder.h does this itself). Returns 0 on success
   and 1 for an unknown name, which changes nothing. */
int p3_set_gs_primer_task(p3_global_settings * p , const char * primer_task);
void p3_set_gs_primer_pick_left_primer(p3_global_settings * p , int pick_left_primer);
void p3_set_gs_primer_pick_right_primer(p3_global_settings * p , int pick_right_primer);
void p3_set_gs_primer_pick_internal_oligo(p3_global_settings * p , int pick_internal_oligo);
void p3_set_gs_primer_internal_oligo_opt_size(p3_global_settings * p , int val);
void p3_set_gs_primer_internal_oligo_max_size(p3_global_settings * p , int val);
void p3_set_gs_primer_internal_oligo_min_size(p3_global_settings * p , int val);
void p3_set_gs_primer_internal_oligo_max_poly_x(p3_global_settings * p , int val);
void p3_set_gs_primer_internal_oligo_opt_tm(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_max_tm(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_min_tm(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_opt_bound(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_max_bound(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_min_bound(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_min_gc(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_opt_gc_percent(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_max_gc(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_salt_conc(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_divalent_conc(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_dntp_conc(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_dna_conc(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_dmso_conc(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_dmso_fact(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_formamide_conc(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_num_ns(p3_global_settings * p , int val);
void p3_set_gs_primer_internal_oligo_min_quality(p3_global_settings * p , int val);
void p3_set_gs_primer_internal_oligo_self_any(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_self_any_th(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_self_end(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_self_end_th(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_hairpin_th(p3_global_settings * p , double val);
/* Limits for the similarity to the mispriming or mishyb library. The limits
   for the template have "template" in their names. */
void p3_set_gs_primer_max_mispriming(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_max_mishyb(p3_global_settings * p , double val);
void p3_set_gs_primer_pair_max_mispriming(p3_global_settings * p , double val);
void p3_set_gs_primer_max_template_mispriming(p3_global_settings * p , double val);
void p3_set_gs_primer_max_template_mispriming_th(p3_global_settings * p , double val);
void p3_set_gs_primer_lib_ambiguity_codes_consensus(p3_global_settings * p , int val);
void p3_set_gs_primer_inside_penalty(p3_global_settings * p , double val);
void p3_set_gs_primer_outside_penalty(p3_global_settings * p , double val);
/* Read the library from the file 'val'; NULL or an empty string removes
   it. If the file cannot be read completely, seq_lib->error_text.data
   holds the message, and choose_primers() returns it in glob_err. If
   memory runs out, choose_primers() returns NULL. */
void p3_set_gs_primer_mispriming_library(p3_global_settings * p , char * val);
void p3_set_gs_primer_internal_oligo_mishyb_library(p3_global_settings * p , char * val);
void p3_set_gs_primer_max_end_stability(p3_global_settings * p , double val);
void p3_set_gs_primer_lowercase_masking(p3_global_settings * p , int val);
void p3_set_gs_primer_thermodynamic_oligo_alignment(p3_global_settings * p , int val);
void p3_set_gs_primer_thermodynamic_template_alignment(p3_global_settings * p , int val);
void p3_set_gs_primer_wt_tm_gt(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_tm_lt(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_bound_gt(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_bound_lt(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_gc_percent_gt(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_gc_percent_lt(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_size_lt(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_size_gt(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_compl_any(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_compl_any_th(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_compl_end(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_compl_end_th(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_hairpin_th(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_num_ns(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_rep_sim(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_seq_qual(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_end_qual(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_pos_penalty(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_end_stability(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_template_mispriming(p3_global_settings * p , double val);
void p3_set_gs_primer_wt_template_mispriming_th(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_tm_gt(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_tm_lt(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_bound_gt(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_bound_lt(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_gc_percent_gt(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_gc_percent_lt(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_size_lt(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_size_gt(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_compl_any(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_compl_end(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_compl_any_th(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_compl_end_th(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_hairpin_th(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_num_ns(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_rep_sim(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_seq_qual(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_end_qual(p3_global_settings * p , double val);
void p3_set_gs_primer_pair_wt_pr_penalty(p3_global_settings * p , double val);
void p3_set_gs_primer_pair_wt_io_penalty(p3_global_settings * p , double val);
void p3_set_gs_primer_pair_wt_diff_tm(p3_global_settings * p , double val);
void p3_set_gs_primer_pair_wt_compl_any(p3_global_settings * p , double val);
void p3_set_gs_primer_pair_wt_compl_any_th(p3_global_settings * p , double val);
void p3_set_gs_primer_pair_wt_compl_end(p3_global_settings * p , double val);
void p3_set_gs_primer_pair_wt_compl_end_th(p3_global_settings * p , double val);
void p3_set_gs_primer_pair_wt_product_tm_lt(p3_global_settings * p , double val);
void p3_set_gs_primer_pair_wt_product_tm_gt(p3_global_settings * p , double val);
void p3_set_gs_primer_pair_wt_product_size_gt(p3_global_settings * p , double val);
void p3_set_gs_primer_pair_wt_product_size_lt(p3_global_settings * p , double val);
void p3_set_gs_primer_pair_wt_rep_sim(p3_global_settings * p , double val);
void p3_set_gs_primer_pair_wt_template_mispriming(p3_global_settings * p , double val);
void p3_set_gs_primer_pair_wt_template_mispriming_th(p3_global_settings * p , double val);
/* The same as the functions p3_set_gs_primer_...() with the same ending */
void p3_set_gs_pick_anyway(p3_global_settings * p , int pick_anyway);
void p3_set_gs_lib_ambiguity_codes_consensus(p3_global_settings * p , int lib_ambiguity_codes_consensus);
void p3_set_gs_quality_range_min(p3_global_settings * p , int quality_range_min);
void p3_set_gs_quality_range_max(p3_global_settings * p , int quality_range_max);

/* Delete all product size ranges, also the default one (100 to 300) */
void p3_empty_gs_product_size_range(p3_global_settings *pa);

/* Append a product size range, given as smallest and largest size. The pair
   search uses it only if the earlier ranges do not give enough pairs. Returns
   0 on success and 1 if the list is full. */
int  p3_add_to_gs_product_size_range(p3_global_settings *, int, int);
args_for_one_oligo_or_primer *p3_get_gs_primer_args(p3_global_settings * p);
args_for_one_oligo_or_primer *p3_get_gs_intl_args(p3_global_settings * p);

/* max_end_gc must be >= 0 and <= 5; 5 is no limit, a smaller value must
   not be below gc_clamp */
void p3_set_gs_max_end_gc(p3_global_settings *p, int max_end_gc);

/* The same as the functions p3_set_gs_primer_...() with the same ending */
void p3_set_gs_max_end_stability(p3_global_settings * p , double max_end_stability);
void p3_set_gs_gc_clamp(p3_global_settings * p , int gc_clamp);
void p3_set_gs_lowercase_masking(p3_global_settings * p , int lowercase_masking);
void p3_set_gs_outside_penalty(p3_global_settings * p , double outside_penalty);
void p3_set_gs_inside_penalty(p3_global_settings * p , double inside_penalty);

void p3_set_gs_pair_max_template_mispriming(p3_global_settings * p ,
                                            double pair_max_template_mispriming);

void p3_set_gs_pair_max_template_mispriming_th(p3_global_settings * p ,
                                            double pair_max_template_mispriming_th);
     
/* The same as p3_set_gs_primer_pair_max_mispriming() */
void p3_set_gs_pair_repeat_compl(p3_global_settings * p, double pair_repeat_compl); 

void p3_set_gs_pair_compl_any(p3_global_settings * p , double  pair_compl_any);
void p3_set_gs_pair_compl_end(p3_global_settings * p , double  pair_compl_end);
void p3_set_gs_pair_compl_any_th(p3_global_settings * p , double  pair_compl_any_th);
void p3_set_gs_pair_compl_end_th(p3_global_settings * p , double  pair_compl_end_th);

void p3_set_gs_min_left_three_prime_distance(p3_global_settings *p, int min_distance);
void p3_set_gs_min_internal_three_prime_distance(p3_global_settings *p, int min_distance);
void p3_set_gs_min_right_three_prime_distance(p3_global_settings *p, int min_distance);
void p3_set_gs_min_5_prime_overlap_of_junction(p3_global_settings *p, int min_5_prime);
void p3_set_gs_min_3_prime_overlap_of_junction(p3_global_settings *p, int min_3_prime);
void p3_set_gs_min_5_internal_overlap_of_junction(p3_global_settings *p, int min_5_prime);
void p3_set_gs_min_3_internal_overlap_of_junction(p3_global_settings *p, int min_3_prime);

/* 
 * Choose individual primers or oligos, or primer pairs, or primer
 * pairs with internal oligos. On ENOMEM return NULL and set errno. 
 * Otherwise return retval (updated).  Errors are returned in
 * retval, also a bug in Primer3 that a check finds ("Program error
 * (...)"), see p3_get_rv_error_code(). The library can be used again
 * after every error.
 *
 * choose_primers() changes sa: positions become 0-based and relative
 * to the included region. A seq_args can therefore be used for one
 * call only; a second call with the same sa returns an error in
 * per_sequence_err. Create a new seq_args for each call.
 *
 * Several threads can call choose_primers() at the same time only if the
 * library is compiled with -DP3_THREADS. Each thread needs its own pa and
 * sa and calls destroy_dpal_thal_arg_holder() before it ends. All threads
 * share the thermodynamic parameters and kmer_lists_path (read_boulder.h):
 * set them before the threads start.
 *
 * Numbers in the files that the library reads (mispriming libraries,
 * thermodynamic parameters, see thal.h) and writes
 * (p3_print_oligo_lists()) have a '.' as decimal point. strtod() and
 * printf() follow LC_NUMERIC, so LC_NUMERIC must be "C" while the
 * library runs. Every C program starts like that; a program that calls
 * setlocale(LC_ALL, ""), as Qt programs do, must then call
 * setlocale(LC_NUMERIC, "C").
 */
p3retval *choose_primers(const p3_global_settings *pa, 
                         seq_args *sa);

/* For testing/debugging: print the values in pa and sa to stdout. */
void p3_print_args(const p3_global_settings *pa, seq_args *sa) ;

/* Print the first oligos of an array (their number comes before the array) as
   a table with three header lines. The two integers before the file are the
   first base index, see p3_get_first_base_index(), and whether to add the
   column for the mispriming library; the last one must be
   thermodynamic_oligo_alignment of the settings. Returns 1 on error,
   otherwise 0. */
int    p3_print_one_oligo_list(const seq_args *, 
                               int, const primer_rec[],
                               const oligo_type, const int, 
                               const int, FILE *,int);

/* Return the sequence of an oligo from 5' to 3', in upper and lower case as
   in the template. The function must fit the type of the oligo, because start
   is the rightmost base of a right primer:
     left primer      pr_left_overhang_sequence(), or pr_oligo_sequence()
                      without the overhang
     right primer     pr_right_overhang_sequence(), or
                      pr_right_sequence() without the overhang
     internal oligo   pr_oligo_sequence(), or pr_revcomp_intl_sequence()
                      if is_revcomp is set
   The result is in static storage, which the next call of the same function
   overwrites. NULL if the oligo does not lie in the sequence. */
char  *pr_oligo_sequence(const seq_args *, const primer_rec *);
char  *pr_left_overhang_sequence(const seq_args *, const primer_rec *);

char  *pr_right_sequence(const seq_args *, const primer_rec *);
char  *pr_revcomp_intl_sequence(const seq_args *sa, const primer_rec *oligo);
char  *pr_right_overhang_sequence(const seq_args *, const primer_rec *);

/* Return NULL on ENOMEM */
pr_append_str *create_pr_append_str();
void          init_pr_append_str(pr_append_str *append_str);

void          pr_set_empty(pr_append_str *);
int           pr_is_empty(const pr_append_str *);

/* Free the text. destroy_pr_append_str() also frees the struct, which must
   come from create_pr_append_str(); destroy_pr_append_str_data() is for a
   variable or a member set up with init_pr_append_str(). */
void          destroy_pr_append_str(pr_append_str *);
void          destroy_pr_append_str_data(pr_append_str *append_str);

/* Append a text; if it is NULL, nothing happens. If the string is not empty,
   pr_append_new_chunk_external() puts "; " before it and
   pr_append_w_sep_external() puts sep. Return 1 on ENOMEM, otherwise 0. Like
   ferror() for a file, the member out_of_memory remembers the error, so it is
   enough to look at it once after several calls. */
int           pr_append_external(pr_append_str *, const char *);

int           pr_append_w_sep_external(pr_append_str *append_str, 
                                       const char *separator_text,
                                       const char *new_text);

int           pr_append_new_chunk_external(pr_append_str *, const char *);

/* Return the text, or NULL if nothing was appended yet */
const char *  pr_append_str_chars(const pr_append_str *append_str);

/* Warning, return pointers to static storage;  overwritten on each call. */
const char *p3_get_pair_array_explain_string(const pair_array_t *);
const char *p3_get_oligo_array_explain_string(const oligo_array *);

const char *libprimer3_release(void);
const char *primer3_copyright(void);

/* Return the larger one of template_mispriming_own and
   template_mispriming_other, or the structure that belongs to it (NULL if it
   was not drawn). The first two functions do the same: whether the value is a
   score or a Tm depends on thermodynamic_template_alignment. */
double oligo_max_template_mispriming(const primer_rec *);
double oligo_max_template_mispriming_thermod(const primer_rec *);
char * oligo_max_template_mispriming_struct(const primer_rec *oligo);

/* Compare two strings without regard to case. Returns 0 if they are equal and
   1 if they differ or one is NULL; unlike strcmp() it gives no order. */
int   strcmp_nocase(const char *, const char *);

/* Has no effect any more, because the library prints no messages with the
   program name. Kept for programs that call it. */
void
p3_set_program_name(const char *program_name);

/*
 * Read one line of any length and return it without its line end. It is in
 * static storage: the next call overwrites it, and a call that returns NULL
 * frees it, so copy what you need. A UTF-8 byte order mark at the start of
 * the line is skipped. Returns NULL at end of file and on error, and sets
 * errno:
 *   0          end of file
 *   ENOMEM     out of memory
 *   EOVERFLOW  the line has INT_MAX - 1 or more characters
 *   EILSEQ     the line contains a NUL byte
 *   other      reading the file failed (EIO if the read set no errno)
 * After an error, the rest of the line is not read.
 */
char* p3_read_line(FILE *input_file);

/* 
   Return 1 iff the argument 'oligo' has any problems -- i.e.
   violations of design constraints.
 */
int        p3_ol_has_any_problem(const primer_rec *oligo);

/*  
    Return a string that details the problems in 'oligo', i.e. the
    constraints that 'oligo' violates.  WARNING: Returns a pointer to
    static storage, which is over-written on next call.
 */
const char *p3_get_ol_problem_string(const primer_rec *oligo);


/* 
   Creates up to three files, the names of which are based on the
   argument 'oligo_list_prefix' with the endings .for, .rev and .int; existing
   files are overwritten.  One file is a table of forward primers, one a table
   of reverse primers, and one a table of internal hybridization oligos,
   depending on what the caller to choose_primers() requested (in the 'pa'
   argument).  Returns 0 on success, 1 on error.  If a file cannot be opened or
   written, a message is appended to error_text; an error without a message is
   out of memory (errno is ENOMEM). Used to implement P3_FILE_FLAG=1. Unless
   choose_primers() returned lists, it needs file_flag set before
   choose_primers(), and is an error without.
 */
int    p3_print_oligo_lists(const p3retval*, 
                            const seq_args *, 
                            const p3_global_settings *, 
                            pr_append_str *error_text,
                            const char* oligo_list_prefix);


/* 
   Translate the values in the oligo_stats struct into a warning string.
   Call this function only if oligo_stats contains the _errors_
   associated with a given primer i.e. that primer was supplied by the
   caller and pick_anyway is set.
   Returns 0 on success and 1 if memory runs out.
*/
int add_must_use_warnings(pr_append_str *warnings,
                          const char* oligo_name,
                          const oligo_stats *oligo_stats);



/* Write the reverse complement of the first sequence to the second one, which
   must have room for as many characters and the end mark. Case is kept, and
   every character that is no IUPAC code becomes N. */
void   p3_reverse_complement(const char *, char *);

#ifdef __cplusplus
    }
#endif

#endif
