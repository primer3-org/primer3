/*
Copyright (c) 1996,1997,1998,1999,2000,2001,2004,2006,2007,2008,2009,
              2010,2011,2012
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

/* ALIGN_SCORE_UNDEF is used only libprimer3 and clients, not in dpal */
#define ALIGN_SCORE_UNDEF            -DBL_MAX
     
/* These next 5 are exposed for format_output.c -- probably should be reviewed. */
#define PR_INFINITE_POSITION_PENALTY -1.0
#define PR_DEFAULT_INSIDE_PENALTY     PR_INFINITE_POSITION_PENALTY
#define PR_DEFAULT_OUTSIDE_PENALTY    0.0
/* PRIMER_PRODUCT_MAX_TM of 100 or more and PRIMER_PRODUCT_MIN_TM of 0 or
   less mean no limit, so the old defaults 1000000.0 and -1000000.0 still
   work. Only a limit makes Primer3 check the product Tm and print it with
   four decimals, PRODUCT_TM_OLIGO_TM_DIFF and T_OPT_A. */
#define PR_DEFAULT_PRODUCT_MAX_TM     100.0
#define PR_DEFAULT_PRODUCT_MIN_TM     0.0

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
   also 0. read_boulder_record() stores an empty
   PRIMER_PRODUCT_OPT_SIZE as PR_OPT_NOT_SET. */
#define PR_OPT_NOT_SET                -1

/*  Exposed in the read_boulder input routine.... */
#define PR_NULL_START_CODON_POS       -1000000
#define PR_DEFAULT_START_CODON_POS    -2000000
#define PR_START_CODON_POS_IS_NULL(SA) ((SA)->start_codon_pos <= PR_NULL_START_CODON_POS)

#define _PR_DEFAULT_POSITION_PENALTIES(PA) \
    (PR_DEFAULT_INSIDE_PENALTY == (PA)->inside_penalty \
     && PR_DEFAULT_OUTSIDE_PENALTY == (PA)->outside_penalty)

#define PR_ALIGN_SCORE_PRECISION 100.0

#define MACRO_STRING(X) #X
#define MACRO_VALUE_AS_STRING(A) MACRO_STRING(A)

/* Enum to define tasks primer3 can do */
typedef enum task { 
  /* The first five tasks are no longer used: p3_set_gs_primer_task()
     sets generic and the matching pick_... flags for their names.
     They stay for programs that use the library. */
  pick_pcr_primers               = 0,
  /*  For backward compatibility, equivalent to
      generic
      plus pick_left_primer =1
      plus pick_right_primer = 1
      plus pick_internal_oligo = 0 */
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

/* Enum explaining if output are pairs */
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
 * Arguments to the primer program as a whole.  Values for these arguments are
 * retained _across_ different input records.  (These are the so-called
 * "Global" arguments in the documentation.)
 */
typedef struct oligo_weights {

  double compl_any;
  double compl_any_th;
  double compl_end;
  double compl_end_th;
  double end_quality;
  double end_stability;
  double gc_content_gt;
  double gc_content_lt;
  double hairpin_th;
  double length_gt;
  double length_lt;
  double num_ns;
  double pos_penalty;
  double repeat_sim;
  double seq_quality;
  double temp_cutoff;
  double temp_gt;
  double temp_lt;
  double bound_gt;
  double bound_lt;
  double template_mispriming;
  double template_mispriming_th;
  double failure_rate;

} oligo_weights;

typedef struct pair_weights {
  double primer_quality;
  double io_quality;
  double diff_tm;
  double compl_any;
  double compl_any_th;
  double compl_end;
  double compl_end_th;
  double temp_cutoff;
  double product_tm_lt;
  double product_tm_gt;
  double product_size_lt;
  double product_size_gt;
  double repeat_sim;
  double template_mispriming;
  double template_mispriming_th;
} pair_weights;

typedef struct sequencing_parameters {
  int lead;
  int spacing;
  int interval;
  int accuracy;
} sequencing_parameters;

#include "p3_exit_codes.h"
#include "p3_seq_lib.h"

typedef struct args_for_one_oligo_or_primer {
  seq_lib       *repeat_lib;
  int            repeat_lib_out_of_memory; /* 1 if the memory was too small to
                                              read repeat_lib */
  oligo_weights weights;
  double opt_tm;
  double min_tm;
  double max_tm;
  double opt_bound;
  double min_bound;
  double max_bound;
  double opt_gc_content;
  double max_gc;
  double min_gc;

  /* Warning: also used for product Tm (TO DO: factor this out) */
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

  int    num_ns_accepted;
  int    opt_size;
  int    min_size;
  int    max_size;
  int    max_poly_x;      /* 
                           * Maximum length of mononucleotide sequence in an
                           * oligo.
                           */

  int    min_5_prime_overlap_of_junction;   /* The number of basepairs
                                               the primer has to
                                               overlap an overlap
                                               junction. */
  int    min_3_prime_overlap_of_junction;

  int    min_end_quality;
  int    min_quality;       /* Minimum quality permitted for oligo sequence.*/

  double max_self_any;  
  double max_self_end;
  double max_self_any_th;
  double max_self_end_th;
  double max_hairpin_th;
  double max_repeat_compl;   /* 
                              * Acceptable complementarity with repeat
                              * sequences.
                              */

  double max_template_mispriming;
  double max_template_mispriming_th;

  char *must_match_five_prime;
  char *must_match_three_prime;
  /* Primers and Oligos must match this 5 prime and 3 prime sequences.
     This allows to select a set of primer pair with an identical 3' end
     to avoid primer dimers. On the 5 prime end bases quenching
     fluorochromes can be avoided.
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

typedef struct p3_global_settings {

  /* ================================================== */
  /* Arguments that control behavior of choose_primers() */

  task   primer_task;

  int    pick_left_primer;
  int    pick_right_primer;
  int    pick_internal_oligo;

  /* For a check_primers record, reading the tags sets the three flags
     above from the oligos of the record. The flags of the user are kept
     here (if saved_pick_valid is 1) and restored for the next record. */
  int    saved_pick_valid;
  int    saved_pick_left;
  int    saved_pick_right;
  int    saved_pick_intl;

  int    rev_comp_internal_oligo_g_c; /* Reverse internal oligos with more Gs
                                         than Cs to reduce quenching */
  int    no_internal_oligo_5_G; /* Do not pick internal oligos with a G on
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
     It turns out that this _not_ what one normally wants,
     since many libraries contain strings of N, which then
     match every oligo (very bad).
  */

  int    quality_range_min;
  int    quality_range_max;

  /* ================================================== */
  /* Arguments for individual oligos and/or primers */
  args_for_one_oligo_or_primer p_args;
  args_for_one_oligo_or_primer o_args;

  tm_method_type tm_santalucia;  
  /* 
     tm_santalucia added by T.Koressaar for updated table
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
  /* The actual annealing temperature of the PCR reaction. */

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
     reject primers overlapping lowercase a base exactly at the 3'
     end.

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

  double inside_penalty;  /* Multiply this value times the number of NT
                           * positions by which the primer overlaps
                           * the (unique) target to the 'position penalty'.
                           * Meaningless if there are multiple targets
                           * or if the primer cannot be part of a pair
                           * that spans the target.
                           */

  /* ================================================== */
  /* Arguments for primer pairs and products. */

  /* Warning: Use p3_empty_gs_product_size_range and
     p3_add_to_gs_product_size_range to set these next
     three slots. */
  int    pr_min[PR_MAX_INTERVAL_ARRAY]; /* Minimum product sizes. */
  int    pr_max[PR_MAX_INTERVAL_ARRAY]; /* Maximum product sizes. */
  int    num_intervals;         /* 
                                 * Number of product size intervals
                                 * (i.e. number of elements in pr_min and
                                 * pr_max)
                                 */

  int    product_opt_size;
  double product_max_tm;
  double product_min_tm;
  double product_opt_tm;
  double pair_max_template_mispriming;
  double pair_max_template_mispriming_th;
  double pair_repeat_compl;
  double pair_compl_any;
  double pair_compl_any_th;
  double pair_compl_end;
  double pair_compl_end_th;
   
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

  thal_parameters thermodynamic_parameters;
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

  double max_diff_tm; 
  /* Maximum allowed difference between the melting temperatures of
     the left and the right primer (PRIMER_PAIR_MAX_DIFF_TM). */

  pair_weights  pr_pair_weights;

  int    min_left_three_prime_distance;
  int    min_internal_three_prime_distance;
  int    min_right_three_prime_distance;
  /* Minimum number of base pairs between the 3' ends of any two left
     or any two right primers when returning num_return primer pairs.
     The objective is get 'truly different' primer pairs.

     Please see the user documentation (primer3_manual.htm) for
     PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE and
     PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE.
  */
  
  int    mask_template;
  int    masking_parameters_changed;
  /* Turn on masking of the trimmed_orig_seq (added by M. Lepamets)*/
      
  masker_parameters mp;
   /*
    a struct containing all masking parameters
   */
  int    kmer_lists_loaded; /* 1 if p3_run_record() loaded the lists in
                               mp.fp. p3_destroy_global_settings() frees
                               them then, but not the lists that a program
                               loaded itself. */
  int dump;  /* dump fields for global settings and seq args if dump == 1 */
} p3_global_settings;

typedef enum oligo_type { OT_LEFT = 0, OT_RIGHT = 1, OT_INTL = 2 }
  oligo_type;

/* This struct captures information about the similarity of
   an oligo (primer) to elements in a mispriming (repeat)
   library (which is read in from a fasta file). */
typedef struct rep_sim {
  char *name;       /* Name of the sequence format with maximum
                     * similarity to the oligo.
                     */

  int min;          /*
                     * The index of the minimum score in slot 'score' (below).
                     * (Used when the objective function involves
                     * minimization of mispriming possibilities.)
                     */

  int max;          /* The index of the maximum score in slot 'score'
                       (below). */

  double *score;   /*
                    * Array of similarity (i.e. false-priming) scores,
                    * one for each entry in the 'repeat_lib' slot
                    * of the primargs struct.  In libprimer3.c,
                    * score is set to NULL to indicate that
                    * the rep_sim structure is uninitialized.
                    */
} rep_sim;

typedef struct oligo_problems {
  unsigned long int prob;
} oligo_problems;
     
typedef struct primer_rec {
        
  rep_sim repeat_sim;
  /* Information on the best repeat library (mispriming library)
   * match for this oligo (primer), plus additional scores.
   */
        
  double temp; /* The oligo melting temperature calculated for the
                * primer. */
        
  double bound; /* The fraction of primers bound at the annealing
                 * temperature. */

  double gc_content;
        
  double position_penalty; 
  /*
   * Penalty for distance from "ideal" position as specified
   * by inside_penalty and outside_penalty.
   */

  double quality;  /* Part of objective function due to this primer. */
        
  double end_stability;
  /* Delta G of disruption of 5 3' bases. */
        
  int    start;    /* Position of the 5'-most base within the primer
                      WITH RESPECT TO THE seq_args FIELD
                      trimmed_seq. For an internal oligo that is printed
                      as its reverse complement (rev_comp) it is the
                      leftmost base as well, which is its 3' end. */
        
  int    seq_quality; /* Minimum quality score of bases included. */   
  int    seq_end_quality;  /* Minimum quality core of the 5 3' bases. */
        
        
  double self_any; /* Self complementarity as local alignment. */
        
  double self_end; /* Self complementarity at 3' end. */
        
  double hairpin_th; /* hairpin, thermodynamical approach and calculated as any */
        
  double template_mispriming;
  /* Max 3' complementarity to any ectopic site in template
     on the strand that the primer binds at its own site. */
  double template_mispriming_r;
  /* Max 3' complementarity to any ectopic site in the
     template on the other strand. */

  char *self_any_struct; /* Secondary structure of self_any */

  char *self_end_struct; /* Secondary structure of self_end */

  char *hairpin_struct; /* Secondary structure of hairpin_th */

  char *template_mispriming_struct; /* Secondary structure of template_mispriming */

  char *template_mispriming_r_struct; /* Secondary structure of template_mispriming_r */

  char   length;   /* Length of the oligo. */
  char   num_ns;   /* Number of Ns in the oligo. */
        
  char   must_use; /* Non-0 if the oligo must be used even if it is illegal. */
  char   overlaps; /* Non-0 if the oligo overlaps some oligo used in one of the best pairs. */
  int    rev_comp; /* Non-0 if the oligo is reverse complemented to the sequence. */
        
  oligo_problems problems;
  char   overlaps_overlap_position;

  char template_mispriming_ok; /* Non-0 if the oligo was checked for this already and it is ok. */
  
  double failure_rate; /* Primer failure rate due to non-specific priming */
        
} primer_rec;

/* Return 1 if the oligo was checked to the end. It can still violate
   constraints (PRIMER_PICK_ANYWAY), see p3_ol_has_any_problem(). */
int p3_ol_is_ok(const primer_rec *);

/* 
 * The structure for a pair of primers and for a pair of
 * primers plus an internal oligo.
 */
typedef struct primer_pair {
  double pair_quality;  /* Penalty value of the primer pair */

  double diff_tm;       /* Absolute value of the difference between melting
                         * temperatures for left and right primers. 
                         */
   
  double product_tm;    /* Estimated melting temperature of the product. */

  double product_tm_oligo_tm_diff;
                        /* Difference in Tm between the primer with lowest Tm
                           the product Tm. */

  double t_opt_a;

  double compl_any;     /* 
                         * Local complementarity score between left and right
                         * primers.
                         */

  double compl_end;     /* 
                         * 3'-anchored global complementarity score between
                         * left and right primers.
                         */
  
  double template_mispriming;
                        /* Maximum total mispriming score of both primers
                           to ectopic sites in the template, with the two
                           primers on opposite strands, so that they could
                           amplify a product. */

  char *compl_any_struct; /* Secondary structure of compl_any */

  char *compl_end_struct; /* Secondary structure of compl_end */

  double repeat_sim;    /* Maximum total similarity of both primers to the
                         * sequence from given file in fasta format.
                         */
  primer_rec *left;     /* Left primer. */
  primer_rec *right;    /* Right primer. */
  primer_rec *intl;     /* Internal oligo. */

  char   must_use;

  int    product_size;  /* Product size. */
  int    target;        /* 
                         * 1 if there is a target between the right and left
                         * primers, -1 if there is none but there should be
                         * (forced pair), 0 if there are no targets.
                         */
  char   *rep_name;
} primer_pair;

typedef int interval_array_t[PR_MAX_INTERVAL_ARRAY][2];

typedef struct interval_array_t2 {
  int pairs[PR_MAX_INTERVAL_ARRAY][2];
  int count;
} interval_array_t2;

typedef struct interval_array_t4 {
  int left_pairs[PR_MAX_INTERVAL_ARRAY][2];
  int right_pairs[PR_MAX_INTERVAL_ARRAY][2];
  int any_left;  /* set to 1 if the empty pair ",," is given for any
                    left interval */
  int any_right; /* set to 1 if the empty pair ",," is given for any
                    right interval */
  int any_pair;  /* set to 1 if both intervals are given as empty */
  int count;     /* total number of pairs */
} interval_array_t4;

int interval_array_t2_count(const interval_array_t2 *array);

/* Returns NULL if there is no pair i */
const int *
interval_array_t2_get_pair(const interval_array_t2 *array, int i);

typedef struct oligo_stats {
  int sequencing_location; /* Number of locations for sequencing primers    */
  int considered;          /* Total number of tested oligos of given type   */
  int ns;                  /* Number of oligos rejected because of Ns       */
  int target;              /* Overlapping targets.                          */
  int excluded;            /* Overlapping excluded regions.                 */
  int gc;                  /* Unacceptable GC content.                      */
  int gc_clamp;            /* Don't have required number of GCs at 3' end.  */
  int gc_end_high;         /* Too many G+Cs at the 3' end.                  */
  int temp_min;            /* Melting temperature below t_min.              */
  int temp_max;            /* Melting temperature more than t_max.          */
  int bound_min;           /* Fraction bound below min.                     */
  int bound_max;           /* Fraction bound above max.                     */
  int size_min;            /* Primer shorter than minimal size.             */
  int size_max;            /* Primer longer than maximal size.              */
  int compl_any;           /* Self-complementarity too high.                */
  int compl_end;           /* Self-complementarity at 3' end too high.      */
  int hairpin_th;          /* Hairpin structure too stable in
                              thermodynamical approach                      */
  int repeat_score;        /* Complementarity with repeat sequence too high.*/
  int poly_x;              /* Long mononucleotide sequence inside.          */
  int seq_quality;         /* Low quality of bases included.                */
  int stability;           /* Stability of 5 3' bases too high.             */
  int no_orf;              /* Would not amplify any of the specified ORF
                             (valid for left primers only).                 */
  int template_mispriming; /* Template mispriming score too high.           */
  int ok;                  /* Number of acceptable oligos.                  */
  int gmasked;             /* Added by T. Koressaar, number of gmasked
                              oligos */
  int must_match_fail;     /* Added by A. Untergasser, number of oligos 
                              failing must match */
  int not_in_any_left_ok_region; /* Oligo not included in any of the
                                    left regions given in
                                    SEQUENCE_PRIMER_PAIR_OK_REGION_LIST. */
  int not_in_any_right_ok_region;/* Oligo not included in any of the
                                    right regions given in
                                    SEQUENCE_PRIMER_PAIR_OK_REGION_LIST. */
  int does_not_overlap_a_required_point; /* Oligo does not overlap one of
                                            the "required sites". */

} oligo_stats;

/* Not int: with large templates there can be billions of pairs */
typedef struct pair_stats {
  long long considered;    /* Total number of pairs or triples tested.      */
  long long product;       /* Pairs providing incorrect product size.       */
  long long target;        /* Pairs without any target between primers.     */
  long long temp_diff;     /* Melting temperature difference too high.      */
  long long compl_any;     /* Pairwise complementarity larger than allowed. */
  long long compl_end;     /* The same for 3' end complementarity.          */
  long long internal;      /* Internal oligo was not found.                 */
  long long repeat_sim;    /* Complementarity with repeat sequence too high.*/
  long long high_tm;       /* Product Tm too high.                          */
  long long low_tm;        /* Product Tm too low.                           */

  /* Sum of template mispriming scores too high.                            */
  long long template_mispriming;

  /* Neither oligo in the pairs overlaps one of the "required sites".       */
  long long does_not_overlap_a_required_point;

  /* One of the oligos in the pair overlaps an oligo in a better_pair:       */
  long long overlaps_oligo_in_better_pair;

  /* The left and right oligos are not in any of the pair of regions given in
     SEQUENCE_PRIMER_PAIR_OK_REGION_LIST. */
  long long not_in_any_ok_region;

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
  pair_stats  expl;
} pair_array_t;

/*
 * Arguments relating to a single particular source sequence (for which
 * we will pick primer(s), etc.
 */
typedef struct seq_args {

                          /* The net next 3 slots are presented as
                           * indexes within the sequence slot, but
                           * they are recalculated to be indexes
                           * within trimmed_seq (i.e. within the
                           * "included region").
                           */

  interval_array_t2 tar2; /* The targets.  tar2->pairs[i][0] is the start
                           * of the ith target, tar2->pairs[i][1] its length.  */

  interval_array_t2 excl2;/* The number of excluded regions. */

  interval_array_t2 excl_internal2; 
                          /* Number of excluded regions for internal
                             oligo; similar to excl2.*/

  interval_array_t4 ok_regions;

  interval_array_t4 ok_regions_given;
                          /* ok_regions before choose_primers() narrows
                             them, for the report of --format_output */

  int primer_overlap_junctions[PR_MAX_INTERVAL_ARRAY]; 
  /* List of overlap junction positions. */

  int primer_overlap_junctions_count;

  int intl_overlap_junctions[PR_MAX_INTERVAL_ARRAY];
  /* List of overlap junction positions. */

  int intl_overlap_junctions_count;

  int incl_s;             /*
                           * The start of the included region, given with
                           * the first base index like all positions here;
                           * 0-based after choose_primers().
                           */
  int incl_l;             /* 
                           * The length of the included region, which is
                           * also the length of the trimmed_seq field.
                           * -1 means that no included region is given.
                           */
  int  start_codon_pos;   /* Index of first base of the start codon. */
  char start_codon_seq[4];  /* Sequence of the start codon, usually ATG\0 */

  int  first_base_index;  /* SEQUENCE_FIRST_BASE_INDEX: the index of the
                           * first base of this record's sequence, or
                           * PR_FIRST_BASE_INDEX_NOT_SET; then
                           * PRIMER_FIRST_BASE_INDEX applies. If set,
                           * PRIMER_FIRST_BASE_INDEX must be 0 or 1. Not changed
                           * by choose_primers(). Use
                           * p3_get_first_base_index() to get the index
                           * that applies. */

  int  *quality;             /* Vector of quality scores. */
  int  n_quality;            /* Number of valid elements in 'quality' */
  int  quality_storage_size; /* Amount of storage quality points to. */

  char *sequence;         /* The template sequence itself as input, 
                             not trimmed, not up-cased. */
  char *sequence_name;    /* An identifier for the sequence. */
  char *trimmed_seq;      /* The included region only, _UPCASED_. */

  /* Element add by T. Koressaar support lowercase masking: */
  char *trimmed_orig_seq; /* Trimmed version of the original,
                             mixed-case sequence. */
  
  /* Added by M. Lepamets */
  char *trimmed_masked_seq; /* Masked version of the trimmed seq */
  char *trimmed_masked_seq_r; /* Masked version of the other strand
                                of the trimmed seq */                           

  char *upcased_seq;      /* Upper case version of sequence
                             (_not_ trimmed). */

  char *upcased_seq_r;    /* Upper case version of sequence, 
                             other strand (_not_ trimmed). */

  char *left_input;       /* A left primer to check or design around. */

  char *right_input;      /* A right primer to check or design around. */

  char *internal_input;   /* An internal oligo to check or design around. */
  
  /* Forced positions, given with the first base index; after
     choose_primers() 0-based in the included region. */
  int force_left_start;   /* The forced 5' start left primer. */
  int force_left_end;     /* The forced 3' end left primer. */
  int force_right_start;  /* The forced 5' start right primer. */
  int force_right_end;    /* The forced 3' end right primer. */
  char *overhang_left;    /* sequence added to the 5' end of the left primer */
  char *overhang_right;   /* sequence added to the 5' end of the right primer */
  char *overhang_right_rv;  /* the reverse complement of *overhang_right
                               matching the sequence */
  int used_by_choose_primers; /* Set by choose_primers(), which changes
                                 the positions in this struct; a
                                 seq_args can be used for one call
                                 only. */

} seq_args;

/* oligo_array is used to store a list of oligos or primers */
typedef struct oligo_array {

 /* Array of oligo (primer) records. */
 primer_rec *oligo;

 /* Number of initialized elements */
 int num_elem;

 /* Storage lengths of oligo */
 int storage_size;

 /* Type of oligos in the array */
 oligo_type type;

 /* Primers statistics. */
 oligo_stats expl;

} oligo_array;

/*
 * The return value for primer3.
 * After use, free memory with destroy_p3retval().
 */
typedef struct p3retval {
        
  /* Arrays of oligo (primer) records. */
  oligo_array fwd, intl, rev;
        
  /* Array of best primer pairs */
  pair_array_t best_pairs;

  /* Enum to store type of output */
  p3_output_type output_type;

  /* Place for error messages */
  pr_append_str glob_err;
  pr_append_str per_sequence_err;
  pr_append_str warnings;

  /* 
   * An optional _output_, meaningful if a
   * start_codon_pos is "not null".  The position of
   * the initial base of the leftmost stop codon that
   * is to the right of sa->start_codon_pos.
   */
  int stop_codon_pos;

  int upstream_stop_codon;  /* TO DO needs docs */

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

/* Deallocate a primer3 state. destroy_p3retval() frees everything,
   destroy_secondary_structures() only the structure texts. */
void destroy_secondary_structures(const p3_global_settings *pa, p3retval *retval);
void destroy_p3retval(p3retval *);

void destroy_dpal_thal_arg_holder();
       
/* get elements of p3retval */
const pair_array_t *p3_get_rv_best_pairs(const p3retval *r);
const oligo_array *p3_get_rv_fwd(const p3retval *r);
const oligo_array *p3_get_rv_intl(const p3retval *r);
const oligo_array *p3_get_rv_rev(const p3retval *r);

/* Whether choose_primers() succeeded, as one of the codes in
   p3_exit_codes.h:
     P3_EXIT_OK (0)
     P3_EXIT_OUT_OF_MEMORY (2)   r is NULL
     P3_EXIT_INPUT_ERROR (4)     the message is in glob_err or
                                 per_sequence_err
     P3_EXIT_PROGRAM_ERROR (6)   a bug in Primer3; the message is in
                                 glob_err */
int p3_get_rv_error_code(const p3retval *r);

/* TO DO -- needs more documentation
   It is the responsibility of caller to free the return value.
   Returns NULL if there are no warnings (errno is 0) or if memory runs
   out (errno is ENOMEM). The warnings of the libraries in pa are left
   out if retval->tag_error is set. */
char *p3_get_rv_and_gs_warnings(const p3retval *retval, 
                                      const p3_global_settings *pa);

/* Return a char * describing global errors (usually/always?)  errors
   caused by problems detected in the p3_global_settings * argument to
   choose primers. Returned storage is free'ed on calling
   destroy_p3retval(r).  Returns NULL if no error. */
const char *p3_get_rv_global_errors(const p3retval *r);

/* Return a char * describing per-sequence errors (usually/always?)
   errors caused by problems detected in the seq_args * argument to
   choose primers. Returned storage is free'ed on calling
   destroy_p3retval(r). Returns NULL if no error. */
const char *p3_get_rv_per_sequence_errors(const p3retval *r);

/* Return a char * describing warnings generated in
   choose_primers. Returned storage is free'ed on calling
   destroy_p3retval(r). Returns NULL if no warnings. */
const char *p3_get_rv_warnings(const p3retval *r);

p3_output_type p3_get_rv_output_type(const p3retval *r);
int            p3_get_rv_stop_codon_pos(p3retval *r);

/* We still need accessors (getters) for the elements of
   primer_rec */

/* Functions for seq_args -- create, destroy, set, set slots */
seq_args *create_seq_arg();
void destroy_seq_args(seq_args *);
int p3_set_sa_sequence(seq_args *sargs, const char *sequence);
void p3_set_sa_primer_sequence_quality(seq_args *sargs, int quality);
int p3_set_sa_sequence_name(seq_args *sargs, const char* sequence_name);
int p3_set_sa_left_input(seq_args *sargs, const char *left_input);
int p3_set_sa_right_input(seq_args *sargs, const char *right_input);
int p3_set_sa_internal_input(seq_args *sargs, const char *internal_input);
void p3_set_sa_empty_quality(seq_args *sargs);
/* Returns 0 on success and 1 if memory runs out. */
int p3_sa_add_to_quality_array(seq_args *sargs, int quality);
int p3_get_sa_n_quality(seq_args *sargs);
int p3_sa_add_to_overlap_junctions_array(seq_args *, int);
int p3_sa_add_to_intl_overlap_junctions_array(seq_args *, int);

/* The following three functions return 0 on success,
   1 on error (no space for additional intervals). */
int p3_add_to_sa_tar2(seq_args *, int, int);
int p3_add_to_sa_excl2(seq_args *, int, int);
int p3_add_to_sa_excl_internal2(seq_args *, int, int);

int p3_add_to_sa_ok_regions(seq_args *, int, int, int, int);

const interval_array_t2 *p3_get_sa_tar2(const seq_args *sargs);
const interval_array_t2 *p3_get_sa_excl2(const seq_args *sargs);
const interval_array_t2 *p3_get_sa_excl_internal2(const seq_args *sargs);
const interval_array_t4 *p3_get_sa_ok_regions(const seq_args *sargs);

const int* p3_get_sa_overlap_junctions(const seq_args *sargs);
const int* p3_get_sa_intl_overlap_junctions(const seq_args *sargs);

/*
  use p3_add_to_interval_array(interval_array_t2 *interval_arr, int i1, int i2);
  to do the sets for tar2, excl2, and excl_internal2
*/
int p3_add_to_interval_array(interval_array_t2 *interval_arr, int i1, int i2);

/*
  use p3_add_to_2_interval_array
  to do the sets for ok_regions
*/
int p3_add_to_2_interval_array(interval_array_t4 *interval_arr, int i1, int i2, int i3, int i4);

/*
  included region
*/
void p3_set_sa_incl_s(seq_args *sargs, int incl_s);
void p3_set_sa_incl_l(seq_args *sargs, int incl_l);

void p3_set_sa_start_codon_pos(seq_args *sargs, int start_codon_pos);

/* SEQUENCE_FIRST_BASE_INDEX; PR_FIRST_BASE_INDEX_NOT_SET unsets it. */
void p3_set_sa_first_base_index(seq_args *sargs, int first_base_index);

/* The index of the first base that applies to the record in sargs:
   SEQUENCE_FIRST_BASE_INDEX if it is set, otherwise
   PRIMER_FIRST_BASE_INDEX. Input positions count from it, and output
   positions are printed counting from it. */
int p3_get_first_base_index(const p3_global_settings *pa,
                            const seq_args *sargs);


/* ============================================================ */
/* Functions for p3_global_settings -- create, destroy,
   set slots, get slots */
/* ============================================================ */

/* Allocate the global settings and fill in the defaults */
p3_global_settings *p3_create_global_settings();

void p3_destroy_global_settings(p3_global_settings *);

void p3_set_gs_prmin (p3_global_settings * p , int val, int i);
void p3_set_gs_prmax (p3_global_settings * p , int val, int i);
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
/* Returns 0 on success, 1 if primer_task is not a known task name
   (the settings stay unchanged). With "check_primers", also set the three
   flags below for every record: 1 for each given oligo, 0 for the others.
   p3_end_record() (read_boulder.h) does this itself. */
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
void p3_set_gs_primer_max_mispriming(p3_global_settings * p , double val);
void p3_set_gs_primer_internal_oligo_max_mishyb(p3_global_settings * p , double val);
void p3_set_gs_primer_pair_max_mispriming(p3_global_settings * p , double val);
void p3_set_gs_primer_max_template_mispriming(p3_global_settings * p , double val);
void p3_set_gs_primer_max_template_mispriming_th(p3_global_settings * p , double val);
void p3_set_gs_primer_lib_ambiguity_codes_consensus(p3_global_settings * p , int val);
void p3_set_gs_primer_inside_penalty(p3_global_settings * p , double val);
void p3_set_gs_primer_outside_penalty(p3_global_settings * p , double val);
/* Read the library from the file 'val'; NULL or an empty string removes
   it. If the file cannot be read completely, repeat_lib->error.data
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
void p3_set_gs_primer_io_wt_wt_compl_any(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_compl_end(p3_global_settings * p , double val);
void p3_set_gs_primer_io_wt_wt_compl_any_th(p3_global_settings * p , double val);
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
void p3_set_gs_pick_anyway(p3_global_settings * p , int pick_anyway);
void p3_set_gs_lib_ambiguity_codes_consensus(p3_global_settings * p , int lib_ambiguity_codes_consensus);
void p3_set_gs_quality_range_min(p3_global_settings * p , int quality_range_min);
void p3_set_gs_quality_range_max(p3_global_settings * p , int quality_range_max);

void p3_empty_gs_product_size_range(p3_global_settings *pgs);
/* Return 1 on error (product size range is full);
   otherwise return 0. */

int  p3_add_to_gs_product_size_range(p3_global_settings *, int, int);
args_for_one_oligo_or_primer *p3_get_gs_p_args(p3_global_settings * p);
args_for_one_oligo_or_primer *p3_get_gs_o_args(p3_global_settings * p);

/* max_end_gc must be >= 0 and <= 5; 5 is no limit, a smaller value must
   not be below gc_clamp */
void p3_set_gs_max_end_gc(p3_global_settings *p, int max_end_gc);

void p3_set_gs_max_end_stability(p3_global_settings * p , double max_end_stability);
void p3_set_gs_gc_clamp(p3_global_settings * p , int gc_clamp);
void p3_set_gs_lowercase_masking(p3_global_settings * p , int lowercase_masking);
void p3_set_gs_outside_penalty(p3_global_settings * p , double outside_penalty);
void p3_set_gs_inside_penalty(p3_global_settings * p , double inside_penalty);

void p3_set_gs_pair_max_template_mispriming(p3_global_settings * p ,
                                            double pair_max_template_mispriming);

void p3_set_gs_pair_max_template_mispriming_th(p3_global_settings * p ,
                                            double pair_max_template_mispriming_th);
     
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

/* Print out the content of one primer array */
/* Return 1 on error, otherwise 0. */
int    p3_print_one_oligo_list(const seq_args *, 
                               int, const primer_rec[],
                               const oligo_type, const int, 
                               const int, FILE *,int);

/* These functions return a pointer to static storage, which the next call
   overwrites, or NULL if the oligo does not lie in the sequence */
char  *pr_oligo_sequence(const seq_args *, const primer_rec *);
char  *pr_oligo_overhang_sequence(const seq_args *, const primer_rec *);

char  *pr_oligo_rev_c_sequence(const seq_args *, const primer_rec *);
char  *pr_internal_rev_c_sequence(const seq_args *sa, const primer_rec *o);
char  *pr_oligo_rev_c_overhang_sequence(const seq_args *, const primer_rec *);

/* Return NULL on ENOMEM */
pr_append_str *create_pr_append_str();
void          init_pr_append_str(pr_append_str *s);

void          pr_set_empty(pr_append_str *);
int           pr_is_empty(const pr_append_str *);
void          destroy_pr_append_str(pr_append_str *);
void          destroy_pr_append_str_data(pr_append_str *str);

/* Return 1 on ENOMEM, otherwise 0. Like ferror() for a file, the member
   out_of_memory remembers the error, so it is enough to look at it once
   after several calls. */
int           pr_append_external(pr_append_str *, const char *);

int           pr_append_w_sep_external(pr_append_str *x, 
                                       const char *sep,
                                       const char *s);

int           pr_append_new_chunk_external(pr_append_str *, const char *);

const char *  pr_append_str_chars(const pr_append_str *x);

/* Warning, return pointers to static storage;  overwritten on each call. */
const char *p3_get_pair_array_explain_string(const pair_array_t *);
const char *p3_get_oligo_array_explain_string(const oligo_array *);

const char *libprimer3_release(void);
const char *primer3_copyright(void);

/* An accessor function for a primer_rec *. */
double oligo_max_template_mispriming(const primer_rec *);
double oligo_max_template_mispriming_thermod(const primer_rec *);
char * oligo_max_template_mispriming_struct(const primer_rec *h);

int   strcmp_nocase(const char *, const char *);

/* Has no effect any more, because the library prints no messages with the
   program name. Kept for programs that call it. */
void
p3_set_program_name(const char *name);

/* 
 * Utility function for C clients -- will not overflow
 * buffer.  Warning: points to static storage that is over-written
 * on the next call. A UTF-8 byte order mark at the start of the line is
 * skipped.
 * Returns NULL at end of file and on error, and sets errno:
 *   0          end of file
 *   ENOMEM     out of memory
 *   EOVERFLOW  the line has INT_MAX - 1 or more characters
 *   EILSEQ     the line contains a NUL byte
 *   other      reading the file failed (EIO if the read set no errno)
 * After an error, the rest of the line is not read.
 */
char* p3_read_line(FILE *file);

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
   argument 'file_name'.  One file is a table of forward primers, one a table
   of reverse primers, and one a table of internal hybridization
   oligos, depending on what the caller to choose_primers() requested
   (in the 'pa' argument).  Returns 0 on success, 1 on error.  If a
   file cannot be opened or written, a message is appended to err; an
   error without a message is out of memory (errno is ENOMEM). Used to
   implement P3_FILE_FLAG=1. Unless choose_primers() returned lists, it
   needs file_flag set before choose_primers(), and is an error without.
 */
int    p3_print_oligo_lists(const p3retval*, 
                            const seq_args *, 
                            const p3_global_settings *, 
                            pr_append_str *err,
                            const char* file_name);


/* 
   Translate the values in the stats struct into an warning string.
   Call this function only if the 'stat's contains the _errors_
   associated with a given primer i.e. that primer was supplied by the
   caller and pick_anyway is set.
   Returns 0 on success and 1 if memory runs out.
*/
int add_must_use_warnings(pr_append_str *warning,
                          const char* text,
                          const oligo_stats *stats);



/* 
   Reverse and complement the sequence seq and put the result in s.
   WARNING: It is up the caller to ensure that s points to enough
   space.
*/ 
void   p3_reverse_complement(const char *, char *);

#ifdef __cplusplus
    }
#endif

#endif
