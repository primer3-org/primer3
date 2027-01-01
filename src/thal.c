/*
 Copyright (c) 1996-2027
 Whitehead Institute for Biomedical Research, Steve Rozen
 (http://purl.com/STEVEROZEN/), Andreas Untergasser and Helen Skaletsky
 All rights reserved.

       This file is part of the primer3 software suite.

       This software suite is free software;
       you can redistribute it and/or modify it under the terms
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
 DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY
 OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
 OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */

/* Thermodynamic alignment: thal() finds the most stable dimer of two oligos
   or the best hairpin ("monomer") of one oligo by dynamic programming over
   nearest-neighbor energies and calculates its melting temperature.

   In all functions
   - base_codes1, base_codes2 and dpt count the bases from 1;
   - sequence 2 of a dimer is reversed (3' to 5'), so that paired bases face
     each other;
   - S is in cal/(mol K), H in cal/mol; SH returns S in [0] and H in [1];
   - S = -1 with H = _INFINITY means "not possible" and loses every
     comparison: dG is then +infinity and H / S -infinity. */

#include <limits.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <setjmp.h>
#include <ctype.h>
#include <math.h>

#include "thal.h"
#include "thal_internal.h"
/* The thermodynamic parameter tables live in thal_params.c (the sole TU
   that includes thal_default_params.h).  We see them via the extern
   declarations in thal_internal.h. */

#define MACRO_STRING(X) #X
#define LONG_SEQ_ERR_STR(MAX_LEN) \
  "Target sequence length > maximum allowed (" MACRO_STRING(MAX_LEN) ") in thermodynamic alignment"
#define MACRO_VAL_AS_STRING(X) MACRO_STRING(X)

/* file-private constants */
static const int min_hrpn_loop = 3;
static const double R = 1.987; /* cal/Kmol, as in SantaLucia (1998) and oligotm() */
/* Asymmetry of an internal loop: 0.3 kcal/mol at 37 C for each base that one
   side has more than the other, all of it in the entropy */
static const double asymmetry_S = (-300 / 310.15); /* cal/(mol K) */
static const double asymmetry_H = 0.0;             /* cal/mol */
static const double dplx_init_H_dimer = 200;
/* Duplex initiation of SantaLucia (1998): 0.1 kcal/mol and -2.8 cal/(mol K)
   for each terminal G-C pair, 2.3 kcal/mol and 4.1 cal/(mol K) for each
   terminal A-T pair. Written as one initiation (dH 200, dS -5.6) plus the
   terminal AT penalty AT_H/AT_S (2200, 6.9; thal_params.c) for each A-T
   end, which gives the same values. SantaLucia and Hicks (2004) use -5.7. */
static const double dplx_init_S_dimer = -5.6;
/* watson-crick bp -> 1; else 0 */
static const int is_complement[5][5] = {
    /* A, C, G, T, N */
    {0, 0, 0, 1, 0}, /* A */
    {0, 0, 1, 0, 0}, /* C */
    {0, 1, 0, 0, 0}, /* G */
    {1, 0, 0, 0, 0}, /* T */
    {0, 0, 0, 0, 0}, /* N */
};

/* constants exported through thal_internal.h */
/* Start value of S in the cells of a hairpin whose bases can pair. With H =
   0, dG is about +1,000,000 cal/mol at 37 C, so the first structure replaces
   it. thal_trace.c recognizes these cells by this value. */
const double START_ENTROPY = -3224.0;
const double KELVIN_OFFSET = 273.15;
const double TEMP_37C = 310.15;
/* MAX_LOOP / MIN_LOOP are exported through thal.h */
const int MAX_LOOP = 30;
const int MIN_LOOP = 0;

/* One step of traceback_hairpin */
struct tracer {
  int i;
  int j;
  int trace_table; /* 0 = stem (dpt), 1 = prefix (prefix_S/prefix_H), -1 = no step */
};

//=====================================================================================
// Functions for dimer calculation
//=====================================================================================
static void fill_dpt_dimer(int maxLoop, struct dpt_entry **dpt, double salt_S,
                           const unsigned char *base_codes1, const unsigned char *base_codes2,
                           int strand1_len, int strand2_len, thal_results *thal_res);
static void calc_bulge_internal_dimer(int ii, int jj, int i, int j, double *SH,
                                      const struct dpt_entry *const *dpt, double salt_S,
                                      const unsigned char *base_codes1,
                                      const unsigned char *base_codes2);
static void traceback_dimer(int i, int j, int *partner1, int *partner2,
                            const struct dpt_entry *const *dpt);
static void left_end_SH(int i, int j, double *SH, const unsigned char *base_codes1,
                        const unsigned char *base_codes2);

static void right_end_SH(int i, int j, double *SH, const unsigned char *base_codes1,
                         const unsigned char *base_codes2);

//=====================================================================================
// Functions for hairpin calculation
//=====================================================================================
static void init_dpt_hairpin(struct dpt_entry **dpt, const unsigned char *base_codes1,
                             int strand1_len);
static void fill_dpt_hairpin(int maxLoop, struct dpt_entry **dpt, double salt_S,
                             const unsigned char *base_codes1, int strand1_len,
                             thal_results *thal_res);
static void calc_bulge_internal_hairpin(int i, int j, int ii, int jj, double *SH, int loop_only,
                                        int maxLoop, const struct dpt_entry *const *dpt,
                                        double salt_S, const unsigned char *base_codes1);
static void choose_hairpin(const struct dpt_entry *const *dpt, double *prefix_S, double *prefix_H,
                           double conc_S, const unsigned char *base_codes1, int strand1_len);
/* (S, H) for one of the four exterior-loop attachment patterns
   END5_1..END5_4; shared between choose_hairpin and traceback_hairpin */
static void hairpin_SH(int stem_end, int i, int k, const struct dpt_entry *const *dpt,
                       const unsigned char *base_codes1, double *SH);
static void calc_hairpin_loop(int i, int j, double *SH, const struct dpt_entry *const *dpt,
                              const unsigned char *base_codes1, int strand1_len);
static void set_step(struct tracer *trace_step, int i, int j, int trace_table);
static void traceback_hairpin(int *, int, const struct dpt_entry *const *dpt, double *prefix_S,
                              double *prefix_H, double conc_S, double salt_S,
                              const unsigned char *base_codes1, int strand1_len);

/* drawDimer / report_hairpin are declared in thal_internal.h (defined in
   thal_draw.c) */

//=====================================================================================
// Misc helper functions
//=====================================================================================
static int compare_triloop_key(const void *, const void *);
static int compare_tetraloop_key(const void *, const void *);
static int equal(double number1, double number2);

//=====================================================================================
// Initializing functions
//=====================================================================================
static int thal_is_self_complementary(const unsigned char *seq);
static double saltCorrectS(double salt_conc, double divalent_conc,
                           double dntp_conc); /* SantaLucia-style salt correction */
static int thal_check_errors(const unsigned char *seq1, const unsigned char *seq2, int *seq1_len,
                             int *seq2_len, const thal_args *thal_args, thal_results *thal_res);
static double tm_correction(const thal_args *thal_args, const unsigned char *strand1,
                            const int *partner, int strand1_len); /* DMSO and formamide */

//=====================================================================================
// Functions for allocating memory
//=====================================================================================
/* thal_calloc/malloc/realloc live in thal_util.c (declared in thal_internal.h) */
static struct dpt_entry **allocate_dpt(int num_rows, int num_columns, jmp_buf _jmp_buf,
                                       thal_results *thal_res);

//=====================================================================================
// Functions for string manipulation
//=====================================================================================
static int
seq_length(const unsigned char
               *seq); /* returns length of unsigned char; to avoid warnings while compiling */
/* base2int — declared in thal_internal.h (shared with thal_params.c) */
static void reverse(unsigned char *seq);

/* Parameter file loaders (readDouble, readParamFile, readLoop, readLoopBonus,
   get*, fill_atp*) live in thal_params.c.  Output-formatting helpers
   (append_char, append_..._to_drawing) live in thal_draw.c.  Anything called
   from here is declared in thal_internal.h. */

/* central method: execute all sub-methods for calculating secondary
   structure for dimer or for monomer */
void
thal(const unsigned char *seq1, const unsigned char *seq2, const thal_args *thal_args,
     const thal_mode thal_mode, thal_results *thal_res)
{
  int seq1_len, seq2_len;
  jmp_buf _jmp_buf;
  double conc_S;
  double sym_S = 0.0; /* symmetry correction of the entropy */
  int strand1_len;
  int strand2_len;

  unsigned char *base_codes1 = NULL;
  unsigned char *base_codes2 = NULL;
  unsigned char *strand1 = NULL;
  unsigned char *strand2 = NULL;
  struct dpt_entry **dpt = NULL;
  if (NULL == thal_res) {
    return; /* Leave it to the caller to crash */
  }
  strcpy(thal_res->msg, "");
  thal_res->tm = THAL_ERROR_SCORE;
  /* These values stay if there is no structure */
  thal_res->dg = 0.0;
  thal_res->ds = 0.0;
  thal_res->dh = 0.0;
  thal_res->align_end_1 = -1;
  thal_res->align_end_2 = -1;
  /* Set only if a structure is drawn (THL_STRUCT); NULL on every other
     return, also after an error. The caller frees it. */
  thal_res->sec_struct = NULL;
  thal_res->num_memory_blocks = 0;
  errno = 0;

  if (setjmp(_jmp_buf) != 0) {
    /* If we get here, that means we returned via a longjmp.  In this
       case errno might be ENOMEM, but not necessarily; free() must not
       change it. */
    int saved_errno = errno;
    thal_free_blocks(thal_res);
    errno = saved_errno;
    thal_res->tm = THAL_ERROR_SCORE;
    return;
  }

  if (thal_check_errors(seq1, seq2, &seq1_len, &seq2_len, thal_args, thal_res)) {
    return;
  }

  /* strand1 and strand2 are copies of the input. thal_end2 is calculated
     like thal_end1 with exchanged sequences: from here on strand1 is then the
     second sequence, also in align_end_1 and in the drawing. */
  if (thal_args->align_type != thal_end2) {
    strand1
        = (unsigned char *) thal_malloc((seq1_len + 1) * sizeof(unsigned char), _jmp_buf, thal_res);
    strand2
        = (unsigned char *) thal_malloc((seq2_len + 1) * sizeof(unsigned char), _jmp_buf, thal_res);
    strcpy((char *) strand1, (const char *) seq1);
    strcpy((char *) strand2, (const char *) seq2);
  } else {
    strand1
        = (unsigned char *) thal_malloc((seq2_len + 1) * sizeof(unsigned char), _jmp_buf, thal_res);
    strand2
        = (unsigned char *) thal_malloc((seq1_len + 1) * sizeof(unsigned char), _jmp_buf, thal_res);
    strcpy((char *) strand1, (const char *) seq2);
    strcpy((char *) strand2, (const char *) seq1);
  }
  strand1_len = seq_length(strand1);
  strand2_len = seq_length(strand2);
  for (int i = 0; i < strand1_len; i++) {
    strand1[i] = toupper(strand1[i]);
  }
  for (int i = 0; i < strand2_len; i++) {
    strand2[i] = toupper(strand2[i]);
  }
  /*** INIT values for unimolecular and bimolecular structures ***/
  if (thal_args->align_type == thal_hairpin) { /* unimolecular folding */
    conc_S = 0;
  } else {
    /* hybridization of two oligos. A self-complementary oligo paired
       with itself gets the terms of SantaLucia (1998) for symmetric
       duplexes, as in oligotm(): R*ln(c) instead of R*ln(c/4) and the
       symmetry correction of the entropy. Two different palindromes
       are two different molecules and get the normal terms.
       Strictly, ln(c) applies to any two identical molecules, also
       to the self-dimer of a non-palindromic oligo; this is not done
       to stay consistent with oligotm(). */
    if (thal_is_self_complementary(strand1)
        && strcmp((const char *) strand1, (const char *) strand2) == 0) {
      conc_S = R * log(thal_args->dna_conc / 1000000000.0);
      sym_S = -1.4;
    } else {
      conc_S = R * log(thal_args->dna_conc / 4000000000.0);
    }
    reverse(strand2); /* REVERSE strand2, so it goes to dpt 3'->5' direction */
  }
  /* convert nucleotides to numbers */
  base_codes1 = (unsigned char *) thal_malloc(strand1_len + 2, _jmp_buf, thal_res);
  base_codes2 = (unsigned char *) thal_malloc(strand2_len + 2, _jmp_buf, thal_res);

  // Allocate Dynamic Programming Table
  /* A hairpin uses only strand1 and indexes dpt up to
     [strand1_len][strand1_len], whatever the second sequence is */
  if (thal_args->align_type == thal_hairpin) {
    dpt = allocate_dpt(strand1_len, strand1_len, _jmp_buf, thal_res);
  } else {
    dpt = allocate_dpt(strand1_len, strand2_len, _jmp_buf, thal_res);
  }

  for (int i = 1; i <= strand1_len; ++i) {
    base_codes1[i] = base2int(strand1[i - 1]);
  }
  for (int i = 1; i <= strand2_len; ++i) {
    base_codes2[i] = base2int(strand2[i - 1]);
  }
  /* An N before the first and after the last base, so that left_end_SH() and
     right_end_SH() can look at the neighbors of every base. An N pairs with
     nothing. */
  base_codes1[0] = base_codes1[strand1_len + 1] = base_codes2[0] = base_codes2[strand2_len + 1] = 4;

  if (thal_args->align_type == thal_hairpin) { /* calculate structure of monomer */
    double dh, ds;
    /* The salt correction of the entropy is part of the DP: every base
       pair after the first one of a stem gets it. So the structure is
       chosen for the given salt conditions and ds needs no correction
       afterwards. */
    double salt_S
        = saltCorrectS(thal_args->salt_conc, thal_args->divalent_conc, thal_args->dntp_conc);
    double *prefix_H
        = (double *) thal_malloc((strand1_len + 1) * sizeof(double), _jmp_buf, thal_res);
    double *prefix_S
        = (double *) thal_malloc((strand1_len + 1) * sizeof(double), _jmp_buf, thal_res);
    int *partner = (int *) thal_calloc(strand1_len, sizeof(int), _jmp_buf, thal_res);
    init_dpt_hairpin(dpt, base_codes1, strand1_len);
    fill_dpt_hairpin(thal_args->maxLoop, dpt, salt_S, base_codes1, strand1_len, thal_res);
    choose_hairpin((const struct dpt_entry **) dpt, prefix_S, prefix_H, conc_S, base_codes1,
                   strand1_len);
    prefix_dump(prefix_S, prefix_H, strand1_len, "after choose_hairpin");
    dh = prefix_H[strand1_len];
    ds = prefix_S[strand1_len];
    for (int i = 0; i < strand1_len; ++i) {
      partner[i] = 0;
    }
    if (isFinite(dh)) {
      traceback_hairpin(partner, thal_args->maxLoop, (const struct dpt_entry **) dpt, prefix_S,
                        prefix_H, conc_S, salt_S, base_codes1, strand1_len);
      /* partner marks both bases of each pair */
      double tm_corr = tm_correction(thal_args, strand1, partner, strand1_len);
      /* Also stores tm, dg, ds and dh in thal_res, so it is called in every
         mode */
      thal_res->sec_struct
          = report_hairpin(partner, dh, ds, thal_mode, thal_args->temp_kelvin, tm_corr, strand1,
                           strand2, strand1_len, strand2_len, _jmp_buf, thal_res);
    } else if ((thal_mode != THL_FAST) && (thal_mode != THL_DEBUG_F) && (thal_mode != THL_STRUCT)) {
      fputs("No secondary structure could be calculated\n", stderr);
    }

    /* tm still has its start value THAL_ERROR_SCORE, but there is no
       message: no hairpin was found, which is not an error */
    if (thal_res->tm == -_INFINITY && (!strcmp(thal_res->msg, ""))) {
      thal_res->tm = 0.0;
    }
    thal_free_blocks(thal_res);
    dpt_dump_end_call();
    return;
  } else if (thal_args->align_type != thal_hairpin) { /* Hybridization of two molecules */
    int align_end_1;
    int align_end_2;
    double newG, bestG;
    double SH[2];
    int i, j;
    int *partner1, *partner2;
    /* As for the hairpin, the salt correction of the entropy is part of
       the DP: every base pair after the first one gets it. So the
       structure with the lowest free energy is chosen for the given
       salt conditions and thal_res->ds needs no correction afterwards. */
    double salt_S
        = saltCorrectS(thal_args->salt_conc, thal_args->divalent_conc, thal_args->dntp_conc);
    partner1 = (int *) thal_calloc(strand1_len, sizeof(int), _jmp_buf, thal_res);
    partner2 = (int *) thal_calloc(strand2_len, sizeof(int), _jmp_buf, thal_res);
    fill_dpt_dimer(thal_args->maxLoop, dpt, salt_S, base_codes1, base_codes2, strand1_len,
                   strand2_len, thal_res);
    /* calculate terminal basepairs */
    align_end_1 = align_end_2 = 1;
    newG = bestG = _INFINITY;

    if (thal_args->align_type == thal_any) {
      i = 1;
    } else {
      i = strand1_len; // thal_end1: strand1 3' end must be part of terminal pair
    }

    for (; i <= strand1_len; i++) {
      for (j = 1; j <= strand2_len; j++) {
        if (is_complement[base_codes1[i]][base_codes2[j]]) {
          right_end_SH(i, j, SH, base_codes1, base_codes2);
          newG = (dpt[i][j].H + SH[1] + dplx_init_H_dimer)
                 - TEMP_37C * (dpt[i][j].S + SH[0] + dplx_init_S_dimer);
          if (newG < bestG) {
            bestG = newG;
            align_end_1 = i;
            align_end_2 = j;
          }
        }
      }
    }

    /* tracebacking; bestG stays infinite if no terminal pair was
       found (for END1/END2: none with the required 3' end) */
    if (isFinite(bestG)) {
      right_end_SH(align_end_1, align_end_2, SH, base_codes1, base_codes2);
      traceback_dimer(align_end_1, align_end_2, partner1, partner2,
                      (const struct dpt_entry **) dpt);
      thal_res->dh = dpt[align_end_1][align_end_2].H + SH[1] + dplx_init_H_dimer;
      thal_res->ds = (dpt[align_end_1][align_end_2].S + SH[0] + dplx_init_S_dimer) + sym_S;
      thal_res->dg = (thal_res->dh) - (thal_args->temp_kelvin * thal_res->ds);
      if (thal_res->dh >= 0.0 || (thal_res->ds + conc_S) >= 0.0) {
        /* Never forms: the formula would give a temperature below
           absolute zero. Same result as without a structure. */
        thal_res->tm = 0.0;
        thal_res->dg = 0.0;
        thal_res->ds = 0.0;
        thal_res->dh = 0.0;
      } else {
        thal_res->tm = ((thal_res->dh) / (thal_res->ds + conc_S)) - KELVIN_OFFSET;
        /* partner1 marks the bases of strand1 that pair with strand2;
           before drawDimer(), so that the drawing shows the corrected Tm */
        double tm_corr = tm_correction(thal_args, strand1, partner1, strand1_len);
        if (tm_corr != 0.0) {
          thal_res->tm += tm_corr;
        }
        thal_res->align_end_1 = align_end_1;
        thal_res->align_end_2 = align_end_2;
        if (thal_mode != THL_FAST) {
          thal_res->sec_struct
              = drawDimer(partner1, partner2, thal_mode, thal_args->temp_kelvin, strand1, strand2,
                          strand1_len, strand2_len, _jmp_buf, thal_res);
        }
      }
    } else {
      thal_res->tm = 0.0;
    }
    thal_free_blocks(thal_res);
    dpt_dump_end_call();
    return;
  }
  dpt_dump_end_call();
  return;
}
/*** END thal() ***/

//=====================================================================================
// Functions for dimer calculation
//=====================================================================================

/* Fills dpt for a dimer: each cell gets S and H of the most stable structure
   at 37 C that ends with the pair (i, j), and in prev_i and prev_j the pair
   before it (-1 if (i, j) is the first one). The right end and the initiation
   are missing; thal() adds them. */
static void
fill_dpt_dimer(int maxLoop, struct dpt_entry **dpt, double salt_S, const unsigned char *base_codes1,
               const unsigned char *base_codes2, int strand1_len, int strand2_len,
               thal_results *thal_res)
{
  int loop_distance, i, j, ii, jj;
  double SH[2];
  double right_SH[2];
  double bestG, newG;

  for (i = 1; i <= strand1_len; ++i) {
    for (j = 1; j <= strand2_len; ++j) {
      dpt[i][j].prev_i = -1;
      dpt[i][j].prev_j = -1;
      if (!is_complement[base_codes1[i]][base_codes2[j]]) {
        dpt[i][j].H = _INFINITY;
        dpt[i][j].S = -1.0;
      } else {
        left_end_SH(i, j, SH, base_codes1, base_codes2);
        dpt[i][j].S = SH[0];
        dpt[i][j].H = SH[1];
        if (i > 1 && j > 1) {
          right_end_SH(i, j, SH, base_codes1, base_codes2);
          right_SH[0] = SH[0];
          right_SH[1] = SH[1];

          if (is_complement[base_codes1[i - 1]][base_codes2[j - 1]]) {
            /* salt_S: the pair (i,j) is one more base pair of the duplex */
            double stack_S = dpt[i - 1][j - 1].S
                             + stackEntropies[base_codes1[i - 1]][base_codes1[i]]
                                             [base_codes2[j - 1]][base_codes2[j]]
                             + salt_S;
            double stack_H = dpt[i - 1][j - 1].H
                             + stackEnthalpies[base_codes1[i - 1]][base_codes1[i]]
                                              [base_codes2[j - 1]][base_codes2[j]];
            /* At low salt a stack can be unfavorable: extend the helix
               only if that is more stable than a helix starting here */
            if (stack_H - TEMP_37C * stack_S < dpt[i][j].H - TEMP_37C * dpt[i][j].S) {
              dpt[i][j].S = stack_S;
              dpt[i][j].H = stack_H;
              dpt[i][j].prev_i = i - 1;
              dpt[i][j].prev_j = j - 1;
            }
          }
          bestG = dpt[i][j].H + right_SH[1] - TEMP_37C * (dpt[i][j].S + right_SH[0]);
          /* Loops: loop_distance = (i - ii) + (j - jj), so
             loop_distance - 2 bases are unpaired; loop_distance = 2 is the
             stack above. For each loop_distance, all pairs (ii, jj) inside
             the table are tried. right_SH is the same for all of them and
             does not change the choice. */
          for (loop_distance = 3; loop_distance <= maxLoop + 2; loop_distance++) {
            ii = i - 1;
            jj = -ii - loop_distance + (j + i);
            if (jj < 1) {
              ii += jj - 1;
              jj = 1;
            }
            for (; ii > 0 && jj < j; --ii, ++jj) {
              if (is_complement[base_codes1[ii]][base_codes2[jj]]) {
                calc_bulge_internal_dimer(ii, jj, i, j, SH, (const struct dpt_entry **) dpt, salt_S,
                                          base_codes1, base_codes2);
                newG = SH[1] + right_SH[1] - TEMP_37C * (SH[0] + right_SH[0]);
                if (newG < bestG) {
                  bestG = newG;
                  /* The same values except for rounding: keep the
                     pair that was found first, so that rounding does
                     not choose between equal structures */
                  if (!(equal(dpt[i][j].H, SH[1]) && equal(dpt[i][j].S, SH[0]))) {
                    dpt[i][j].prev_i = ii;
                    dpt[i][j].prev_j = jj;
                  }
                  dpt[i][j].H = SH[1];
                  dpt[i][j].S = SH[0];
                }
              }
            }
          }
        } /* if */
      }
    } /* for */
    {
      char dump_title[64];
      snprintf(dump_title, sizeof dump_title, "fill_dpt_dimer after row i=%d", i);
      dpt_dump(dpt, strand1_len, strand2_len, 0, dump_title);
    }
  } /* for */
}

/* Calculates S and H of a dimer that ends with the pair given second and has
   a bulge or an internal loop between it and the pair given first: the cell
   of the first pair, the loop and the salt correction for the second pair,
   without the right end. H is _INFINITY if the loop is not allowed. Same
   energy rules as in calc_bulge_internal_hairpin(): change both together. */
static void
calc_bulge_internal_dimer(int ii, int jj, int i, int j, double *SH,
                          const struct dpt_entry *const *dpt, double salt_S,
                          const unsigned char *base_codes1, const unsigned char *base_codes2)
{
  int loopSize1, loopSize2, loop_index;
  double S, H;
  S = -1.0;
  H = _INFINITY;
  loopSize1 = i - ii - 1;
  loopSize2 = j - jj - 1;
  loop_index = loopSize1 + loopSize2 - 1;
  if (loopSize1 == 0 || loopSize2 == 0) { /* only bulges have to be considered */
    // bulge loop of size one is treated differently. the intervening nn-pair must be added
    if (loopSize2 == 1 || loopSize1 == 1) {
      H = bulgeLoopEnthalpies[loop_index]
          + stackEnthalpies[base_codes1[ii]][base_codes1[i]][base_codes2[jj]][base_codes2[j]];
      S = bulgeLoopEntropies[loop_index]
          + stackEntropies[base_codes1[ii]][base_codes1[i]][base_codes2[jj]][base_codes2[j]];
    } else {
      /* we have _not_ implemented Jacobson-Stockmayer equation; the maximum
         bulgeloop size is 30 */
      H = bulgeLoopEnthalpies[loop_index] + atpH[base_codes1[ii]][base_codes2[jj]]
          + atpH[base_codes1[i]][base_codes2[j]];
      S = bulgeLoopEntropies[loop_index] + atpS[base_codes1[ii]][base_codes2[jj]]
          + atpS[base_codes1[i]][base_codes2[j]];
    }
  } else if (loopSize1 == 1 && loopSize2 == 1) {
    S = stackmmEntropies[base_codes1[ii]][base_codes1[ii + 1]][base_codes2[jj]][base_codes2[jj + 1]]
        + stackmmEntropies[base_codes2[j]][base_codes2[j - 1]][base_codes1[i]][base_codes1[i - 1]];
    H = stackmmEnthalpies[base_codes1[ii]][base_codes1[ii + 1]][base_codes2[jj]]
                         [base_codes2[jj + 1]]
        + stackmmEnthalpies[base_codes2[j]][base_codes2[j - 1]][base_codes1[i]][base_codes1[i - 1]];
  } else { /* only internal loops */
    /* Internal loop: count it only if both closing pairs are followed by a
       mismatch. A complementary neighbor would pair and is no first
       mismatch of the loop. tstack2 also has values for complementary
       neighbors, which must not be used here. ii,jj and i,j are known to be
       complementary at this point, so only the neighbors are checked. */
    if ((!is_complement[base_codes1[i - 1]][base_codes2[j - 1]])
        && (!is_complement[base_codes1[ii + 1]][base_codes2[jj + 1]])) {
      H = internalLoopEnthalpies[loop_index]
          + tstack2Enthalpies[base_codes1[ii]][base_codes1[ii + 1]][base_codes2[jj]]
                             [base_codes2[jj + 1]]
          + tstack2Enthalpies[base_codes2[j]][base_codes2[j - 1]][base_codes1[i]]
                             [base_codes1[i - 1]]
          + (asymmetry_H * abs(loopSize1 - loopSize2));
      S = internalLoopEntropies[loop_index]
          + tstack2Entropies[base_codes1[ii]][base_codes1[ii + 1]][base_codes2[jj]]
                            [base_codes2[jj + 1]]
          + tstack2Entropies[base_codes2[j]][base_codes2[j - 1]][base_codes1[i]][base_codes1[i - 1]]
          + (asymmetry_S * abs(loopSize1 - loopSize2));
    }
  }
  /* salt_S: the pair (i,j) is one more base pair of the duplex */
  SH[0] = S + dpt[ii][jj].S + salt_S;
  SH[1] = H + dpt[ii][jj].H;
  return;
}

/* Marks the base pairs of the dimer that ends with the pair (i, j):
   partner1[i-1] = j and partner2[j-1] = i for each pair, counted from 1.
   Follows prev_i and prev_j to the first pair (-1). partner1 and partner2 must
   be all 0 before (0 = unpaired). */
static void
traceback_dimer(int i, int j, int *partner1, int *partner2, const struct dpt_entry *const *dpt)
{
  int prev_i;
  partner1[i - 1] = j;
  partner2[j - 1] = i;
  while (dpt[i][j].prev_i >= 0) {
    prev_i = dpt[i][j].prev_i;
    j = dpt[i][j].prev_j;
    i = prev_i;
    partner1[i - 1] = j;
    partner2[j - 1] = i;
  }
}

/* Calculates S and H of the left end of a dimer whose first base pair is (i,
   j): the AT penalty and, if it stabilizes the end at 37 C, one term for the
   neighbors i-1 and j-1. Left is towards the 5' end of sequence 1. Does not
   check that i and j can pair. right_end_SH() follows the same rules: change
   both together. */
static void
left_end_SH(int i, int j, double *SH, const unsigned char *base_codes1,
            const unsigned char *base_codes2)
{
  double bestS, bestH, bestG;
  double newS, newH, newG;
  double dangle3_S, dangle3_H, dangle5_S, dangle5_H;

  /* A helix end gets at most one end term: the terminal mismatch or one
     dangling end, as in hairpin_SH() for hairpins. The variants are
     compared by their free energy at 37 C, as the rest of the dimer DP
     does. All of them include the AT penalty of the terminal pair. */

  /* Terminal mismatch */
  bestS
      = atpS[base_codes1[i]][base_codes2[j]]
        + tstack2Entropies[base_codes2[j]][base_codes2[j - 1]][base_codes1[i]][base_codes1[i - 1]];
  bestH
      = atpH[base_codes1[i]][base_codes2[j]]
        + tstack2Enthalpies[base_codes2[j]][base_codes2[j - 1]][base_codes1[i]][base_codes1[i - 1]];
  bestG = bestH - TEMP_37C * bestS;

  if (!is_complement[base_codes1[i - 1]][base_codes2[j - 1]]) {
    /* Dangling end */
    newS = atpS[base_codes1[i]][base_codes2[j]];
    newH = atpH[base_codes1[i]][base_codes2[j]];
    /* 4 = N, also before the first base: only the base of the other strand
       dangles */
    if ((base_codes1[i - 1] == 4)) {
      newS += dangleEntropies3[base_codes2[j]][base_codes2[j - 1]][base_codes1[i]];
      newH += dangleEnthalpies3[base_codes2[j]][base_codes2[j - 1]][base_codes1[i]];
    } else if ((base_codes2[j - 1] == 4)) {
      newS += dangleEntropies5[base_codes2[j]][base_codes1[i]][base_codes1[i - 1]];
      newH += dangleEnthalpies5[base_codes2[j]][base_codes1[i]][base_codes1[i - 1]];
    } else {
      /* Both strands go on: only the more stable of the two dangling
         ends counts, not their sum */
      dangle3_S = dangleEntropies3[base_codes2[j]][base_codes2[j - 1]][base_codes1[i]];
      dangle3_H = dangleEnthalpies3[base_codes2[j]][base_codes2[j - 1]][base_codes1[i]];
      dangle5_S = dangleEntropies5[base_codes2[j]][base_codes1[i]][base_codes1[i - 1]];
      dangle5_H = dangleEnthalpies5[base_codes2[j]][base_codes1[i]][base_codes1[i - 1]];
      if (dangle3_H - TEMP_37C * dangle3_S < dangle5_H - TEMP_37C * dangle5_S) {
        newS += dangle3_S;
        newH += dangle3_H;
      } else {
        newS += dangle5_S;
        newH += dangle5_H;
      }
    }
    newG = newH - TEMP_37C * newS;
    if (newG < bestG) {
      bestS = newS;
      bestH = newH;
      bestG = newG;
    }
  } else {
    /* Complementary neighbors would pair: no end term */
    bestG = _INFINITY;
  }

  /* No end term: an end term counts only if it stabilizes at 37 C */
  newS = atpS[base_codes1[i]][base_codes2[j]];
  newH = atpH[base_codes1[i]][base_codes2[j]];
  newG = newH - TEMP_37C * newS;
  if (bestG < newG) {
    SH[0] = bestS;
    SH[1] = bestH;
  } else {
    SH[0] = newS;
    SH[1] = newH;
  }
  return;
}

/* Calculates S and H of the right end of a dimer whose last base pair is (i,
   j), like left_end_SH(), but with the neighbors i+1 and j+1. Returns S = -1
   and H = _INFINITY if i and j cannot pair. */
static void
right_end_SH(int i, int j, double *SH, const unsigned char *base_codes1,
             const unsigned char *base_codes2)
{
  double bestS, bestH, bestG;
  double newS, newH, newG;
  double dangle3_S, dangle3_H, dangle5_S, dangle5_H;
  if (is_complement[base_codes1[i]][base_codes2[j]] == 0) {
    SH[0] = -1.0;
    SH[1] = _INFINITY;
    return;
  }

  /* One end term per helix end, compared by the free energy at 37 C; see
     left_end_SH(). */

  /* Terminal mismatch */
  bestS
      = atpS[base_codes1[i]][base_codes2[j]]
        + tstack2Entropies[base_codes1[i]][base_codes1[i + 1]][base_codes2[j]][base_codes2[j + 1]];
  bestH
      = atpH[base_codes1[i]][base_codes2[j]]
        + tstack2Enthalpies[base_codes1[i]][base_codes1[i + 1]][base_codes2[j]][base_codes2[j + 1]];
  bestG = bestH - TEMP_37C * bestS;

  if (!is_complement[base_codes1[i + 1]][base_codes2[j + 1]]) {
    /* Dangling end */
    newS = atpS[base_codes1[i]][base_codes2[j]];
    newH = atpH[base_codes1[i]][base_codes2[j]];
    if ((base_codes2[j + 1] == 4)) {
      newS += dangleEntropies3[base_codes1[i]][base_codes1[i + 1]][base_codes2[j]];
      newH += dangleEnthalpies3[base_codes1[i]][base_codes1[i + 1]][base_codes2[j]];
    } else if ((base_codes1[i + 1] == 4)) {
      newS += dangleEntropies5[base_codes1[i]][base_codes2[j]][base_codes2[j + 1]];
      newH += dangleEnthalpies5[base_codes1[i]][base_codes2[j]][base_codes2[j + 1]];
    } else {
      /* Both strands go on: only the more stable of the two dangling
         ends counts, not their sum */
      dangle3_S = dangleEntropies3[base_codes1[i]][base_codes1[i + 1]][base_codes2[j]];
      dangle3_H = dangleEnthalpies3[base_codes1[i]][base_codes1[i + 1]][base_codes2[j]];
      dangle5_S = dangleEntropies5[base_codes1[i]][base_codes2[j]][base_codes2[j + 1]];
      dangle5_H = dangleEnthalpies5[base_codes1[i]][base_codes2[j]][base_codes2[j + 1]];
      if (dangle3_H - TEMP_37C * dangle3_S < dangle5_H - TEMP_37C * dangle5_S) {
        newS += dangle3_S;
        newH += dangle3_H;
      } else {
        newS += dangle5_S;
        newH += dangle5_H;
      }
    }
    newG = newH - TEMP_37C * newS;
    if (newG < bestG) {
      bestS = newS;
      bestH = newH;
      bestG = newG;
    }
  } else {
    /* Complementary neighbors would pair: no end term */
    bestG = _INFINITY;
  }

  /* No end term: an end term counts only if it stabilizes at 37 C */
  newS = atpS[base_codes1[i]][base_codes2[j]];
  newH = atpH[base_codes1[i]][base_codes2[j]];
  newG = newH - TEMP_37C * newS;
  if (bestG < newG) {
    SH[0] = bestS;
    SH[1] = bestH;
  } else {
    SH[0] = newS;
    SH[1] = newH;
  }
  return;
}

//=====================================================================================
// Functions used in hairpin calculations
//=====================================================================================

/* Sets the start values of dpt for a hairpin: H = _INFINITY if the bases
   cannot pair or are too close, otherwise S = START_ENTROPY, which the first
   structure replaces. */
static void
init_dpt_hairpin(struct dpt_entry **dpt, const unsigned char *base_codes1, int strand1_len)
{
  int i, j;
  for (i = 1; i <= strand1_len; ++i) {
    for (j = i; j <= strand1_len; ++j) {
      if (j - i < min_hrpn_loop + 1 || (is_complement[base_codes1[i]][base_codes1[j]] == 0)) {
        dpt[i][j].H = _INFINITY;
        dpt[i][j].S = -1.0;
      } else {
        dpt[i][j].H = 0.0;
        dpt[i][j].S = START_ENTROPY;
      }
      dpt[i][j].prev_i = -1;
      dpt[i][j].prev_j = -1;
    }
  }
  dpt_dump(dpt, strand1_len, strand1_len, 1, "init_dpt_hairpin");
}

/* Fills dpt for a hairpin: each cell gets S and H of the most stable
   structure at 37 C that the pair (i, j) closes, without the outer end, which
   hairpin_SH() adds. Goes column by column, because a cell needs only
   cells with a smaller j. Call init_dpt_hairpin() before. */
static void
fill_dpt_hairpin(int maxLoop, struct dpt_entry **dpt, double salt_S,
                 const unsigned char *base_codes1, int strand1_len, thal_results *thal_res)
{
  int i, j;
  double SH[2];
  double stack_S;
  double stack_H;

  for (j = 2; j <= strand1_len; ++j) {
    for (i = j - min_hrpn_loop - 1; i >= 1; --i) {
      if (is_complement[base_codes1[i]][base_codes1[j]]) {
        /* salt_S: the pair (i,j) is one more base pair of the stem */
        stack_S = (dpt[i + 1][j - 1].S
                   + stackEntropies[base_codes1[i]][base_codes1[i + 1]][base_codes1[j]]
                                   [base_codes1[j - 1]])
                  + salt_S;
        stack_H = (dpt[i + 1][j - 1].H
                   + stackEnthalpies[base_codes1[i]][base_codes1[i + 1]][base_codes1[j]]
                                    [base_codes1[j - 1]]);
        /* Parts of a structure are compared by their free energy at
           37 C, as in calc_hairpin_loop() and in the dimer. H / S is a
           melting temperature only for a complete structure with
           negative H and S. */
        if (isFinite(stack_H)
            && (stack_H - TEMP_37C * stack_S) < (dpt[i][j].H - TEMP_37C * dpt[i][j].S)) {
          dpt[i][j].S = stack_S;
          dpt[i][j].H = stack_H;
        }

        /* Loops: here inner_span = jj - ii, unlike in fill_dpt_dimer(), so
           j - i - 2 - inner_span bases are unpaired, from 1 to maxLoop.
           traceback_hairpin() must try them in the same order. */
        int inner_span, ii, jj;
        for (inner_span = j - i - 3;
             inner_span >= min_hrpn_loop + 1 && inner_span >= j - i - 2 - maxLoop; --inner_span) {
          for (ii = i + 1; ii < j - inner_span && ii <= strand1_len; ++ii) {
            jj = inner_span + ii;
            SH[0] = -1.0;
            SH[1] = _INFINITY;
            if (is_complement[base_codes1[ii]][base_codes1[jj]]) {
              calc_bulge_internal_hairpin(i, j, ii, jj, SH, 0, maxLoop,
                                          (const struct dpt_entry **) dpt, salt_S, base_codes1);
              if (isFinite(SH[1])) {
                dpt[i][j].H = SH[1];
                dpt[i][j].S = SH[0];
              }
            }
          }
        }
        /* Last, because it compares the hairpin loop with the cell: SH is
           then the best of all possibilities */
        calc_hairpin_loop(i, j, SH, (const struct dpt_entry **) dpt, base_codes1, strand1_len);
        dpt[i][j].S = SH[0];
        dpt[i][j].H = SH[1];
      }
    }
    {
      char dump_title[64];
      snprintf(dump_title, sizeof dump_title, "fill_dpt_hairpin after outer j=%d", j);
      dpt_dump(dpt, strand1_len, strand1_len, 1, dump_title);
    }
  }
}

/* Calculates S and H of the hairpin loop that the pair (i, j) closes. Returns
   the values of dpt[i][j] instead if they are more stable at 37 C, so call it
   last for a pair. At least min_hrpn_loop bases must lie between i and j. */
static void
calc_hairpin_loop(int i, int j, double *SH, const struct dpt_entry *const *dpt,
                  const unsigned char *base_codes1, int strand1_len)
{
  int loopSize = j - i - 1;
  double loopG, cellG;
  loopG = cellG = -_INFINITY;

  if (loopSize <= 30) {
    SH[1] = hairpinLoopEnthalpies[loopSize - 1];
    SH[0] = hairpinLoopEntropies[loopSize - 1];
  } else {
    /* Loops above the table: Jacobson-Stockmayer extrapolation as in
       SantaLucia & Hicks (2004) */
    SH[1] = hairpinLoopEnthalpies[29];
    SH[0] = hairpinLoopEntropies[29] - 2.44 * R * log(loopSize / 30.0);
  }

  if (loopSize > 3) { /* for loops 4 bp and more in length, terminal mm are accounted */
    SH[1] += tstack2Enthalpies[base_codes1[i]][base_codes1[i + 1]][base_codes1[j]]
                              [base_codes1[j - 1]];
    SH[0]
        += tstack2Entropies[base_codes1[i]][base_codes1[i + 1]][base_codes1[j]][base_codes1[j - 1]];
    if (loopSize == 4) { /* terminal mismatch, tetraloop bonus, hairpin of 4 */
      struct tetraloop *tetraloop;
      if (numTetraloops) {
        if ((tetraloop
             = (struct tetraloop *) bsearch(base_codes1 + i, tetraloopEnthalpies, numTetraloops,
                                            sizeof(struct tetraloop), compare_tetraloop_key))) {
          SH[1] += tetraloop->bonus;
        }
        if ((tetraloop
             = (struct tetraloop *) bsearch(base_codes1 + i, tetraloopEntropies, numTetraloops,
                                            sizeof(struct tetraloop), compare_tetraloop_key))) {
          SH[0] += tetraloop->bonus;
        }
      }
    }
  } else if (loopSize == 3) { /* for loops 3 bp in length at-penalty is considered */
    SH[1] += atpH[base_codes1[i]][base_codes1[j]];
    SH[0] += atpS[base_codes1[i]][base_codes1[j]];
    struct triloop *triloop;
    if (numTriloops) {
      if ((triloop = (struct triloop *) bsearch(base_codes1 + i, triloopEnthalpies, numTriloops,
                                                sizeof(struct triloop), compare_triloop_key))) {
        SH[1] += triloop->bonus;
      }
      if ((triloop = (struct triloop *) bsearch(base_codes1 + i, triloopEntropies, numTriloops,
                                                sizeof(struct triloop), compare_triloop_key))) {
        SH[0] += triloop->bonus;
      }
    }
  }

  /* Closing a hairpin loop always costs entropy. An entropy of 0 or more
     can only come from wrong parameters, for example a tetraloop.ds of a
     release before 3.0.0 with bonuses 1000 times too large. Such a loop
     is not formed; compared by free energy it would win against every
     valid structure. */
  if (SH[0] >= 0.0) {
    SH[1] = _INFINITY;
    SH[0] = -1.0;
  }

  /* Take the better one of this loop and the best structure so far that
     this pair closes. What follows outside of the pair adds the same to
     both, so it is not needed here. */
  loopG = SH[1] - TEMP_37C * SH[0];
  cellG = dpt[i][j].H - TEMP_37C * dpt[i][j].S;
  if (cellG < loopG) {
    SH[0] = dpt[i][j].S;
    SH[1] = dpt[i][j].H;
  }
  return;
}

/* Calculates S and H of a bulge or an internal loop between the outer pair
   (i, j) and the inner pair (ii, jj) of a hairpin, with the salt correction
   for (i, j). loop_only == 1: returns the loop alone. loop_only == 0: adds
   dpt[ii][jj] and returns the sum, but only if it is more stable at 37 C than
   dpt[i][j]. If there is nothing to return, SH stays unchanged:
   set it to -1 and _INFINITY before the call. Same energy rules as in
   calc_bulge_internal_dimer(): change both together. */
static void
calc_bulge_internal_hairpin(int i, int j, int ii, int jj, double *SH, int loop_only, int maxLoop,
                            const struct dpt_entry *const *dpt, double salt_S,
                            const unsigned char *base_codes1)
{
  int loopSize1, loopSize2, loop_index;
  double S, H;
  S = -1.0;
  H = _INFINITY;
  loopSize1 = ii - i - 1;
  loopSize2 = j - jj - 1;
  loop_index = loopSize1 + loopSize2 - 1;   /* for indx only */
  if (loopSize1 == 0 || loopSize2 == 0) {   /* only bulges have to be considered */
    if (loopSize2 == 1 || loopSize1 == 1) { /* bulge loop of size one is treated differently
                                             the intervening nn-pair must be added */
      H = bulgeLoopEnthalpies[loop_index]
          + stackEnthalpies[base_codes1[i]][base_codes1[ii]][base_codes1[j]][base_codes1[jj]];
      S = bulgeLoopEntropies[loop_index]
          + stackEntropies[base_codes1[i]][base_codes1[ii]][base_codes1[j]][base_codes1[jj]];
    } else {
      /* we have _not_ implemented Jacobson-Stockmayer equation; the maximum
         bulgeloop size is 30 */
      H = bulgeLoopEnthalpies[loop_index] + atpH[base_codes1[i]][base_codes1[j]]
          + atpH[base_codes1[ii]][base_codes1[jj]];
      S = bulgeLoopEntropies[loop_index] + atpS[base_codes1[i]][base_codes1[j]]
          + atpS[base_codes1[ii]][base_codes1[jj]];
    }
  } /* end of calculating bulges */
  else if (loopSize1 == 1 && loopSize2 == 1) {
    /* mismatch nearest neighbor parameters */
    S = stackmmEntropies[base_codes1[i]][base_codes1[i + 1]][base_codes1[j]][base_codes1[j - 1]]
        + stackmmEntropies[base_codes1[jj]][base_codes1[jj + 1]][base_codes1[ii]]
                          [base_codes1[ii - 1]];
    H = stackmmEnthalpies[base_codes1[i]][base_codes1[i + 1]][base_codes1[j]][base_codes1[j - 1]]
        + stackmmEnthalpies[base_codes1[jj]][base_codes1[jj + 1]][base_codes1[ii]]
                           [base_codes1[ii - 1]];
  } else { /* only internal loops */
    if ((!is_complement[base_codes1[ii - 1]][base_codes1[jj + 1]])
        && (!is_complement[base_codes1[i + 1]][base_codes1[j - 1]])) {
      H = internalLoopEnthalpies[loop_index]
          + tstack2Enthalpies[base_codes1[i]][base_codes1[i + 1]][base_codes1[j]]
                             [base_codes1[j - 1]]
          + tstack2Enthalpies[base_codes1[jj]][base_codes1[jj + 1]][base_codes1[ii]]
                             [base_codes1[ii - 1]]
          + (asymmetry_H * abs(loopSize1 - loopSize2));
      S = internalLoopEntropies[loop_index]
          + tstack2Entropies[base_codes1[i]][base_codes1[i + 1]][base_codes1[j]][base_codes1[j - 1]]
          + tstack2Entropies[base_codes1[jj]][base_codes1[jj + 1]][base_codes1[ii]]
                            [base_codes1[ii - 1]]
          + (asymmetry_S * abs(loopSize1 - loopSize2));
    }
  }

  /* The pair (i,j) is one more base pair of the stem. The salt correction
     is added in both modes, because traceback_hairpin() compares this
     value with the difference of two cells. */
  S += salt_S;

  if (loop_only != 1) {
    H += dpt[ii][jj].H; /* add the best structure that (ii, jj) closes */
    S += dpt[ii][jj].S;
  }

  if (isFinite(H)) {
    /* Compared by the free energy at 37 C, see fill_dpt_hairpin() */
    if (loop_only == 1 || (H - TEMP_37C * S) < (dpt[i][j].H - TEMP_37C * dpt[i][j].S)) {
      SH[0] = S;
      SH[1] = H;
    }
  }
  return;
}

/* (S, H) for one of the four exterior-loop attachment patterns used in
   choose_hairpin / traceback_hairpin.

     stem_end 1 = END5_1: stem (k+1..i), no flanks
         5' k+1  k+2  3'
         3'  i   i-1  5'

     stem_end 2 = END5_2: stem (k+2..i) with 5' overhang at k+1
         5' k+1  k+2       3'
         3'       i   i-1  5'

     stem_end 3 = END5_3: stem (k+1..i-1) with 3' overhang at i
         5'      k+1  k+2  3'
         3'  i   i-1       5'

     stem_end 4 = END5_4: stem (k+2..i-1) with both flanks (terminal mismatch)
         5' k+1 k+2 3'
         3'  i  i-1 5'

   Variants 2 and 3 also apply if the overhanging base could pair with
   the base on the other side of the stem. left_end_SH() and right_end_SH() use
   no end term there, but for hairpins the highest melting temperature counts,
   and closing the end pair can lower it.

   The (S, H) value is that of the stem alone. A structure in the prefix
   (bases 1..k) is not added: the melting temperature of two structures
   together, (H1 + H2) / (S1 + S2), lies between the two single values,
   so the sum never has the highest one. prefix_H[i] and prefix_S[i] in
   choose_hairpin therefore hold the best single hairpin in bases
   1..i, and traceback_hairpin traces only this stem.

   No is_complement validity check is performed. choose_hairpin
   applies one per variant; traceback_hairpin relies on _INFINITY in
   invalid dpt cells to reject candidates via the downstream
   H<=0, S<=0 test. */
static void
hairpin_SH(int stem_end, int i, int k, const struct dpt_entry *const *dpt,
           const unsigned char *base_codes1, double *SH)
{
  double H = _INFINITY;
  double S = -1.0;
  switch (stem_end) {
    case 1: /* END5_1 */
      H = atpH[base_codes1[k + 1]][base_codes1[i]] + dpt[k + 1][i].H;
      S = atpS[base_codes1[k + 1]][base_codes1[i]] + dpt[k + 1][i].S;
      break;
    case 2: /* END5_2 */
      H = atpH[base_codes1[k + 2]][base_codes1[i]]
          + dangleEnthalpies5[base_codes1[i]][base_codes1[k + 2]][base_codes1[k + 1]]
          + dpt[k + 2][i].H;
      S = atpS[base_codes1[k + 2]][base_codes1[i]]
          + dangleEntropies5[base_codes1[i]][base_codes1[k + 2]][base_codes1[k + 1]]
          + dpt[k + 2][i].S;
      break;
    case 3: /* END5_3 */
      H = atpH[base_codes1[k + 1]][base_codes1[i - 1]]
          + dangleEnthalpies3[base_codes1[i - 1]][base_codes1[i]][base_codes1[k + 1]]
          + dpt[k + 1][i - 1].H;
      S = atpS[base_codes1[k + 1]][base_codes1[i - 1]]
          + dangleEntropies3[base_codes1[i - 1]][base_codes1[i]][base_codes1[k + 1]]
          + dpt[k + 1][i - 1].S;
      break;
    case 4: /* END5_4 — choose_hairpin does not use this variant if k+1
               and i are complementary; in that case k+1 and i are the
               terminal bp instead (END5_1). */
      H = atpH[base_codes1[k + 2]][base_codes1[i - 1]]
          + tstack2Enthalpies[base_codes1[i - 1]][base_codes1[i]][base_codes1[k + 2]]
                             [base_codes1[k + 1]]
          + dpt[k + 2][i - 1].H;
      S = atpS[base_codes1[k + 2]][base_codes1[i - 1]]
          + tstack2Entropies[base_codes1[i - 1]][base_codes1[i]][base_codes1[k + 2]]
                            [base_codes1[k + 1]]
          + dpt[k + 2][i - 1].S;
      break;
  }
  SH[0] = S;
  SH[1] = H;
}

/* Chooses the hairpin: prefix_S[i] and prefix_H[i] get S and H of the hairpin
   with the highest melting temperature within the bases 1..i, including its
   outer end. The last entry, [strand1_len], is the result for the sequence; its
   H is _INFINITY if there is no hairpin. conc_S is always 0 for a hairpin. */
static void
choose_hairpin(const struct dpt_entry *const *dpt, double *prefix_S, double *prefix_H,
               double conc_S, const unsigned char *base_codes1, int strand1_len)
{
  int i, k;
  /* No hairpin yet: bestTm becomes _INFINITY / -1, that is -infinity, so
     that every hairpin replaces it */
  prefix_S[0] = prefix_S[1] = -1.0;
  prefix_H[0] = prefix_H[1] = _INFINITY;

  /* The hairpin with the highest melting temperature is taken, whatever
     this temperature is. There is no test for stability at 37 C, so the
     result can be far below 37 C, as for dimers. The inside of each stem
     was already chosen by dG at 37 C, so a hairpin with another inside
     can melt a little higher. */
  double bestTm, bestS, bestH, H, S, newTm;
  double SH[2];
  for (i = 2; i <= strand1_len; i++) {
    bestTm = (prefix_H[i - 1]) / (prefix_S[i - 1] + conc_S);
    bestS = prefix_S[i - 1];
    bestH = prefix_H[i - 1];
    /* The bases 1..k stay free. The limit fits END5_1: with the last k the
       pair (k+1, i) just encloses min_hrpn_loop bases. The shorter stems of
       the other variants can then be too short; their cells hold
       _INFINITY. */
    for (k = 0; k <= i - min_hrpn_loop - 2; ++k) {
      /* END5_1: stem (k+1..i), no flanks. The pair (k+1, i) may close a
         bulge or an internal loop, so k+2 and i-1 need not pair. */
      if (is_complement[base_codes1[i]][base_codes1[k + 1]]) {
        hairpin_SH(1, i, k, dpt, base_codes1, SH);
        S = SH[0];
        H = SH[1];
        if (H <= 0 && S <= 0) {
          newTm = H / (S + conc_S);
          if (bestTm < newTm) {
            bestH = H;
            bestS = S;
            bestTm = newTm;
          }
        }
      }

      /* END5_2: stem (k+2..i) with 5' overhang at k+1 */
      if (is_complement[base_codes1[i]][base_codes1[k + 2]]) {
        hairpin_SH(2, i, k, dpt, base_codes1, SH);
        S = SH[0];
        H = SH[1];
        if (H <= 0 && S <= 0) {
          newTm = H / (S + conc_S);
          if (bestTm < newTm) {
            bestH = H;
            bestS = S;
            bestTm = newTm;
          }
        }
      }

      /* END5_3: stem (k+1..i-1) with 3' overhang at i */
      if (is_complement[base_codes1[i - 1]][base_codes1[k + 1]]) {
        hairpin_SH(3, i, k, dpt, base_codes1, SH);
        S = SH[0];
        H = SH[1];
        if (H <= 0 && S <= 0) {
          newTm = H / (S + conc_S);
          if (bestTm < newTm) {
            bestH = H;
            bestS = S;
            bestTm = newTm;
          }
        }
      }

      /* END5_4: stem (k+2..i-1) with both flanks (terminal mismatch).
         Complementary flanks are no mismatch; they pair (END5_1). */
      if (is_complement[base_codes1[i - 1]][base_codes1[k + 2]]
          && !is_complement[base_codes1[i]][base_codes1[k + 1]]) {
        hairpin_SH(4, i, k, dpt, base_codes1, SH);
        S = SH[0];
        H = SH[1];
        if (H <= 0 && S <= 0) {
          newTm = H / (S + conc_S);
          if (bestTm < newTm) {
            bestH = H;
            bestS = S;
            bestTm = newTm;
          }
        }
      }
    }
    prefix_H[i] = bestH;
    prefix_S[i] = bestS;
  }
}

static void
set_step(struct tracer *trace_step, int i, int j, int trace_table)
{
  trace_step->i = i;
  trace_step->j = j;
  trace_step->trace_table = trace_table;
}

/* Marks the base pairs of the chosen hairpin: partner[i-1] = j and
   partner[j-1] = i, counted from 1. partner must be all 0 before
   (0 = unpaired). The cells hold no references for a hairpin, so the function
   calculates the possibilities of choose_hairpin() and fill_dpt_hairpin() again
   and follows the one with the stored S and H: the terms and their order must
   be the same here and there. */
static void
traceback_hairpin(int *partner, int maxLoop, const struct dpt_entry *const *dpt, double *prefix_S,
                  double *prefix_H, double conc_S, double salt_S, const unsigned char *base_codes1,
                  int strand1_len)
{
  int i, j;
  i = j = 0;
  int ii, jj, k;
  struct tracer trace_step, trace_next_step;
  double SH[2];
  double newTm, H, S, prevTm;

  /* A step is followed by one more at most, so no stack is needed */
  set_step(&trace_next_step, strand1_len, 0, 1);
  while (trace_next_step.trace_table != -1) {
    trace_step = trace_next_step;
    trace_next_step.trace_table = -1;
    i = trace_step.i;
    j = trace_step.j;
    if (trace_step.trace_table == 1) {
      // if previous structure is the same as this one
      while (equal(prefix_S[i], prefix_S[i - 1]) && equal(prefix_H[i], prefix_H[i - 1])) {
        --i;
      }
      if (i == 0) {
        continue;
      }
      prevTm = (prefix_H[i - 1]) / (prefix_S[i - 1] + conc_S);
      for (k = 0; k <= i - min_hrpn_loop - 2; ++k) {
        /* END5_1: stem (k+1..i), no flanks */
        hairpin_SH(1, i, k, dpt, base_codes1, SH);
        S = SH[0];
        H = SH[1];
        if (H <= 0 && S <= 0) {
          newTm = H / (S + conc_S);
          if (prevTm < newTm) {
            if (equal(prefix_S[i], S) && equal(prefix_H[i], H)) {
              set_step(&trace_next_step, k + 1, i, 0);
              break;
            }
          }
        }

        /* END5_2: stem (k+2..i) with 5' overhang at k+1 */
        hairpin_SH(2, i, k, dpt, base_codes1, SH);
        S = SH[0];
        H = SH[1];
        if (H <= 0 && S <= 0) {
          newTm = H / (S + conc_S);
          if (prevTm < newTm) {
            if (equal(prefix_S[i], S) && equal(prefix_H[i], H)) {
              set_step(&trace_next_step, k + 2, i, 0);
              break;
            }
          }
        }

        /* END5_3: stem (k+1..i-1) with 3' overhang at i */
        hairpin_SH(3, i, k, dpt, base_codes1, SH);
        S = SH[0];
        H = SH[1];
        if (H <= 0 && S <= 0) {
          newTm = H / (S + conc_S);
          if (prevTm < newTm) {
            if (equal(prefix_S[i], S) && equal(prefix_H[i], H)) {
              set_step(&trace_next_step, k + 1, i - 1, 0);
              break;
            }
          }
        }

        /* END5_4: stem (k+2..i-1) with both flanks (terminal mismatch);
           not used for complementary flanks, as in choose_hairpin() */
        hairpin_SH(4, i, k, dpt, base_codes1, SH);
        S = SH[0];
        H = SH[1];
        if (H <= 0 && S <= 0 && !is_complement[base_codes1[i]][base_codes1[k + 1]]) {
          newTm = H / (S + conc_S);
          if (prevTm < newTm) {
            if (equal(prefix_S[i], S) && equal(prefix_H[i], H)) {
              set_step(&trace_next_step, k + 2, i - 1, 0);
              break;
            }
          }
        }
      }
    }
    if (trace_step.trace_table == 0) {
      partner[i - 1] = j;
      partner[j - 1] = i;
      SH[0] = -1.0;
      SH[1] = _INFINITY;
      if (equal(
              dpt[i][j].S,
              stackEntropies[base_codes1[i]][base_codes1[i + 1]][base_codes1[j]][base_codes1[j - 1]]
                  + dpt[i + 1][j - 1].S + salt_S)
          && equal(dpt[i][j].H, stackEnthalpies[base_codes1[i]][base_codes1[i + 1]][base_codes1[j]]
                                               [base_codes1[j - 1]]
                                    + dpt[i + 1][j - 1].H)) {
        set_step(&trace_next_step, i + 1, j - 1, 0);
      } else {
        /* If no (ii, jj) fits either, (i, j) closes the hairpin loop:
           trace_next_step.trace_table stays -1, and the traceback ends */
        int inner_span, trace_step_found;
        for (trace_step_found = 0, inner_span = j - i - 3;
             inner_span >= min_hrpn_loop + 1 && inner_span >= j - i - 2 - maxLoop
             && !trace_step_found;
             --inner_span) {
          for (ii = i + 1; ii < j - inner_span; ++ii) {
            jj = inner_span + ii;
            SH[0] = -1.0;
            SH[1] = _INFINITY;
            calc_bulge_internal_hairpin(i, j, ii, jj, SH, 1, maxLoop, dpt, salt_S, base_codes1);
            if (equal(dpt[i][j].S, SH[0] + dpt[ii][jj].S)
                && equal(dpt[i][j].H, SH[1] + dpt[ii][jj].H)) {
              set_step(&trace_next_step, ii, jj, 0);
              ++trace_step_found;
              break;
            }
          }
        }
      }
    }
  }
}
//=====================================================================================
// Misc helper functions
//=====================================================================================

/* Comparison functions for bsearch(). element1: the closing base pair with the
   loop between, in base_codes1. element2: a struct triloop or struct
   tetraloop. */
static int
compare_triloop_key(const void *element1, const void *element2)
{

  int i;
  const unsigned char *loop_codes = (const unsigned char *) element1;
  const struct triloop *triloop = (const struct triloop *) element2;

  for (i = 0; i < 5; ++i) {
    if (loop_codes[i] < triloop->loop_codes[i]) {
      return -1;
    } else if (loop_codes[i] > triloop->loop_codes[i]) {
      return 1;
    }
  }

  return 0;
}

static int
compare_tetraloop_key(const void *element1, const void *element2)
{
  int i;
  const unsigned char *loop_codes = (const unsigned char *) element1;
  const struct tetraloop *tetraloop = (const struct tetraloop *) element2;

  for (i = 0; i < 6; ++i) {
    if (loop_codes[i] < tetraloop->loop_codes[i]) {
      return -1;
    } else if (loop_codes[i] > tetraloop->loop_codes[i]) {
      return 1;
    }
  }

  return 0;
}

/* Returns 1 if number1 and number2 are the same except for rounding errors,
   otherwise 0. Infinite values never match: they mark structures that are not
   possible. */
static int
equal(double number1, double number2)
{
  if (!isfinite(number1) || !isfinite(number2)) {
    return 0;
  }
  return fabs(number1 - number2) < 1e-5;
}

//=====================================================================================
// Initializing functions
//=====================================================================================

/* Returns the salt correction of S for one base pair in cal/(mol K); salt_conc,
   divalent_conc and dntp_conc are in mM. Same formula as in oligotm(), so that
   a perfect duplex gets the same melting temperature. thal_check_errors() tests
   the argument of the logarithm. */
static double
saltCorrectS(double salt_conc, double divalent_conc, double dntp_conc)
{
  if (divalent_conc <= 0) {
    dntp_conc = divalent_conc;
  }
  return 0.368 * ((log((salt_conc + 120 * (sqrt(fmax(0.0, divalent_conc - dntp_conc)))) / 1000)));
}

/* Check the arguments of thal() and set *seq1_len and *seq2_len to the lengths
   of the two sequences. Returns 1 after an error, with a message in
   thal_res->msg, otherwise 0. */
static int
thal_check_errors(const unsigned char *seq1, const unsigned char *seq2, int *seq1_len,
                  int *seq2_len, const thal_args *thal_args, thal_results *thal_res)
{
  if (NULL == thal_res) {
    return 1; /* Leave it to the caller to crash */
  }
  if (seq1 == NULL) {
    strcpy(thal_res->msg, "NULL first sequence");
    return 1;
  }
  if (seq2 == NULL) {
    strcpy(thal_res->msg, "NULL second sequence");
    return 1;
  }
  *seq1_len = seq_length(seq1);
  *seq2_len = seq_length(seq2);

  if (NULL == thal_args) {
    strcpy(thal_res->msg, "NULL 'in' pointer");
    return 1;
  }

  /* The following error messages will be seen by end users and will
     not be easy to understand. */
  if (thal_args->align_type == thal_hairpin) {
    /* A hairpin uses only the first sequence */
    if (*seq1_len > THAL_MAX_ALIGN) {
      strcpy(thal_res->msg,
             "Sequence"
             " longer than " MACRO_VAL_AS_STRING(THAL_MAX_ALIGN) " for hairpin calculation");
      return 1;
    }
  } else if ((*seq1_len > THAL_MAX_ALIGN) && (*seq2_len > THAL_MAX_ALIGN)) {
    strcpy(thal_res->msg,
           "Both sequences"
           " longer than " MACRO_VAL_AS_STRING(THAL_MAX_ALIGN) " for thermodynamic alignment");
    return 1;
  }
  /* seq_length() returns -1 for INT_MAX or more characters */
  if ((*seq1_len < 0) || (*seq1_len > THAL_MAX_SEQ)) {
    strcpy(thal_res->msg, LONG_SEQ_ERR_STR(THAL_MAX_SEQ) " (1)");
    return 1;
  }
  if ((*seq2_len < 0) || (*seq2_len > THAL_MAX_SEQ)) {
    strcpy(thal_res->msg, LONG_SEQ_ERR_STR(THAL_MAX_SEQ) " (2)");
    return 1;
  }

  if ((thal_args->align_type != thal_any) && (thal_args->align_type != thal_end1)
      && (thal_args->align_type != thal_end2) && (thal_args->align_type != thal_hairpin)) {
    strcpy(thal_res->msg, "Illegal type");
    return 1;
  }
  /* The loop tables have 30 entries */
  if ((thal_args->maxLoop < MIN_LOOP) || (thal_args->maxLoop > MAX_LOOP)) {
    strcpy(thal_res->msg, "Illegal maxLoop (must be 0 to 30)");
    return 1;
  }
  /* thal() takes the logarithm of the DNA concentration, except for
     hairpins */
  if ((thal_args->align_type != thal_hairpin) && !(thal_args->dna_conc > 0.0)) {
    strcpy(thal_res->msg, "DNA concentration must be > 0");
    return 1;
  }
  /* saltCorrectS() takes the logarithm of this value */
  if (!isfinite(thal_args->salt_conc) || !isfinite(thal_args->divalent_conc)
      || !isfinite(thal_args->dntp_conc)
      || thal_args->salt_conc
                 + 120.0
                       * sqrt(
                           fmax(0.0, thal_args->divalent_conc
                                         - (thal_args->divalent_conc <= 0 ? thal_args->divalent_conc
                                                                          : thal_args->dntp_conc)))
             <= 0.0) {
    strcpy(thal_res->msg, "Salt concentration too low for the salt correction");
    return 1;
  }
  if (seq1 && '\0' == *seq1) {
    strcpy(thal_res->msg, "Empty first sequence");
    thal_res->tm = 0.0;
    return 1;
  }
  if (seq2 && '\0' == *seq2) {
    strcpy(thal_res->msg, "Empty second sequence");
    thal_res->tm = 0.0;
    return 1;
  }
  if (0 == *seq1_len) {
    thal_res->tm = 0.0;
    return 1;
  }
  if (0 == *seq2_len) {
    thal_res->tm = 0.0;
    return 1;
  }
  return 0;
}

/* Set default args */
void
set_thal_default_args(thal_args *thal_args)
{
  memset(thal_args, 0, sizeof(*thal_args));
  thal_args->align_type = thal_any;
  thal_args->maxLoop = MAX_LOOP;
  thal_args->salt_conc = 50;         /* mM */
  thal_args->divalent_conc = 1.5;    /* mM, as in primer3_core and oligotm */
  thal_args->dntp_conc = 0.6;        /* mM */
  thal_args->dna_conc = 50;          /* nM */
  thal_args->temp_kelvin = TEMP_37C; /* Kelvin */
  thal_args->dimer = 1;              /* by default dimer structure is calculated */
  thal_args->dmso_conc = 0.0;        /* percent */
  thal_args->dmso_fact = 0.6;        /* as PRIMER_DMSO_FACTOR in primer3_core */
  thal_args->formamide_conc = 0.0;   /* mol/l */
}

/* Set default args for oligo */
void
set_thal_oligo_default_args(thal_args *thal_args)
{
  memset(thal_args, 0, sizeof(*thal_args));
  thal_args->align_type = thal_any;
  thal_args->maxLoop = MAX_LOOP;
  thal_args->salt_conc = 50;         /* mM */
  thal_args->divalent_conc = 1.5;    /* mM, as in primer3_core */
  thal_args->dntp_conc = 0.6;        /* mM */
  thal_args->dna_conc = 50;          /* nM */
  thal_args->temp_kelvin = TEMP_37C; /* Kelvin */
  thal_args->dimer = 1;              /* by default dimer structure is calculated */
  thal_args->dmso_conc = 0.0;        /* percent */
  thal_args->dmso_fact = 0.6;        /* as PRIMER_DMSO_FACTOR in primer3_core */
  thal_args->formamide_conc = 0.0;   /* mol/l */
}

/* Correction of the melting temperature (C) of a structure for DMSO and
   formamide, as oligotm() corrects the Tm of an oligo. The formamide
   term needs a GC fraction: here that of the paired bases, the bases
   strand1[k] with partner[k] != 0. Only complementary bases pair, so a pair
   is a GC pair if its base is G or C. */
static double
tm_correction(const thal_args *thal_args, const unsigned char *strand1, const int *partner,
              int strand1_len)
{
  double tm_corr = 0.0;

  if (thal_args->dmso_conc != 0.0) {
    tm_corr -= thal_args->dmso_conc * thal_args->dmso_fact;
  }
  if (thal_args->formamide_conc != 0.0) {
    int num_paired = 0;
    int num_gc = 0;
    double gc_fraction = 0.0;
    for (int k = 0; k < strand1_len; k++) {
      if (partner[k] != 0) {
        num_paired++;
        if (strand1[k] == 'G' || strand1[k] == 'C') {
          num_gc++;
        }
      }
    }
    if (num_paired > 0) {
      gc_fraction = (double) num_gc / num_paired;
    }
    tm_corr += (0.453 * gc_fraction - 2.88) * thal_args->formamide_conc;
  }
  return tm_corr;
}

/* Return 1 if seq is equal to its reverse complement, 0 otherwise; see
   is_self_complementary() in oligotm.h */
static int
thal_is_self_complementary(const unsigned char *seq)
{
  char base_from_start;
  char base_from_end;
  const unsigned char *base_from_end_ptr = seq;
  int i = 0;
  int seq_len = seq_length(seq);
  int half_len = seq_len / 2;
  if (seq_len % 2 == 1) {
    return 0;
  }
  base_from_end_ptr += seq_len;
  base_from_end_ptr--;
  while (i < half_len) {
    i++;
    base_from_start = toupper(*seq);
    base_from_end = toupper(*base_from_end_ptr);
    /* Only Watson-Crick pairs count; an N (or any other character)
       may be any base, so the sequence is not known to be symmetric */
    if (!((base_from_start == 'A' && base_from_end == 'T')
          || (base_from_start == 'T' && base_from_end == 'A')
          || (base_from_start == 'C' && base_from_end == 'G')
          || (base_from_start == 'G' && base_from_end == 'C'))) {
      return 0;
    }
    seq++;
    base_from_end_ptr--;
  }
  return 1;
}

static struct dpt_entry **
allocate_dpt(int num_rows, int num_columns, jmp_buf _jmp_buf, thal_results *thal_res)
{
  // Add one to each dimension due to the way the DPT is indexed
  // Row i=0 and column j=0 are never used, but the wasted memory is negligible
  struct dpt_entry *cells = (struct dpt_entry *) thal_malloc(
      sizeof(struct dpt_entry) * (num_rows + 1) * (num_columns + 1), _jmp_buf, thal_res);
  struct dpt_entry **dpt = (struct dpt_entry **) thal_malloc(
      sizeof(struct dpt_entry *) * (num_rows + 1), _jmp_buf, thal_res);
  for (int i = 0; i < num_rows + 1; i++) {
    dpt[i] = &cells[i * (num_columns + 1)];
  }
  /* Mark all cells as not calculated, only for the dumps of thal_trace.c:
     the calculation writes every cell before it reads it */
  for (int i = 0; i <= num_rows; ++i) {
    for (int j = 0; j <= num_columns; ++j) {
      dpt[i][j].H = NAN;
      dpt[i][j].S = NAN;
      dpt[i][j].prev_i = -2; /* -2 = unvisited; -1 = visited, no predecessor */
      dpt[i][j].prev_j = -2;
    }
  }
  return dpt;
}

//=====================================================================================
// Functions for string manipulation
//=====================================================================================

unsigned char
base2int(char base)
{
  switch (base) {
    case 'A':
    case '0': return 0;
    case 'C':
    case '1': return 1;
    case 'G':
    case '2': return 2;
    case 'T':
    case '3': return 3;
  }
  return 4;
}
static void
reverse(unsigned char *seq)
{
  int i, j;
  char saved_base;
  for (i = 0, j = seq_length(seq) - 1; i < j; i++, j--) {
    saved_base = seq[i];
    seq[i] = seq[j];
    seq[j] = saved_base;
  }
}

/* strlen() for unsigned char; -1 for INT_MAX or more characters */
static int
seq_length(const unsigned char *seq)
{
  int i = 0;
  while (*(seq++)) {
    i++;
    if (i == INT_MAX) {
      return -1;
    }
  }
  return i;
}

/* get_thermodynamic_values, destroy_thal_structures, and all parameter
   file loaders live in thal_params.c. */
