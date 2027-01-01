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
   - numSeq1, numSeq2 and dpt count the bases from 1;
   - sequence 2 of a dimer is reversed (3' to 5'), so that paired bases face
     each other;
   - S is in cal/(mol K), H in cal/mol; EntropyEnthalpy (SH in the callers)
     returns S in [0] and H in [1];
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

#define STR(X) #X
#define LONG_SEQ_ERR_STR(MAX_LEN) "Target sequence length > maximum allowed (" STR(MAX_LEN) ") in thermodynamic alignment"
#define XSTR(X) STR(X)

/* file-private constants */
static const int min_hrpn_loop = 3;
static const double R = 1.987; /* cal/Kmol, as in SantaLucia (1998) and oligotm() */
/* Asymmetry of an internal loop: 0.3 kcal/mol at 37 C for each base that one
   side has more than the other, all of it in the entropy */
static const double ILAS = (-300 / 310.15); /* cal/(mol K) */
static const double ILAH = 0.0; /* cal/mol */
static const double dplx_init_H_dimer = 200;
/* Duplex initiation of SantaLucia (1998): 0.1 kcal/mol and -2.8 cal/(mol K)
   for each terminal G-C pair, 2.3 kcal/mol and 4.1 cal/(mol K) for each
   terminal A-T pair. Written as one initiation (dH 200, dS -5.6) plus the
   terminal AT penalty AT_H/AT_S (2200, 6.9; thal_params.c) for each A-T
   end, which gives the same values. SantaLucia and Hicks (2004) use -5.7. */
static const double dplx_init_S_dimer = -5.6;
static const int is_complement[5][5] = { /* watson-crick bp -> 1; else 0 */
     {0, 0, 0, 1, 0}, /* A, C, G, T, N */
     {0, 0, 1, 0, 0},
     {0, 1, 0, 0, 0},
     {1, 0, 0, 0, 0},
     {0, 0, 0, 0, 0}};

/* constants exported through thal_internal.h */
/* Start value of S in the cells of a hairpin whose bases can pair. With H =
   0, dG is about +1,000,000 cal/mol at 37 C, so the first structure replaces
   it. thal_trace.c recognizes these cells by this value. */
const double MinEntropy = -3224.0;
const double ABSOLUTE_ZERO = 273.15;
const double TEMP_KELVIN = 310.15;
/* MAX_LOOP / MIN_LOOP are exported through thal.h */
const int MAX_LOOP = 30;
const int MIN_LOOP = 0;

/* One step of traceback_monomer */
struct tracer {
   int i;
   int j;
   int mtrx; /* 0 = stem (dpt), 1 = prefix (send5/hend5), -1 = no step */
};


//=====================================================================================
//Functions for dimer calculation
//=====================================================================================
static void fillMatrix_dimer(int maxLoop, struct dpt_entry **dpt, double salt_S,
                                 const unsigned char *numSeq1, const unsigned char *numSeq2, int oligo1_len,
                                 int oligo2_len, thal_results* o);
static void calc_bulge_internal_dimer(int ii, int jj, int i, int j, double* EntropyEnthalpy,
                                 const struct dpt_entry* const *dpt, double salt_S,
                                 const unsigned char *numSeq1, const unsigned char *numSeq2);
static void traceback_dimer(int i, int j, int* ps1, int* ps2, const struct dpt_entry* const *dpt);
static void LSH(int i, int j, double* EntropyEnthalpy,
               const unsigned char *numSeq1, const unsigned char *numSeq2);

static void RSH(int i, int j, double* EntropyEnthalpy,
               const unsigned char *numSeq1, const unsigned char *numSeq2);

//=====================================================================================
//Functions for hairpin calculation
//=====================================================================================
static void initMatrix_monomer(struct dpt_entry **dpt, const unsigned char *numSeq1,
                              int oligo1_len);
static void fillMatrix_monomer(int maxLoop, struct dpt_entry **dpt, double salt_S,
                              const unsigned char *numSeq1, int oligo1_len, thal_results* o);
static void calc_bulge_internal_monomer(int ii, int jj, int i, int j, double* EntropyEnthalpy, int traceback, int maxLoop,
                                    const struct dpt_entry* const *dpt, double salt_S,
                                    const unsigned char *numSeq1);
static void calc_terminal_bp(const struct dpt_entry* const *dpt, double *send5, double *hend5,
                              double RC, const unsigned char *numSeq1, int oligo1_len);
/* (S, H) for one of the four exterior-loop attachment patterns
   END5_1..END5_4; shared between calc_terminal_bp and traceback_monomer */
static void end5_candidate(int variant, int i, int k,
                           const struct dpt_entry* const *dpt,
                           const unsigned char *numSeq1,
                           double *EntropyEnthalpy);
static void calc_hairpin(int i, int j, double* EntropyEnthalpy, const struct dpt_entry* const *dpt,
                        const unsigned char *numSeq1, int oligo1_len);
static void set_step(struct tracer *step, int i, int j, int mtrx);
static void traceback_monomer(int*, int, const struct dpt_entry* const *dpt, double *send5, double *hend5, double RC,
                              double salt_S, const unsigned char *numSeq1, int oligo1_len);

/* drawDimer / drawHairpin are declared in thal_internal.h (defined in thal_draw.c) */

//=====================================================================================
//Misc helper functions
//=====================================================================================
static int comp3loop(const void*, const void*);
static int comp4loop(const void*, const void*);
static int equal(double a, double b);

//=====================================================================================
//Initializing functions
//=====================================================================================
static int symmetry_thermo(const unsigned char* seq);
static double saltCorrectS(double mv, double dv, double dntp); /* SantaLucia-style salt correction */
static int thal_check_errors(const unsigned char *oligo_f, const unsigned char *oligo_r, int *len_f, int *len_r, const thal_args *a, thal_results *o);
static double tm_correction(const thal_args *a, const unsigned char *seq,
                            const int *pairs, int len); /* DMSO and formamide */

//=====================================================================================
//Functions for allocating memory
//=====================================================================================
/* thal_calloc/malloc/realloc live in thal_util.c (declared in thal_internal.h) */
static struct dpt_entry **allocate_DPT(int oligo1_len, int oligo2_len, jmp_buf _jmp_buf, thal_results *o);

//=====================================================================================
//Functions for string manipulation
//=====================================================================================
static int length_unsig_char(const unsigned char * str); /* returns length of unsigned char; to avoid warnings while compiling */
/* str2int — declared in thal_internal.h (shared with thal_params.c) */
static void reverse(unsigned char *s);

/* Parameter file loaders (readDouble, readParamFile, readLoop, readTLoop,
   get*, tableStart*) live in thal_params.c.  Output-formatting helpers
   (strcatc, save_append_*) live in thal_draw.c.  Anything called from
   here is declared in thal_internal.h. */

/* central method: execute all sub-methods for calculating secondary
   structure for dimer or for monomer */
void 
thal(const unsigned char *oligo_f, 
     const unsigned char *oligo_r, 
     const thal_args *a,
     const thal_mode mode,
     thal_results *o)
{
   int len_f, len_r;
   jmp_buf _jmp_buf;
   double RC;
   double sym_dS = 0.0; /* symmetry correction of the entropy */
   int oligo1_len;
   int oligo2_len;

   unsigned char *numSeq1 = NULL;
   unsigned char *numSeq2 = NULL;
   unsigned char *oligo1 = NULL;
   unsigned char *oligo2 = NULL;
   struct dpt_entry **dpt = NULL;
   if (NULL == o) return; /* Leave it to the caller to crash */
   strcpy(o->msg, "");
   o->temp = THAL_ERROR_SCORE;
   /* These values stay if there is no structure */
   o->dg = 0.0;
   o->ds = 0.0;
   o->dh = 0.0;
   o->align_end_1 = -1;
   o->align_end_2 = -1;
   /* Set only if a structure is drawn (THL_STRUCT); NULL on every other
      return, also after an error. The caller frees it. */
   o->sec_struct = NULL;
   o->num_blocks = 0;
   errno = 0; 

   if (setjmp(_jmp_buf) != 0) {
     /* If we get here, that means we returned via a longjmp.  In this
        case errno might be ENOMEM, but not necessarily; free() must not
        change it. */
     int jump_errno = errno;
     thal_free_blocks(o);
     errno = jump_errno;
     o->temp = THAL_ERROR_SCORE;
     return;
   }

   if(thal_check_errors(oligo_f, oligo_r, &len_f, &len_r, a, o))
      return;

   /* oligo1 and oligo2 are copies of the input. thal_end2 (3) is calculated
      like thal_end1 with exchanged sequences: from here on oligo1 is then the
      second sequence, also in align_end_1 and in the drawing. */
   if(a->type!=3) {
      oligo1 = (unsigned char*) thal_malloc((len_f + 1) * sizeof(unsigned char), _jmp_buf, o);
      oligo2 = (unsigned char*) thal_malloc((len_r + 1) * sizeof(unsigned char), _jmp_buf, o);
      strcpy((char*)oligo1,(const char*)oligo_f);
      strcpy((char*)oligo2,(const char*)oligo_r);
   } else  {
      oligo1 = (unsigned char*) thal_malloc((len_r + 1) * sizeof(unsigned char), _jmp_buf, o);
      oligo2 = (unsigned char*) thal_malloc((len_f + 1) * sizeof(unsigned char), _jmp_buf, o);
      strcpy((char*)oligo1,(const char*)oligo_r);
      strcpy((char*)oligo2,(const char*)oligo_f);
   }
   oligo1_len = length_unsig_char(oligo1);
   oligo2_len = length_unsig_char(oligo2);
   for(int i = 0; i < oligo1_len; i++) oligo1[i] = toupper(oligo1[i]);
   for(int i = 0; i < oligo2_len; i++) oligo2[i] = toupper(oligo2[i]);
   /*** INIT values for unimolecular and bimolecular structures ***/
   if (a->type==4) { /* unimolecular folding */
      RC=0;
   } else  {
      /* hybridization of two oligos. A self-complementary oligo paired
         with itself gets the terms of SantaLucia (1998) for symmetric
         duplexes, as in oligotm(): R*ln(c) instead of R*ln(c/4) and the
         symmetry correction of the entropy. Two different palindromes
         are two different molecules and get the normal terms.
         Strictly, ln(c) applies to any two identical molecules, also
         to the self-dimer of a non-palindromic oligo; this is not done
         to stay consistent with oligotm(). */
      if(symmetry_thermo(oligo1)
         && strcmp((const char*)oligo1, (const char*)oligo2) == 0) {
         RC = R  * log(a->dna_conc/1000000000.0);
         sym_dS = -1.4;
      } else {
         RC = R  * log(a->dna_conc/4000000000.0);
      }
      reverse(oligo2); /* REVERSE oligo2, so it goes to dpt 3'->5' direction */
   }
   /* convert nucleotides to numbers */
   numSeq1 = (unsigned char*) thal_malloc(oligo1_len + 2, _jmp_buf, o);
   numSeq2 = (unsigned char*) thal_malloc(oligo2_len + 2, _jmp_buf, o);

   //Allocate Dynamic Programming Table
   /* A hairpin uses only oligo1 and indexes dpt up to
      [oligo1_len][oligo1_len], whatever the second sequence is */
   if (a->type == thal_hairpin) {
      dpt = allocate_DPT(oligo1_len, oligo1_len, _jmp_buf, o);
   } else {
      dpt = allocate_DPT(oligo1_len, oligo2_len, _jmp_buf, o);
   }

   for(int i = 1; i <= oligo1_len; ++i) numSeq1[i] = str2int(oligo1[i - 1]);
   for(int i = 1; i <= oligo2_len; ++i) numSeq2[i] = str2int(oligo2[i - 1]);
   /* An N before the first and after the last base, so that LSH() and RSH()
      can look at the neighbors of every base. An N pairs with nothing. */
   numSeq1[0] = numSeq1[oligo1_len + 1] = numSeq2[0] = numSeq2[oligo2_len + 1] = 4;

   if (a->type==4) { /* calculate structure of monomer */
      double mh, ms;
      /* The salt correction of the entropy is part of the DP: every base
         pair after the first one of a stem gets it. So the structure is
         chosen for the given salt conditions and ms needs no correction
         afterwards. */
      double salt_S = saltCorrectS(a->mv, a->dv, a->dntp);
      double *hend5 = (double*) thal_malloc((oligo1_len + 1) * sizeof(double), _jmp_buf, o);
      double *send5 = (double*) thal_malloc((oligo1_len + 1) * sizeof(double), _jmp_buf, o);
      int *bp = (int*) thal_calloc(oligo1_len, sizeof(int), _jmp_buf, o);
      initMatrix_monomer(dpt, numSeq1, oligo1_len);
      fillMatrix_monomer(a->maxLoop, dpt, salt_S, numSeq1, oligo1_len, o);
      calc_terminal_bp((const struct dpt_entry **)dpt, send5, hend5, RC, numSeq1, oligo1_len);
      send5_dump(send5, hend5, oligo1_len, "after calc_terminal_bp");
      mh = hend5[oligo1_len];
      ms = send5[oligo1_len];
      for (int i = 0; i < oligo1_len; ++i) bp[i] = 0;
      if(isFinite(mh)) {
        traceback_monomer(bp, a->maxLoop, (const struct dpt_entry **) dpt,
                          send5, hend5, RC, salt_S, numSeq1, oligo1_len);
        /* bp marks both bases of each pair */
        double tm_corr = tm_correction(a, oligo1, bp, oligo1_len);
        /* Also stores temp, dg, ds and dh in o, so it is called in every
           mode */
        o->sec_struct=drawHairpin(bp, mh, ms, mode, a->temp, tm_corr,
                                  oligo1, oligo2, oligo1_len, oligo2_len,
                                  _jmp_buf, o);
      } else if((mode != THL_FAST) && (mode != THL_DEBUG_F) && (mode != THL_STRUCT)) {
        fputs("No secondary structure could be calculated\n",stderr);
      }

      /* temp still has its start value THAL_ERROR_SCORE, but there is no
         message: no hairpin was found, which is not an error */
      if(o->temp==-_INFINITY && (!strcmp(o->msg, ""))) o->temp=0.0;
      thal_free_blocks(o);
      dpt_dump_close();
      return;
   } else if(a->type!=4) { /* Hybridization of two molecules */
      int bestI;
      int bestJ;
      double G1, bestG;
      double SH[2];
      int i, j;
      int *ps1, *ps2;
      /* As for the hairpin, the salt correction of the entropy is part of
         the DP: every base pair after the first one gets it. So the
         structure with the lowest free energy is chosen for the given
         salt conditions and o->ds needs no correction afterwards. */
      double salt_S = saltCorrectS(a->mv, a->dv, a->dntp);
      ps1 = (int*) thal_calloc(oligo1_len, sizeof(int), _jmp_buf, o);
      ps2 = (int*) thal_calloc(oligo2_len, sizeof(int), _jmp_buf, o);
      fillMatrix_dimer(a->maxLoop, dpt, salt_S, numSeq1, numSeq2, oligo1_len, oligo2_len, o);
      /* calculate terminal basepairs */
      bestI = bestJ = 1; 
      G1 = bestG = _INFINITY;

      if(a->type==1)
         i = 1;
      else
         i = oligo1_len; //thal_end1: oligo1 3' end must be part of terminal pair

      for (; i <= oligo1_len; i++) {
         for (j = 1; j <= oligo2_len; j++) {
            if(is_complement[numSeq1[i]][numSeq2[j]]){
               RSH(i, j, SH, numSeq1, numSeq2);
               G1 = (dpt[i][j].h+ SH[1] + dplx_init_H_dimer) - TEMP_KELVIN*(dpt[i][j].s + SH[0] + dplx_init_S_dimer);  
               if(G1<bestG){
                  bestG = G1;
                  bestI = i;
                  bestJ = j;
               }
            }
         }
      }

      /* tracebacking; bestG stays infinite if no terminal pair was
         found (for END1/END2: none with the required 3' end) */
      if(isFinite(bestG)){
         RSH(bestI, bestJ, SH, numSeq1, numSeq2);
         traceback_dimer(bestI, bestJ, ps1, ps2, (const struct dpt_entry **)dpt);
         o->dh = dpt[bestI][bestJ].h+ SH[1] + dplx_init_H_dimer;
         o->ds = (dpt[bestI][bestJ].s + SH[0] + dplx_init_S_dimer) + sym_dS;
         o->dg = (o->dh) - (a->temp * o->ds);
         if (o->dh >= 0.0 || (o->ds + RC) >= 0.0) {
            /* Never forms: the formula would give a temperature below
               absolute zero. Same result as without a structure. */
            o->temp = 0.0;
            o->dg = 0.0;
            o->ds = 0.0;
            o->dh = 0.0;
         } else {
            o->temp = ((o->dh) / (o->ds + RC)) - ABSOLUTE_ZERO;
            /* ps1 marks the bases of oligo1 that pair with oligo2; before
               drawDimer(), so that the drawing shows the corrected Tm */
            double tm_corr = tm_correction(a, oligo1, ps1, oligo1_len);
            if (tm_corr != 0.0) {
               o->temp += tm_corr;
            }
            o->align_end_1=bestI;
            o->align_end_2=bestJ;
            if (mode != THL_FAST) {
               o->sec_struct=drawDimer(ps1, ps2, mode, a->temp, oligo1, oligo2, oligo1_len, oligo2_len, _jmp_buf, o);
            }
         }
      } else  {
         o->temp = 0.0;
      }
      thal_free_blocks(o);
      dpt_dump_close();
      return;
   }
   dpt_dump_close();
   return;
}
/*** END thal() ***/

//=====================================================================================
//Functions for dimer calculation
//=====================================================================================

/* Fills dpt for a dimer: each cell gets S and H of the most stable structure
   at 37 C that ends with the pair (i, j), and in tb_i and tb_j the pair
   before it (-1 if (i, j) is the first one). The right end and the initiation
   are missing; thal() adds them. */
static void fillMatrix_dimer(int maxLoop, struct dpt_entry **dpt, double salt_S,
                                 const unsigned char *numSeq1, const unsigned char *numSeq2, int oligo1_len,
                                 int oligo2_len, thal_results* o)
{
   int d, i, j, ii, jj;
   double SH[2];
   double saved_RSH[2];
   double bestG, newG;

   for (i = 1; i <= oligo1_len; ++i) {
      for (j = 1; j <= oligo2_len; ++j) {
         dpt[i][j].tb_i = -1;
         dpt[i][j].tb_j = -1;
         if(!is_complement[numSeq1[i]][numSeq2[j]]){
            dpt[i][j].h = _INFINITY;
            dpt[i][j].s = -1.0;
         } else {
            LSH(i, j, SH, numSeq1, numSeq2);
            dpt[i][j].s = SH[0];
            dpt[i][j].h = SH[1];
            if (i > 1 && j > 1){
               RSH(i, j, SH, numSeq1, numSeq2);
               saved_RSH[0] = SH[0];
               saved_RSH[1] = SH[1];

               if(is_complement[numSeq1[i-1]][numSeq2[j-1]]){
                  /* salt_S: the pair (i,j) is one more base pair of the duplex */
                  double ext_s = dpt[i-1][j-1].s + stackEntropies[numSeq1[i-1]][numSeq1[i]][numSeq2[j-1]][numSeq2[j]] + salt_S;
                  double ext_h = dpt[i-1][j-1].h + stackEnthalpies[numSeq1[i-1]][numSeq1[i]][numSeq2[j-1]][numSeq2[j]];
                  /* At low salt a stack can be unfavorable: extend the helix
                     only if that is more stable than a helix starting here */
                  if (ext_h - TEMP_KELVIN * ext_s < dpt[i][j].h - TEMP_KELVIN * dpt[i][j].s) {
                     dpt[i][j].s = ext_s;
                     dpt[i][j].h = ext_h;
                     dpt[i][j].tb_i = i-1;
                     dpt[i][j].tb_j = j-1;
                  }
               }
               bestG = dpt[i][j].h + saved_RSH[1] - TEMP_KELVIN * (dpt[i][j].s + saved_RSH[0]);
               /* Loops: d = (i - ii) + (j - jj), so d - 2 bases are unpaired;
                  d = 2 is the stack above. For each d, all pairs (ii, jj)
                  inside the table are tried. saved_RSH is the same for all of
                  them and does not change the choice. */
               for(d = 3; d <= maxLoop + 2; d++) {
                  ii = i - 1;
                  jj = - ii - d + (j + i);
                  if (jj < 1) {
                     ii += jj-1;
                     jj = 1;
                  }
                  for (; ii > 0 && jj < j; --ii, ++jj) {
                     if(is_complement[numSeq1[ii]][numSeq2[jj]]){
                        calc_bulge_internal_dimer(ii, jj, i, j, SH, (const struct dpt_entry **)dpt, salt_S, numSeq1, numSeq2);
                        newG = SH[1]+saved_RSH[1] -TEMP_KELVIN*(SH[0]+saved_RSH[0]);
                        if(newG < bestG ) {
                           bestG = newG;
                           /* The same values except for rounding: keep the
                              pair that was found first, so that rounding does
                              not choose between equal structures */
                           if(!(equal(dpt[i][j].h, SH[1]) && equal(dpt[i][j].s, SH[0]))){
                              dpt[i][j].tb_i = ii;
                              dpt[i][j].tb_j = jj;
                           }
                           dpt[i][j].h = SH[1];
                           dpt[i][j].s = SH[0];
                        }
                     }
                  }
               }
            } /* if */
         }
      } /* for */
      {
         char _lbl[64];
         snprintf(_lbl, sizeof _lbl, "fillMatrix_dimer after row i=%d", i);
         dpt_dump(dpt, oligo1_len, oligo2_len, 0, _lbl);
      }
   } /* for */
}

/* Calculates S and H of a dimer that ends with the pair given second and has
   a bulge or an internal loop between it and the pair given first: the cell
   of the first pair, the loop and the salt correction for the second pair,
   without the right end. H is _INFINITY if the loop is not allowed. Same
   energy rules as in calc_bulge_internal_monomer(): change both together. */
static void 
calc_bulge_internal_dimer(int i, int j, int ii, int jj, double* EntropyEnthalpy,
                        const struct dpt_entry* const *dpt, double salt_S,
                        const unsigned char *numSeq1, const unsigned char *numSeq2)
{
   int loopSize1, loopSize2, loopSize;
   double S,H;
   S = -1.0;
   H = _INFINITY;
   loopSize1 = ii - i - 1;
   loopSize2 = jj - j - 1;
   loopSize = loopSize1 + loopSize2-1;
   if(loopSize1 == 0 || loopSize2 == 0) { /* only bulges have to be considered */
      //bulge loop of size one is treated differently. the intervening nn-pair must be added
      if(loopSize2 == 1 || loopSize1 == 1) {
         H = bulgeLoopEnthalpies[loopSize] +
             stackEnthalpies[numSeq1[i]][numSeq1[ii]][numSeq2[j]][numSeq2[jj]];
         S = bulgeLoopEntropies[loopSize] +
             stackEntropies[numSeq1[i]][numSeq1[ii]][numSeq2[j]][numSeq2[jj]];
      } else { /* we have _not_ implemented Jacobson-Stockmayer equation; the maximum bulgeloop size is 30 */
         H = bulgeLoopEnthalpies[loopSize] + atpH[numSeq1[i]][numSeq2[j]] + atpH[numSeq1[ii]][numSeq2[jj]];
         S = bulgeLoopEntropies[loopSize] + atpS[numSeq1[i]][numSeq2[j]] + atpS[numSeq1[ii]][numSeq2[jj]];
      }
   } else if (loopSize1 == 1 && loopSize2 == 1) {
      S = stackint2Entropies[numSeq1[i]][numSeq1[i+1]][numSeq2[j]][numSeq2[j+1]] +
          stackint2Entropies[numSeq2[jj]][numSeq2[jj-1]][numSeq1[ii]][numSeq1[ii-1]];
      H = stackint2Enthalpies[numSeq1[i]][numSeq1[i+1]][numSeq2[j]][numSeq2[j+1]] +
          stackint2Enthalpies[numSeq2[jj]][numSeq2[jj-1]][numSeq1[ii]][numSeq1[ii-1]];
   } else { /* only internal loops */
      /* Internal loop: count it only if both closing pairs are followed by a
         mismatch. A complementary neighbor would pair and is no first
         mismatch of the loop. tstack2 also has values for complementary
         neighbors, which must not be used here. i,j and ii,jj are known to be
         complementary at this point, so only the neighbors are checked. */
      if((!is_complement[numSeq1[ii-1]][numSeq2[jj-1]]) && (!is_complement[numSeq1[i+1]][numSeq2[j+1]])){
         H = interiorLoopEnthalpies[loopSize] + tstack2Enthalpies[numSeq1[i]][numSeq1[i+1]][numSeq2[j]][numSeq2[j+1]] +
             tstack2Enthalpies[numSeq2[jj]][numSeq2[jj-1]][numSeq1[ii]][numSeq1[ii-1]] +
             (ILAH * abs(loopSize1 - loopSize2));
         S = interiorLoopEntropies[loopSize] + tstack2Entropies[numSeq1[i]][numSeq1[i+1]][numSeq2[j]][numSeq2[j+1]] +
             tstack2Entropies[numSeq2[jj]][numSeq2[jj-1]][numSeq1[ii]][numSeq1[ii-1]] + 
             (ILAS * abs(loopSize1 - loopSize2));
      }
   }
   /* salt_S: the pair (ii,jj) is one more base pair of the duplex */
   EntropyEnthalpy[0] = S + dpt[i][j].s + salt_S;
   EntropyEnthalpy[1] = H + dpt[i][j].h;
   return;
}

/* Marks the base pairs of the dimer that ends with the pair (i, j): ps1[i-1]
   = j and ps2[j-1] = i for each pair, counted from 1. Follows tb_i and tb_j
   to the first pair (-1). ps1 and ps2 must be all 0 before (0 = unpaired). */
static void 
traceback_dimer(int i, int j, int* ps1, int* ps2, const struct dpt_entry* const *dpt)
{
   int tmp_i;
   ps1[i-1] = j;
   ps2[j-1] = i;
   while(dpt[i][j].tb_i >= 0){
      tmp_i = dpt[i][j].tb_i;
      j = dpt[i][j].tb_j;
      i = tmp_i;
      ps1[i-1] = j;
      ps2[j-1] = i;
   }
}

/* Calculates S and H of the left end of a dimer whose first base pair is (i,
   j): the AT penalty and, if it stabilizes the end at 37 C, one term for the
   neighbors i-1 and j-1. Left is towards the 5' end of sequence 1. Does not
   check that i and j can pair. RSH() follows the same rules: change both
   together. */
static void 
LSH(int i, int j, double* EntropyEnthalpy, const unsigned char *numSeq1, const unsigned char *numSeq2)
{
   double S1, H1, G1;
   double S2, H2, G2;
   double S3, H3, S5, H5;

   /* A helix end gets at most one end term: the terminal mismatch or one
      dangling end, as in end5_candidate() for hairpins. The variants are
      compared by their free energy at 37 C, as the rest of the dimer DP
      does. All of them include the AT penalty of the terminal pair. */

   /* Terminal mismatch */
   S1 = atpS[numSeq1[i]][numSeq2[j]] + tstack2Entropies[numSeq2[j]][numSeq2[j-1]][numSeq1[i]][numSeq1[i-1]];
   H1 = atpH[numSeq1[i]][numSeq2[j]] + tstack2Enthalpies[numSeq2[j]][numSeq2[j-1]][numSeq1[i]][numSeq1[i-1]];
   G1 = H1 - TEMP_KELVIN*S1;

   if(!is_complement[numSeq1[i-1]][numSeq2[j-1]]){
      /* Dangling end */
      S2 = atpS[numSeq1[i]][numSeq2[j]];
      H2 = atpH[numSeq1[i]][numSeq2[j]];
      /* 4 = N, also before the first base: only the base of the other strand
         dangles */
      if ((numSeq1[i-1] == 4)){
         S2 += dangleEntropies3[numSeq2[j]][numSeq2[j - 1]][numSeq1[i]];
         H2 += dangleEnthalpies3[numSeq2[j]][numSeq2[j - 1]][numSeq1[i]];
      } else if ((numSeq2[j-1] == 4)){
         S2 += dangleEntropies5[numSeq2[j]][numSeq1[i]][numSeq1[i - 1]];
         H2 += dangleEnthalpies5[numSeq2[j]][numSeq1[i]][numSeq1[i - 1]];
      } else {
         /* Both strands go on: only the more stable of the two dangling
            ends counts, not their sum */
         S3 = dangleEntropies3[numSeq2[j]][numSeq2[j - 1]][numSeq1[i]];
         H3 = dangleEnthalpies3[numSeq2[j]][numSeq2[j - 1]][numSeq1[i]];
         S5 = dangleEntropies5[numSeq2[j]][numSeq1[i]][numSeq1[i - 1]];
         H5 = dangleEnthalpies5[numSeq2[j]][numSeq1[i]][numSeq1[i - 1]];
         if (H3 - TEMP_KELVIN*S3 < H5 - TEMP_KELVIN*S5) {
            S2 += S3;
            H2 += H3;
         } else {
            S2 += S5;
            H2 += H5;
         }
      }
      G2 = H2 - TEMP_KELVIN*S2;
      if (G2 < G1) {
         S1 = S2;
         H1 = H2;
         G1 = G2;
      }
   } else {
      /* Complementary neighbors would pair: no end term */
      G1 = _INFINITY;
   }

   /* No end term: an end term counts only if it stabilizes at 37 C */
   S2 = atpS[numSeq1[i]][numSeq2[j]];
   H2 = atpH[numSeq1[i]][numSeq2[j]];
   G2 = H2 - TEMP_KELVIN*S2;
   if (G1 < G2) {
      EntropyEnthalpy[0] = S1;
      EntropyEnthalpy[1] = H1;
   } else {
      EntropyEnthalpy[0] = S2;
      EntropyEnthalpy[1] = H2;
   }
   return;
}

/* Calculates S and H of the right end of a dimer whose last base pair is (i,
   j), like LSH(), but with the neighbors i+1 and j+1. Returns S = -1 and H =
   _INFINITY if i and j cannot pair. */
static void 
RSH(int i, int j, double* EntropyEnthalpy, const unsigned char *numSeq1, const unsigned char *numSeq2)
{
   double S1, H1, G1;
   double S2, H2, G2;
   double S3, H3, S5, H5;
   if (is_complement[numSeq1[i]][numSeq2[j]] == 0) {
      EntropyEnthalpy[0] = -1.0;
      EntropyEnthalpy[1] = _INFINITY;
      return;
   }

   /* One end term per helix end, compared by the free energy at 37 C; see
      LSH(). */

   /* Terminal mismatch */
   S1 = atpS[numSeq1[i]][numSeq2[j]] + tstack2Entropies[numSeq1[i]][numSeq1[i + 1]][numSeq2[j]][numSeq2[j + 1]];
   H1 = atpH[numSeq1[i]][numSeq2[j]] + tstack2Enthalpies[numSeq1[i]][numSeq1[i + 1]][numSeq2[j]][numSeq2[j + 1]];
   G1 = H1 - TEMP_KELVIN*S1;

   if(!is_complement[numSeq1[i+1]][numSeq2[j+1]]){
      /* Dangling end */
      S2 = atpS[numSeq1[i]][numSeq2[j]];
      H2 = atpH[numSeq1[i]][numSeq2[j]];
      if((numSeq2[j+1] == 4)){
         S2 += dangleEntropies3[numSeq1[i]][numSeq1[i + 1]][numSeq2[j]];
         H2 += dangleEnthalpies3[numSeq1[i]][numSeq1[i + 1]][numSeq2[j]];
      } else if((numSeq1[i+1] == 4)){
         S2 += dangleEntropies5[numSeq1[i]][numSeq2[j]][numSeq2[j + 1]];
         H2 += dangleEnthalpies5[numSeq1[i]][numSeq2[j]][numSeq2[j + 1]];
      } else {
         /* Both strands go on: only the more stable of the two dangling
            ends counts, not their sum */
         S3 = dangleEntropies3[numSeq1[i]][numSeq1[i + 1]][numSeq2[j]];
         H3 = dangleEnthalpies3[numSeq1[i]][numSeq1[i + 1]][numSeq2[j]];
         S5 = dangleEntropies5[numSeq1[i]][numSeq2[j]][numSeq2[j + 1]];
         H5 = dangleEnthalpies5[numSeq1[i]][numSeq2[j]][numSeq2[j + 1]];
         if (H3 - TEMP_KELVIN*S3 < H5 - TEMP_KELVIN*S5) {
            S2 += S3;
            H2 += H3;
         } else {
            S2 += S5;
            H2 += H5;
         }
      }
      G2 = H2 - TEMP_KELVIN*S2;
      if (G2 < G1) {
         S1 = S2;
         H1 = H2;
         G1 = G2;
      }
   } else {
      /* Complementary neighbors would pair: no end term */
      G1 = _INFINITY;
   }

   /* No end term: an end term counts only if it stabilizes at 37 C */
   S2 = atpS[numSeq1[i]][numSeq2[j]];
   H2 = atpH[numSeq1[i]][numSeq2[j]];
   G2 = H2 - TEMP_KELVIN*S2;
   if (G1 < G2) {
      EntropyEnthalpy[0] = S1;
      EntropyEnthalpy[1] = H1;
   } else {
      EntropyEnthalpy[0] = S2;
      EntropyEnthalpy[1] = H2;
   }
   return;
}

//=====================================================================================
//Functions used in hairpin calculations
//=====================================================================================

/* Sets the start values of dpt for a hairpin: H = _INFINITY if the bases
   cannot pair or are too close, otherwise S = MinEntropy, which the first
   structure replaces. */
static void 
initMatrix_monomer(struct dpt_entry **dpt, const unsigned char *numSeq1, int oligo1_len)
{
   int i, j;
   for (i = 1; i <= oligo1_len; ++i){
     for (j = i; j <= oligo1_len; ++j){
       if (j - i < min_hrpn_loop + 1 || (is_complement[numSeq1[i]][numSeq1[j]] == 0)) {
          dpt[i][j].h = _INFINITY;
          dpt[i][j].s = -1.0;
       } else {
          dpt[i][j].h = 0.0;
          dpt[i][j].s = MinEntropy;
       }
       dpt[i][j].tb_i = -1;
       dpt[i][j].tb_j = -1;
      }
   }
   dpt_dump(dpt, oligo1_len, oligo1_len, 1, "initMatrix_monomer");
}

/* Fills dpt for a hairpin: each cell gets S and H of the most stable
   structure at 37 C that the pair (i, j) closes, without the outer end, which
   end5_candidate() adds. Goes column by column, because a cell needs only
   cells with a smaller j. Call initMatrix_monomer() before. */
static void
fillMatrix_monomer(int maxLoop, struct dpt_entry **dpt, double salt_S, const unsigned char *numSeq1, int oligo1_len, thal_results* o)
{
   int i, j;
   double SH[2];
   double S1;
   double H1;

   for (j = 2; j <= oligo1_len; ++j) {
      for (i = j - min_hrpn_loop - 1; i >= 1; --i) {
         if (is_complement[numSeq1[i]][numSeq1[j]]) {
            /* salt_S: the pair (i,j) is one more base pair of the stem */
            S1 = (dpt[i+1][j-1].s + stackEntropies[numSeq1[i]][numSeq1[i+1]][numSeq1[j]][numSeq1[j-1]]) + salt_S;
            H1 = (dpt[i+1][j-1].h + stackEnthalpies[numSeq1[i]][numSeq1[i+1]][numSeq1[j]][numSeq1[j-1]]);
            /* Parts of a structure are compared by their free energy at
               37 C, as in calc_hairpin() and in the dimer. H / S is a
               melting temperature only for a complete structure with
               negative H and S. */
            if (isFinite(H1)
                && (H1 - TEMP_KELVIN * S1) < (dpt[i][j].h - TEMP_KELVIN * dpt[i][j].s)) {
               dpt[i][j].s = S1;
               dpt[i][j].h = H1;
            }

            /* Loops: here d = jj - ii, unlike in fillMatrix_dimer(), so
               j - i - 2 - d bases are unpaired, from 1 to maxLoop.
               traceback_monomer() must try them in the same order. */
            int d, ii, jj;
            for (d = j - i - 3; d >= min_hrpn_loop + 1 && d >= j - i - 2 - maxLoop; --d){
               for (ii = i + 1; ii < j - d && ii <= oligo1_len; ++ii) {
                  jj = d + ii;
                  SH[0] = -1.0;
                  SH[1] = _INFINITY;
                  if (is_complement[numSeq1[ii]][numSeq1[jj]]) {
                     calc_bulge_internal_monomer(i, j, ii, jj, SH, 0, maxLoop, (const struct dpt_entry **) dpt, salt_S, numSeq1);
                     if(isFinite(SH[1])) {
                        dpt[i][j].h = SH[1];
                        dpt[i][j].s = SH[0];
                     }
                  }
               }
            }
            /* Last, because it compares the hairpin loop with the cell: SH is
               then the best of all possibilities */
            calc_hairpin(i, j, SH, (const struct dpt_entry **)dpt, numSeq1, oligo1_len);
            dpt[i][j].s = SH[0];
            dpt[i][j].h = SH[1];
        }
      }
      {
         char _lbl[64];
         snprintf(_lbl, sizeof _lbl, "fillMatrix_monomer after outer j=%d", j);
         dpt_dump(dpt, oligo1_len, oligo1_len, 1, _lbl);
      }
   }
}

/* Calculates S and H of the hairpin loop that the pair (i, j) closes. Returns
   the values of dpt[i][j] instead if they are more stable at 37 C, so call it
   last for a pair. At least min_hrpn_loop bases must lie between i and j. */
static void 
calc_hairpin(int i, int j, double* EntropyEnthalpy, const struct dpt_entry* const *dpt, const unsigned char *numSeq1, int oligo1_len)
{
   int loopSize = j - i - 1;
   double G1, G2;
   G1 = G2 = -_INFINITY;

   if(loopSize <= 30) {
      EntropyEnthalpy[1] = hairpinLoopEnthalpies[loopSize - 1];
      EntropyEnthalpy[0] = hairpinLoopEntropies[loopSize - 1];
   } else {
      /* Loops above the table: Jacobson-Stockmayer extrapolation as in
         SantaLucia & Hicks (2004) */
      EntropyEnthalpy[1] = hairpinLoopEnthalpies[29];
      EntropyEnthalpy[0] = hairpinLoopEntropies[29]
                           - 2.44 * R * log(loopSize / 30.0);
   }

   if (loopSize > 3) { /* for loops 4 bp and more in length, terminal mm are accounted */
      EntropyEnthalpy[1] += tstack2Enthalpies[numSeq1[i]][numSeq1[i + 1]][numSeq1[j]][numSeq1[j - 1]];
      EntropyEnthalpy[0] += tstack2Entropies[numSeq1[i]][numSeq1[i + 1]][numSeq1[j]][numSeq1[j - 1]];
      if (loopSize == 4) { /* terminal mismatch, tetraloop bonus, hairpin of 4 */
         struct tetraloop* loop;
         if (numTetraloops) {
            if ((loop = (struct tetraloop*) bsearch(numSeq1 + i, tetraloopEnthalpies, numTetraloops, sizeof(struct tetraloop), comp4loop))) {
               EntropyEnthalpy[1] += loop->value;
            }
            if ((loop = (struct tetraloop*) bsearch(numSeq1 + i, tetraloopEntropies, numTetraloops, sizeof(struct tetraloop), comp4loop))) {
               EntropyEnthalpy[0] += loop->value;
            }
         }
      }
   } else if(loopSize == 3){ /* for loops 3 bp in length at-penalty is considered */
      EntropyEnthalpy[1] += atpH[numSeq1[i]][numSeq1[j]];
      EntropyEnthalpy[0] += atpS[numSeq1[i]][numSeq1[j]];
      struct triloop* loop;
      if (numTriloops) {
         if ((loop = (struct triloop*) bsearch(numSeq1 + i, triloopEnthalpies, numTriloops, sizeof(struct triloop), comp3loop)))
           EntropyEnthalpy[1] += loop->value;
         if ((loop = (struct triloop*) bsearch(numSeq1 + i, triloopEntropies, numTriloops, sizeof(struct triloop), comp3loop)))
           EntropyEnthalpy[0] += loop->value;
      }
   }

   /* Closing a hairpin loop always costs entropy. An entropy of 0 or more
      can only come from wrong parameters, for example a tetraloop.ds of a
      release before 3.0.0 with bonuses 1000 times too large. Such a loop
      is not formed; compared by free energy it would win against every
      valid structure. */
   if (EntropyEnthalpy[0] >= 0.0) {
      EntropyEnthalpy[1] = _INFINITY;
      EntropyEnthalpy[0] = -1.0;
   }

   /* Take the better one of this loop and the best structure so far that
      this pair closes. What follows outside of the pair adds the same to
      both, so it is not needed here. */
   G1 = EntropyEnthalpy[1] - TEMP_KELVIN * EntropyEnthalpy[0];
   G2 = dpt[i][j].h - TEMP_KELVIN * dpt[i][j].s;
   if(G2 < G1) {
      EntropyEnthalpy[0] = dpt[i][j].s;
      EntropyEnthalpy[1] = dpt[i][j].h;
   }
   return;
}

/* Calculates S and H of a bulge or an internal loop between the outer pair
   (i, j) and the inner pair (ii, jj) of a hairpin, with the salt correction
   for (i, j). traceback == 1: returns the loop alone. traceback == 0: adds
   dpt[ii][jj] and returns the sum, but only if it is more stable at 37 C than
   dpt[i][j]. If there is nothing to return, EntropyEnthalpy stays unchanged:
   set it to -1 and _INFINITY before the call. Same energy rules as in
   calc_bulge_internal_dimer(): change both together. */
static void 
calc_bulge_internal_monomer(int i, int j, int ii, int jj, double* EntropyEnthalpy, int traceback, int maxLoop,
                        const struct dpt_entry* const *dpt, double salt_S,
                        const unsigned char *numSeq1)
{
   int loopSize1, loopSize2, loopSize;
   double S,H;
   S = -1.0;
   H = _INFINITY;
   loopSize1 = ii - i - 1;
   loopSize2 = j - jj - 1;
   loopSize = loopSize1 + loopSize2 -1; /* for indx only */
   if(loopSize1 == 0 || loopSize2 == 0) { /* only bulges have to be considered */
      if(loopSize2 == 1 || loopSize1 == 1) { /* bulge loop of size one is treated differently
                                              the intervening nn-pair must be added */
         H = bulgeLoopEnthalpies[loopSize] +
            stackEnthalpies[numSeq1[i]][numSeq1[ii]][numSeq1[j]][numSeq1[jj]];
         S = bulgeLoopEntropies[loopSize] +
            stackEntropies[numSeq1[i]][numSeq1[ii]][numSeq1[j]][numSeq1[jj]];
      } else { /* we have _not_ implemented Jacobson-Stockmayer equation; the maximum bulgeloop size is 30 */
         H = bulgeLoopEnthalpies[loopSize] + atpH[numSeq1[i]][numSeq1[j]] + atpH[numSeq1[ii]][numSeq1[jj]];
         S = bulgeLoopEntropies[loopSize] + atpS[numSeq1[i]][numSeq1[j]] + atpS[numSeq1[ii]][numSeq1[jj]];
      }
   } /* end of calculating bulges */
   else if (loopSize1 == 1 && loopSize2 == 1) {
      /* mismatch nearest neighbor parameters */
      S = stackint2Entropies[numSeq1[i]][numSeq1[i+1]][numSeq1[j]][numSeq1[j-1]] +
        stackint2Entropies[numSeq1[jj]][numSeq1[jj+1]][numSeq1[ii]][numSeq1[ii-1]];
      H = stackint2Enthalpies[numSeq1[i]][numSeq1[i+1]][numSeq1[j]][numSeq1[j-1]] +
        stackint2Enthalpies[numSeq1[jj]][numSeq1[jj+1]][numSeq1[ii]][numSeq1[ii-1]];
   } else { /* only internal loops */
      if((!is_complement[numSeq1[ii-1]][numSeq1[jj+1]]) && (!is_complement[numSeq1[i+1]][numSeq1[j-1]])){
         H = interiorLoopEnthalpies[loopSize] + tstack2Enthalpies[numSeq1[i]][numSeq1[i+1]][numSeq1[j]][numSeq1[j-1]] +
         tstack2Enthalpies[numSeq1[jj]][numSeq1[jj+1]][numSeq1[ii]][numSeq1[ii-1]]
         + (ILAH * abs(loopSize1 - loopSize2));
         S = interiorLoopEntropies[loopSize] + tstack2Entropies[numSeq1[i]][numSeq1[i+1]][numSeq1[j]][numSeq1[j-1]] +
         tstack2Entropies[numSeq1[jj]][numSeq1[jj+1]][numSeq1[ii]][numSeq1[ii-1]] + (ILAS * abs(loopSize1 - loopSize2));
      }
   }

   /* The pair (i,j) is one more base pair of the stem. The salt correction
      is added in both modes, because traceback_monomer() compares this
      value with the difference of two cells. */
   S += salt_S;

   if(traceback!=1) {
      H += dpt[ii][jj].h; /* add the best structure that (ii, jj) closes */
      S += dpt[ii][jj].s;
   }

   if(isFinite(H)) {
      /* Compared by the free energy at 37 C, see fillMatrix_monomer() */
      if (traceback == 1
          || (H - TEMP_KELVIN * S) < (dpt[i][j].h - TEMP_KELVIN * dpt[i][j].s)) {
         EntropyEnthalpy[0] = S;
         EntropyEnthalpy[1] = H;
      }
   }
   return;
}

/* (S, H) for one of the four exterior-loop attachment patterns used in
   calc_terminal_bp / traceback_monomer.

     variant 1 = END5_1: stem (k+1..i), no flanks
         5' k+1  k+2  3'
         3'  i   i-1  5'

     variant 2 = END5_2: stem (k+2..i) with 5' overhang at k+1
         5' k+1  k+2       3'
         3'       i   i-1  5'

     variant 3 = END5_3: stem (k+1..i-1) with 3' overhang at i
         5'      k+1  k+2  3'
         3'  i   i-1       5'

     variant 4 = END5_4: stem (k+2..i-1) with both flanks (terminal mismatch)
         5' k+1 k+2 3'
         3'  i  i-1 5'

   Variants 2 and 3 also apply if the overhanging base could pair with
   the base on the other side of the stem. LSH() and RSH() use no end
   term there, but for hairpins the highest melting temperature counts,
   and closing the end pair can lower it.

   The (S, H) value is that of the stem alone. A structure in the prefix
   (bases 1..k) is not added: the melting temperature of two structures
   together, (H1 + H2) / (S1 + S2), lies between the two single values,
   so the sum never has the highest one. hend5[i] and send5[i] in
   calc_terminal_bp therefore hold the best single hairpin in bases
   1..i, and traceback_monomer traces only this stem.

   No is_complement validity check is performed. calc_terminal_bp
   applies one per variant; traceback_monomer relies on _INFINITY in
   invalid dpt cells to reject candidates via the downstream
   H<=0, S<=0 test. */
static void
end5_candidate(int variant, int i, int k,
               const struct dpt_entry* const *dpt,
               const unsigned char *numSeq1,
               double *EntropyEnthalpy)
{
   double H = _INFINITY;
   double S = -1.0;
   switch (variant) {
   case 1: /* END5_1 */
      H = atpH[numSeq1[k + 1]][numSeq1[i]] + dpt[k + 1][i].h;
      S = atpS[numSeq1[k + 1]][numSeq1[i]] + dpt[k + 1][i].s;
      break;
   case 2: /* END5_2 */
      H = atpH[numSeq1[k + 2]][numSeq1[i]]
        + dangleEnthalpies5[numSeq1[i]][numSeq1[k + 2]][numSeq1[k + 1]]
        + dpt[k + 2][i].h;
      S = atpS[numSeq1[k + 2]][numSeq1[i]]
        + dangleEntropies5[numSeq1[i]][numSeq1[k + 2]][numSeq1[k + 1]]
        + dpt[k + 2][i].s;
      break;
   case 3: /* END5_3 */
      H = atpH[numSeq1[k + 1]][numSeq1[i - 1]]
        + dangleEnthalpies3[numSeq1[i - 1]][numSeq1[i]][numSeq1[k + 1]]
        + dpt[k + 1][i - 1].h;
      S = atpS[numSeq1[k + 1]][numSeq1[i - 1]]
        + dangleEntropies3[numSeq1[i - 1]][numSeq1[i]][numSeq1[k + 1]]
        + dpt[k + 1][i - 1].s;
      break;
   case 4: /* END5_4 — calc_terminal_bp does not use this variant if k+1
              and i are complementary; in that case k+1 and i are the
              terminal bp instead (END5_1). */
      H = atpH[numSeq1[k + 2]][numSeq1[i - 1]]
        + tstack2Enthalpies[numSeq1[i - 1]][numSeq1[i]][numSeq1[k + 2]][numSeq1[k + 1]]
        + dpt[k + 2][i - 1].h;
      S = atpS[numSeq1[k + 2]][numSeq1[i - 1]]
        + tstack2Entropies[numSeq1[i - 1]][numSeq1[i]][numSeq1[k + 2]][numSeq1[k + 1]]
        + dpt[k + 2][i - 1].s;
      break;
   }
   EntropyEnthalpy[0] = S;
   EntropyEnthalpy[1] = H;
}

/* Chooses the hairpin: send5[i] and hend5[i] get S and H of the hairpin with
   the highest melting temperature within the bases 1..i, including its outer
   end. The last entry, [oligo1_len], is the result for the sequence; its H is
   _INFINITY if there is no hairpin. RC is always 0 for a hairpin. */
static void
calc_terminal_bp(const struct dpt_entry* const *dpt, double *send5, double *hend5, double RC,
                  const unsigned char *numSeq1, int oligo1_len) {
   int i, k;
   /* No hairpin yet: max_tm becomes _INFINITY / -1, that is -infinity, so
      that every hairpin replaces it */
   send5[0] = send5[1] = -1.0;
   hend5[0] = hend5[1] = _INFINITY;

   /* The hairpin with the highest melting temperature is taken, whatever
      this temperature is. There is no test for stability at 37 C, so the
      result can be far below 37 C, as for dimers. The inside of each stem
      was already chosen by dG at 37 C, so a hairpin with another inside
      can melt a little higher. */
   double max_tm, S_max, H_max, H, S, T1;
   double SH[2];
   for (i = 2; i <= oligo1_len; i++){
      max_tm = (hend5[i - 1]) / (send5[i - 1] + RC);
      S_max = send5[i-1];
      H_max = hend5[i-1];
      /* The bases 1..k stay free. The limit fits END5_1: with the last k the
         pair (k+1, i) just encloses min_hrpn_loop bases. The shorter stems of
         the other variants can then be too short; their cells hold
         _INFINITY. */
      for(k = 0; k <= i - min_hrpn_loop - 2; ++k) {
         /* END5_1: stem (k+1..i), no flanks. The pair (k+1, i) may close a
            bulge or an internal loop, so k+2 and i-1 need not pair. */
         if (is_complement[numSeq1[i]][numSeq1[k+1]]) {
            end5_candidate(1, i, k, dpt, numSeq1, SH);
            S = SH[0]; H = SH[1];
            if (H <= 0 && S <= 0) {
               T1 = H / (S + RC);
               if (max_tm < T1) {
                  H_max = H; S_max = S; max_tm = T1;
               }
            }
         }

         /* END5_2: stem (k+2..i) with 5' overhang at k+1 */
         if (is_complement[numSeq1[i]][numSeq1[k+2]]) {
            end5_candidate(2, i, k, dpt, numSeq1, SH);
            S = SH[0]; H = SH[1];
            if (H <= 0 && S <= 0) {
               T1 = H / (S + RC);
               if (max_tm < T1) {
                  H_max = H; S_max = S; max_tm = T1;
               }
            }
         }

         /* END5_3: stem (k+1..i-1) with 3' overhang at i */
         if (is_complement[numSeq1[i-1]][numSeq1[k+1]]) {
            end5_candidate(3, i, k, dpt, numSeq1, SH);
            S = SH[0]; H = SH[1];
            if (H <= 0 && S <= 0) {
               T1 = H / (S + RC);
               if (max_tm < T1) {
                  H_max = H; S_max = S; max_tm = T1;
               }
            }
         }

         /* END5_4: stem (k+2..i-1) with both flanks (terminal mismatch).
            Complementary flanks are no mismatch; they pair (END5_1). */
         if (is_complement[numSeq1[i-1]][numSeq1[k+2]]
             && !is_complement[numSeq1[i]][numSeq1[k+1]]) {
            end5_candidate(4, i, k, dpt, numSeq1, SH);
            S = SH[0]; H = SH[1];
            if (H <= 0 && S <= 0) {
               T1 = H / (S + RC);
               if (max_tm < T1) {
                  H_max = H; S_max = S; max_tm = T1;
               }
            }
         }
      }
      hend5[i] = H_max;
      send5[i] = S_max;
   }
}

static void 
set_step(struct tracer *step, int i, int j, int mtrx)
{
   step->i = i;
   step->j = j;
   step->mtrx = mtrx;
}

/* Marks the base pairs of the chosen hairpin: bp[i-1] = j and bp[j-1] = i,
   counted from 1. bp must be all 0 before (0 = unpaired). The cells hold no
   references for a hairpin, so the function calculates the possibilities of
   calc_terminal_bp() and fillMatrix_monomer() again and follows the one with
   the stored S and H: the terms and their order must be the same here and
   there. */
static void 
traceback_monomer(int* bp, int maxLoop, const struct dpt_entry* const *dpt,
               double *send5, double *hend5, double RC, double salt_S,
               const unsigned char *numSeq1, int oligo1_len)
{
   int i, j;
   i = j = 0;
   int ii, jj, k;
   struct tracer step, next;
   double SH[2];
   double T1, H, S, max_tm;

   /* A step is followed by one more at most, so no stack is needed */
   set_step(&next, oligo1_len, 0, 1);
   while(next.mtrx != -1) {
      step = next;
      next.mtrx = -1;
      i = step.i;
      j = step.j;
      if(step.mtrx==1) {
         while (equal(send5[i], send5[i - 1]) && equal(hend5[i], hend5[i - 1])) //if previous structure is the same as this one 
           --i;
         if (i == 0)
           continue;
         max_tm = (hend5[i - 1]) / (send5[i - 1] + RC);
         for (k = 0; k <= i - min_hrpn_loop - 2; ++k){
            /* END5_1: stem (k+1..i), no flanks */
            end5_candidate(1, i, k, dpt, numSeq1, SH);
            S = SH[0]; H = SH[1];
            if (H <= 0 && S <= 0) {
               T1 = H / (S + RC);
               if (max_tm < T1) {
                  if (equal(send5[i], S) && equal(hend5[i], H)) {
                     set_step(&next, k + 1, i, 0);
                     break;
                  }
               }
            }

            /* END5_2: stem (k+2..i) with 5' overhang at k+1 */
            end5_candidate(2, i, k, dpt, numSeq1, SH);
            S = SH[0]; H = SH[1];
            if (H <= 0 && S <= 0) {
               T1 = H / (S + RC);
               if (max_tm < T1) {
                  if (equal(send5[i], S) && equal(hend5[i], H)) {
                     set_step(&next, k + 2, i, 0);
                     break;
                  }
               }
            }

            /* END5_3: stem (k+1..i-1) with 3' overhang at i */
            end5_candidate(3, i, k, dpt, numSeq1, SH);
            S = SH[0]; H = SH[1];
            if (H <= 0 && S <= 0) {
               T1 = H / (S + RC);
               if (max_tm < T1) {
                  if (equal(send5[i], S) && equal(hend5[i], H)) {
                     set_step(&next, k + 1, i - 1, 0);
                     break;
                  }
               }
            }

            /* END5_4: stem (k+2..i-1) with both flanks (terminal mismatch);
               not used for complementary flanks, as in calc_terminal_bp() */
            end5_candidate(4, i, k, dpt, numSeq1, SH);
            S = SH[0]; H = SH[1];
            if (H <= 0 && S <= 0 && !is_complement[numSeq1[i]][numSeq1[k+1]]) {
               T1 = H / (S + RC);
               if (max_tm < T1) {
                  if (equal(send5[i], S) && equal(hend5[i], H)) {
                     set_step(&next, k + 2, i - 1, 0);
                     break;
                  }
               }
            }
         }
      }
      if(step.mtrx==0) {
         bp[i - 1] = j;
         bp[j - 1] = i;
         SH[0] = -1.0;
         SH[1] = _INFINITY;
         if (equal(dpt[i][j].s, stackEntropies[numSeq1[i]][numSeq1[i+1]][numSeq1[j]][numSeq1[j-1]] + dpt[i + 1][j - 1].s + salt_S) &&
             equal(dpt[i][j].h, stackEnthalpies[numSeq1[i]][numSeq1[i+1]][numSeq1[j]][numSeq1[j-1]] + dpt[i + 1][j - 1].h)) {
            set_step(&next, i + 1, j - 1, 0);
         }
         else{
            /* If no (ii, jj) fits either, (i, j) closes the hairpin loop:
               next.mtrx stays -1, and the traceback ends */
            int d, done;
            for (done = 0, d = j - i - 3; d >= min_hrpn_loop + 1 && d >= j - i - 2 - maxLoop && !done; --d)
              for (ii = i + 1; ii < j - d; ++ii) {
                 jj = d + ii;
                 SH[0] = -1.0;
                 SH[1] = _INFINITY;
                 calc_bulge_internal_monomer(i, j, ii, jj, SH, 1, maxLoop, dpt, salt_S, numSeq1);
                 if (equal(dpt[i][j].s, SH[0] + dpt[ii][jj].s) &&
                     equal(dpt[i][j].h, SH[1] + dpt[ii][jj].h)) {
                    set_step(&next, ii, jj, 0);
                    ++done;
                    break;
                 }
              }
         }
      }
   }
}
//=====================================================================================
//Misc helper functions
//=====================================================================================

/* Comparison functions for bsearch(). loop1: the closing base pair with the
   loop between, in numSeq1. loop2: a struct triloop or struct tetraloop. */
static int 
comp3loop(const void* loop1, const void* loop2)
{

     int i;
     const unsigned char* h1 = (const unsigned char*) loop1;
     const struct triloop *h2 = (const struct triloop*) loop2;

     for (i = 0; i < 5; ++i)
         if (h1[i] < h2->loop[i])
             return -1;
       else if (h1[i] > h2->loop[i])
           return 1;

     return 0;
}

static int 
comp4loop(const void* loop1, const void* loop2)
{
   int i;
   const unsigned char* h1 = (const unsigned char*) loop1;
   const struct tetraloop *h2 = (const struct tetraloop*) loop2;

   for (i = 0; i < 6; ++i)
     if (h1[i] < h2->loop[i])
       return -1;
   else if (h1[i] > h2->loop[i])
     return 1;

   return 0;
}

/* Returns 1 if a and b are the same except for rounding errors, otherwise 0.
   Infinite values never match: they mark structures that are not possible. */
static int 
equal(double a, double b)
{
   if (!isfinite(a) || !isfinite(b))
     return 0;
   return fabs(a - b) < 1e-5;
}

//=====================================================================================
//Initializing functions
//=====================================================================================

/* Returns the salt correction of S for one base pair in cal/(mol K); mv, dv
   and dntp are in mM. Same formula as in oligotm(), so that a perfect duplex
   gets the same melting temperature. thal_check_errors() tests the argument
   of the logarithm. */
static double 
saltCorrectS (double mv, double dv, double dntp)
{
   if(dv<=0) dntp=dv;
   return 0.368*((log((mv+120*(sqrt(fmax(0.0, dv-dntp))))/1000)));
}

/* Check the arguments of thal() and set *len_f and *len_r to the lengths of
   the two sequences. Returns 1 after an error, with a message in o->msg,
   otherwise 0. */
static int
thal_check_errors(const unsigned char *oligo_f, const unsigned char *oligo_r, int *len_f, int *len_r, const thal_args *a, thal_results *o){
   if (NULL == o) return 1; /* Leave it to the caller to crash */
   if (oligo_f == NULL){
      strcpy(o->msg, "NULL first sequence");
      return 1;
   }
   if (oligo_r == NULL){
      strcpy(o->msg, "NULL second sequence");
      return 1;
   }
   *len_f = length_unsig_char(oligo_f);
   *len_r = length_unsig_char(oligo_r);

   if(NULL == a){
      strcpy(o->msg, "NULL 'in' pointer");
      return 1;
   }

   /* The following error messages will be seen by end users and will
      not be easy to understand. */
   if (a->type == thal_hairpin) {
      /* A hairpin uses only the first sequence */
      if (*len_f > THAL_MAX_ALIGN) {
         strcpy(o->msg, "Sequence longer than " XSTR(THAL_MAX_ALIGN)
            " for hairpin calculation");
         return 1;
      }
   } else if ((*len_f > THAL_MAX_ALIGN) && (*len_r > THAL_MAX_ALIGN)) {
      strcpy(o->msg, "Both sequences longer than " XSTR(THAL_MAX_ALIGN)
         " for thermodynamic alignment");
      return 1;
   }
   /* length_unsig_char() returns -1 for INT_MAX or more characters */
   if((*len_f < 0) || (*len_f > THAL_MAX_SEQ)){ 
      strcpy(o->msg, LONG_SEQ_ERR_STR(THAL_MAX_SEQ) " (1)");
      return 1;
   }
   if((*len_r < 0) || (*len_r > THAL_MAX_SEQ)){ 
      strcpy(o->msg, LONG_SEQ_ERR_STR(THAL_MAX_SEQ) " (2)");
      return 1;
   }

   if((a->type != thal_any) && (a->type != thal_end1) && (a->type != thal_end2) && (a->type != thal_hairpin)){
      strcpy(o->msg, "Illegal type");
      return 1;
   }
   /* The loop tables have 30 entries */
   if ((a->maxLoop < MIN_LOOP) || (a->maxLoop > MAX_LOOP)) {
      strcpy(o->msg, "Illegal maxLoop (must be 0 to 30)");
      return 1;
   }
   /* thal() takes the logarithm of the DNA concentration, except for
      hairpins */
   if ((a->type != thal_hairpin) && !(a->dna_conc > 0.0)) {
      strcpy(o->msg, "DNA concentration must be > 0");
      return 1;
   }
   /* saltCorrectS() takes the logarithm of this value */
   if (!isfinite(a->mv) || !isfinite(a->dv) || !isfinite(a->dntp)
       || a->mv + 120.0 * sqrt(fmax(0.0, a->dv - (a->dv <= 0 ? a->dv : a->dntp))) <= 0.0) {
      strcpy(o->msg, "Salt concentration too low for the salt correction");
      return 1;
   }
   if (oligo_f && '\0' == *oligo_f) {
      strcpy(o->msg, "Empty first sequence");
      o->temp = 0.0;
      return 1;
   }
   if (oligo_r && '\0' == *oligo_r) {
      strcpy(o->msg, "Empty second sequence");
      o->temp = 0.0;
      return 1;
   }
   if (0 == *len_f) {
      o->temp = 0.0;
      return 1;
   }
   if (0 == *len_r) {
      o->temp = 0.0;
      return 1;
   }
   return 0;
}

/* Set default args */
void 
set_thal_default_args(thal_args *a)
{
   memset(a, 0, sizeof(*a));
   a->type = thal_any;
   a->maxLoop = MAX_LOOP;
   a->mv = 50; /* mM */
   a->dv = 1.5; /* mM, as in primer3_core and oligotm */
   a->dntp = 0.6; /* mM */
   a->dna_conc = 50; /* nM */
   a->temp = TEMP_KELVIN; /* Kelvin */
   a->dimer = 1; /* by default dimer structure is calculated */
   a->dmso_conc = 0.0; /* percent */
   a->dmso_fact = 0.6; /* as PRIMER_DMSO_FACTOR in primer3_core */
   a->formamide_conc = 0.0; /* mol/l */
}

/* Set default args for oligo */
void
set_thal_oligo_default_args(thal_args *a)    
{
   memset(a, 0, sizeof(*a));
   a->type = thal_any;
   a->maxLoop = MAX_LOOP;
   a->mv = 50; /* mM */
   a->dv = 1.5; /* mM, as in primer3_core */
   a->dntp = 0.6; /* mM */
   a->dna_conc = 50; /* nM */
   a->temp = TEMP_KELVIN; /* Kelvin */
   a->dimer = 1; /* by default dimer structure is calculated */
   a->dmso_conc = 0.0; /* percent */
   a->dmso_fact = 0.6; /* as PRIMER_DMSO_FACTOR in primer3_core */
   a->formamide_conc = 0.0; /* mol/l */
}

/* Correction of the melting temperature (C) of a structure for DMSO and
   formamide, as oligotm() corrects the Tm of an oligo. The formamide
   term needs a GC fraction: here that of the paired bases, the bases
   seq[k] with pairs[k] != 0. Only complementary bases pair, so a pair
   is a GC pair if its base is G or C. */
static double
tm_correction(const thal_args *a, const unsigned char *seq,
              const int *pairs, int len)
{
   double corr = 0.0;

   if (a->dmso_conc != 0.0) {
      corr -= a->dmso_conc * a->dmso_fact;
   }
   if (a->formamide_conc != 0.0) {
      int paired = 0;
      int gc = 0;
      double gc_fraction = 0.0;
      for (int k = 0; k < len; k++) {
         if (pairs[k] != 0) {
            paired++;
            if (seq[k] == 'G' || seq[k] == 'C') {
               gc++;
            }
         }
      }
      if (paired > 0) {
         gc_fraction = (double) gc / paired;
      }
      corr += (0.453 * gc_fraction - 2.88) * a->formamide_conc;
   }
   return corr;
}

/* Return 1 if seq is equal to its reverse complement, 0 otherwise; see
   symmetry() in oligotm.h */
static int 
symmetry_thermo(const unsigned char* seq)
{
   char s;
   char e;
   const unsigned char *seq_end=seq;
   int i = 0;
   int seq_len=length_unsig_char(seq);
   int mp = seq_len/2;
   if(seq_len%2==1) {
      return 0;
   }
   seq_end+=seq_len;
   seq_end--;
   while(i<mp) {
      i++;
      s=toupper(*seq);
      e=toupper(*seq_end);
      /* Only Watson-Crick pairs count; an N (or any other character)
         may be any base, so the sequence is not known to be symmetric */
      if (!((s=='A' && e=='T')
            || (s=='T' && e=='A')
            || (s=='C' && e=='G')
            || (s=='G' && e=='C'))) {
         return 0;
      }
      seq++;
      seq_end--;
   }
   return 1;
}


static struct dpt_entry **
allocate_DPT(int oligo1_len, int oligo2_len, jmp_buf _jmp_buf, thal_results *o){
   //Add one to each dimension due to the way the DPT is indexed
   //Row i=0 and column j=0 are never used, but the wasted memory is negligible
   struct dpt_entry *dpt = (struct dpt_entry *) thal_malloc(sizeof(struct dpt_entry) * (oligo1_len + 1) * (oligo2_len +1), _jmp_buf, o);
   struct dpt_entry **rows = (struct dpt_entry **) thal_malloc(sizeof(struct dpt_entry *) * (oligo1_len + 1), _jmp_buf, o);
   for(int i = 0; i < oligo1_len+1; i++){
      rows[i] = &dpt[i * (oligo2_len +1)];
   }
   /* Mark all cells as not calculated, only for the dumps of thal_trace.c:
      the calculation writes every cell before it reads it */
   for (int i = 0; i <= oligo1_len; ++i) {
      for (int j = 0; j <= oligo2_len; ++j) {
         rows[i][j].h = NAN;
         rows[i][j].s = NAN;
         rows[i][j].tb_i = -2;  /* -2 = unvisited; -1 = visited, no predecessor */
         rows[i][j].tb_j = -2;
      }
   }
   return rows;
}

//=====================================================================================
//Functions for string manipulation
//=====================================================================================

unsigned char
str2int(char c)
{
   switch (c) {
    case 'A': case '0':
      return 0;
    case 'C': case '1':
      return 1;
    case 'G': case '2':
      return 2;
    case 'T': case '3':
      return 3;
   }
   return 4;
}
static void 
reverse(unsigned char *s)
{
   int i,j;
   char c;
   for (i = 0, j = length_unsig_char(s)-1; i < j; i++, j--) {
      c = s[i];
      s[i] = s[j];
      s[j] = c;
   }
}


/* strlen() for unsigned char; -1 for INT_MAX or more characters */
static int 
length_unsig_char(const unsigned char * str)
{
   int i = 0;
   while(*(str++)) {
      i++;
      if(i == INT_MAX)
        return -1;
   }
   return i;
}


/* get_thermodynamic_values, destroy_thal_structures, and all parameter
   file loaders live in thal_params.c. */



