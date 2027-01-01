/*
Copyright (c) 1996-2027
Whitehead Institute for Biomedical Research, Steve Rozen
(http://purl.com/STEVEROZEN/), Andreas Untergasser and Helen Skaletsky
All rights reserved.

    This file is part of the oligotm library.

    The oligotm library is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    The oligotm library is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with the oligotm library (file LICENSE in the source
    distribution); if not, write to the Free Software
    Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301  USA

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

#include <limits.h>
#include <math.h>
#include <string.h>
#include "oligotm.h"

#ifndef MAX_PRIMER_LENGTH
#define MAX_PRIMER_LENGTH 36
#endif
static const double KELVIN_OFFSET = 273.15;
/*
 * Three sets of nearest-neighbor parameters. table[x][y] is the value of base
 * x followed by base y (5' to 3'), in the order A, C, G, T, N. The numbers
 * are stored without their sign, it is in the unit above each table.
 *
 * These are included in this file because they are not needed by clients
 * (callers) of oligotm().
 *
 * Unknown bases (N): the last column (XN) and the last row (NX) hold
 * replacement values derived from the 16 known pairs.
 * - Breslauer 1986: XN is the mean of row X, NX the mean of column X, NN the
 *   mean of all 16 pairs.
 * - SantaLucia 1998 and 2004: the values that give the lowest Tm, that is the
 *   smallest dH and dG (row or column minimum) and the largest dS (row or
 *   column maximum); NN is the minimum or maximum of all.
 * Pair XN on one strand is pair N comp(X) on the other strand, so table[X][N]
 * must equal table[N][comp(X)]. Because the 16 known pairs are symmetric in
 * this way, row X and column comp(X) hold the same values, and the rules
 * above keep the Tm independent of the strand. Keep both the row and the
 * column in step when changing a table.
 *
 * An N at the 5' or 3' end gets the end term of a C or G in oligotm()
 * (SantaLucia 1998: the C/G initiation; SantaLucia 2004: no terminal AT
 * penalty), which destabilizes more than the A/T term above 46 C. With the
 * table values for N, an oligo with an N at an end then has a lower Tm than
 * with any of the four bases there, for every Tm above -8 C.
 */

/* Table 1 (old parameters):
 * See table 2 in the paper [Breslauer KJ, Frank R, Bloecker H and
 * Marky LA (1986) "Predicting DNA duplex stability from the base
 * sequence" Proc Natl Acad Sci 83:3746-50
 * http://dx.doi.org/10.1073/pnas.83.11.3746]
 */

/* dH *-100 cal/mol */
static const int Breslauer_1986_dH[5][5] =  {
     {91,  65,  78, 86, 80},  /* AA, AC, AG, AT, AN; */
     {58, 110, 119, 78, 91},  /* CA, CC, CG, CT, CN; */
     {56, 111, 110, 65, 85},  /* GA, GC, GG, GT, GN; */
     {60,  56,  58, 91, 66},  /* TA, TC, TG, TT, TN; */
     {66,  85,  91, 80, 80}}; /* NA, NC, NG, NT, NN; */

/* dS *-0.1 cal/k*mol */
static const int Breslauer_1986_dS[5][5] =  {
     {240, 173, 208, 239, 215},  /* AA, AC, AG, AT, AN; */
     {129, 266, 278, 208, 220},  /* CA, CC, CG, CT, CN; */
     {135, 267, 266, 173, 210},  /* GA, GC, GG, GT, GN; */
     {169, 135, 129, 240, 168},  /* TA, TC, TG, TT, TN; */
     {168, 210, 220, 215, 203}}; /* NA, NC, NG, NT, NN; */

/* dG at 25 C, *-0.001 kcal/mol */
static const int Breslauer_1986_dG[5][5] =  {
     {1900, 1300, 1600, 1500, 1575},  /* AA, AC, AG, AT, AN; */
     {1900, 3100, 3600, 1600, 2550},  /* CA, CC, CG, CT, CN; */
     {1600, 3100, 3100, 1300, 2275},  /* GA, GC, GG, GT, GN; */
     { 900, 1600, 1900, 1900, 1575},  /* TA, TC, TG, TT, TN; */
     {1575, 2275, 2550, 1575, 1994}}; /* NA, NC, NG, NT, NN; */


/* Table 2, new parameters:
 * Tables of nearest-neighbor thermodynamics for DNA bases, from the
 * paper [SantaLucia JR (1998) "A unified view of polymer, dumbbell
 * and oligonucleotide DNA nearest-neighbor thermodynamics", Proc Natl
 * Acad Sci 95:1460-65 http://dx.doi.org/10.1073/pnas.95.4.1460]
 */

/* dH *-100 cal/mol */
static const int SantaLucia_1998_dH[5][5] =  {
     {79, 84,  78, 72, 72},  /* AA, AC, AG, AT, AN; */
     {85, 80, 106, 78, 78},  /* CA, CC, CG, CT, CN; */
     {82, 98,  80, 84, 80},  /* GA, GC, GG, GT, GN; */
     {72, 82,  85, 79, 72},  /* TA, TC, TG, TT, TN; */
     {72, 80,  78, 72, 72}}; /* NA, NC, NG, NT, NN; */

/* dS *-0.1 cal/k*mol */
static const int SantaLucia_1998_dS[5][5] =  {
     {222, 224, 210, 204, 224},  /* AA, AC, AG, AT, AN; */
     {227, 199, 272, 210, 272},  /* CA, CC, CG, CT, CN; */
     {222, 244, 199, 224, 244},  /* GA, GC, GG, GT, GN; */
     {213, 222, 227, 222, 227},  /* TA, TC, TG, TT, TN; */
     {227, 244, 272, 224, 272}}; /* NA, NC, NG, NT, NN; */

/* dG at 37 C, *-0.001 kcal/mol */
static const int SantaLucia_1998_dG[5][5] =  {
     {1000, 1440, 1280,  880,  880},  /* AA, AC, AG, AT, AN; */
     {1450, 1840, 2170, 1280, 1280},  /* CA, CC, CG, CT, CN; */
     {1300, 2240, 1840, 1440, 1300},  /* GA, GC, GG, GT, GN; */
     { 580, 1300, 1450, 1000,  580},  /* TA, TC, TG, TT, TN; */
     { 580, 1300, 1280,  880,  580}}; /* NA, NC, NG, NT, NN; */


/* Table 3, updated parameters:
 * Tables of nearest-neighbor thermodynamics for DNA bases, from the
 * paper [SantaLucia JR and Hicks (2004) "The Thermodynamics of DNA
 * Structural Motifs", Annu. Rev. Biophys. Biomol. Struct. 2004. 33:
 * 415–40 http://dx.doi.org/10.1146/annurev.biophys.32.110601.141800]
 */

/* dH *-100 cal/mol */
static const int SantaLucia_2004_dH[5][5] =  {
     {76, 84,  78, 72, 72},  /* AA, AC, AG, AT, AN; */
     {85, 80, 106, 78, 78},  /* CA, CC, CG, CT, CN; */
     {82, 98,  80, 84, 80},  /* GA, GC, GG, GT, GN; */
     {72, 82,  85, 76, 72},  /* TA, TC, TG, TT, TN; */
     {72, 80,  78, 72, 72}}; /* NA, NC, NG, NT, NN; */

/* dS *-0.1 cal/k*mol */
static const int SantaLucia_2004_dS[5][5] =  {
     {213, 224, 210, 204, 224},  /* AA, AC, AG, AT, AN; */
     {227, 199, 272, 210, 272},  /* CA, CC, CG, CT, CN; */
     {222, 244, 199, 224, 244},  /* GA, GC, GG, GT, GN; */
     {213, 222, 227, 213, 227},  /* TA, TC, TG, TT, TN; */
     {227, 244, 272, 224, 272}}; /* NA, NC, NG, NT, NN; */

/* dG: SantaLucia_1998_dG, the values are the same */

/* Return the fraction bound in percent for x = K * C / 4, or K * C
   for a symmetrical oligo, in the form with z = 1 / x from "GENERAL
   THOUGHTS ON PRIMER BINDING" in the manual. */
static double
fraction_bound(double x)
{
  double z = 1.0 / x;
  return 4.0 / (4.0 + z + sqrt(z) * sqrt(z + 8.0)) * 100.0;
}

/* The upper case of a letter; much faster than toupper() */
static char
upper_base(char base)
{
  return (char) (base & ~0x20);
}

/* Calculate the melting temperature of oligo seq.  See
   oligotm.h for documentation of arguments.
*/
tm_ret
oligotm(const  char *seq,
        double dna_conc,
        double salt_conc,
        double divalent_conc,
        double dntp_conc,
        double dmso_conc,
        double dmso_fact,
        double formamide_conc,
        tm_method_type  tm_method,
        salt_correction_type salt_corrections,
        double annealing_temp)
{
  int base_codes[MAX_PRIMER_LENGTH+1];
  /* Sums in the units of the tables, that is with the opposite sign: dh_sum in
     -100 cal/mol, ds_sum in -0.1 cal/(K*mol). ds_sum += 28 is an entropy of
     -2.8, dh_sum += -23 an enthalpy of +2300. */
  register int dh_sum = 0, ds_sum = 0;
  double dh = 0.0;
  double ds = 0.0;
  double dg, ka;
  double tm_corr; /* Tm shift by DMSO and formamide */
  tm_ret tm_res;
  tm_res.bound = OLIGOTM_ERROR;
  double sodium_equivalent; /* all cations as monovalent ones, in mol/l */
  int seq_len, last, self_complementary, i;
  int num_gc = 0;

  if(divalent_to_monovalent(divalent_conc, dntp_conc) == OLIGOTM_ERROR) {
    tm_res.tm = OLIGOTM_ERROR;
    return tm_res;
  }
  sodium_equivalent
    = (salt_conc + divalent_to_monovalent(divalent_conc, dntp_conc)) / 1000.0;
  /* The logarithms below need concentrations above 0; the negated tests
     also reject NaN */
  if (!(dna_conc > 0.0) || !(salt_conc >= 0.0) || !(sodium_equivalent > 0.0)) {
    tm_res.tm = OLIGOTM_ERROR;
    return tm_res;
  }
  if (tm_method != breslauer_1986 && tm_method != santalucia_1998
      && tm_method != santalucia_2004) {
    tm_res.tm = OLIGOTM_ERROR;
    return tm_res;
  }
  if (salt_corrections != schildkraut
      && salt_corrections != santalucia
      && salt_corrections != owczarzy) {
    tm_res.tm = OLIGOTM_ERROR;
    return tm_res;
  }

  seq_len = strlen(seq);
  if (seq_len < 2 || seq_len > MAX_PRIMER_LENGTH) {
    tm_res.tm = OLIGOTM_ERROR;
    return tm_res;
  }

  /* Translate to int array */
  for (i = 0; i < seq_len; i++) {
    switch (upper_base(seq[i])) {
      case 'A':
        base_codes[i] = 0;
        break;
      case 'C':
        base_codes[i] = 1;
        num_gc++;
        break;
      case 'G':
        base_codes[i] = 2;
        num_gc++;
        break;
      case 'T':
        base_codes[i] = 3;
        break;
      case 'N':
        base_codes[i] = 4;
        break;
      default:
        tm_res.tm = OLIGOTM_ERROR;
        return tm_res;
    }
  }

  last = seq_len - 1;
  self_complementary = is_self_complementary(seq); /*Add symmetry correction if seq is symmetrical*/
  if(tm_method == santalucia_1998) {
    if(self_complementary == 1) {
      ds_sum += 14;
    }

    /** Terminal penalty **/
    switch (upper_base(seq[0])) {
      case 'A':
      case 'T':
        ds_sum += -41;
        dh_sum += -23;
        break;
      case 'C':
      case 'G':
      case 'N':   /* unknown end: as C/G, as in the santalucia_2004 branch */
        ds_sum += 28;
        dh_sum += -1;
        break;
    }
    /* Sum the pairs up */
    for (i = 0; i < last; i++) {
      ds_sum += SantaLucia_1998_dS[base_codes[i]][base_codes[i+1]];
      dh_sum += SantaLucia_1998_dH[base_codes[i]][base_codes[i+1]];
    }
    /** Terminal penalty **/
    switch (upper_base(seq[last])) {
      case 'A':
      case 'T':
        ds_sum += -41;
        dh_sum += -23;
        break;
      case 'C':
      case 'G':
      case 'N':   /* unknown end: as C/G, as in the santalucia_2004 branch */
        ds_sum += 28;
        dh_sum += -1;
        break;
    }
  } else if(tm_method == santalucia_2004) {
    /* Start of the helix: dH +0.2 kcal/mol, dS -5.7 cal/(K*mol) */
    ds_sum += 57;
    dh_sum += -2;

    if(self_complementary == 1) {
      ds_sum += 14;
    }

    /** Terminal penalty **/
    switch (upper_base(seq[0])) {
      case 'A':
      case 'T':
        ds_sum += -69;
        dh_sum += -22;
        break;
    }
    /* Sum the pairs up */
    for (i = 0; i < last; i++) {
      ds_sum += SantaLucia_2004_dS[base_codes[i]][base_codes[i+1]];
      dh_sum += SantaLucia_2004_dH[base_codes[i]][base_codes[i+1]];
    }
    /** Terminal penalty **/
    switch (upper_base(seq[last])) {
      case 'A':
      case 'T':
        ds_sum += -69;
        dh_sum += -22;
        break;
    }
  } else {
    /* Start of the helix: dS -10.8 cal/(K*mol); no terms for the ends */
    ds_sum = 108;
    /* Sum the pairs up */
    for (i = 0; i < last; i++) {
      ds_sum += Breslauer_1986_dS[base_codes[i]][base_codes[i+1]];
      dh_sum += Breslauer_1986_dH[base_codes[i]][base_codes[i+1]];
    }
  }

  dh = dh_sum * -100.0;   /*
                           * Nearest-neighbor thermodynamic values for dh
                           * are given in 100 cal/mol of interaction.
                           */
  ds = ds_sum * -0.1;      /*
                            * Nearest-neighbor thermodynamic values for ds
                            * are in .1 cal/K per mol of interaction.
                            */
  tm_res.tm=0;  /* Melting temperature */

  /* Tm shift by DMSO and formamide. The fraction bound at the
     annealing temperature is computed at the temperature shifted the
     other way, so that 50% are bound at the Tm also with DMSO or
     formamide. */
  tm_corr = -dmso_conc * dmso_fact
            + (0.453 * ((double) num_gc) / seq_len - 2.88) * formamide_conc;

   /**********************************************/
  if (salt_corrections == schildkraut) {
    double salt_corr = 16.6 * log10(sodium_equivalent); /* in C */
    tm_res.tm = dh / (ds + 1.987 * log(dna_conc/4000000000.0)) + salt_corr - KELVIN_OFFSET;
    tm_res.tm -= dmso_conc * dmso_fact;
    tm_res.tm += (0.453 * ((double) num_gc) / seq_len - 2.88) * formamide_conc;
    if (annealing_temp > 0.0) {
      dg = dh - (annealing_temp - salt_corr - tm_corr + KELVIN_OFFSET) * ds;
      ka = exp(-dg / (1.987 * (annealing_temp - salt_corr - tm_corr + KELVIN_OFFSET)));
      tm_res.bound = fraction_bound((dna_conc/4000000000.0) * ka);
    }
  } else if (salt_corrections == santalucia) {
    ds = ds + 0.368 * (seq_len - 1) * log(sodium_equivalent);
    if(self_complementary == 1) {
      /* Self-complementary: both strands are the same molecule, so ln(C) */
      tm_res.tm = dh / (ds + 1.987 * log(dna_conc/1000000000.0)) - KELVIN_OFFSET;
      tm_res.tm -= dmso_conc * dmso_fact;
      tm_res.tm += (0.453 * ((double) num_gc) / seq_len - 2.88) * formamide_conc;
      if (annealing_temp > 0.0) {
        dg = dh - (annealing_temp - tm_corr + KELVIN_OFFSET) * ds;
        ka = exp(-dg / (1.987 * (annealing_temp - tm_corr + KELVIN_OFFSET)));
        tm_res.bound = fraction_bound((dna_conc/1000000000.0) * ka);
      }
    } else {
      /* Two different strands with C / 2 each, so ln(C / 4) */
      tm_res.tm = dh / (ds + 1.987 * log(dna_conc/4000000000.0)) - KELVIN_OFFSET;
      tm_res.tm -= dmso_conc * dmso_fact;
      tm_res.tm += (0.453 * ((double) num_gc) / seq_len - 2.88) * formamide_conc;
      if (annealing_temp > 0.0) {
        dg = dh - (annealing_temp - tm_corr + KELVIN_OFFSET) * ds;
        ka = exp(-dg / (1.987 * (annealing_temp - tm_corr + KELVIN_OFFSET)));
        tm_res.bound = fraction_bound((dna_conc/4000000000.0) * ka);
      }
    }
  } else if (salt_corrections == owczarzy) {
    double gc_fraction;
    double free_divalent; /* conc of divalent cations minus dNTP conc */
    double owczarzy_corr; /* added to 1/Tm, in 1/K */
    gc_fraction = (double)num_gc/((double)seq_len);
    /**** BEGIN: UPDATED SALT BY OWCZARZY *****/
    /* This correction changes 1/Tm; the other two change the Tm or the
       entropy. salt_conc holds only the monovalent cations, free_divalent is
       in mol/l. The gas constant is 1.9872 on purpose, not 1.987 as above. */
    /* different salt corrections for monovalent (Owczarzy et al.,2004)
       and divalent cations (Owczarzy et al.,2008)
    */
    /* competition bw magnesium and monovalent cations, see Owczarzy et al., 2008 Figure 9 and Equation 16 */

    /* Below this value of div_monov_ratio Eq 22 (monovalent corr, Owczarzy et
       al., 2004) should be used, otherwise Eq 16 (divalent corr, Owczarzy et
       al., 2008) */
    static const double div_monov_ratio_limit = 0.22;
    double div_monov_ratio;
    if(dntp_conc >= divalent_conc) {
      free_divalent = 0.00000000001; /* not to get log(0) */
    } else {
      free_divalent = (divalent_conc - dntp_conc)/1000.0;
    }
    double owczarzy_a = 0,owczarzy_b = 0,owczarzy_c = 0,owczarzy_d = 0,owczarzy_e = 0,owczarzy_f = 0,owczarzy_g = 0;
    if(salt_conc==0) {
      div_monov_ratio = 6.0;
    } else if (dntp_conc >= divalent_conc) {
      div_monov_ratio = 0.0; /* no free divalent cations: Eq 22 */
    } else {
      /* if conc of monov cations is provided a ratio is calculated to further
         calculate the _correct_ correction */
      div_monov_ratio = (sqrt(free_divalent))/(salt_conc/1000);
    }
    if (div_monov_ratio < div_monov_ratio_limit) {
      /* use only monovalent salt correction, Eq 22 (Owczarzy et al., 2004) */
      owczarzy_corr = (((4.29 * gc_fraction) - 3.95) * pow(10,-5) * log(salt_conc / 1000.0))
                   + (9.40 * pow(10,-6) * (pow(log(salt_conc / 1000.0),2)));
    } else {
      /* magnesium effects are dominant, Eq 16 (Owczarzy et al., 2008) is used */
      owczarzy_a =  3.92 * pow(10,-5);
      owczarzy_b = -9.11 * pow(10,-6);
      owczarzy_c =  6.26 * pow(10,-5);
      owczarzy_d =  1.42 * pow(10,-5);
      owczarzy_e = -4.82 * pow(10,-4);
      owczarzy_f =  5.25 * pow(10,-4);
      owczarzy_g =  8.31 * pow(10,-5);
      if(div_monov_ratio < 6.0) {
        /* in particular ratio of conc of monov and div cations
         *             some parameters of Eq 16 must be corrected (a,d,g) */
        owczarzy_a = 3.92 * pow(10,-5) * (0.843 - (0.352 * sqrt(salt_conc/1000.0) * log(salt_conc/1000.0)));
        owczarzy_d = 1.42 * pow(10,-5) * (1.279 - 4.03 * pow(10,-3) * log(salt_conc/1000.0) - 8.03 * pow(10,-3) * pow(log(salt_conc/1000.0),2));
        owczarzy_g = 8.31 * pow(10,-5) * (0.486 - 0.258 * log(salt_conc/1000.0) + 5.25 * pow(10,-3) * pow(log(salt_conc/1000.0),3));
      }

      owczarzy_corr = owczarzy_a + (owczarzy_b * log(free_divalent))
                     + gc_fraction * (owczarzy_c + (owczarzy_d * log(free_divalent)))
                     + (1/(2 * (((double) seq_len)- 1))) * (owczarzy_e + (owczarzy_f * log(free_divalent)) + owczarzy_g * (pow((log(free_divalent)),2)));
    }
    /**** END: UPDATED SALT BY OWCZARZY *****/
    if (self_complementary == 1) {
      /* As above: ln(C) for a self-complementary oligo, otherwise ln(C /
         4) */
      tm_res.tm = 1/((1/(dh
                    /
                    (ds + 1.9872 * log(dna_conc/1000000000.0)))) + owczarzy_corr) - KELVIN_OFFSET;
    } else {
      tm_res.tm = 1/((1/(dh
                      /
                      (ds + 1.9872 * log(dna_conc/4000000000.0)))) + owczarzy_corr) - KELVIN_OFFSET;
    }
    tm_res.tm -= dmso_conc * dmso_fact;
    tm_res.tm += (0.453 * ((double) num_gc) / ((double) seq_len) - 2.88) * formamide_conc;
  } /* END else if (salt_corrections == owczarzy) { */
  /***************************************/
  /* An impossible concentration can make one of the denominators 0 */
  if (!isfinite(tm_res.tm)) {
    tm_res.tm = OLIGOTM_ERROR;
  }
  return tm_res;
}

double
oligodg(const char *seq,    /* The sequence. */
        int tm_method)
{
  register int dg_sum = 0;
  int base_codes[MAX_PRIMER_LENGTH+1];
  int seq_len, last, i, self_complementary;

  /* SantaLucia & Hicks (2004) use the same nearest-neighbor dG values
     as SantaLucia (1998), so both share the branch below. */
  if (tm_method != breslauer_1986
      && tm_method != santalucia_1998
      && tm_method != santalucia_2004)
    return OLIGOTM_ERROR;

  seq_len = strlen(seq);
  if (seq_len < 1 || seq_len > MAX_PRIMER_LENGTH)
    return OLIGOTM_ERROR;

  /* Translate to int array */
  for (i = 0; i < seq_len; i++) {
    switch (upper_base(seq[i])) {
      case 'A':
        base_codes[i] = 0;
        break;
      case 'C':
        base_codes[i] = 1;
        break;
      case 'G':
        base_codes[i] = 2;
        break;
      case 'T':
        base_codes[i] = 3;
        break;
      case 'N':
        base_codes[i] = 4;
        break;
      default:
        return OLIGOTM_ERROR;
    }
  }

  last = seq_len - 1;
  if ((tm_method == santalucia_1998) || (tm_method == santalucia_2004)) {
    dg_sum  = -1960; /* Initial dG */

    self_complementary = is_self_complementary(seq);
    if(self_complementary == 1) {
      dg_sum += -430; /* symmetry correction for dG */
    }

    /** Terminal penalty **/
    switch (upper_base(seq[0])) {
      case 'A':
      case 'T':
        dg_sum += -50; /* terminal AT penalty */
        break;
    }
     /* Sum the pairs up */
    for (i = 0; i < last; i++) {
      dg_sum += SantaLucia_1998_dG[base_codes[i]][base_codes[i+1]];
    }
    /** Terminal penalty **/
    switch (upper_base(seq[last])) {
      case 'A':
      case 'T':
        dg_sum += -50; /* terminal AT penalty */
        break;
    }
  } else {
    /* Sum the pairs up */
    for (i = 0; i < last; i++) {
      dg_sum += Breslauer_1986_dG[base_codes[i]][base_codes[i+1]];
    }
  }

  return dg_sum / 1000.0;
}

double end_oligodg(const char *seq,
  int end_len, /* Number of bases at the 3' end */
  int tm_method)
{
  int seq_len = strlen(seq);

  if (tm_method != breslauer_1986
      && tm_method != santalucia_1998
      && tm_method != santalucia_2004)
    return OLIGOTM_ERROR;

  return
    seq_len < end_len
    ? oligodg(seq,tm_method) :
    oligodg(seq + (seq_len - end_len),tm_method);
}

/* See oligotm.h for documentation of arguments. */
tm_ret seqtm(const  char *seq,
             double dna_conc,
             double salt_conc,
             double divalent_conc,
             double dntp_conc,
             double dmso_conc,
             double dmso_fact,
             double formamide_conc,
             int    nn_max_len,
             tm_method_type tm_method,
             salt_correction_type salt_corrections,
             double annealing_temp)
{
  int seq_len = strlen(seq);
  tm_ret tm_res;
  tm_res.bound = OLIGOTM_ERROR;
  tm_res.tm = OLIGOTM_ERROR;
  if (tm_method != breslauer_1986
      && tm_method != santalucia_1998
      && tm_method != santalucia_2004)
    return tm_res;
  if (salt_corrections != schildkraut
      && salt_corrections != santalucia
      && salt_corrections != owczarzy)
    return tm_res;

  if (seq_len > nn_max_len) {
    return long_seq_tm(seq, 0, seq_len, salt_conc, divalent_conc, dntp_conc,
                       dmso_conc, dmso_fact, formamide_conc);
  } else {
    return oligotm(seq, dna_conc, salt_conc, divalent_conc, dntp_conc, dmso_conc,
                   dmso_fact, formamide_conc, tm_method, salt_corrections, annealing_temp);
  }
}

/* See oligotm.h for documentation on this function and the formula it
   uses. */
tm_ret
long_seq_tm(const char *seq,
            int first,
            int length,
            double salt_conc,
            double divalent_conc,
            double dntp_conc,
            double dmso_conc,
            double dmso_fact,
            double formamide_conc)
{
  int num_gc = 0;
  double sodium_equivalent; /* all cations as monovalent ones, in mol/l */
  const char *base_ptr, *seq_end;
  tm_ret tm_res;
  tm_res.bound = OLIGOTM_ERROR;
  tm_res.tm = OLIGOTM_ERROR;

  if (divalent_to_monovalent(divalent_conc, dntp_conc) == OLIGOTM_ERROR)
    return tm_res;

  sodium_equivalent
    = (salt_conc + divalent_to_monovalent(divalent_conc, dntp_conc)) / 1000.0;
  /* log10() below; the negated test also rejects NaN */
  if (!(sodium_equivalent > 0.0)) {
    return tm_res;
  }

  if ((unsigned) (first + length) > strlen(seq) || first < 0 || length <= 0)
    return tm_res;
  seq_end = &seq[first + length];
  /* Length <= 0 is nonsensical. */
  for (base_ptr = &seq[first]; base_ptr < seq_end; base_ptr++) {
    char base = upper_base(*base_ptr);
    if ('G' == base || 'C' == base) {
      num_gc++;
    }
  }

  tm_res.tm = 81.5 - dmso_conc * dmso_fact
                + (0.453 * ((double) num_gc) / ((double) length) - 2.88) * formamide_conc
                + (16.6 * log10(sodium_equivalent))
                + (41.0 * (((double) num_gc) / ((double) length)))
                - (600.0 / ((double) length));

  return tm_res;
}

/* See oligotm.h */
int is_self_complementary(const char* seq) {
             register char base_from_start;
             register char base_from_end;
             const char *base_from_end_ptr=seq;
             int i = 0;
             int seq_len=strlen(seq);
             int half_len = seq_len/2;
  if(seq_len%2==1) {
    return 0;
  }
  base_from_end_ptr+=seq_len;
  base_from_end_ptr--;
  while(i<half_len) {
    i++;
    base_from_start=upper_base(*seq);
    base_from_end=upper_base(*base_from_end_ptr);
    /* Only Watson-Crick pairs count; an N may be any base, so the
       sequence is not known to be symmetric (as thal_is_self_complementary() in
       thal.c) */
    if (!((base_from_start=='A' && base_from_end=='T')
          || (base_from_start=='T' && base_from_end=='A')
          || (base_from_start=='C' && base_from_end=='G')
          || (base_from_start=='G' && base_from_end=='C'))) {
      return 0;
    }
    seq++;
    base_from_end_ptr--;
  }
  return 1;
}

/* Convert divalent salt concentration to monovalent */
double divalent_to_monovalent(double divalent_conc,
                              double dntp_conc)
{
  if(divalent_conc<0 || dntp_conc<0) return OLIGOTM_ERROR;
  if(divalent_conc<dntp_conc)
    /* The dNTPs bind all divalent cations, none is left */
    divalent_conc=dntp_conc;
  return 120*(sqrt(divalent_conc-dntp_conc));
}
