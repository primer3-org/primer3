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
static const double t_kelvin = 273.15;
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
upper_base(char c)
{
  return (char) (c & ~0x20);
}

/* Calculate the melting temperature of oligo s.  See
   oligotm.h for documentation of arguments.
*/
tm_ret
oligotm(const  char *s,
        double DNA_nM,
        double K_mM,
        double divalent_conc,
        double dntp_conc,
        double dmso_conc,
        double dmso_fact,
        double formamide_conc,
        tm_method_type  tm_method,
        salt_correction_type salt_corrections,
        double annealing_temp)
{
  int oligo_int[MAX_PRIMER_LENGTH+1];
  /* Sums in the units of the tables, that is with the opposite sign: dh in
     -100 cal/mol, ds in -0.1 cal/(K*mol). ds += 28 is an entropy of -2.8, dh
     += -23 an enthalpy of +2300. */
  register int dh = 0, ds = 0;
  double delta_H = 0.0;
  double delta_S = 0.0;
  double ddG, ka;
  double t_shift; /* Tm shift by DMSO and formamide */
  tm_ret ret;
  ret.bound = OLIGOTM_ERROR;
  double correction;
  int len, sym, i;
  int GC_count = 0;

  if(divalent_to_monovalent(divalent_conc, dntp_conc) == OLIGOTM_ERROR) {
    ret.Tm = OLIGOTM_ERROR;
    return ret;
  }
  /* The logarithms below need concentrations above 0; the negated tests
     also reject NaN */
  if (!(DNA_nM > 0.0) || !(K_mM >= 0.0)
      || !((K_mM + divalent_to_monovalent(divalent_conc, dntp_conc)) / 1000.0 > 0.0)) {
    ret.Tm = OLIGOTM_ERROR;
    return ret;
  }
  if (tm_method != breslauer_auto && tm_method != santalucia_auto
      && tm_method != santalucia_2004) {
    ret.Tm = OLIGOTM_ERROR;
    return ret;
  }
  if (salt_corrections != schildkraut
      && salt_corrections != santalucia
      && salt_corrections != owczarzy) {
    ret.Tm = OLIGOTM_ERROR;
    return ret;
  }

  len = strlen(s);
  if (len < 2 || len > MAX_PRIMER_LENGTH) {
    ret.Tm = OLIGOTM_ERROR;
    return ret;
  }

  /* Translate to int array */
  len = len - 1;
  for (i = 0; i < len + 1; i++) {
    switch (upper_base(s[i])) {
      case 'A':
        oligo_int[i] = 0;
        break;
      case 'C':
        oligo_int[i] = 1;
        GC_count++;
        break;
      case 'G':
        oligo_int[i] = 2;
        GC_count++;
        break;
      case 'T':
        oligo_int[i] = 3;
        break;
      case 'N':
        oligo_int[i] = 4;
        break;
      default:
        ret.Tm = OLIGOTM_ERROR;
        return ret;
    }
  }

  sym = symmetry(s); /*Add symmetry correction if seq is symmetrical*/
  if(tm_method == santalucia_auto) {
    if(sym == 1) {
      ds += 14;
    }

    /** Terminal penalty **/
    switch (upper_base(s[0])) {
      case 'A':
      case 'T':
        ds += -41;
        dh += -23;
        break;
      case 'C':
      case 'G':
      case 'N':   /* unknown end: as C/G, as in the santalucia_2004 branch */
        ds += 28;
        dh += -1;
        break;
    }
    /* Sum the pairs up */
    for (i = 0; i < len; i++) {
      ds += SantaLucia_1998_dS[oligo_int[i]][oligo_int[i+1]];
      dh += SantaLucia_1998_dH[oligo_int[i]][oligo_int[i+1]];
    }
    /** Terminal penalty **/
    switch (upper_base(s[len])) {
      case 'A':
      case 'T':
        ds += -41;
        dh += -23;
        break;
      case 'C':
      case 'G':
      case 'N':   /* unknown end: as C/G, as in the santalucia_2004 branch */
        ds += 28;
        dh += -1;
        break;
    }
  } else if(tm_method == santalucia_2004) {
    /* Start of the helix: dH +0.2 kcal/mol, dS -5.7 cal/(K*mol) */
    ds += 57;
    dh += -2;

    if(sym == 1) {
      ds += 14;
    }

    /** Terminal penalty **/
    switch (upper_base(s[0])) {
      case 'A':
      case 'T':
        ds += -69;
        dh += -22;
        break;
    }
    /* Sum the pairs up */
    for (i = 0; i < len; i++) {
      ds += SantaLucia_2004_dS[oligo_int[i]][oligo_int[i+1]];
      dh += SantaLucia_2004_dH[oligo_int[i]][oligo_int[i+1]];
    }
    /** Terminal penalty **/
    switch (upper_base(s[len])) {
      case 'A':
      case 'T':
        ds += -69;
        dh += -22;
        break;
    }
  } else {
    /* Start of the helix: dS -10.8 cal/(K*mol); no terms for the ends */
    ds = 108;
    /* Sum the pairs up */
    for (i = 0; i < len; i++) {
      ds += Breslauer_1986_dS[oligo_int[i]][oligo_int[i+1]];
      dh += Breslauer_1986_dH[oligo_int[i]][oligo_int[i+1]];
    }
  }

  delta_H = dh * -100.0;  /*
                           * Nearest-neighbor thermodynamic values for dh
                           * are given in 100 cal/mol of interaction.
                           */
  delta_S = ds * -0.1;     /*
                            * Nearest-neighbor thermodynamic values for ds
                            * are in .1 cal/K per mol of interaction.
                            */
  ret.Tm=0;  /* Melting temperature */
  len=len+1;

  /* Tm shift by DMSO and formamide. The fraction bound at the
     annealing temperature is computed at the temperature shifted the
     other way, so that 50% are bound at the Tm also with DMSO or
     formamide. */
  t_shift = -dmso_conc * dmso_fact
            + (0.453 * ((double) GC_count) / len - 2.88) * formamide_conc;

   /**********************************************/
  if (salt_corrections == schildkraut) {
    K_mM = K_mM + divalent_to_monovalent(divalent_conc, dntp_conc);
    correction = 16.6 * log10(K_mM/1000.0);
    ret.Tm = delta_H / (delta_S + 1.987 * log(DNA_nM/4000000000.0)) + correction - t_kelvin;
    ret.Tm -= dmso_conc * dmso_fact;
    ret.Tm += (0.453 * ((double) GC_count) / len - 2.88) * formamide_conc;
    if (annealing_temp > 0.0) {
      ddG = delta_H - (annealing_temp - correction - t_shift + t_kelvin) * delta_S;
      ka = exp(-ddG / (1.987 * (annealing_temp - correction - t_shift + t_kelvin)));
      ret.bound = fraction_bound((DNA_nM/4000000000.0) * ka);
    }
  } else if (salt_corrections == santalucia) {
    K_mM = K_mM + divalent_to_monovalent(divalent_conc, dntp_conc);
    delta_S = delta_S + 0.368 * (len - 1) * log(K_mM / 1000.0 );
    if(sym == 1) {
      /* Self-complementary: both strands are the same molecule, so ln(C) */
      ret.Tm = delta_H / (delta_S + 1.987 * log(DNA_nM/1000000000.0)) - t_kelvin;
      ret.Tm -= dmso_conc * dmso_fact;
      ret.Tm += (0.453 * ((double) GC_count) / len - 2.88) * formamide_conc;
      if (annealing_temp > 0.0) {
        ddG = delta_H - (annealing_temp - t_shift + t_kelvin) * delta_S;
        ka = exp(-ddG / (1.987 * (annealing_temp - t_shift + t_kelvin)));
        ret.bound = fraction_bound((DNA_nM/1000000000.0) * ka);
      }
    } else {
      /* Two different strands with C / 2 each, so ln(C / 4) */
      ret.Tm = delta_H / (delta_S + 1.987 * log(DNA_nM/4000000000.0)) - t_kelvin;
      ret.Tm -= dmso_conc * dmso_fact;
      ret.Tm += (0.453 * ((double) GC_count) / len - 2.88) * formamide_conc;
      if (annealing_temp > 0.0) {
        ddG = delta_H - (annealing_temp - t_shift + t_kelvin) * delta_S;
        ka = exp(-ddG / (1.987 * (annealing_temp - t_shift + t_kelvin)));
        ret.bound = fraction_bound((DNA_nM/4000000000.0) * ka);
      }
    }
  } else if (salt_corrections == owczarzy) {
    double gcFract;
    double free_divalent; /* conc of divalent cations minus dNTP conc */
    gcFract = (double)GC_count/((double)len);
    /**** BEGIN: UPDATED SALT BY OWCZARZY *****/
    /* This correction is added to 1/Tm, in 1/K; the other two change the Tm
       or the entropy. K_mM holds only the monovalent cations here,
       free_divalent is in mol/l. The gas constant is 1.9872 on purpose, not
       1.987 as above. */
    /* different salt corrections for monovalent (Owczarzy et al.,2004)
       and divalent cations (Owczarzy et al.,2008)
    */
    /* competition bw magnesium and monovalent cations, see Owczarzy et al., 2008 Figure 9 and Equation 16 */

    static const double crossover_point = 0.22; /* depending on the value of div_monov_ratio respect
                                                   to value of crossover_point Eq 16 (divalent corr, Owczarzy et al., 2008)
                                                   or Eq 22 (monovalent corr, Owczarzy et al., 2004) should be used */
    double div_monov_ratio;
    if(dntp_conc >= divalent_conc) {
      free_divalent = 0.00000000001; /* not to get log(0) */
    } else {
      free_divalent = (divalent_conc - dntp_conc)/1000.0;
    }
    double a = 0,b = 0,c = 0,d = 0,e = 0,f = 0,g = 0;
    if(K_mM==0) {
      div_monov_ratio = 6.0;
    } else if (dntp_conc >= divalent_conc) {
      div_monov_ratio = 0.0; /* no free divalent cations: Eq 22 */
    } else {
      div_monov_ratio = (sqrt(free_divalent))/(K_mM/1000); /* if conc of monov cations is provided
                                                              a ratio is calculated to further calculate
                                                              the _correct_ correction */
    }
    if (div_monov_ratio < crossover_point) {
      /* use only monovalent salt correction, Eq 22 (Owczarzy et al., 2004) */
      correction = (((4.29 * gcFract) - 3.95) * pow(10,-5) * log(K_mM / 1000.0))
                   + (9.40 * pow(10,-6) * (pow(log(K_mM / 1000.0),2)));
    } else {
      /* magnesium effects are dominant, Eq 16 (Owczarzy et al., 2008) is used */
      a =  3.92 * pow(10,-5);
      b = -9.11 * pow(10,-6);
      c =  6.26 * pow(10,-5);
      d =  1.42 * pow(10,-5);
      e = -4.82 * pow(10,-4);
      f =  5.25 * pow(10,-4);
      g =  8.31 * pow(10,-5);
      if(div_monov_ratio < 6.0) {
        /* in particular ratio of conc of monov and div cations
         *             some parameters of Eq 16 must be corrected (a,d,g) */
        a = 3.92 * pow(10,-5) * (0.843 - (0.352 * sqrt(K_mM/1000.0) * log(K_mM/1000.0)));
        d = 1.42 * pow(10,-5) * (1.279 - 4.03 * pow(10,-3) * log(K_mM/1000.0) - 8.03 * pow(10,-3) * pow(log(K_mM/1000.0),2));
        g = 8.31 * pow(10,-5) * (0.486 - 0.258 * log(K_mM/1000.0) + 5.25 * pow(10,-3) * pow(log(K_mM/1000.0),3));
      }

      correction = a + (b * log(free_divalent))
                     + gcFract * (c + (d * log(free_divalent)))
                     + (1/(2 * (((double) len)- 1))) * (e + (f * log(free_divalent)) + g * (pow((log(free_divalent)),2)));
    }
    /**** END: UPDATED SALT BY OWCZARZY *****/
    if (sym == 1) {
      /* As above: ln(C) for a self-complementary oligo, otherwise ln(C /
         4) */
      ret.Tm = 1/((1/(delta_H
                    /
                    (delta_S + 1.9872 * log(DNA_nM/1000000000.0)))) + correction) - t_kelvin;
    } else {
      ret.Tm = 1/((1/(delta_H
                      /
                      (delta_S + 1.9872 * log(DNA_nM/4000000000.0)))) + correction) - t_kelvin;
    }
    ret.Tm -= dmso_conc * dmso_fact;
    ret.Tm += (0.453 * ((double) GC_count) / ((double) len) - 2.88) * formamide_conc;
  } /* END else if (salt_corrections == owczarzy) { */
  /***************************************/
  /* An impossible concentration can make one of the denominators 0 */
  if (!isfinite(ret.Tm)) {
    ret.Tm = OLIGOTM_ERROR;
  }
  return ret;
}

double
oligodg(const char *s,      /* The sequence. */
        int tm_method)
{
  register int dg = 0;
  int oligo_int[MAX_PRIMER_LENGTH+1];
  int len, i, sym;

  /* SantaLucia & Hicks (2004) use the same nearest-neighbor dG values
     as SantaLucia (1998), so both share the branch below. */
  if (tm_method != breslauer_auto
      && tm_method != santalucia_auto
      && tm_method != santalucia_2004)
    return OLIGOTM_ERROR;

  len = strlen(s);
  if (len < 1 || len > MAX_PRIMER_LENGTH)
    return OLIGOTM_ERROR;

  /* Translate to int array */
  len = len - 1;
  for (i = 0; i < len + 1; i++) {
    switch (upper_base(s[i])) {
      case 'A':
        oligo_int[i] = 0;
        break;
      case 'C':
        oligo_int[i] = 1;
        break;
      case 'G':
        oligo_int[i] = 2;
        break;
      case 'T':
        oligo_int[i] = 3;
        break;
      case 'N':
        oligo_int[i] = 4;
        break;
      default:
        return OLIGOTM_ERROR;
    }
  }

  if ((tm_method == santalucia_auto) || (tm_method == santalucia_2004)) {
    dg  = -1960; /* Initial dG */

    sym = symmetry(s);
    if(sym == 1) {
      dg += -430; /* symmetry correction for dG */
    }

    /** Terminal penalty **/
    switch (upper_base(s[0])) {
      case 'A':
      case 'T':
        dg += -50; /* terminal AT penalty */
        break;
    }
     /* Sum the pairs up */
    for (i = 0; i < len; i++) {
      dg += SantaLucia_1998_dG[oligo_int[i]][oligo_int[i+1]];
    }
    /** Terminal penalty **/
    switch (upper_base(s[len])) {
      case 'A':
      case 'T':
        dg += -50; /* terminal AT penalty */
        break;
    }
  } else {
    /* Sum the pairs up */
    for (i = 0; i < len; i++) {
      dg += Breslauer_1986_dG[oligo_int[i]][oligo_int[i+1]];
    }
  }

  return dg / 1000.0;
}

double end_oligodg(const char *s,
  int len, /* Number of bases at the 3' end */
  int tm_method)
{
  int x = strlen(s);

  if (tm_method != breslauer_auto
      && tm_method != santalucia_auto
      && tm_method != santalucia_2004)
    return OLIGOTM_ERROR;

  return
    x < len
    ? oligodg(s,tm_method) :
    oligodg(s + (x - len),tm_method);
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
  int len = strlen(seq);
  tm_ret ret;
  ret.bound = OLIGOTM_ERROR;
  ret.Tm = OLIGOTM_ERROR;
  if (tm_method != breslauer_auto
      && tm_method != santalucia_auto
      && tm_method != santalucia_2004)
    return ret;
  if (salt_corrections != schildkraut
      && salt_corrections != santalucia
      && salt_corrections != owczarzy)
    return ret;

  if (len > nn_max_len) {
    return long_seq_tm(seq, 0, len, salt_conc, divalent_conc, dntp_conc,
                       dmso_conc, dmso_fact, formamide_conc);
  } else {
    return oligotm(seq, dna_conc, salt_conc, divalent_conc, dntp_conc, dmso_conc,
                   dmso_fact, formamide_conc, tm_method, salt_corrections, annealing_temp);
  }
}

/* See oligotm.h for documentation on this function and the formula it
   uses. */
tm_ret
long_seq_tm(const char *s,
            int start,
            int len,
            double salt_conc,
            double divalent_conc,
            double dntp_conc,
            double dmso_conc,
            double dmso_fact,
            double formamide_conc)
{
  int GC_count = 0;
  const char *p, *end;
  tm_ret ret;
  ret.bound = OLIGOTM_ERROR;
  ret.Tm = OLIGOTM_ERROR;

  if (divalent_to_monovalent(divalent_conc, dntp_conc) == OLIGOTM_ERROR)
    return ret;

  salt_conc = salt_conc + divalent_to_monovalent(divalent_conc, dntp_conc);
  /* log10() below; the negated test also rejects NaN */
  if (!(salt_conc / 1000.0 > 0.0)) {
    return ret;
  }

  if ((unsigned) (start + len) > strlen(s) || start < 0 || len <= 0)
    return ret;
  end = &s[start + len];
  /* Length <= 0 is nonsensical. */
  for (p = &s[start]; p < end; p++) {
    char base = upper_base(*p);
    if ('G' == base || 'C' == base) {
      GC_count++;
    }
  }

  ret.Tm = 81.5 - dmso_conc * dmso_fact
                + (0.453 * ((double) GC_count) / ((double) len) - 2.88) * formamide_conc
                + (16.6 * log10(salt_conc / 1000.0))
                + (41.0 * (((double) GC_count) / ((double) len)))
                - (600.0 / ((double) len));

  return ret;
}

/* See oligotm.h */
int symmetry(const char* seq) {
             register char s;
             register char e;
             const char *seq_end=seq;
             int i = 0;
             int seq_len=strlen(seq);
             int mp = seq_len/2;
  if(seq_len%2==1) {
    return 0;
  }
  seq_end+=seq_len;
  seq_end--;
  while(i<mp) {
    i++;
    s=upper_base(*seq);
    e=upper_base(*seq_end);
    /* Only Watson-Crick pairs count; an N may be any base, so the
       sequence is not known to be symmetric (as symmetry_thermo() in
       thal.c) */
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

/* Convert divalent salt concentration to monovalent */
double divalent_to_monovalent(double divalent,
                              double dntp)
{
  if(divalent<0 || dntp<0) return OLIGOTM_ERROR;
  if(divalent<dntp)
    /* The dNTPs bind all divalent cations, none is left */
    divalent=dntp;
  return 120*(sqrt(divalent-dntp));
}
