/*
    Amplicon3 calculates melting temperatures for amplicons.
    Copyright (c) 2021-2027 Andreas Untergasser

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <https://www.gnu.org/licenses/>.

    ----------------------------------------------------------------

    Amplicon3 is based on MeltPolymer.c from the DECIPHER package
    created by Erik Wright. DECIPHER is GPL-3 licensed.
*/

#ifndef _AMPLICON_TM
#define _AMPLICON_TM 1

#define AMP_MIN_LENGTH 20

#include <stddef.h> /* size_t */

#ifdef __cplusplus
  extern "C" {
#endif

/* error codes: 0 - no errors
                1 - out of memory
                2 - sodium equivalent concentration below 0.01 M
                3 - no melting temperature found between 60 and 100 C
                4 - Owczarzy salt correction is not supported
                5 - Breslauer parameters are not supported
                6 - the sequence contains no A, C, G or T
                7 - the sequence has fewer than AMP_MIN_LENGTH A, C, G or T
                8 - unknown value of tm_method or salt_corrections
                9 - a concentration of salt, divalent cations or dNTPs
                    is negative, or one of the values is not a number
               10 - ampliconfindsalt(): the melting temperature at the
                    lowest sodium concentration (10 mM) is already above
                    wanted_tm
               11 - ampliconfindsalt(): the melting temperature at the
                    highest sodium concentration (about 1 M) is still
                    below wanted_tm
*/

typedef struct amplicon_result {
    int amp_error;  /* See description above. */
    double salt_conc;  /* Salt concentration (millimolar). */
    double divalent_conc;  /* Concentration of divalent cations (millimolar) */
    double dntp_conc;  /* Concentration of dNTPs (millimolar) */
    double dmso_conc;  /* Concentration of DMSO (%) */
    double dmso_fact;  /* DMSO correction factor (default 0.6) */
    double formamide_conc;  /* Concentration of formamide (mol/l) */
    int seq_len;   /* Length of the sequence. */
    char *seq;     /* A, C, G and T of the sequence, in upper case. */
    double gc_content;  /* GC content of the sequence in % . */
    int num_temps;  /* Number of temperatures. */
    double *temps;  /* The temperatures in C: 60.0 to 100.0 in steps of 0.1. */
    double *pos_prob;  /* With output_format 0: the probability that pair i of
                          seq (from 0) is closed at temperature k is
                          pos_prob[i * num_temps + k]. */
    double *melt;  /* The melting curve [num_temps]: the mean of these
                      probabilities over all pairs, 0 to 1. */
    double *deriv;  /* The negative derivative of melt per C [num_temps]; its
                       peaks are the melting points. */
    int num_melt_points;  /* Number of melting points found, at most 10. */
    double melt_points[10];  /* The melting points in C, the highest first;
                                unused ones are -10. */
} amplicon_result;

/* Free the arrays of a result and set their pointers to NULL; *amp_res itself
   belongs to the caller. */
void free_amplicon_result(amplicon_result *amp_res);

void amp_init_memory_blocks(void **memory_blocks, int max_memory_blocks);

/* malloc() for the working memory of amplicontm(): notes the block in
   memory_blocks at the index 1 to *num_memory_blocks, so that
   amp_free_memory_blocks() can free all blocks at every return. The size of
   memory_blocks is not checked: it must be larger than the number of calls. */
void *amp_malloc(void **memory_blocks, int *num_memory_blocks, size_t num_bytes);

void amp_free_memory_blocks(void **memory_blocks, int num_memory_blocks);

void amp_zero_int(int *int_array, int num_elem);

void amp_zero_double(double *double_array, int num_elem);

typedef enum amp_tm_parameters_type {
        breslauer_amp      = 0,
        santalucia_amp     = 1,
} amp_tm_parameters_type;

typedef enum amp_salt_correction_type {
        schildkraut_salt_amp    = 0,
        santalucia_salt_amp     = 1,
        owczarzy_salt_amp       = 2,
} amp_salt_correction_type;

/*
   If tm_method==santalucia_amp, then the table of
   nearest-neighbor thermodynamic parameters and method for Tm
   calculation in the paper [SantaLucia JR (1998) "A unified view of
   polymer, dumbbell and oligonucleotide DNA nearest-neighbor
   thermodynamics", Proc Natl Acad Sci 95:1460-65
   http://dx.doi.org/10.1073/pnas.95.4.1460] is used.
   *THIS IS THE RECOMMENDED VALUE*.

   If tm_method==breslauer_amp, then method for Tm
   calculations in the paper [Rychlik W, Spencer WJ and Rhoads RE
   (1990) "Optimization of the annealing temperature for DNA
   amplification in vitro", Nucleic Acids Res 18:6409-12
   http://www.pubmedcentral.nih.gov/articlerender.fcgi?tool=pubmed&pubmedid=2243783].
   and the thermodynamic parameters in the paper [Breslauer KJ, Frank
   R, Bloecker H and Marky LA (1986) "Predicting DNA duplex stability
   from the base sequence" Proc Natl Acad Sci 83:3746-50
   http://dx.doi.org/10.1073/pnas.83.11.3746], are used.  This is
   the method and the table that primer3 used up to and including
   version 1.0.1. amplicontm() does not support it (error 5).

   If salt_corrections==schildkraut_salt_amp, then formula for
   salt correction in the paper [Schildkraut, C, and Lifson, S (1965)
   "Dependence of the melting temperature of DNA on salt
   concentration", Biopolymers 3:195-208 (not available on-line)] is
   used.  This is the formula that primer3 used up to and including
   version 1.0.1.

   If salt_corrections==santalucia_salt_amp, then formula for
   salt correction suggested by the paper [SantaLucia JR (1998) "A
   unified view of polymer, dumbbell and oligonucleotide DNA
   nearest-neighbor thermodynamics", Proc Natl Acad Sci 95:1460-65
   http://dx.doi.org/10.1073/pnas.95.4.1460] is used.

   *THIS IS THE RECOMMENDED VALUE*.

   The salt_corrections==owczarzy_salt_amp, according to formula for
   salt correction in the paper [Owczarzy, R., Moreira, B.G., You, Y.,
   Behlke, M.A., and Walder, J.A. (2008) "Predicting stability of DNA
   duplexes in solutions containing magnesium and monovalent cations",
   Biochemistry 47:5336-53 http://dx.doi.org/10.1021/bi702363u] is not
   supported.

 */

typedef enum amp_tm_formula_type {
        bolton_amp      = 0,
        wright_amp      = 1,
} amp_tm_formula_type;

/*
   If tm_formula==bolton_amp, then the formula from Bolton and McCarthy,
   PNAS 48:1390 (1962) as presented in Sambrook, Fritsch and Maniatis,
   Molecular Cloning, p 11.46 (1989, CSHL Press).

   Tm = 81.5 + 16.6*(log10([Na+] + sqrt([Mg++])*120/sqrt(1000)))
             + 0.41*(%GC) - 600/length
             - [DMSO] * dmso_fact
             + (0.453 * GC_fract - 2.88) * [formamide]

   Where [Na+] is the molar sodium concentration, [Mg++] is the molar
   magnesium concentration minus the molar dNTP concentration (0 if the
   dNTPs exceed the magnesium), (%GC) is the percent of Gs and Cs in the
   sequence, and length is the length of the sequence. [DMSO] is the
   percent concentration of DMSO and dmso_fact the correction factor,
   GC_fract is the fraction of Gs and Cs and [formamide] the
   concentration of formamide in mol/l.

   If tm_formula==wright_amp, then the formula from Wright and
   Vetsigian (2016) "DesignSignatures: a tool for designing primers
   that yields amplicons with distinct signatures.", Bioinformatics,
   32:1565-7 http://doi.org/10.1093/bioinformatics/btw047 is used.
   *THIS IS THE RECOMMENDED VALUE*.

 */




/* Calculate the melting points of a PCR product and, with wright_amp, its
   melting curve from 60 to 100 C. Characters of given_seq other than A, C, G
   and T are left out; positions in the result refer to its field seq. Look at
   the field amp_error first: with error 3 the curves are valid, after any other
   error do not use the rest. The caller frees the result with
   free_amplicon_result(), also after an error.
   output_format: 0       only pos_prob, no melting points
                  1 or 2  melt, deriv and melt_points, both the same; the
                          programs print the curves only with 2
   With bolton_amp there is no curve, only melt_points[0]. */
amplicon_result amplicontm(const  char *given_seq,  /* The sequence. */
                           double salt_conc,       /* Salt concentration (millimolar). */
                           double divalent_conc,   /* Concentration of divalent cations (millimolar) */
                           double dntp_conc,       /* Concentration of dNTPs (millimolar) */
                           double dmso_conc,       /* Concentration of DMSO (%) */
                           double dmso_fact,       /* DMSO correction factor (default 0.6) */
                           double formamide_conc,  /* Concentration of formamide (mol/l) */
                           amp_tm_parameters_type tm_method,           /* See description above. */
                           amp_salt_correction_type salt_corrections,  /* See description above. */
                           amp_tm_formula_type tm_formula,             /* See description above. */
                           int output_format  /* 0, 1 or 2, see above. */
                           );

/* Find the concentration of monovalent cations at which the highest melting
   point of given_seq is wanted_tm (rounded to 0.1 C), without divalent cations
   and dNTPs. Returns the result of amplicontm() for this concentration, which
   is in the field salt_conc (in mM), or error 10 or 11 if no concentration from
   10 mM to 1 M reaches wanted_tm. The melting points of a curve are multiples
   of 0.1 C, so a range of concentrations can fit; the result is its middle. */
amplicon_result ampliconfindsalt(const  char *given_seq,  /* The sequence. */
                                 double wanted_tm,    /* Desired melting temperature. */
                                 double dmso_conc,    /* Concentration of DMSO (%) */
                                 double dmso_fact,    /* DMSO correction factor (default 0.6) */
                                 double formamide_conc,  /* Concentration of formamide (mol/l) */
                                 amp_tm_parameters_type tm_method,           /* See description above. */
                                 amp_salt_correction_type salt_corrections,  /* See description above. */
                                 amp_tm_formula_type tm_formula,             /* See description above. */
                                 int output_format  /* See description above. */
                                 );

#ifdef __cplusplus
  }
#endif

#endif
