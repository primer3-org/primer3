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


#ifndef _OLIGO_TM
#define _OLIGO_TM 1

#ifdef __cplusplus
  extern "C" {
#endif

#define OLIGOTM_ERROR -999999.9999

/* In all functions below lowercase letters count like uppercase letters. */

/* Result of oligotm(), seqtm() and long_seq_tm() */
typedef struct tm_ret {
  double tm;     /* In C, or OLIGOTM_ERROR */
  double bound;  /* Percent of the primers that are bound at annealing_temp.
                    OLIGOTM_ERROR if annealing_temp is 0 or less, with the
                    owczarzy correction and from long_seq_tm(). */
} tm_ret;

/* Return the delta G of disruption of the last end_len bases of seq, or of the
   whole oligo if it is shorter, as if they were an oligo of their own. Unit,
   sign and errors as for oligodg(). */
double end_oligodg(const char *seq, int end_len, int tm_method);

/* Calculate the melting temperature of substr(seq, first, length) using the
   formula from Bolton and McCarthy, PNAS 48:1390 (1962) as presented in
   Sambrook, Fritsch and Maniatis, Molecular Cloning, p 11.46 (1989, CSHL
   Press).

   Tm = 81.5 + 16.6(log10([Na+])) + .41*(%GC) - 600/length
             - [DMSO] * dmso_fact
             + (0.453 * GC_fract - 2.88) * [formamide]

   Where [Na+] is the molar sodium concentration, (%GC) is the percent of Gs
   and Cs in the sequence, and length is the length of the sequence.

   [DMSO] is the percent concentration of DMSO and dmso_fact the correction
   factor, by default 0.6. GC_fract is the fraction of C and G in seq
   and [formamide] the concentration of formamide in mol/l. See
   primer3_manual.htm for details and citations.

   A similar formula is used by the prime primer selection program in GCG
   (http://www.gcg.com), which instead uses 675.0 / length in the last term
   (after F. Baldino, Jr, M.-F. Chesselet, and M.E.  Lewis, Methods in
   Enzymology 168:766 (1989) eqn (1) on page 766 without the mismatch and
   formamide terms).  The formulas here and in Baldino et al. assume Na+ rather
   than K+.  According to J.G. Wetmur, Critical Reviews in BioChem. and
   Mol. Bio. 26:227 (1991) 50 mM K+ should be equivalent in these formulae to .2
   M Na+.

   This function takes salt_conc to be the millimolar (mM) concentration,
   since mM is the usual units in PCR applications.

   It returns OLIGOTM_ERROR for a negative divalent_conc or dntp_conc, if
   there is no salt (salt_conc together with the divalent cations 0 or
   less), and if first and length are not within seq.

 */
tm_ret long_seq_tm(const char *seq,
                   int first, 
                   int length, 
                   double salt_conc, 
                   double divalent_conc, 
                   double dntp_conc,
                   double dmso_conc,
                   double dmso_fact,
                   double formamide_conc);

/* 
   For oligotm() and seqtm()

   Both functions return the melting temperature of the given oligo
   calculated as specified by user.  oligotm() returns OLIGOTM_ERROR
   for sequences shorter than 2 or longer than MAX_PRIMER_LENGTH bases
   (which is defined elsewhere), for letters other than A, C, G, T and
   N, for a dna_conc of 0 or less, for a negative salt_conc,
   divalent_conc or dntp_conc, and if there is no salt at all (salt_conc
   0 and divalent_conc not above dntp_conc).  seqtm() uses oligotm() for
   sequences of length <= nn_max_len, and long_seq_tm(), a G+C% based
   formula, for longer sequences.

   We use the following typedefs:
*/
typedef enum tm_method_type {
        breslauer_1986      = 0,
        santalucia_1998     = 1,
        santalucia_2004     = 2,
} tm_method_type;

typedef enum salt_correction_type {
        schildkraut    = 0,
        santalucia     = 1,
        owczarzy       = 2,
} salt_correction_type;

/*
   If tm_method==santalucia_1998, then the table of
   nearest-neighbor thermodynamic parameters and method for Tm
   calculation in the paper [SantaLucia JR (1998) "A unified view of
   polymer, dumbbell and oligonucleotide DNA nearest-neighbor
   thermodynamics", Proc Natl Acad Sci 95:1460-65
   http://dx.doi.org/10.1073/pnas.95.4.1460] is used.
   *THIS IS THE RECOMMENDED VALUE*.

   If tm_method==santalucia_2004, then the same method is used with
   the table of nearest-neighbor thermodynamic parameters in the paper
   [SantaLucia JR and Hicks D (2004) "The thermodynamics of DNA
   structural motifs", Annu Rev Biophys Biomol Struct 33:415-40
   http://dx.doi.org/10.1146/annurev.biophys.32.110601.141800].

   If tm_method==breslauer_1986, then method for Tm
   calculations in the paper [Rychlik W, Spencer WJ and Rhoads RE
   (1990) "Optimization of the annealing temperature for DNA
   amplification in vitro", Nucleic Acids Res 18:6409-12
   http://www.pubmedcentral.nih.gov/articlerender.fcgi?tool=pubmed&pubmedid=2243783].
   and the thermodynamic parameters in the paper [Breslauer KJ, Frank
   R, Bloecker H and Marky LA (1986) "Predicting DNA duplex stability
   from the base sequence" Proc Natl Acad Sci 83:3746-50
   http://dx.doi.org/10.1073/pnas.83.11.3746], are used.  This is
   the method and the table that primer3 used up to and including
   version 1.0.1
 
   If salt_corrections==schildkraut, then formula for
   salt correction in the paper [Schildkraut, C, and Lifson, S (1965)
   "Dependence of the melting temperature of DNA on salt
   concentration", Biopolymers 3:195-208 (not available on-line)] is
   used.  This is the formula that primer3 used up to and including
   version 1.0.1.  Self-complementary oligos get the symmetry
   correction of the entropy (only with the two SantaLucia tables), but
   not that of the concentration.  They are useless as PCR primers, so
   the old formula is kept.

   If salt_corrections==santalucia, then formula for
   salt correction suggested by the paper [SantaLucia JR (1998) "A
   unified view of polymer, dumbbell and oligonucleotide DNA
   nearest-neighbor thermodynamics", Proc Natl Acad Sci 95:1460-65
   http://dx.doi.org/10.1073/pnas.95.4.1460] is used.

   *THIS IS THE RECOMMENDED VALUE*. 
  
   If salt_corrections==owczarzy, then formula for
   salt correction in the paper [Owczarzy, R., Moreira, B.G., You, Y., 
   Behlke, M.A., and Walder, J.A. (2008) "Predicting stability of DNA 
   duplexes in solutions containing magnesium and monovalent cations", 
   Biochemistry 47:5336-53 http://dx.doi.org/10.1021/bi702363u] is used.
   If sqrt([Mg++]) / [monovalent cations] (both molar) is below 0.22,
   the monovalent salt correction (Eq 22) in the paper [Owczarzy R,
   You Y, Moreira BG, Manthey JA, Huang L, Behlke MA and Walder JA
   (2004) "Effects of sodium ions on DNA duplex oligomers: Improved
   predictions of melting temperatures", Biochemistry 43:3537-54
   http://dx.doi.org/10.1021/bi034621r] is used instead.

 */

tm_ret oligotm(const  char *seq,     /* The sequence. */
               double dna_conc,      /* DNA concentration (nanomolar). */
               double salt_conc,     /* Salt concentration (millimolar). */
               double divalent_conc, /* Concentration of divalent cations (millimolar) */
               double dntp_conc,     /* Concentration of dNTPs (millimolar) */
               double dmso_conc,     /* Concentration of DMSO (%) */
               double dmso_fact,     /* DMSO correction factor, default 0.6 */
               double formamide_conc, /* Concentration of formamide (mol/l) */
               tm_method_type tm_method,    /* See description above. */
               salt_correction_type salt_corrections, /* See description above. */
               double annealing_temp /* Actual annealing temperature of the PCR reaction */
               );

/* Return the melting temperature of a given sequence, 'seq', of any
   length.
*/
tm_ret seqtm(const  char *seq,  /* The sequence. */
             double dna_conc,   /* DNA concentration (nanomolar). */
             double salt_conc,  /* Concentration of monovalent cations (millimolar). */
             double divalent_conc, /* Concentration of divalent cations (millimolar) */
             double dntp_conc,     /* Concentration of dNTPs (millimolar) */
             double dmso_conc,     /* Concentration of DMSO (%) */
             double dmso_fact,     /* DMSO correction factor, default 0.6 */
             double formamide_conc, /* Concentration of formamide (mol/l) */
             int    nn_max_len,  /* The maximum sequence length for
                                    using the nearest neighbor model
                                    (as implemented in oligotm).  For
                                    sequences longer than this, seqtm
                                    uses the "GC%" formula implemented
                                    in long_seq_tm.
                                 */

             tm_method_type  tm_method,       /* See description above. */
             salt_correction_type salt_corrections, /* See description above. */
             double annealing_temp /* Actual annealing temperature of the PCR reaction */
             );

     
/* Return the delta G of disruption of seq from the nearest neighbor model in
   kcal/mol: the higher, the more stable (the delta G of binding has the
   opposite sign). It holds for 37 C (SantaLucia) or 25 C (Breslauer) and is
   not corrected for salt. OLIGOTM_ERROR for 0 or more than MAX_PRIMER_LENGTH
   bases, for letters other than A, C, G, T and N and for an unknown
   tm_method. */
double oligodg(const char *seq, 
               int tm_method /* See description above. */
               );

/* Return 1 if seq is equal to its reverse complement (such as GAATTC), 0
   otherwise. An N makes it 0. */
int is_self_complementary(const char *seq);

/* Return the concentration of monovalent cations that has the same effect on
   the Tm as divalent: 120 * sqrt(divalent - dntp), all in mM. dNTPs bind
   divalent cations, so with more dNTPs than cations the result is 0. Returns
   OLIGOTM_ERROR for a negative argument. */

double divalent_to_monovalent(double divalent_conc, double dntp_conc);

#ifdef __cplusplus
    }
#endif

#endif
