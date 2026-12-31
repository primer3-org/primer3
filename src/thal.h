/* Copyright (c) 1996 - 2018
 Whitehead Institute for Biomedical Research, Steve Rozen, Andreas Untergasser
 (http://purl.com/STEVEROZEN/), and Helen Skaletsky
 All rights reserved.

     This file is part the primer3 software suite.

     This software suite is free software;
     you can redistribute is and/or modify it under the terms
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
 THEORY OF LIABILITY, WHETHER IN CONTRACT, ST
 RICT LIABILITY, OR TORT
 (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
 OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE. */

#ifndef _THAL_H
#define _THAL_H

#include <float.h> /* ! mul ei ole float.h-d includes DBL_MAX */
#include <math.h>
#include <limits.h>

#ifdef __cplusplus
  extern "C" {
#endif

#ifndef THAL_ERROR_SCORE
# define THAL_ERROR_SCORE -_INFINITY
#endif

/* The maximum length of _one_ of the two sequences being aligned in a
   thermodynamic alignment. In other words, the length of one sequence
   must be <= THAL_MAX_ALIGN, but the other sequence can be longer.
   The rationale behind this value (60) is that this is the maximum
   reasonable length for nearest neighbor models. It is the maximum
   length at which we can restrict our model to only two states of
   melting: fully intact duplex or completely dissociated single
   strands. */
#ifndef THAL_MAX_ALIGN
#define THAL_MAX_ALIGN 60
#endif

/* The maximum length of the other sequence in a thermodynamic
   alignment. This value can be increased, though alignments against
   very long sequences will be quite slow. As of 2012-05-18, we only
   potentially see sequences longer this when checking for mispriming
   in the template ('max_template_mispriming') in libprimer3.c, which
   is really designed to find sites of ectopic primer very close (a
   few kilobases) from the location of the candidate primer. */
#ifndef THAL_MAX_SEQ
#define THAL_MAX_SEQ   10000
#endif

/* The largest number of memory blocks that one call of thal() uses */
#define THAL_MAX_BLOCKS 20

/*** BEGIN CONSTANTS ***/

/* A macro and not a variable: it stands in the initial values of the
   parameter tables, where the Microsoft compiler accepts no variable */
#define _INFINITY INFINITY
extern const double ABSOLUTE_ZERO;
extern const int MAX_LOOP; /* the maximum size of loop that can be calculated;
                              for larger loops formula must be implemented */
extern const int MIN_LOOP;

/*** END CONSTANTS ***/

/* BEGIN TYPEDEFs */

typedef enum thal_alignment_type {
  thal_any = 1,
  thal_end1 = 2,
  thal_end2 = 3,
  thal_hairpin = 4,
} thal_alignment_type;

/* Structure for passing arguments to THermodynamic ALignment calculation */
typedef struct {
   thal_alignment_type type; /* one of the
              1 THAL_ANY, (by default)
              2 THAL_END1,
              3 THAL_END2,
              4 THAL_HAIRPIN */
   int maxLoop;  /* maximum size of a bulge or internal loop, 0 to 30; the loop
                    at the end of a hairpin is not limited */
   double mv; /* concentration of monovalent cations */
   double dv; /* concentration of divalent cations */
   double dntp; /* concentration of dNTP-s */
   double dna_conc; /* concentration of oligonucleotides */
   double temp; /* temperature (Kelvin) of the reported dG; the structure is chosen at 37 C */
   int dimer; /* used only by ntthal; thal() looks at type */
   /* DMSO and formamide correct the reported melting temperature of a
      structure, also in the drawing, as oligotm() corrects the Tm of an
      oligo: Tm - dmso_conc * dmso_fact
         + (0.453 * GC fraction - 2.88) * formamide_conc,
      with the GC fraction of the paired bases of the structure. */
   double dmso_conc;      /* DMSO in percent; 0 by default */
   double dmso_fact;      /* DMSO correction factor; 0.6 by default */
   double formamide_conc; /* formamide in mol/l; 0 by default */
} thal_args;

/* Structure for receiving results from the thermodynamic alignment
   calculation. If there is no structure, or if a dimer never forms
   (dH >= 0), temp, dg, ds and dh are 0 and align_end_1 and align_end_2
   are -1. For a hairpin that never forms only temp is 0. After an error
   temp is THAL_ERROR_SCORE, msg holds the reason and sec_struct is NULL;
   do not use the other fields. */
typedef struct {
   char msg[255];
   double temp; /* melting temperature in C */
   double dg;   /* cal/mol, at the temperature temp of thal_args */
   double ds;   /* cal/(mol*K) */
   double dh;   /* cal/mol */
   /* The terminal base pair of a dimer, counted from 1; -1 for a
      hairpin. align_end_1 counts from the 5' end of the first sequence,
      align_end_2 from the 3' end of the second one. With thal_end2 the
      sequences are swapped: align_end_1 counts from the 5' end of the
      second sequence, align_end_2 from the 3' end of the first one. */
   int align_end_1;
   int align_end_2;
   char *sec_struct; /* Drawn structure (THL_STRUCT) or NULL; set by
                        thal(), freed by the caller */
   /* Not a result: the memory that thal() uses and frees at its end */
   int num_blocks;
   void *blocks[THAL_MAX_BLOCKS];
} thal_results;

/* The files from the directory primer3_config loaded as strings */
typedef struct thal_parameters {
  char *dangle_dh;
  char *dangle_ds;
  char *loops_dh;
  char *loops_ds;
  char *stack_dh;
  char *stack_ds;
  char *stackmm_dh;
  char *stackmm_ds;
  char *tetraloop_dh;
  char *tetraloop_ds;
  char *triloop_dh;
  char *triloop_ds;
  char *tstack2_dh;
  char *tstack2_ds;
} thal_parameters;

struct triloop {
  char loop[5];
  double value; };

struct tetraloop {
  char loop[6];
  double value; };

/*
 * What thal() does with the structure, besides filling thal_results:
 * THL_FAST    = 0 - nothing
 * THL_GENERAL = 1 - prints the values and the drawing to stdout (ntthal)
 * THL_DEBUG_F = 2 - prints the values of a dimer to stdout
 * THL_DEBUG   = 3 - prints the values to stdout, for a hairpin also the
 *                   drawing
 * THL_STRUCT  = 4 - returns the drawing in sec_struct, prints nothing
 * If there is no hairpin, THL_GENERAL and THL_DEBUG print a message to
 * stderr. A missing dimer is not reported, see align_end_1.
 */
typedef enum thal_mode { 
  THL_FAST    = 0,
  THL_GENERAL = 1,
  THL_DEBUG_F = 2,
  THL_DEBUG   = 3, 
  THL_STRUCT  = 4
} thal_mode;


/*** END OF TYPEDEFS ***/

void set_thal_default_args(thal_args *a);
void set_thal_oligo_default_args(thal_args *a);

/* thal_load_parameters() reads the thermodynamic values (parameters)
   from the parameter files in the directory 'path' into 'a'.
   get_thermodynamic_values() then stores them in the process-wide
   tables that thal() uses. Both return 0 on success and -1 on error,
   with the reason in o->msg. After -1 from get_thermodynamic_values()
   the tables are undefined (some may already hold the new values):
   call thal() only after a successful load. The numbers in the files
   have a '.' as decimal point and are read with strtod(), which
   follows LC_NUMERIC: it must be "C", the start value of every C
   program (see choose_primers() in libprimer3.h). Example (as in
   thal_main.c): */
#if 0
  thal_parameters tp;
  thal_results o;
  thal_set_null_parameters(&tp);
  if (thal_load_parameters(path, &tp, &o) == -1
      || get_thermodynamic_values(&tp, &o) != 0) {
    fprintf(stderr, "%s\n", o.msg);
    thal_free_parameters(&tp);
    exit(P3_EXIT_INPUT_ERROR);
  }
  thal_free_parameters(&tp);
#endif
int  thal_set_null_parameters(thal_parameters *a);

int  thal_load_parameters(const char *path, thal_parameters *a, thal_results* o);

int  thal_free_parameters(thal_parameters *a);

int  get_thermodynamic_values(const thal_parameters *tp, thal_results *o);

void destroy_thal_structures();

/* thal_restore_default_values() puts the built-in values back into the
   process-wide tables, after get_thermodynamic_values() has stored
   others (or failed half way), and frees loaded loop tables. */
void thal_restore_default_values(void);

/* Central method for finding the best alignment.  On error, o->temp
   is set to THAL_ERROR_SCORE and a message is put in o->msg.  If thal
   ran out of memory, o->msg is "Out of memory" and errno is ENOMEM
   (thal sets errno to 0 at the start). An empty sequence is no error:
   the result is that without a structure, and o->msg names the empty
   sequence.
   With a->type == thal_hairpin only oligo1 is folded and may have at
   most THAL_MAX_ALIGN bases. oligo2 is checked like any sequence (not
   empty, at most THAL_MAX_SEQ bases) but is otherwise not used;
   primer3 passes oligo1 twice.
   Checked are the pointers, the sequence lengths, a->type, a->maxLoop
   (0 to 30), a->dna_conc (> 0, except for hairpins) and the salt
   concentrations (finite and high enough for the salt correction).
   The other members of a are used unchecked.
   Several threads can call thal() at the same time only if the library is
   compiled with -DP3_THREADS.
*/

void thal(const unsigned char *oligo1, 
          const unsigned char *oligo2, 
          const thal_args* a,
          const thal_mode mode, 
          thal_results* o);

#ifdef __cplusplus
    }
#endif

#endif
