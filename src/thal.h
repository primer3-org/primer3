/* Copyright (c) 1996-2027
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
 OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE. */

#ifndef _THAL_H
#define _THAL_H

#include <float.h>
#include <math.h>
#include <limits.h>

#ifdef __cplusplus
extern "C" {
#endif

#ifndef THAL_ERROR_SCORE
#define THAL_ERROR_SCORE -_INFINITY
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
   alignment. This value can be increased, but the time grows with the
   product of both lengths. Primer3 needs more than THAL_MAX_ALIGN bases
   only to check for mispriming in the template. */
#ifndef THAL_MAX_SEQ
#define THAL_MAX_SEQ 10000
#endif

/* The largest number of memory blocks that one call of thal() uses */
#define THAL_MAX_BLOCKS 20

/*** BEGIN CONSTANTS ***/

/* A macro and not a variable: it stands in the initial values of the
   parameter tables, where the Microsoft compiler accepts no variable */
#define _INFINITY INFINITY
extern const double KELVIN_OFFSET;
extern const int MAX_LOOP; /* largest maxLoop: the tables for bulges and
                              internal loops have 30 entries. The loop of a
                              hairpin may be longer. */
extern const int MIN_LOOP; /* smallest maxLoop, 0: no bulges and no internal
                              loops */

/*** END CONSTANTS ***/

/* BEGIN TYPEDEFs */

/* What thal() looks for. A dimer is chosen by its free energy at 37 C, a
   hairpin by its melting temperature. */
typedef enum thal_alignment_type {
  thal_any = 1,     /* dimer, wherever the sequences pair */
  thal_end1 = 2,    /* dimer, the 3' end of the first sequence is paired */
  thal_end2 = 3,    /* dimer, the 3' end of the second sequence is paired */
  thal_hairpin = 4, /* hairpin of the first sequence */
} thal_alignment_type;

/* Structure for passing arguments to THermodynamic ALignment calculation */
typedef struct {
  thal_alignment_type align_type; /* thal_any after set_thal_default_args() */
  int maxLoop;                    /* maximum size of a bulge or internal loop, 0 to 30; the loop
                                     at the end of a hairpin is not limited */
  double salt_conc;               /* concentration of monovalent cations in mM */
  double divalent_conc;           /* concentration of divalent cations in mM */
  double dntp_conc;               /* concentration of dNTPs in mM */
  double dna_conc;                /* concentration of the oligos in nM */
  double temp_kelvin;             /* temperature (Kelvin) of the reported dG; it does not
                                     change the structure */
  int dimer;                      /* used only by ntthal; thal() looks at align_type */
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
   (dH >= 0), tm, dg, ds and dh are 0 and align_end_1 and align_end_2
   are -1. For a hairpin that never forms only tm is 0. After an error
   tm is THAL_ERROR_SCORE, msg holds the reason and sec_struct is NULL;
   do not use the other fields. */
typedef struct {
  char msg[255];
  double tm; /* melting temperature in C */
  double dg; /* cal/mol, at the temperature temp_kelvin of thal_args */
  double ds; /* cal/(mol*K) */
  double dh; /* cal/mol */
  /* The terminal base pair of a dimer, counted from 1; -1 for a
     hairpin. align_end_1 counts from the 5' end of the first sequence,
     align_end_2 from the 3' end of the second one. With thal_end2 the
     sequences are swapped: align_end_1 counts from the 5' end of the
     second sequence, align_end_2 from the 3' end of the first one. */
  int align_end_1;
  int align_end_2;
  char *sec_struct; /* Drawn structure (THL_STRUCT) or NULL; set by
                       thal(), freed by the caller. One line for an output
                       tag: a line break is the two characters \n, the
                       degree sign &deg;, and the turn of a hairpin U+2510,
                       U+2502 and U+2518. */
  /* Not a result: the memory that thal() uses and frees at its end */
  int num_memory_blocks;
  void *memory_blocks[THAL_MAX_BLOCKS];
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

/* Bonus of a hairpin loop of 3 or 4 bases. loop_codes holds the closing base
   pair with the loop between, as numbers (A = 0, C = 1, G = 2, T = 3) and
   without a '\0'; bonus is in cal/mol or cal/(mol*K). */
struct triloop {
  char loop_codes[5];
  double bonus;
};

struct tetraloop {
  char loop_codes[6];
  double bonus;
};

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
  THL_FAST = 0,
  THL_GENERAL = 1,
  THL_DEBUG_F = 2,
  THL_DEBUG = 3,
  THL_STRUCT = 4
} thal_mode;

/*** END OF TYPEDEFS ***/

/* Fill *thal_args with default values: a dimer (thal_any), the concentrations
   that primer3_core uses by default, dG at 37 C, no DMSO and no formamide. Both
   functions set the same values; the second one is meant for probes. Call one
   of them before you set single members, so that all have a value. */
void set_thal_default_args(thal_args *thal_args);
void set_thal_oligo_default_args(thal_args *thal_args);

/* thal_load_parameters() reads the thermodynamic values (parameters)
   from the parameter files in params_dir into thal_parameters.
   get_thermodynamic_values() then stores them in the process-wide
   tables that thal() uses. Both return 0 on success and -1 on error,
   with the reason in thal_res->msg. After -1 from get_thermodynamic_values()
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

/* Sets all pointers in *thal_parameters to NULL. Call it once before the first
   thal_load_parameters(), which frees what *thal_parameters holds. Returns
   0. */
int thal_set_null_parameters(thal_parameters *thal_parameters);

int thal_load_parameters(const char *params_dir, thal_parameters *thal_parameters,
                         thal_results *thal_res);

/* Frees the loaded files in *thal_parameters and sets the pointers to NULL. The
   tables that get_thermodynamic_values() filled from them stay. Returns 0. */
int thal_free_parameters(thal_parameters *thal_parameters);

int get_thermodynamic_values(const thal_parameters *thal_parameters, thal_results *thal_res);

/* Frees loaded triloop and tetraloop tables at the end of the program. thal()
   then uses the built-in ones, but all other tables keep the loaded values.
   To go on with the built-in values, call thal_restore_default_values()
   instead. */
void destroy_thal_structures();

/* thal_restore_default_values() puts the built-in values back into the
   process-wide tables, after get_thermodynamic_values() has stored
   others (or failed half way), and frees loaded loop tables. */
void thal_restore_default_values(void);

/* Central method for finding the best alignment.  On error, thal_res->tm
   is set to THAL_ERROR_SCORE and a message is put in thal_res->msg.  If
   thal ran out of memory, thal_res->msg is "Out of memory" and errno is
   ENOMEM (thal sets errno to 0 at the start). An empty sequence is no
   error: the result is that without a structure, and thal_res->msg names
   the empty sequence.
   With align_type == thal_hairpin in thal_args only seq1 is folded and may
   have at most THAL_MAX_ALIGN bases. seq2 is checked like any sequence
   (not empty, at most THAL_MAX_SEQ bases) but is otherwise not used;
   primer3 passes seq1 twice.
   Checked are the pointers, the sequence lengths and in thal_args the
   align_type, maxLoop (0 to 30), dna_conc (> 0, except for hairpins) and
   the salt concentrations (finite and high enough for the salt
   correction). The other members of thal_args are used unchecked.
   Several threads can call thal() at the same time only if the library is
   compiled with -DP3_THREADS.
*/

void thal(const unsigned char *seq1, const unsigned char *seq2, const thal_args *thal_args,
          const thal_mode thal_mode, thal_results *thal_res);

#ifdef __cplusplus
}
#endif

#endif
