/* Private header shared among thal.c, thal_params.c, thal_trace.c,
   thal_draw.c and thal_util.c.
   Not part of the public API — do not include from outside this directory. */
#ifndef THAL_INTERNAL_H
#define THAL_INTERNAL_H

#include <math.h>
#include <setjmp.h>
#include <stddef.h>

#include "thal.h"  /* thal_mode, thal_results, etc. */

/* One cell dpt[i][j] of the DP table; i and j count from 1. Dimer: the best
   structure whose last pair is base i of sequence 1 with base j of the
   reversed sequence 2. Hairpin (i < j): the best structure that the pair (i,
   j) closes. */
struct dpt_entry {
   double H;  /* cal/mol; _INFINITY if i and j cannot pair */
   double S;  /* cal/(mol K), salt correction included; -1 if they cannot */
   int prev_i;  /* dimer: the pair before (i, j), -1 if there is none. Hairpin:
                   always -1. -2 = cell not calculated */
   int prev_j;
};

/* Defined in thal.c. */
extern const double TEMP_37C;
extern const double KELVIN_OFFSET;
extern const double START_ENTROPY;

#define isFinite(x) isfinite(x)

/* Allocators that longjmp through `_jmp_buf` on OOM after writing an
   error message to `thal_res`. Defined in thal_util.c. */
void *safe_calloc(size_t num_elem, size_t elem_size, jmp_buf _jmp_buf, thal_results *thal_res);
void *safe_malloc(size_t num_bytes, jmp_buf _jmp_buf, thal_results *thal_res);
void *safe_realloc(void *old_memory_block, size_t num_bytes, jmp_buf _jmp_buf, thal_results *thal_res);

/* The same for memory that thal() needs only until its end. The blocks are
   listed in thal_res, and thal() frees them together with thal_free_blocks(),
   also after a longjmp(). Do not call free() for them. */
void *thal_calloc(size_t num_elem, size_t elem_size, jmp_buf _jmp_buf, thal_results *thal_res);
void *thal_malloc(size_t num_bytes, jmp_buf _jmp_buf, thal_results *thal_res);
void *thal_realloc(void *old_memory_block, size_t num_bytes, jmp_buf _jmp_buf, thal_results *thal_res);
void thal_free_blocks(thal_results *thal_res);

/* Dump API.  No-ops when neither THAL_DPT_DUMP_MD nor THAL_DPT_DUMP_JSON
   is set in the environment.

     THAL_DPT_DUMP_MD=<path|->    markdown snapshots (- = stderr)
     THAL_DPT_DUMP_JSON=<path|->  JSON array of snapshots (- = stderr)

   The files stay open for all thal() calls of the process; see
   thal_trace.c. dpt_dump_end_call() ends one thal() call. */
void dpt_dump_end_call(void);
void dpt_dump(struct dpt_entry **dpt, int num_rows, int num_columns,
              int is_hairpin, const char *dump_title);
void prefix_dump(double *prefix_S, double *prefix_H, int strand1_len, const char *dump_title);

/* Secondary-structure text-art rendering. Defined in thal_draw.c. */
char *drawDimer(int *partner1, int *partner2, const thal_mode thal_mode, double temp_kelvin,
                const unsigned char *strand1, const unsigned char *strand2,
                int strand1_len, int strand2_len,
                jmp_buf _jmp_buf, thal_results *thal_res);
char *report_hairpin(int *partner, double dh, double ds, const thal_mode thal_mode,
                  double temp_kelvin, double tm_corr,
                  const unsigned char *strand1,
                  const unsigned char *strand2,
                  int strand1_len, int strand2_len,
                  jmp_buf _jmp_buf, thal_results *thal_res);

/* DNA-base → small-integer encoding (A=0, C=1, G=2, T=3, anything else=4).
   Defined in thal.c; needed by thal_params.c's triloop/tetraloop loaders. */
unsigned char base2int(char base);

/* Parameter file → table loaders. Each fills the destination array(s)
   from the corresponding `thal_parameters->*_dh` / `thal_parameters->*_ds`
   strings.  Defined and dispatched in thal_params.c, which also owns the
   (default-initialised) storage for the destination arrays. */
void getStack(double stackEntropies[5][5][5][5],
              double stackEnthalpies[5][5][5][5],
              const thal_parameters *thal_parameters, jmp_buf _jmp_buf, thal_results *thal_res);
void getStackmm(double stackmmEntropies[5][5][5][5],
                  double stackmmEnthalpies[5][5][5][5],
                  const thal_parameters *thal_parameters, jmp_buf _jmp_buf, thal_results *thal_res);
void getDangle(double dangleEntropies3[5][5][5],
               double dangleEnthalpies3[5][5][5],
               double dangleEntropies5[5][5][5],
               double dangleEnthalpies5[5][5][5],
               const thal_parameters *thal_parameters, jmp_buf _jmp_buf, thal_results *thal_res);
void getLoop(double hairpinLoopEntropies[30],
             double internalLoopEntropies[30],
             double bulgeLoopEntropies[30],
             double hairpinLoopEnthalpies[30],
             double internalLoopEnthalpies[30],
             double bulgeLoopEnthalpies[30],
             const thal_parameters *thal_parameters, jmp_buf _jmp_buf, thal_results *thal_res);
void getTstack2(double tstack2Entropies[5][5][5][5],
                double tstack2Enthalpies[5][5][5][5],
                const thal_parameters *thal_parameters, jmp_buf _jmp_buf, thal_results *thal_res);
void getTriloop(struct triloop **triloopEntropies,
                struct triloop **triloopEnthalpies,
                int *num_loops, const thal_parameters *thal_parameters,
                jmp_buf _jmp_buf, thal_results *thal_res);
void getTetraloop(struct tetraloop **tetraloopEntropies,
                  struct tetraloop **tetraloopEnthalpies,
                  int *num_loops, const thal_parameters *thal_parameters,
                  jmp_buf _jmp_buf, thal_results *thal_res);
void fill_atpS(double at_penalty, double atpS[5][5]);
void fill_atpH(double at_penalty, double atpH[5][5]);

/* Thermodynamic parameter tables.  Storage is provided by thal_params.c
   (the sole TU that includes thal_default_params.h, which carries the
   default initial values).  Everyone else reads them through these
   extern declarations.

   S is in cal/(mol K), H in cal/mol. The indices are bases as numbers, see
   base2int(), in this order:

      5'-X Y-3'    X-Z is a base pair, Y the next base after X towards the
      3'-Z W-5'    3' end, W the next base after Z towards the 5' end.

   stack, stackmm, tstack2: [X][Y][Z][W]; Y-W is a base pair in stack and a
   mismatch in the other two. dangle...3: [X][Y][Z]. dangle...5: [X][Z][W].
   atp: [X][Z]. Loop tables: [n - 1] is for n unpaired bases.
   S = -1 with H = _INFINITY means "not allowed". This includes every N (4),
   except in atp and as Y or W in tstack2, where it counts 0. */
extern double atpS[5][5];
extern double atpH[5][5];
extern double dangleEntropies3[5][5][5];
extern double dangleEnthalpies3[5][5][5];
extern double dangleEntropies5[5][5][5];
extern double dangleEnthalpies5[5][5][5];
extern double stackEntropies[5][5][5][5];
extern double stackEnthalpies[5][5][5][5];
extern double stackmmEntropies[5][5][5][5];
extern double stackmmEnthalpies[5][5][5][5];
extern double internalLoopEntropies[30];
extern double bulgeLoopEntropies[30];
extern double hairpinLoopEntropies[30];
extern double internalLoopEnthalpies[30];
extern double bulgeLoopEnthalpies[30];
extern double hairpinLoopEnthalpies[30];
extern double tstack2Entropies[5][5][5][5];
extern double tstack2Enthalpies[5][5][5][5];
extern int numTriloops;
extern int numTetraloops;
extern struct triloop *triloopEntropies;
extern struct triloop *triloopEnthalpies;
extern struct tetraloop *tetraloopEntropies;
extern struct tetraloop *tetraloopEnthalpies;
extern struct triloop defaultTriloopEntropies[];
extern struct triloop defaultTriloopEnthalpies[];
extern struct tetraloop defaultTetraloopEntropies[];
extern struct tetraloop defaultTetraloopEnthalpies[];

#endif /* THAL_INTERNAL_H */
