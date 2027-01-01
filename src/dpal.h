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
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/

#ifndef _DPAL_H
#define _DPAL_H
#include <limits.h> /* INT_MIN */

#ifdef __cplusplus
    extern "C" {
#endif

#define DPAL_ERROR_SCORE INT_MIN

#ifndef DPAL_MAX_ALIGN
#define DPAL_MAX_ALIGN   1600 /* 
                               * The maximum length of a sequence that can be
                               * aligned with _dpal_generic(), the only
                               * version that returns a path. It allocates up
                               * to 41 MB for each call.
                               */
#endif

#define DPAL_LOCAL        0  /* Return a local alignment. */
#define DPAL_GLOBAL_END   1  /* 
                              * Return a global alignment _anchored at the end
                              * of the first sequence_.
                              */
#define DPAL_GLOBAL       2  /* 
                              * Return an arbitrary global alignment, that is
                              * one anchored at the end of either the first or
                              * the second sequence.
                              */
#define DPAL_LOCAL_END    3   /* 
                               * Return a local alignment that includes the
                               * end (but not necessarily the beginning) of
                               * the first sequence.
                               */

/*
 * The global kinds are not Needleman-Wunsch alignments: they start at the
 * first base of one of the two sequences, and bases of the other one before
 * the start and after the end cost nothing.
 */

/* 
 * The data structure that stores the "scoring system matrix". (The scoring
 * system matrix data structure is of size UCHAR_MAX + 1 by UCHAR_MAX + 1.)
 */
typedef int dpal_ssm[UCHAR_MAX + 1][UCHAR_MAX + 1];

/* Structure for passing in arguments to the main function, dpal. */
typedef struct {
    int check_chars;        /* 
                             * If non-0, check for and raise an error on an
                             * illegal character in the input strings.
                             */
    int align_type;          /* 
                              * One of DPAL_GLOBAL, DPAL_LOCAL,
                              * DPAL_GLOBAL_END, DPAL_LOCAL_END
                              */
    int force_generic;      /* Force the use of the generic function. */
    int force_long_generic; /* 
                             * Force the use of the long generic no-path
                             * function.
                             */
    int gap_open;            /* Score of the first base of a gap, */
    int gap_extend;          /*
                              * and of each further one, both 0 or negative:
                              * n bases cost gap_open + (n - 1) * gap_extend.
                              */
    int max_gap;             /*
                              * The maximum allowable size for a gap,
                              * 0 for no gaps. Must not be negative.
                              */
    dpal_ssm score_matrix;   /*
                              * score_matrix[x][y] is the score of x opposite
                              * y in hundredths, 100 for a match. INT_MIN
                              * marks illegal characters.
                              */
} dpal_args;

/* Structure for receiving results from the main function, dpal. Positions
   count from 0. With DPM_FAST only the score is sure to be set;
   force_long_generic adds the end, every other mode the end and the path.
   After an error only score and msg are valid. */
typedef struct {
    const   char *msg;   /* Reason of an error, or that a sequence is empty,
                            else NULL. Do not free it. */
    int     path[DPAL_MAX_ALIGN + 1][2];  /* The aligned pairs from first to
                            last, each as position in the 1st and in the 2nd
                            sequence. */
    int     path_length; /* Number of pairs in path, 0 without a path. */
    int     align_end_1; /* Last alignment position in the 1st sequence, -1 if
                            it was not calculated or nothing is aligned. */
    int     align_end_2; /* The same in the 2nd sequence. */
    double  score;       /* In hundredths, or DPAL_ERROR_SCORE. */
    char    *sec_struct; /* The drawing of DPM_STRUCT, else NULL. The caller
                            frees it. */
} dpal_results;

/* 
 * DPM_FAST    = 0 - score only with optimized functions (fast)
 * DPM_GENERAL = 1 - use general function without debug (slow)
 * DPM_DEBUG   = 2 - debug mode print alignments on STDERR
 * DPM_STRUCT  = 3 - calculate secondary structures as string
 */
typedef enum dpal_mode { 
  DPM_FAST    = 0,
  DPM_GENERAL = 1,
  DPM_DEBUG   = 2, 
  DPM_STRUCT  = 3
} dpal_mode;

/* Set all arguments to the defaults of ntdpal: as set_dpal_primer_args(), but
   gaps of up to 3 bases for -100 each, and the characters are checked. */
void dpal_set_ntdpal_args(dpal_args *);

/* Replace the matrix, for tests (ntdpal -h): C and G matches 300, A and T
   matches 200, mismatches and N -50. */
void dpal_set_gc_matrix(dpal_args *dpal_args);

/* The argument must hold a DNA scoring matrix.  Modifies it so that for a
   match between any two ambiguity codes (or between ambiguity code and base),
   e.g. B and S, the score will be the maximum of score between any base in B
   and any base in S, in the example between any pair in {C, G, T} X {C, G}.
   This function overwrites any scores already associated with pairs of
   ambiguity codes.  Return 0 on error, 1 on success.
*/
int dpal_set_ambiguity_code_matrix(dpal_args *);

/* The argument must hold a DNA scoring matrix.  Modifies it so that
   each ambiguity code other than N (B, D, H, V, R, Y, K, M, S, W) is
   scored like N, that is as an unknown base and not as a consensus.
*/
void dpal_set_ambiguity_codes_like_n(dpal_args *);

/* 
 * Align the first 2 arguments, using the scoring
 * matrix and other arguments supplied in the dpal_args
 * argument.  Return results in argument 'dpal_res'.
 * The sequences are in upper case. dpal looks for similar bases: to see
 * whether two oligos bind to each other, pass the reverse complement of one.
 * An empty sequence gives the score 0.
 * On error, sets dpal_res->score to DPAL_ERROR_SCORE
 * and puts the reason in dpal_res->msg; errno is ENOMEM if memory ran out.
 * Several threads can call dpal() at the same time only if the library is
 * compiled with -DP3_THREADS.
 */
void dpal(const unsigned char *, const unsigned char*,
          const dpal_args *, const dpal_mode dpal_mode, dpal_results *dpal_res);

/* Set all arguments to the values for picking primers: match 100, mismatch
   -100, N -25, gaps of one base for -200, DPAL_LOCAL, no check of the
   characters. */
void set_dpal_primer_args(dpal_args *);

#ifdef __cplusplus
    }
#endif

#endif
