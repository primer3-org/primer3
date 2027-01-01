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
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/

#include <limits.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "dpal.h"
#include "p3_threads.h"

/*
 * Draw the alignment that ends with the pair of the two int arguments. The
 * "trace" matrix holds for each pair the pair before it; path_length in the
 * result must be set. DPM_DEBUG prints the drawing on stderr and returns
 * NULL. DPM_STRUCT returns it as a string that the caller frees, or NULL with
 * msg set if memory runs out.
 */
static char *draw_align(const unsigned char *, const unsigned char *,
                         int[DPAL_MAX_ALIGN][DPAL_MAX_ALIGN][3], int, int,
                         const dpal_args*, const dpal_mode dpal_mode, dpal_results *);

/* 
 * Return 1 if there is an illegal character in the first argument, and place
 * the illegal character in the address contained in the last argument.
 */
static int  illegal_char(const unsigned char *, const dpal_ssm, char *);

static const unsigned char *xlate_ambiguity_code(char);

/*
 * The versions of the alignment. Each one fills a table in which the cell (i,
 * j) holds the best score of an alignment that ends with the pair seq1[i],
 * seq2[j]: the score of this pair plus the best of
 *   cell (i-1, j-1)                                     no gap
 *   cell (i-1-n, j-1) + gap_open + (n-1) * gap_extend   n bases of seq1 are
 *                                                       skipped
 *   cell (i-1, j-1-n) + gap_open + (n-1) * gap_extend   n bases of seq2 are
 *                                                       skipped
 * with n <= max_gap. The local kinds raise a negative score to 0, so that an
 * alignment can start at any pair; the global kinds start at the first base
 * of seq1 or seq2. In the names, long means sequences of any length, nopath
 * that no path is returned and maxgap1 that max_gap must be 1.
 */
static void _dpal_generic(const unsigned char *,
                          const unsigned char *,
                          const int,
                          const int,
                          const dpal_args *,
                          const dpal_mode dpal_mode,
                          dpal_results *);

static void _dpal_long_nopath_maxgap1_local_end(const unsigned char *,
                                                const unsigned char *,
                                                const int,
                                                const int,
                                                const dpal_args *,
                                                dpal_results *);

static void _dpal_long_nopath_generic(const unsigned char *,
                          const unsigned char *,
                          const int,
                          const int,
                          const dpal_args *,
                          dpal_results *);

static void _dpal_long_nopath_maxgap1_local(const unsigned char *,
                                            const unsigned char *,
                                            const int,
                                            const int,
                                            const dpal_args *,
                                            dpal_results *);

static void _dpal_long_nopath_maxgap1_global_end(const unsigned char *,
                                                 const unsigned char *,
                                                 const int,
                                                 const int,
                                                 const dpal_args *,
                                                 dpal_results *);

/* Set dpal args to appropriate values for primer picking. */
void
set_dpal_primer_args(dpal_args *dpal_args) {
  unsigned int i, j;

  memset(dpal_args, 0, sizeof(*dpal_args));
  for (i = 0; i <= UCHAR_MAX; i++)
    for (j = 0; j <= UCHAR_MAX; j++)
      if (('A' == i || 'C' == i || 'G' == i || 'T' == i || 'N' == i)
          && ('A' == j || 'C' == j || 'G' == j || 'T' == j 
              || 'N' == j)) {
        if (i == 'N' || j == 'N') 
          dpal_args->score_matrix[i][j] = -25;
        else if (i == j)
          dpal_args->score_matrix[i][j] = 100;
        else 
          dpal_args->score_matrix[i][j] = -100;
      } else
        dpal_args->score_matrix[i][j] = INT_MIN;

  dpal_args->gap_open                = -200;
  dpal_args->gap_extend               = -200;
  dpal_args->align_type               = DPAL_LOCAL;
  dpal_args->max_gap            = 1;
  dpal_args->check_chars        = 0;
  dpal_args->force_generic      = 0;
  dpal_args->force_long_generic = 0;
}

void
dpal_set_ntdpal_args(dpal_args *dpal_args) {
  set_dpal_primer_args(dpal_args);
  dpal_args->check_chars        = 1;
  dpal_args->gap_open                = -100;
  dpal_args->gap_extend               = -100;
  dpal_args->max_gap            = 3;
}

void
dpal_set_gc_matrix(dpal_args *dpal_args) {
  unsigned int i, j;

  for (i = 0; i <= UCHAR_MAX; i++)
    for (j = 0; j <= UCHAR_MAX; j++)
      if (('A' == i || 'C' == i || 'G' == i || 'T' == i || 'N' == i)
          && ('A' == j || 'C' == j || 'G' == j || 'T' == j 
              || 'N' == j)) {
        if (i == 'N' || j == 'N') 
          dpal_args->score_matrix[i][j] = -50;
        else if (i == j) {
          if ('C' == i || 'G' == i)
            dpal_args->score_matrix[i][j] = 300;
          else
            dpal_args->score_matrix[i][j] = 200;
        }
        else 
          dpal_args->score_matrix[i][j] = -50;
      } else
        dpal_args->score_matrix[i][j] = INT_MIN;
}

/* The argument dpal_args must be a DNA scoring matrix.
   Modify dpal_args so that for a match between
   any two ambiguity codes (or between ambiguity code and base),
   e.g. B and S, the score will be the maximum of
   score between any base in B and any base in S,
   in the example between any pair in {C, G, T} X {C, G}.
*/
int
dpal_set_ambiguity_code_matrix(dpal_args *dpal_args)
{
  const unsigned char *code1_ptr, *code2_ptr;
  const unsigned char *iupac_codes = (unsigned char *) "BDHVRYKMSWN";
  const unsigned char *all_bases = (unsigned char *) "ACGT";
  const unsigned char *bases1, *bases2, *base1_ptr, *base2_ptr, *base_ptr;
  int score_max_pair;
  for (code1_ptr = iupac_codes; *code1_ptr; code1_ptr++) {
    bases1 = xlate_ambiguity_code(*code1_ptr);
    if (!bases1) return 0;

    /* Do matches between *code1_ptr and all other
       ambiguity codes. */
    for (code2_ptr = iupac_codes; *code2_ptr; code2_ptr++) {
      bases2 = xlate_ambiguity_code(*code2_ptr);
      if (!bases2) return 0;
      score_max_pair = INT_MIN;
      for (base1_ptr = bases1; *base1_ptr; base1_ptr++) {
        for (base2_ptr = bases2; *base2_ptr; base2_ptr++) {
          if (dpal_args->score_matrix[*base1_ptr][*base2_ptr] > score_max_pair) {
            score_max_pair = dpal_args->score_matrix[*base1_ptr][*base2_ptr];
          }
        }
      }
      /* score_max_pair is now the maximum score
         for a match between any 2 bases
         represented by *code1_ptr, *code2_ptr. */
      dpal_args->score_matrix[*code1_ptr][*code2_ptr] = score_max_pair;
    }

    /* Do matches between *code1_ptr and all bases. */
    for (base_ptr = all_bases; *base_ptr; base_ptr++) {
      score_max_pair = INT_MIN;
      for (base1_ptr = bases1; *base1_ptr; base1_ptr++) {
        if (dpal_args->score_matrix[*base1_ptr][*base_ptr] > score_max_pair) {
          score_max_pair = dpal_args->score_matrix[*base1_ptr][*base_ptr];
        }
      }
      dpal_args->score_matrix[*code1_ptr][*base_ptr] = score_max_pair;
      dpal_args->score_matrix[*base_ptr][*code1_ptr] = score_max_pair;
    }
  }
  return 1;
}

/* The argument dpal_args must be a DNA scoring matrix.
   Modify dpal_args so that each ambiguity code other than N
   (B, D, H, V, R, Y, K, M, S, W) is scored like N, that is
   as an unknown base and not as a consensus (compare
   dpal_set_ambiguity_code_matrix()). */
void
dpal_set_ambiguity_codes_like_n(dpal_args *dpal_args)
{
  const unsigned char *iupac_codes_without_n = (const unsigned char *) "BDHVRYKMSW";
  const unsigned char *bases_and_n = (const unsigned char *) "ACGTN";
  const unsigned char *code1_ptr, *code2_ptr, *base_ptr;
  for (code1_ptr = iupac_codes_without_n; *code1_ptr; code1_ptr++) {
    for (code2_ptr = iupac_codes_without_n; *code2_ptr; code2_ptr++) {
      dpal_args->score_matrix[*code1_ptr][*code2_ptr] = dpal_args->score_matrix['N']['N'];
    }
    for (base_ptr = bases_and_n; *base_ptr; base_ptr++) {
      dpal_args->score_matrix[*code1_ptr][*base_ptr] = dpal_args->score_matrix['N'][*base_ptr];
      dpal_args->score_matrix[*base_ptr][*code1_ptr] = dpal_args->score_matrix[*base_ptr]['N'];
    }
  }
}

static const unsigned char *
xlate_ambiguity_code(char iupac_code)
{
  if ('N' == iupac_code)      return (unsigned char *) "ACGT";
  else if ('B' == iupac_code) return (unsigned char *) "CGT";
  else if ('D' == iupac_code) return (unsigned char *) "AGT";
  else if ('H' == iupac_code) return (unsigned char*) "ACT";
  else if ('V' == iupac_code) return (unsigned char*) "ACG";
  else if ('R' == iupac_code) return (unsigned char*) "AG";
  else if ('Y' == iupac_code) return (unsigned char*) "CT";
  else if ('K' == iupac_code) return (unsigned char*) "GT";
  else if ('M' == iupac_code) return (unsigned char*) "AC";
  else if ('S' == iupac_code) return (unsigned char*) "CG";
  else if ('W' == iupac_code) return (unsigned char*) "AT";
  else return NULL; /* Error condition */
}

/* 
   The next two macros require that the output argument is always
   called 'out'.
 */

#define FAIL_IF(COND,MSG) if (COND) { dpal_res->msg = MSG; goto FAIL; }

/* The code at FAIL: returns with dpal_res->score set to
   DPAL_ERROR_SCORE and dpal_res->msg set; dpal never exits the program. */
#define DPAL_OOM_ERROR {dpal_res->msg = "Out of memory", errno=ENOMEM; goto FAIL; }

static void
set_error_score(dpal_results *dpal_res) {
  dpal_res->score=DPAL_ERROR_SCORE; 
}

void
dpal(const unsigned char *seq1,
     const unsigned char *seq2,
     const dpal_args *dpal_args,
     const dpal_mode dpal_mode,
     dpal_results *dpal_res)
{
  int seq1_len, seq2_len;
  /* dpal_res->msg points here. msg[28] below is the '?', the place for the
     illegal character: change the index together with the text. */
  static P3_THREAD_LOCAL char error_msg[] = "Illegal character in input: ?";

  if (NULL == dpal_res) return; /* Leave it to the caller to
                                   crash */

  dpal_res->score = DPAL_ERROR_SCORE;
  dpal_res->path_length = 0;
  dpal_res->msg = NULL;
  dpal_res->sec_struct = NULL;

  FAIL_IF(NULL == seq1,   "NULL first sequence");
  FAIL_IF(NULL == seq2,   "NULL second sequence");
  FAIL_IF(NULL == dpal_args,  "NULL 'in' pointer");

  FAIL_IF(dpal_args->align_type != DPAL_GLOBAL
              && dpal_args->align_type != DPAL_GLOBAL_END
              && dpal_args->align_type != DPAL_LOCAL_END
              && dpal_args->align_type != DPAL_LOCAL,
              "Illegal flag");
  FAIL_IF(dpal_args->max_gap < 0, "max_gap must not be negative");
  if (dpal_args->check_chars) {
    FAIL_IF(illegal_char(seq1, dpal_args->score_matrix, &error_msg[28]), error_msg);
    FAIL_IF(illegal_char(seq2, dpal_args->score_matrix, &error_msg[28]), error_msg);
  }

  seq1_len = strlen((char *) seq1);
  seq2_len = strlen((char *) seq2);

  dpal_res->align_end_1 = -1;
  dpal_res->align_end_2 = -1;

  if ('\0' == *seq1) {
    dpal_res->msg = "Empty first sequence";
    dpal_res->score = 0;
    return;
  }
  if ('\0' == *seq2) {
    dpal_res->msg = "Empty second sequence";
    dpal_res->score = 0;
    return;
  }
  if (1 == dpal_args->force_generic || dpal_mode != 0 ) {
    /* A mode other than DPM_FAST needs _dpal_generic(), the only
       implementation that keeps the path of the alignment. */
    FAIL_IF(seq1_len > DPAL_MAX_ALIGN,
                "Sequence 1 longer than DPAL_MAX_ALIGN and alignment is requested");
    FAIL_IF(seq2_len > DPAL_MAX_ALIGN,
                "Sequence 2 longer than DPAL_MAX_ALIGN and alignment is requested");
    _dpal_generic(seq1, seq2, seq1_len, seq2_len, dpal_args, dpal_mode, dpal_res);
  } else if (1 == dpal_args->force_long_generic) {
    _dpal_long_nopath_generic(seq1, seq2, seq1_len, seq2_len, dpal_args, dpal_res);
  } else if (1 == dpal_args->max_gap && seq1_len >= 4 && seq2_len >= 3) {
    /* The maxgap1 functions handle only these lengths; shorter
       sequences are aligned by the generic functions below. */
    if (DPAL_LOCAL == dpal_args->align_type)
      _dpal_long_nopath_maxgap1_local(seq1, seq2, seq1_len, seq2_len, dpal_args, dpal_res);
    else if (DPAL_GLOBAL_END == dpal_args->align_type)
      _dpal_long_nopath_maxgap1_global_end(seq1, seq2, seq1_len, seq2_len, dpal_args, dpal_res);
    else if (DPAL_LOCAL_END == dpal_args->align_type)
      _dpal_long_nopath_maxgap1_local_end(seq1, seq2, seq1_len, seq2_len, dpal_args, dpal_res);
    else if (seq1_len <= DPAL_MAX_ALIGN && seq2_len <= DPAL_MAX_ALIGN)
      _dpal_generic(seq1, seq2, seq1_len, seq2_len, dpal_args, dpal_mode, dpal_res);
    else _dpal_long_nopath_generic(seq1, seq2, seq1_len, seq2_len, dpal_args, dpal_res);
  }
  else if (seq1_len < DPAL_MAX_ALIGN && seq2_len < DPAL_MAX_ALIGN)
    _dpal_generic(seq1, seq2, seq1_len, seq2_len, dpal_args, dpal_mode, dpal_res);
  else
    _dpal_long_nopath_generic(seq1, seq2, seq1_len, seq2_len, dpal_args, dpal_res);

  return;
 FAIL:
  set_error_score(dpal_res);
}

/* Align seq1 and seq2 for every kind of alignment and every max_gap and return
   score, end and path, but at most DPAL_MAX_ALIGN bases each. The only
   version that keeps the whole table; DPM_DEBUG and DPM_STRUCT also draw the
   alignment. */
static void
_dpal_generic(const unsigned char *seq1,
              const unsigned char *seq2,
              const int seq1_len, 
              const int seq2_len,
              const dpal_args *dpal_args,
              const dpal_mode dpal_mode,
              dpal_results *dpal_res)
{

    /* The "score matrix" (matrix of best scores) and the matrix of
       "trace" pointers, with one row for each base of seq1: path_table[i][j][1]
       and path_table[i][j][2] are the indexes in seq1 and seq2 of the pair
       before the pair i, j ([0] is not used). Allocated for each call: static
       tables of the full size would take 41 MB, and all threads would share
       them. */
    int (*score_table)[DPAL_MAX_ALIGN] = NULL;
    int (*path_table)[DPAL_MAX_ALIGN][3] = NULL;

    register int i, j, k, max_step, score_gap2, score_candidate;
    register int gap_open = dpal_args->gap_open, gap_extend = dpal_args->gap_extend, max_gap = dpal_args->max_gap;

    int prev_i = -99, prev_j = -99;
    int path_index, path_last;

    int align_end_1 = -99, align_end_2 = -99; /* Coordinates of the maximum score. */
    int score_best;       /* The optimum score. */
    int score = -99;      /* Current score. */

    int score_no_gap,score_gap1,score_best_gap;

#ifdef DPAL_PRINT_COVERAGE
    fprintf(stderr, "_dpal_generic called\n");
#endif

    FAIL_IF(seq1_len > DPAL_MAX_ALIGN,
                "First sequence too long for _dpal_generic");
    FAIL_IF(seq2_len > DPAL_MAX_ALIGN,
                "Second sequence too long for _dpal_generic");

    score_table = (int (*)[DPAL_MAX_ALIGN]) malloc(seq1_len * sizeof(*score_table));
    path_table = (int (*)[DPAL_MAX_ALIGN][3]) malloc(seq1_len * sizeof(*path_table));
    if (NULL == score_table || NULL == path_table) {
      DPAL_OOM_ERROR;
    }

    /* Initialize the 0th column of the score matrix. */
    score_best = INT_MIN;
    for(i=0; i < seq1_len; i++) {
        score = dpal_args->score_matrix[seq1[i]][seq2[0]]; 
        if (DPAL_LOCAL == dpal_args->align_type) {
            if (score < 0) score = 0;
            if(score > score_best) {
                score_best = score;
                align_end_1=i; align_end_2=0;
            }
        }
        else if (DPAL_LOCAL_END == dpal_args->align_type) {if (score < 0) score = 0;}
        score_table[i][0] = score;
    }   
    /* Move code for find global-alignment and end-anchored
       alignment below? */
    if (DPAL_LOCAL != dpal_args->align_type) {
        /* 
         * Every kind but DPAL_LOCAL ends at the last base of seq1, DPAL_GLOBAL
         * also at that of seq2. Start with the pair seq1[seq1_len-1], seq2[0].
         */
        score_best = score_table[seq1_len-1][0]; align_end_1=seq1_len-1; align_end_2=0;
    }
           
    /* Initialize the 0th row of the score matrix. */
    for(j=0; j<seq2_len; j++) { 
        score = dpal_args->score_matrix[seq1[0]][seq2[j]]; 

        if(DPAL_LOCAL == dpal_args->align_type){
            if (score < 0) score = 0;
            if(score > score_best){
                score_best = score;
                align_end_1=0; align_end_2=j;
            }
        }
        else if (DPAL_LOCAL_END == dpal_args->align_type) {if (score < 0) score = 0;}
        score_table[0][j] = score;
    }   
    if(DPAL_GLOBAL == dpal_args->align_type&&score_table[0][seq2_len-1]>score_best){
                score_best = score_table[0][seq2_len-1];
                align_end_1=0; align_end_2=seq2_len-1;
    }
    /* The main loop starts at i = 1 and j = 1. With one base in seq1, row 0
       is the last row and every cell of it is an end point of a
       non-local alignment; with one base in seq2, column 0 is the last
       column, an end point for DPAL_GLOBAL. */
    if (DPAL_LOCAL != dpal_args->align_type && seq1_len == 1) {
        for (j = 1; j < seq2_len; j++) {
            if (score_table[0][j] > score_best) {
                score_best = score_table[0][j]; align_end_1 = 0; align_end_2 = j;
            }
        }
    }
    if (DPAL_GLOBAL == dpal_args->align_type && seq2_len == 1) {
        for (i = 0; i < seq1_len; i++) {
            if (score_table[i][0] > score_best) {
                score_best = score_table[i][0]; align_end_1 = i; align_end_2 = 0;
            }
        }
    }

    /* Further is the solution for dynamic programming problem. */
    for(i=1; i<seq1_len; i++) {
        for(j=1; j<seq2_len; j++) {

            score_no_gap=score_table[i-1][j-1];

            score_gap1 = score_gap2 = INT_MIN;
            if (1 == max_gap) {
                if (i > 1) {
                    score_gap1 = score_table[i-2][j-1] + gap_open;
                    prev_i = i - 2;
                }
                if (j > 1) {
                    score_gap2 = score_table[i-1][j-2] + gap_open;
                    prev_j = j - 2;
                }
            } else if (max_gap > 1) {
                score_best_gap=INT_MIN;
                max_step=(max_gap+1>i||max_gap<0)?i:max_gap+1;
                for(k=2; k<=max_step; k++) {
                    score_candidate = score_table[i-k][j-1] + gap_open + gap_extend*(k-2);
                    if(score_candidate>score_best_gap){
                        score_best_gap=score_candidate;
                        prev_i = i-k;
                    }
                }
                score_gap1=score_best_gap;

                score_best_gap=INT_MIN;
                max_step=(max_gap+1>j||max_gap<0)?j:max_gap+1;
                for(k=2;k<=max_step;k++) {
                    score_candidate = score_table[i-1][j-k] + gap_open + gap_extend*(k-2);
                    if(score_candidate>score_best_gap){
                        score_best_gap=score_candidate;
                        prev_j = j-k;
                    }
                }
                score_gap2=score_best_gap;
            }

            if(score_no_gap>=score_gap1 && score_no_gap>=score_gap2) {
                score = score_no_gap + dpal_args->score_matrix[seq1[i]][seq2[j]];
                path_table[i][j][1] = i-1;
                path_table[i][j][2] = j-1;
            } else if (score_gap1 > score_no_gap && score_gap1 >= score_gap2) {
                score = score_gap1 + dpal_args->score_matrix[seq1[i]][seq2[j]];
                path_table[i][j][1] = prev_i;
                path_table[i][j][2] = j-1;
            } else if (score_gap2 > score_no_gap && score_gap2 > score_gap1) {
                score = score_gap2 + dpal_args->score_matrix[seq1[i]][seq2[j]];
                path_table[i][j][1] = i-1;
                path_table[i][j][2] = prev_j;
            }

            if (score >= score_best)
                /* 
                 * Because of comparison '>=' immediately above, dpal reports
                 * the last of several optimum alignments. Among those with
                 * the same end it prefers ungapped (i.e. diagonal) steps.
                 */
                /* Move code to get 'g' and 'e' maxima to a separate loop ? */
                if (DPAL_LOCAL == dpal_args->align_type 
                    || (DPAL_GLOBAL_END == dpal_args->align_type && i == seq1_len-1)
                    || (DPAL_LOCAL_END   == dpal_args->align_type && i == seq1_len-1)
                    || (DPAL_GLOBAL == dpal_args->align_type&& (i==seq1_len-1||j==seq2_len-1))) {
                    /*
                     * Where an alignment may end: with DPAL_LOCAL at any
                     * pair, with DPAL_GLOBAL_END and DPAL_LOCAL_END at the
                     * last base of seq1, with DPAL_GLOBAL at the last base of
                     * seq1 or seq2.
                     */
                    score_best = score;
                    align_end_1 = i;
                    align_end_2 = j;
            } /*  put else here ? */
            if (score < 0 && (DPAL_LOCAL == dpal_args->align_type 
                              || DPAL_LOCAL_END == dpal_args->align_type))
                /* 
                 * For a local alignment, 0 is the lowest score that we record
                 * in score_table.
                 */
                score = 0;

            score_table[i][j]=score;
        }
    }
    /* align_end_1 and align_end_2 now specify the last pair of an optimum
       alignment. */

    path_index = (align_end_1 > align_end_2) ? align_end_1+1 : align_end_2+1;
    path_last=path_index;

    dpal_res->path[path_index][0]=align_end_1; dpal_res->path[path_index][1]=align_end_2;
    while(dpal_res->path[path_index][0]!=0&&dpal_res->path[path_index][1]!=0) {
        if ((dpal_args->align_type== DPAL_LOCAL || dpal_args->align_type == DPAL_LOCAL_END)
                 &&score_table[dpal_res->path[path_index][0]][dpal_res->path[path_index][1]]==0) {
          path_index++; break;
        }
        dpal_res->path[path_index-1][0] = path_table[dpal_res->path[path_index][0]][dpal_res->path[path_index][1]][1];
        dpal_res->path[path_index-1][1] = path_table[dpal_res->path[path_index][0]][dpal_res->path[path_index][1]][2];
        path_index--;
    }
    /* A cell in row 0 or column 0 with score 0 is not part of a local
       alignment either */
    if ((dpal_args->align_type == DPAL_LOCAL || dpal_args->align_type == DPAL_LOCAL_END)
        && path_index < path_last
        && score_table[dpal_res->path[path_index][0]][dpal_res->path[path_index][1]] == 0) {
        path_index++;
    }
    if (path_index>0) {
        for (i=0;i<=path_last-path_index;i++) {
            dpal_res->path[i][0] = dpal_res->path[i+path_index][0];
            dpal_res->path[i][1] = dpal_res->path[i+path_index][1];
        }
    }

    if ((DPAL_LOCAL == dpal_args->align_type 
         || DPAL_LOCAL_END == dpal_args->align_type)&& score_table[align_end_1][align_end_2] <= 0) {
        /* There is no alignment at all. */
        dpal_res->score = 0;
        dpal_res->path_length = 0;
    } else {
        dpal_res->score = score_best;
        dpal_res->align_end_1 = align_end_1;
        dpal_res->align_end_2 = align_end_2;
        dpal_res->path_length = path_last - path_index + 1;
    }
    if (dpal_mode > 1) { 
      dpal_res->sec_struct = draw_align(seq1,seq2,path_table,align_end_1,align_end_2,dpal_args,dpal_mode,dpal_res);
      if (dpal_res->sec_struct == NULL && dpal_res->msg != NULL) {
        dpal_res->score = DPAL_ERROR_SCORE;
      }
    }
    free(score_table);
    free(path_table);
    return;
 FAIL:
    free(score_table);
    free(path_table);
    set_error_score(dpal_res);
} /* _dpal_generic */

/* Return score and end of the alignment, but no path, for every kind and
   every max_gap and for sequences of any length. Keeps only the last max_gap
   + 2 rows. The table is turned: a row of score_rows belongs to a base of seq2,
   score_rows[row_current_index] to seq2[j] and
   score_rows[row_current_index - k] to seq2[j - k]; the index in a row is the
   base of seq1. The comments below still call the bases of seq1 rows, as in
   _dpal_generic(). */
static void
_dpal_long_nopath_generic(const unsigned char *seq1,
                          const unsigned char *seq2,
                          const int seq1_len, 
                          const int seq2_len,
                          const dpal_args *dpal_args,
                          dpal_results *dpal_res)
{
    /* The "score matrix" (matrix of best scores): score_rows are its rows,
       which change places, and row_block is the block that holds them. */
    int **score_rows, *row_oldest, *row_block;

    register int i, j, k, max_step, row_current_index, score_candidate;
    register int gap_open = dpal_args->gap_open, gap_extend = dpal_args->gap_extend, max_gap = dpal_args->max_gap;


    int align_end_1 = -99, align_end_2 = -99; /* Coordinates of the maximum score. */
    int score_best;       /* The optimum score. */
    int score;            /* Current score. */

#ifdef DPAL_PRINT_COVERAGE
    fprintf(stderr, "_dpal_long_nopath_generic called\n");
#endif

    dpal_res->score = DPAL_ERROR_SCORE;
    dpal_res->path_length = 0;
    dpal_res->msg = NULL;

    score_rows = (int **) malloc(sizeof(*score_rows)*(max_gap+2));
    if (!score_rows) { DPAL_OOM_ERROR; }
    /* calloc() also checks that the product is not too large */
    row_block = (int *) calloc(max_gap+2, sizeof(*row_block)*seq1_len);
    if (!row_block) {
      free(score_rows);
      DPAL_OOM_ERROR;
    }
    for(i=0; i<max_gap+2; i++) score_rows[i] = row_block + (size_t) i * seq1_len;

    /* Initialize the 0th column of the score matrix. */
    score_best = INT_MIN;
    for(i=0; i < seq1_len; i++) {
        score = dpal_args->score_matrix[seq1[i]][seq2[0]]; 
        if (DPAL_LOCAL == dpal_args->align_type) {
            if (score < 0) score = 0;
            if(score > score_best) {
                score_best = score;
                align_end_1=i; align_end_2=0;
            }
        }
        else if (DPAL_LOCAL_END == dpal_args->align_type) {if (score < 0) score = 0;}
        score_rows[0][i] = score;
    }   
    /* Move code for find global-alignment and end-anchored
       alignment below? */
    if (DPAL_LOCAL != dpal_args->align_type) {
        /* 
         * Every kind but DPAL_LOCAL ends at the last base of seq1, DPAL_GLOBAL
         * also at that of seq2. Start with the pair seq1[seq1_len-1], seq2[0].
         */
        score_best = score_rows[0][seq1_len-1]; align_end_1=seq1_len-1; align_end_2=0;
    }
    /* With one base in seq2, column 0 is the last column: every cell of it
       is an end point for DPAL_GLOBAL */
    if (DPAL_GLOBAL == dpal_args->align_type && seq2_len == 1) {
        for (i = 0; i < seq1_len; i++) {
            if (score_rows[0][i] > score_best) {
                score_best = score_rows[0][i]; align_end_1 = i; align_end_2 = 0;
            }
        }
    }
           
    /* Further is the solution for dynamic programming problem. */
    for(j=1; j<seq2_len; j++) {
        row_current_index=(max_gap+1>j||max_gap<0)?j:max_gap+1;
        score = dpal_args->score_matrix[seq1[0]][seq2[j]];
         if (DPAL_LOCAL == dpal_args->align_type) {
             if (score < 0) score = 0;
             if (score > score_best) {
                 score_best = score; align_end_1 = 0; align_end_2 = j;
             }
         }    
         else if (DPAL_LOCAL_END == dpal_args->align_type) { if (score < 0) score = 0;}
         else if (DPAL_GLOBAL == dpal_args->align_type && j == seq2_len-1 && score > score_best) {
             score_best = score; align_end_1 = 0; align_end_2 = j;
         }
         /* With one base in seq1, row 0 is the last row: every cell of it is
            an end point of a non-local alignment */
         if (DPAL_LOCAL != dpal_args->align_type && seq1_len == 1 && score > score_best) {
             score_best = score; align_end_1 = 0; align_end_2 = j;
         }
        score_rows[row_current_index][0] = score;
        for(i=1; i<seq1_len; i++) {

            score=score_rows[row_current_index-1][i-1];

                max_step=(max_gap+1>i||max_gap<0)?i:max_gap+1;
                for(k=2; k<=max_step; k++) 
                    if((score_candidate = score_rows[row_current_index-1][i-k] + gap_open + gap_extend*(k-2)) > score)score = score_candidate;

                for(k=2;k<=row_current_index;k++) 
                    if((score_candidate = score_rows[row_current_index-k][i-1] + gap_open + gap_extend*(k-2)) > score)score=score_candidate;

                score += dpal_args->score_matrix[seq1[i]][seq2[j]];

            if (score >= score_best)
                /* 
                 * Because of comparison '>=' immediately above, dpal reports
                 * the last of several optimum alignments. Among those with
                 * the same end it prefers ungapped (i.e. diagonal) steps.
                 */
                /* Move code to get 'g' and 'e' maxima to a separate loop ? */
                if (DPAL_LOCAL == dpal_args->align_type 
                    || ((DPAL_GLOBAL_END == dpal_args->align_type
                         || DPAL_LOCAL_END == dpal_args->align_type) 
                        && i == seq1_len-1)
                    || (DPAL_GLOBAL == dpal_args->align_type&& (i==seq1_len-1||j==seq2_len-1))) {
                    /*
                     * Where an alignment may end: with DPAL_LOCAL at any
                     * pair, with DPAL_GLOBAL_END and DPAL_LOCAL_END at the
                     * last base of seq1, with DPAL_GLOBAL at the last base of
                     * seq1 or seq2.
                     */
                    score_best = score;
                    align_end_1 = i;
                    align_end_2 = j;
            } /*  put else here ? */
            if (score < 0 && (DPAL_LOCAL == dpal_args->align_type
                              || DPAL_LOCAL_END == dpal_args->align_type))
                /* 
                 * For a local alignment, 0 is the lowest score that we record
                 * in score_rows.
                 */
                score = 0;

            score_rows[row_current_index][i]=score;
        }
        if(row_current_index == max_gap + 1){
            row_oldest = score_rows[0];
            for(i=0; i<row_current_index; i++)score_rows[i] = score_rows[i+1];
            score_rows[row_current_index] = row_oldest;
        }
    }
    /* align_end_1 and align_end_2 now specify the last pair of an optimum
       alignment. */

    if ((DPAL_LOCAL == dpal_args->align_type || DPAL_LOCAL_END == dpal_args->align_type) && score_best <= 0) {
        /* There is no alignment at all (as in _dpal_generic()) */
        dpal_res->score = 0;
        dpal_res->path_length = 0;
    } else {
        dpal_res->score = score_best;
        dpal_res->align_end_1 = align_end_1;
        dpal_res->align_end_2 = align_end_2;
    }
    free(score_rows);
    free(row_block);
    return;
 FAIL:
    set_error_score(dpal_res);
} /* _dpal_long_nopath_generic */

/* Return only the score of the best DPAL_LOCAL alignment, for max_gap == 1.
   With gaps of one base two earlier rows are enough: row_current is the row of
   seq1[i], row_minus_1 that of seq1[i-1] and row_minus_2 that of seq1[i-2]; the
   index in a row is the base of seq2. */
static void
_dpal_long_nopath_maxgap1_local(const unsigned char *seq1,
                                const unsigned char *seq2,
                                const int seq1_len, 
                                const int seq2_len,
                                const dpal_args *dpal_args,
                                dpal_results *dpal_res)
{
    /* The "score matrix" (matrix of best scores). */
    int *row_minus_2, *row_minus_1, *row_current; 
    int *row_block; /* The block that holds the three rows */
    int *row_oldest;

    register int i, j;
    register int gap_open = dpal_args->gap_open;
    register int score_best;     /* The optimum score. */
    register int score;          /* Current score. */
    register int score_candidate;

#ifdef DPAL_PRINT_COVERAGE
    fprintf(stderr, "_dpal_long_nopath_maxgap1_local called\n");
#endif

    FAIL_IF(seq2_len < 3,
                "_dpal_long_nopath_maxgap1_local requires seq2_len >= 3\n");
    /* The cells 0 and 1 of each row are calculated without a loop and need
       seq2[1]; dpal() gives shorter sequences to the generic versions. */

    row_block = (int *) malloc(3*sizeof(*row_block)*seq2_len);
    if (!row_block) { DPAL_OOM_ERROR; }

    row_minus_2 = row_block; row_minus_1 = row_minus_2 + seq2_len; row_current = row_minus_1 + seq2_len;

    score_best = 0; /* For local alignment score can never be less than 0. */

    /* Initialize the 0th row of the score matrix. */
    for(j=0; j < seq2_len; j++) { 
        score = dpal_args->score_matrix[seq1[0]][seq2[j]]; 
        if (score < 0) score = 0;
        else if (score > score_best) score_best = score;
        row_minus_2[j] = score;
    }   

    /* Set the 1st row of the score matrix. */
    score = dpal_args->score_matrix[seq1[1]][seq2[0]];
    if(score < 0) score = 0;
    else if (score > score_best) score_best = score;
    row_minus_1[0] = score;
    for(j=1; j < seq2_len; j++) {
        score = row_minus_2[j-1];
        if(j>1 && (score_candidate=row_minus_2[j-2] + gap_open) > score)score = score_candidate;
        score += dpal_args->score_matrix[seq1[1]][seq2[j]];
        if (score < 0) score = 0;
        else if(score > score_best) score_best = score;
        row_minus_1[j] = score;
    }

    for(i=2; i < seq1_len; i++) {
        score = dpal_args->score_matrix[seq1[i]][seq2[0]];
        if (score < 0) score = 0;
        else if (score > score_best) score_best = score;
        row_current[0] = score;
        score = row_minus_1[0];
        if((score_candidate=row_minus_2[0] + gap_open) > score) score = score_candidate;
        score += dpal_args->score_matrix[seq1[i]][seq2[1]];
        if(score < 0) score = 0;
        else if (score > score_best) score_best = score;
        row_current[1] = score;
        for(j=2; j < seq2_len; j++) {
            score = row_minus_2[j-1];
            if((score_candidate=row_minus_1[j-2])>score) score = score_candidate;
            score +=gap_open;
            if((score_candidate=row_minus_1[j-1]) >score) score = score_candidate;

            score += dpal_args->score_matrix[seq1[i]][seq2[j]];       
            if (score < 0 ) score = 0;
            else if (score > score_best) score_best = score;
            row_current[j]=score;
        }
        row_oldest = row_minus_2; row_minus_2 = row_minus_1; row_minus_1 = row_current; row_current = row_oldest;
    }
    dpal_res->score = score_best;
    dpal_res->path_length=0;
    free(row_block);
    return;
 FAIL:
    set_error_score(dpal_res);
} /* _dpal_long_nopath_maxgap1_local */

/* Return only the score of the best DPAL_GLOBAL_END alignment, for max_gap ==
   1 and seq1_len >= 4. The table is turned: row_current is the row of seq2[j],
   row_minus_1 that of seq2[j-1] and row_minus_2 that of seq2[j-2]; the index in
   a row is the base of seq1. An alignment ends at the last base of seq1, that
   is in the last column. */
static void
_dpal_long_nopath_maxgap1_global_end(const unsigned char *seq1,
                                     const unsigned char *seq2,
                                     const int seq1_len, 
                                     const int seq2_len,
                                     const dpal_args *dpal_args,
                                     dpal_results *dpal_res)
{
  /* The "score matrix" (matrix of best scores). */
  int *row_minus_2, *row_minus_1, *row_current, *row_oldest; 
  int *row_block; /* The block that holds the three rows */

  register int i, j, row_last_full;
  register int gap_open = dpal_args->gap_open;
  register int score_best;     /* The optimum score. */
  register int score;          /* Current score. */
  register int score_candidate, first_column;

#ifdef DPAL_PRINT_COVERAGE
  fprintf(stderr, "_dpal_long_nopath_maxgap1_global_end called\n");
#endif

  row_block = (int *) malloc(3*sizeof(*row_block)*seq1_len);
  if (!row_block) { DPAL_OOM_ERROR; }

  row_minus_2 = row_block; row_minus_1 = row_minus_2 + seq1_len; row_current = row_minus_1 + seq1_len;

  score_best = dpal_args->score_matrix[seq1[seq1_len-1]][seq2[0]];
           
  /* Set the 0th row of the score matrix. */
  for(j=0; j<seq1_len; j++) row_minus_2[j] = dpal_args->score_matrix[seq1[j]][seq2[0]]; 

  /* Set the 1st row of the score matrix. */
  row_minus_1[0] = dpal_args->score_matrix[seq1[0]][seq2[1]];
  for(j=1; j < seq1_len; j++){
    score = row_minus_2[j-1];
    if(j>1 && (score_candidate=row_minus_2[j-2] + gap_open)> score)score = score_candidate;
    score += dpal_args->score_matrix[seq1[j]][seq2[1]];
    if(score > score_best && j == seq1_len-1) score_best = score;
    row_minus_1[j] = score;
  }

  /* With each row an alignment gets at most two columns further: one pair and
     one skipped base of seq1. Near the end of seq2 the cells on the left can
     therefore no longer reach the last column and are left out. row_last_full
     is the last row with all columns; each row after it starts two columns
     later (first_column). */
  row_last_full = seq2_len - (int)(seq1_len / 2) + 1;
  if (row_last_full<1) row_last_full = 1;

  /* The rows with all columns */
  for(j=2; j<row_last_full+1; j++) {
    row_current[0] = dpal_args->score_matrix[seq1[0]][seq2[j]];
    score = row_minus_1[0];
    if((score_candidate=row_minus_2[0]+gap_open) > score) score = score_candidate;
    score += dpal_args->score_matrix[seq1[1]][seq2[j]];
    row_current[1] = score;
    for(i=2; i<seq1_len-1; i++) {
      score = row_minus_1[i-2];
      if((score_candidate=row_minus_2[i-1]) > score)score = score_candidate;
      score += gap_open;
      if((score_candidate=row_minus_1[i-1]) > score)score = score_candidate;
      score += dpal_args->score_matrix[seq1[i]][seq2[j]];
      row_current[i] = score;
    }
    score = row_minus_1[seq1_len-3];
    if((score_candidate=row_minus_2[seq1_len-2]) > score)score = score_candidate;
    score += gap_open;
    if((score_candidate=row_minus_1[seq1_len-2]) > score)score = score_candidate;
    score += dpal_args->score_matrix[seq1[seq1_len-1]][seq2[j]];
    row_current[seq1_len-1] = score;
    if(score > score_best) score_best = score;
    row_oldest = row_minus_2; row_minus_2 = row_minus_1; row_minus_1 = row_current; row_current = row_oldest;
  }

  /* The rows that start later */
  first_column = 2;
  for(j=row_last_full+1; j<seq2_len; j++) {
    for(i=first_column; i<seq1_len-1; i++) {
      score = row_minus_1[i-2];
      if((score_candidate=row_minus_2[i-1]) > score) score = score_candidate;
      score += gap_open;
      if((score_candidate=row_minus_1[i-1]) > score) score = score_candidate;
      score += dpal_args->score_matrix[seq1[i]][seq2[j]];
      row_current[i] = score;
    }
    first_column += 2;
    score = row_minus_1[seq1_len-3];
    if((score_candidate=row_minus_2[seq1_len-2]) > score)score = score_candidate;
    score += gap_open;
    if((score_candidate=row_minus_1[seq1_len-2]) > score)score = score_candidate;
    score += dpal_args->score_matrix[seq1[seq1_len-1]][seq2[j]];
    row_current[seq1_len-1] = score;
    if(score > score_best) score_best = score;
    row_oldest = row_minus_2; row_minus_2 = row_minus_1; row_minus_1 = row_current; row_current = row_oldest;
  }

  free(row_block);
  dpal_res->score = score_best;
  dpal_res->path_length=0;
  return;
 FAIL:
  set_error_score(dpal_res);
} /* _dpal_long_nopath_maxgap1_global_end */


/* Write the alignment that ends at seq1[align_end_1] and seq2[align_end_2] as
   three lines: seq1, a '|' for each pair with a positive score, and seq2, with
   '-' for gaps. path_table is the path matrix of the calculation. DPM_DEBUG
   prints them to stderr in pieces of 70 characters and returns NULL. DPM_STRUCT
   returns a drawing, which the caller frees, or NULL if memory runs out. */
char *
draw_align(const unsigned char *seq1,
            const unsigned char *seq2,
            int path_table[DPAL_MAX_ALIGN][DPAL_MAX_ALIGN][3],
            int align_end_1,
            int align_end_2,
            const dpal_args *dpal_args,
            const dpal_mode dpal_mode,
            dpal_results *dpal_res)
{
  /* path_last can be max(align_end_1, align_end_2) + 1 = DPAL_MAX_ALIGN */
  int path1[DPAL_MAX_ALIGN + 1],path2[DPAL_MAX_ALIGN + 1];
  int i,j,path_index,path_last,column,num_columns,piece_first,drawing_len,label_written;
  int seq_offset; /* so many bases one sequence starts behind the other */
  char seq1_line[3*DPAL_MAX_ALIGN],seq2_line[3*DPAL_MAX_ALIGN],pair_line[3*DPAL_MAX_ALIGN];
  char drawing[9*(DPAL_MAX_ALIGN + 10)];
  char *sec_struct = NULL;

  for (i=0; i < 3*DPAL_MAX_ALIGN; i++) {
    seq1_line[i] = ' '; seq2_line[i] = ' '; pair_line[i] = ' ';
  }
  if(align_end_1>align_end_2)path_last=align_end_1+1;
  else path_last=align_end_2+1;

  path_index=path_last;
  path1[path_index] = align_end_1;
  path2[path_index] = align_end_2;
  /* A local alignment can start before row 0 or column 0 is reached;
     path_length counts only its own base pairs */
  while(path1[path_index]!=0&&path2[path_index]!=0 && path_last - path_index + 1 < dpal_res->path_length){
    path1[path_index-1] = path_table[path1[path_index]][path2[path_index]][1];
    path2[path_index-1] = path_table[path1[path_index]][path2[path_index]][2];
    path_index--;
  }
  if(path1[path_index]>path2[path_index]){
    seq_offset = path1[path_index]-path2[path_index];
    for(i=0;i<path1[path_index];i++)seq1_line[i] = seq1[i];
    for(i=0;i<seq_offset;i++)seq2_line[i] = ' ';
    for(i=seq_offset;i<path1[path_index];i++)seq2_line[i] = seq2[i-seq_offset];
    column = path1[path_index];
  }
  else{
    seq_offset = path2[path_index]-path1[path_index];
    for(i=0;i<path2[path_index];i++)seq2_line[i] = seq2[i];
    for(i=0;i<seq_offset;i++)seq1_line[i] = ' ';
    for(i=seq_offset;i<path2[path_index];i++)seq1_line[i] = seq1[i-seq_offset];
    column = path2[path_index];
  }
  for(i=0;i<column;i++)pair_line[i] = ' ';
  for(i=path_index;i<path_last;i++){
    seq1_line[column] = seq1[path1[i]];
    seq2_line[column] = seq2[path2[i]];
    if (dpal_args->score_matrix[(unsigned char)seq1_line[column]][(unsigned char)seq2_line[column]] > 0)
      pair_line[column] = '|';
    else pair_line[column]=' ';
    if(path1[i+1]-path1[i]>path2[i+1]-path2[i]){
      for(j=1;j<path1[i+1]-path1[i];j++){
        seq2_line[column+j] = '-';
        seq1_line[column+j] = seq1[path1[i]+j];
        pair_line[column+j] = ' ';
      }
      column += path1[i+1]-path1[i]-1;
    }
    if(path2[i+1]-path2[i]>path1[i+1]-path1[i]){
      for(j=1;j<path2[i+1]-path2[i];j++){
        seq1_line[column+j] = '-';
        seq2_line[column+j] = seq2[path2[i]+j];
        pair_line[column+j] = ' ';
      }
      column += path2[i+1]-path2[i]-1;
    }
    column++;
  }
  seq1_line[column] = seq1[align_end_1];
  seq2_line[column] = seq2[align_end_2];
  for (i=column+1; i < (signed) (column + strlen((char *) seq1) - align_end_1); i++) 
    seq1_line[i]=seq1[i-column+align_end_1];
  for (i=column+1; i < (signed) (column + strlen((char *) seq2) - align_end_2); i++) 
    seq2_line[i]=seq2[i-column+align_end_2];

  if (dpal_args->score_matrix[(unsigned char)seq1_line[column]][(unsigned char)seq2_line[column]] > 0)
    pair_line[column] = '|';
  else pair_line[column]=' ';
  column++;
  if (strlen((char *) seq1) - align_end_1 > strlen((char *) seq2)-align_end_2) {
    num_columns = column + strlen((char *) seq1) - align_end_1 - 1;
  } else {
    num_columns = column + strlen((char *) seq2) - align_end_2 - 1;
  }
  if (dpal_mode == DPM_DEBUG) {
    piece_first=0;
    while(piece_first<num_columns){
      for(i=piece_first;i<piece_first+70;i++) fprintf(stderr, "%c",seq1_line[i]);
      fprintf(stderr, "\n");
      for(i=piece_first;i<piece_first+70;i++) fprintf(stderr, "%c",pair_line[i]);
      fprintf(stderr, "\n");
      for(i=piece_first;i<piece_first+70;i++) fprintf(stderr, "%c",seq2_line[i]);
      fprintf(stderr,"\n");
      for(i=0;i<70;i++)   fprintf(stderr, "_");
      fprintf(stderr, "\n");
      piece_first +=70;
    }
    return NULL;
  }
  if (dpal_mode == DPM_STRUCT) {
    /* One block without line breaks, as thal() draws it */
    drawing_len = 0;
    if(num_columns>0){
      strcpy(drawing + drawing_len, "   ");
      drawing_len += 3;
      label_written = -1;
      for(i=0;i<num_columns;i++) {
        if (label_written < 0 && seq1_line[i] != ' ') {
          drawing[drawing_len - 3] = '5';
          drawing[drawing_len - 2] = '\'';
          label_written = 1;
        }
        drawing[drawing_len++] = seq1_line[i];
      }
      while (drawing_len > 0 && drawing[drawing_len - 1] == ' ') {
        drawing_len--;
      }
      strcpy(drawing + drawing_len, " 3\'\\n   ");
      drawing_len += 8;
      for(i=0;i<num_columns;i++) {
        drawing[drawing_len++] = pair_line[i];
      }
      while (drawing_len > 0 && drawing[drawing_len - 1] == ' ') {
        drawing_len--;
      }
      strcpy(drawing + drawing_len, "\\n   ");
      drawing_len += 5;
      label_written = -1;
      /* The callers pass the reverse complement of the second oligo as seq2.
         The complement of seq2 is this oligo itself, written from its 3' to its
         5' end: the drawing shows the two oligos as they bind. */
      for(i=0;i<num_columns;i++) {
        if (label_written < 0 && seq2_line[i] != ' ') {
          drawing[drawing_len - 3] = '3';
          drawing[drawing_len - 2] = '\'';
          label_written = 1;
        }
        if (seq2_line[i] == 'A') {
          drawing[drawing_len++] = 'T';
        } else if (seq2_line[i] == 'T') {
          drawing[drawing_len++] = 'A';
        } else if (seq2_line[i] == 'C') {
          drawing[drawing_len++] = 'G';
        } else if (seq2_line[i] == 'G') {
          drawing[drawing_len++] = 'C';
        } else {
          drawing[drawing_len++] = seq2_line[i];
        }
      }
      while (drawing_len > 0 && drawing[drawing_len - 1] == ' ') {
        drawing_len--;
      }
      strcpy(drawing + drawing_len, " 5\'\\n");
      drawing_len += 5;
    }
    drawing[drawing_len++] = '\0';
    sec_struct = (char *) malloc(strlen(drawing) + 1);
    if (!sec_struct) { 
      dpal_res->msg = "Out of memory";
      errno=ENOMEM;
      return NULL;
    }
    strcpy(sec_struct, drawing);
    return sec_struct;
  }
  return NULL;
}  /* draw_align() */

/* Return 1 and the character in *unrecognized_base if seq has one without a
   score in score_matrix, otherwise 0 */
static int
illegal_char(const unsigned char *seq,
             const dpal_ssm score_matrix,
             char *unrecognized_base)
{
  register const unsigned char *base_ptr;
  for (base_ptr = seq; *base_ptr != '\0' && score_matrix[*base_ptr][*base_ptr] != INT_MIN; base_ptr++);
  if (*base_ptr == '\0')
    return 0;
  else {
    *unrecognized_base = *base_ptr;
    return 1;
  }
}

/* As _dpal_long_nopath_maxgap1_local(), but for DPAL_LOCAL_END: an alignment
   ends at the last base of seq1, so only the last row counts for score_best. */
static void
_dpal_long_nopath_maxgap1_local_end(const unsigned char *seq1,
                                    const unsigned char *seq2,
                                    const int seq1_len, 
                                    const int seq2_len,
                                    const dpal_args *dpal_args,
                                    dpal_results *dpal_res)
{
  /* The "score matrix" (matrix of best scores). */
  int *row_minus_2, *row_minus_1, *row_current; 
  int *row_block; /* The block that holds the three rows */
  int *row_oldest;

  register int i, j;
  register int gap_open = dpal_args->gap_open;
  register int score_best;     /* The optimum score. */
  register int score;          /* Current score. */
  register int score_candidate;

#ifdef DPAL_PRINT_COVERAGE
  fprintf(stderr, "_dpal_long_nopath_maxgap1_local_end called\n");
#endif

  FAIL_IF(seq2_len < 3,
              "_dpal_long_nopath_maxgap1_local_end requires seq2_len >= 3\n");
  /* The cells 0 and 1 of each row are calculated without a loop and need
     seq2[1]; dpal() gives shorter sequences to the generic versions. */

  row_block = (int *) malloc(3*sizeof(*row_block)*seq2_len);
  if (!row_block) { DPAL_OOM_ERROR; }

  row_minus_2 = row_block; row_minus_1 = row_minus_2 + seq2_len; row_current = row_minus_1 + seq2_len;

  score_best = 0; /* For local alignment score can never be less than 0. */

  /* Initialize the 0th row of the score matrix. */
  for(j=0; j < seq2_len; j++) { 
    score = dpal_args->score_matrix[seq1[0]][seq2[j]]; 
    if (score < 0) score = 0;
    row_minus_2[j] = score;
  }   

  /* Set the 1st row of the score matrix. */
  score = dpal_args->score_matrix[seq1[1]][seq2[0]];
  if(score < 0) score = 0;
  row_minus_1[0] = score;
  for(j=1; j < seq2_len; j++) {
    score = row_minus_2[j-1];
    if(j>1 && (score_candidate=row_minus_2[j-2] + gap_open) > score)score = score_candidate;
    score += dpal_args->score_matrix[seq1[1]][seq2[j]];
    if (score < 0) score = 0;
    row_minus_1[j] = score;
  }

  for(i=2; i < seq1_len - 1; i++) {
    score = dpal_args->score_matrix[seq1[i]][seq2[0]];
    if (score < 0) score = 0;
    row_current[0] = score;
    score = row_minus_1[0];
    if((score_candidate=row_minus_2[0] + gap_open) > score) score = score_candidate;
    score += dpal_args->score_matrix[seq1[i]][seq2[1]];
    if(score < 0) score = 0;
    row_current[1] = score;
    for(j=2; j < seq2_len; j++) {
      score = row_minus_2[j-1];
      if((score_candidate=row_minus_1[j-2])>score) score = score_candidate;
      score +=gap_open;
      if((score_candidate=row_minus_1[j-1]) >score) score = score_candidate;

      score += dpal_args->score_matrix[seq1[i]][seq2[j]];       
      if (score < 0 ) score = 0;
      row_current[j]=score;
    }
    row_oldest = row_minus_2; row_minus_2 = row_minus_1; row_minus_1 = row_current; row_current = row_oldest;
  }
  /* Calculate scores for last row (i = seq1_len-1) and find score_best */
  i = seq1_len - 1;
  score = dpal_args->score_matrix[seq1[i]][seq2[0]];
  if (score < 0) score = 0;
  else if (score > score_best) score_best = score;
  row_current[0] = score;
  score = row_minus_1[0];
  if((score_candidate=row_minus_2[0] + gap_open) > score) score = score_candidate;
  score += dpal_args->score_matrix[seq1[i]][seq2[1]];
  if(score < 0) score = 0;
  else if (score > score_best) score_best = score;
  row_current[1] = score;
  for(j=2; j < seq2_len; j++) {
    score = row_minus_2[j-1];
    if((score_candidate=row_minus_1[j-2])>score) score = score_candidate;
    score +=gap_open;
    if((score_candidate=row_minus_1[j-1]) >score) score = score_candidate;
    score += dpal_args->score_matrix[seq1[i]][seq2[j]];
    if (score < 0 ) score = 0;
    else if (score > score_best) score_best = score;
    row_current[j]=score;
  }
  dpal_res->score = score_best;
  dpal_res->path_length=0;
  free(row_block);
  return;
 FAIL:
  set_error_score(dpal_res);
} /* _dpal_long_nopath_maxgap1_local_end */
