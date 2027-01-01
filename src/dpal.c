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
static char *print_align(const unsigned char *, const unsigned char *,
                         int[DPAL_MAX_ALIGN][DPAL_MAX_ALIGN][3], int, int,
                         const dpal_args*, const dpal_mode mode, dpal_results *);

/* 
 * Return 1 if there is an illegal character in the first argument, and place
 * the illegal character in the address contained in the last argument.
 */
static int  illegal_char(const unsigned char *, const dpal_ssm, char *);

static const unsigned char *xlate_ambiguity_code(char);

/*
 * The versions of the alignment. Each one fills a table in which the cell (i,
 * j) holds the best score of an alignment that ends with the pair X[i], Y[j]:
 * the score of this pair plus the best of
 *   cell (i-1, j-1)                           no gap
 *   cell (i-1-n, j-1) + gap + (n-1) * gapl    n bases of X are skipped
 *   cell (i-1, j-1-n) + gap + (n-1) * gapl    n bases of Y are skipped
 * with n <= max_gap. The local kinds raise a negative score to 0, so that an
 * alignment can start at any pair; the global kinds start at the first base
 * of X or Y. In the names, long means sequences of any length, nopath that no
 * path is returned and maxgap1 that max_gap must be 1.
 */
static void _dpal_generic(const unsigned char *,
                          const unsigned char *,
                          const int,
                          const int,
                          const dpal_args *,
                          const dpal_mode mode,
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
set_dpal_args(dpal_args *a) {
  unsigned int i, j;

  memset(a, 0, sizeof(*a));
  for (i = 0; i <= UCHAR_MAX; i++)
    for (j = 0; j <= UCHAR_MAX; j++)
      if (('A' == i || 'C' == i || 'G' == i || 'T' == i || 'N' == i)
          && ('A' == j || 'C' == j || 'G' == j || 'T' == j 
              || 'N' == j)) {
        if (i == 'N' || j == 'N') 
          a->ssm[i][j] = -25;
        else if (i == j)
          a->ssm[i][j] = 100;
        else 
          a->ssm[i][j] = -100;
      } else
        a->ssm[i][j] = INT_MIN;

  a->gap                = -200;
  a->gapl               = -200;
  a->flag               = DPAL_LOCAL;
  a->max_gap            = 1;
  a->check_chars        = 0;
  a->force_generic      = 0;
  a->force_long_generic = 0;
}

void
dpal_set_default_nt_args(dpal_args *a) {
  set_dpal_args(a);
  a->check_chars        = 1;
  a->gap                = -100;
  a->gapl               = -100;
  a->max_gap            = 3;
}

void
dpal_set_h_nt_matrix(dpal_args *a) {
  unsigned int i, j;

  for (i = 0; i <= UCHAR_MAX; i++)
    for (j = 0; j <= UCHAR_MAX; j++)
      if (('A' == i || 'C' == i || 'G' == i || 'T' == i || 'N' == i)
          && ('A' == j || 'C' == j || 'G' == j || 'T' == j 
              || 'N' == j)) {
        if (i == 'N' || j == 'N') 
          a->ssm[i][j] = -50;
        else if (i == j) {
          if ('C' == i || 'G' == i)
            a->ssm[i][j] = 300;
          else
            a->ssm[i][j] = 200;
        }
        else 
          a->ssm[i][j] = -50;
      } else
        a->ssm[i][j] = INT_MIN;
}

/* The argument a must be a DNA scoring matrix.
   Modify a so that for a match between
   any two ambiguity codes (or between ambiguity code and base),
   e.g. B and S, the score will be the maximum of
   score between any base in B and any base in S,
   in the example between any pair in {C, G, T} X {C, G}.
*/
int
dpal_set_ambiguity_code_matrix(dpal_args *a)
{
  const unsigned char *c1, *c2;
  const unsigned char *amb_codes = (unsigned char *) "BDHVRYKMSWN";
  const unsigned char *all_bases = (unsigned char *) "ACGT";
  const unsigned char *bases1, *bases2, *b1, *b2;
  int extreme;
  for (c1 = amb_codes; *c1; c1++) {
    bases1 = xlate_ambiguity_code(*c1);
    if (!bases1) return 0;

    /* Do matches between c1 and all other
       ambiguity codes. */
    for (c2 = amb_codes; *c2; c2++) {
      bases2 = xlate_ambiguity_code(*c2);
      if (!bases2) return 0;
      extreme = INT_MIN;
      for (b1 = bases1; *b1; b1++) {
        for (b2 = bases2; *b2; b2++) {
          if (a->ssm[*b1][*b2] > extreme) {
            extreme = a->ssm[*b1][*b2];
          }
        }
      }
      /* extreme is now the maximum score
         for a match between any 2 bases
         represented by *c1, *c2. */
      a->ssm[*c1][*c2] = extreme;
    }

    /* Do matches between c1 and all bases. */
    for (b2 = all_bases; *b2; b2++) {
      extreme = INT_MIN;
      for (b1 = bases1; *b1; b1++) {
        if (a->ssm[*b1][*b2] > extreme) {
          extreme = a->ssm[*b1][*b2];
        }
      }
      a->ssm[*c1][*b2] = extreme;
      a->ssm[*b2][*c1] = extreme;
    }
  }
  return 1;
}

/* The argument a must be a DNA scoring matrix.
   Modify a so that each ambiguity code other than N
   (B, D, H, V, R, Y, K, M, S, W) is scored like N, that is
   as an unknown base and not as a consensus (compare
   dpal_set_ambiguity_code_matrix()). */
void
dpal_set_ambiguity_codes_like_n(dpal_args *a)
{
  const unsigned char *amb_codes = (const unsigned char *) "BDHVRYKMSW";
  const unsigned char *bases_and_n = (const unsigned char *) "ACGTN";
  const unsigned char *c1, *c2, *b;
  for (c1 = amb_codes; *c1; c1++) {
    for (c2 = amb_codes; *c2; c2++) {
      a->ssm[*c1][*c2] = a->ssm['N']['N'];
    }
    for (b = bases_and_n; *b; b++) {
      a->ssm[*c1][*b] = a->ssm['N'][*b];
      a->ssm[*b][*c1] = a->ssm[*b]['N'];
    }
  }
}

static const unsigned char *
xlate_ambiguity_code(char c)
{
  if ('N' == c)      return (unsigned char *) "ACGT";
  else if ('B' == c) return (unsigned char *) "CGT";
  else if ('D' == c) return (unsigned char *) "AGT";
  else if ('H' == c) return (unsigned char*) "ACT";
  else if ('V' == c) return (unsigned char*) "ACG";
  else if ('R' == c) return (unsigned char*) "AG";
  else if ('Y' == c) return (unsigned char*) "CT";
  else if ('K' == c) return (unsigned char*) "GT";
  else if ('M' == c) return (unsigned char*) "AC";
  else if ('S' == c) return (unsigned char*) "CG";
  else if ('W' == c) return (unsigned char*) "AT";
  else return NULL; /* Error condition */
}

/* 
   The next two macros require that the output argument is always
   called 'out'.
 */

#define CHECK_ERROR(COND,MSG) if (COND) { out->msg = MSG; goto FAIL; }

/* The code at FAIL: returns with out->score set to DPAL_ERROR_SCORE
   and out->msg set; dpal never exits the program. */
#define DPAL_OOM_ERROR {out->msg = "Out of memory", errno=ENOMEM; goto FAIL; }

static void
fail_action(dpal_results *out) {
  out->score=DPAL_ERROR_SCORE; 
}

void
dpal(const unsigned char *X,
     const unsigned char *Y,
     const dpal_args *in,
     const dpal_mode mode,
     dpal_results *out)
{
  int xlen, ylen;
  /* out->msg points here. msg[28] below is the '?', the place for the illegal
     character: change the index together with the text. */
  static P3_THREAD_LOCAL char msg[] = "Illegal character in input: ?";

  if (NULL == out) return; /* Leave it to the caller to
                              crash */

  out->score = DPAL_ERROR_SCORE;
  out->path_length = 0;
  out->msg = NULL;
  out->sec_struct = NULL;

  CHECK_ERROR(NULL == X,   "NULL first sequence");
  CHECK_ERROR(NULL == Y,   "NULL second sequence");
  CHECK_ERROR(NULL == in,  "NULL 'in' pointer");

  CHECK_ERROR(in->flag != DPAL_GLOBAL
              && in->flag != DPAL_GLOBAL_END
              && in->flag != DPAL_LOCAL_END
              && in->flag != DPAL_LOCAL,
              "Illegal flag");
  CHECK_ERROR(in->max_gap < 0, "max_gap must not be negative");
  if (in->check_chars) {
    CHECK_ERROR(illegal_char(X, in->ssm, &msg[28]), msg);
    CHECK_ERROR(illegal_char(Y, in->ssm, &msg[28]), msg);
  }

  xlen = strlen((char *) X);
  ylen = strlen((char *) Y);

  out->align_end_1 = -1;
  out->align_end_2 = -1;

  if ('\0' == *X) {
    out->msg = "Empty first sequence";
    out->score = 0;
    return;
  }
  if ('\0' == *Y) {
    out->msg = "Empty second sequence";
    out->score = 0;
    return;
  }
  if (1 == in->force_generic || mode != 0 ) {
    /* A mode other than DPM_FAST needs _dpal_generic(), the only
       implementation that keeps the path of the alignment. */
    CHECK_ERROR(xlen > DPAL_MAX_ALIGN,
                "Sequence 1 longer than DPAL_MAX_ALIGN and alignment is requested");
    CHECK_ERROR(ylen > DPAL_MAX_ALIGN,
                "Sequence 2 longer than DPAL_MAX_ALIGN and alignment is requested");
    _dpal_generic(X, Y, xlen, ylen, in, mode, out);
  } else if (1 == in->force_long_generic) {
    _dpal_long_nopath_generic(X, Y, xlen, ylen, in, out);
  } else if (1 == in->max_gap && xlen >= 4 && ylen >= 3) {
    /* The maxgap1 functions handle only these lengths; shorter
       sequences are aligned by the generic functions below. */
    if (DPAL_LOCAL == in->flag)
      _dpal_long_nopath_maxgap1_local(X, Y, xlen, ylen, in, out);
    else if (DPAL_GLOBAL_END == in->flag)
      _dpal_long_nopath_maxgap1_global_end(X, Y, xlen, ylen, in, out);
    else if (DPAL_LOCAL_END == in->flag)
      _dpal_long_nopath_maxgap1_local_end(X, Y, xlen, ylen, in, out);
    else if (xlen <= DPAL_MAX_ALIGN && ylen <= DPAL_MAX_ALIGN)
      _dpal_generic(X, Y, xlen, ylen, in, mode, out);
    else _dpal_long_nopath_generic(X, Y, xlen, ylen, in, out);
  }
  else if (xlen < DPAL_MAX_ALIGN && ylen < DPAL_MAX_ALIGN)
    _dpal_generic(X, Y, xlen, ylen, in, mode, out);
  else
    _dpal_long_nopath_generic(X, Y, xlen, ylen, in, out);

  return;
 FAIL:
  fail_action(out);
}

/* Align X and Y for every kind of alignment and every max_gap and return
   score, end and path, but at most DPAL_MAX_ALIGN bases each. The only
   version that keeps the whole table; DPM_DEBUG and DPM_STRUCT also draw the
   alignment. */
static void
_dpal_generic(const unsigned char *X,
              const unsigned char *Y,
              const int xlen, 
              const int ylen,
              const dpal_args *in,
              const dpal_mode mode,
              dpal_results *out)
{

    /* The "score matrix" (matrix of best scores) and the matrix of
       "trace" pointers, with one row for each base of X: P[i][j][1] and
       P[i][j][2] are the indexes in X and Y of the pair before the pair i, j
       ([0] is not used). Allocated for each call: static tables of the full
       size would take 41 MB, and all threads would share them. */
    int (*S)[DPAL_MAX_ALIGN] = NULL;
    int (*P)[DPAL_MAX_ALIGN][3] = NULL;

    register int i, j, k, mg, c;
    register int gap = in->gap, gapl = in->gapl, max_gap = in->max_gap;

    int i0 = -99, j0 = -99;
    int saved_k;

    int I = -99, J = -99; /* Coordinates of the maximum score. */
    int smax;             /* The optimum score. */
    int score = -99;      /* Current score. */

    int a,b,max;

#ifdef DPAL_PRINT_COVERAGE
    fprintf(stderr, "_dpal_generic called\n");
#endif

    CHECK_ERROR(xlen > DPAL_MAX_ALIGN,
                "First sequence too long for _dpal_generic");
    CHECK_ERROR(ylen > DPAL_MAX_ALIGN,
                "Second sequence too long for _dpal_generic");

    S = (int (*)[DPAL_MAX_ALIGN]) malloc(xlen * sizeof(*S));
    P = (int (*)[DPAL_MAX_ALIGN][3]) malloc(xlen * sizeof(*P));
    if (NULL == S || NULL == P) {
      DPAL_OOM_ERROR;
    }

    /* Initialize the 0th column of the score matrix. */
    smax = INT_MIN;
    for(i=0; i < xlen; i++) {
        score = in->ssm[X[i]][Y[0]]; 
        if (DPAL_LOCAL == in->flag) {
            if (score < 0) score = 0;
            if(score > smax) {
                smax = score;
                I=i; J=0;
            }
        }
        else if (DPAL_LOCAL_END == in->flag) {if (score < 0) score = 0;}
        S[i][0] = score;
    }   
    /* Move code for find global-alignment and end-anchored
       alignment below? */
    if (DPAL_LOCAL != in->flag) {
        /* 
         * Every kind but DPAL_LOCAL ends at the last base of X, DPAL_GLOBAL
         * also at that of Y. Start with the pair X[xlen-1], Y[0].
         */
        smax = S[xlen-1][0]; I=xlen-1; J=0;
    }
           
    /* Initialize the 0th row of the score matrix. */
    for(j=0; j<ylen; j++) { 
        score = in->ssm[X[0]][Y[j]]; 

        if(DPAL_LOCAL == in->flag){
            if (score < 0) score = 0;
            if(score > smax){
                smax = score;
                I=0; J=j;
            }
        }
        else if (DPAL_LOCAL_END == in->flag) {if (score < 0) score = 0;}
        S[0][j] = score;
    }   
    if(DPAL_GLOBAL == in->flag&&S[0][ylen-1]>smax){
                smax = S[0][ylen-1];
                I=0; J=ylen-1;
    }
    /* The main loop starts at i = 1 and j = 1. With one base in X, row 0
       is the last row and every cell of it is an end point of a
       non-local alignment; with one base in Y, column 0 is the last
       column, an end point for DPAL_GLOBAL. */
    if (DPAL_LOCAL != in->flag && xlen == 1) {
        for (j = 1; j < ylen; j++) {
            if (S[0][j] > smax) {
                smax = S[0][j]; I = 0; J = j;
            }
        }
    }
    if (DPAL_GLOBAL == in->flag && ylen == 1) {
        for (i = 0; i < xlen; i++) {
            if (S[i][0] > smax) {
                smax = S[i][0]; I = i; J = 0;
            }
        }
    }

    /* Further is the solution for dynamic programming problem. */
    for(i=1; i<xlen; i++) {
        for(j=1; j<ylen; j++) {

            a=S[i-1][j-1];

            b = c = INT_MIN;
            if (1 == max_gap) {
                if (i > 1) {
                    b = S[i-2][j-1] + gap;
                    i0 = i - 2;
                }
                if (j > 1) {
                    c = S[i-1][j-2] + gap;
                    j0 = j - 2;
                }
            } else if (max_gap > 1) {
                max=INT_MIN;
                mg=(max_gap+1>i||max_gap<0)?i:max_gap+1;
                for(k=2; k<=mg; k++) {
                    c = S[i-k][j-1] + gap + gapl*(k-2);
                    if(c>max){
                        max=c;
                        i0 = i-k;
                    }
                }
                b=max;

                max=INT_MIN;
                mg=(max_gap+1>j||max_gap<0)?j:max_gap+1;
                for(k=2;k<=mg;k++) {
                    c = S[i-1][j-k] + gap + gapl*(k-2);
                    if(c>max){
                        max=c;
                        j0 = j-k;
                    }
                }
                c=max;
            }

            if(a>=b && a>=c) {
                score = a + in->ssm[X[i]][Y[j]];
                P[i][j][1] = i-1;
                P[i][j][2] = j-1;
            } else if (b > a && b >= c) {
                score = b + in->ssm[X[i]][Y[j]];
                P[i][j][1] = i0;
                P[i][j][2] = j-1;
            } else if (c > a && c > b) {
                score = c + in->ssm[X[i]][Y[j]];
                P[i][j][1] = i-1;
                P[i][j][2] = j0;
            }

            if (score >= smax)
                /* 
                 * Because of comparison '>=' immediately above, dpal reports
                 * the last of several optimum alignments. Among those with
                 * the same end it prefers ungapped (i.e. diagonal) steps.
                 */
                /* Move code to get 'g' and 'e' maxima to a separate loop ? */
                if (DPAL_LOCAL == in->flag 
                    || (DPAL_GLOBAL_END == in->flag && i == xlen-1)
                    || (DPAL_LOCAL_END   == in->flag && i == xlen-1)
                    || (DPAL_GLOBAL == in->flag&& (i==xlen-1||j==ylen-1))) {
                    /*
                     * Where an alignment may end: with DPAL_LOCAL at any
                     * pair, with DPAL_GLOBAL_END and DPAL_LOCAL_END at the
                     * last base of X, with DPAL_GLOBAL at the last base of X
                     * or Y.
                     */
                    smax = score;
                    I = i;
                    J = j;
            } /*  put else here ? */
            if (score < 0 && (DPAL_LOCAL == in->flag 
                              || DPAL_LOCAL_END == in->flag))
                /* 
                 * For a local alignment, 0 is the lowest score that we record
                 * in S.
                 */
                score = 0;

            S[i][j]=score;
        }
    }
    /* I and J now specify the last pair of an optimum alignment. */

    k = (I > J) ? I+1 : J+1;
    saved_k=k;

    out->path[k][0]=I; out->path[k][1]=J;
    while(out->path[k][0]!=0&&out->path[k][1]!=0) {
        if ((in->flag== DPAL_LOCAL || in->flag == DPAL_LOCAL_END)
                 &&S[out->path[k][0]][out->path[k][1]]==0) {
          k++; break;
        }
        out->path[k-1][0] = P[out->path[k][0]][out->path[k][1]][1];
        out->path[k-1][1] = P[out->path[k][0]][out->path[k][1]][2];
        k--;
    }
    /* A cell in row 0 or column 0 with score 0 is not part of a local
       alignment either */
    if ((in->flag == DPAL_LOCAL || in->flag == DPAL_LOCAL_END)
        && k < saved_k
        && S[out->path[k][0]][out->path[k][1]] == 0) {
        k++;
    }
    if (k>0) {
        for (i=0;i<=saved_k-k;i++) {
            out->path[i][0] = out->path[i+k][0];
            out->path[i][1] = out->path[i+k][1];
        }
    }

    if ((DPAL_LOCAL == in->flag 
         || DPAL_LOCAL_END == in->flag)&& S[I][J] <= 0) {
        /* There is no alignment at all. */
        out->score = 0;
        out->path_length = 0;
    } else {
        out->score = smax;
        out->align_end_1 = I;
        out->align_end_2 = J;
        out->path_length = saved_k - k + 1;
    }
    if (mode > 1) { 
      out->sec_struct = print_align(X,Y,P,I,J,in,mode,out);
      if (out->sec_struct == NULL && out->msg != NULL) {
        out->score = DPAL_ERROR_SCORE;
      }
    }
    free(S);
    free(P);
    return;
 FAIL:
    free(S);
    free(P);
    fail_action(out);
} /* _dpal_generic */

/* Return score and end of the alignment, but no path, for every kind and
   every max_gap and for sequences of any length. Keeps only the last max_gap
   + 2 rows. The table is turned: a row of S belongs to a base of Y, S[mgy] to
   Y[j] and S[mgy - k] to Y[j - k]; the index in a row is the base of X. The
   comments below still call the bases of X rows, as in _dpal_generic(). */
static void
_dpal_long_nopath_generic(const unsigned char *X,
                          const unsigned char *Y,
                          const int xlen, 
                          const int ylen,
                          const dpal_args *in,
                          dpal_results *out)
{
    /* The "score matrix" (matrix of best scores): S are its rows, which
       change places, and P is the block that holds them. */
    int **S, *SI, *P;

    register int i, j, k, mg, mgy, c;
    register int gap = in->gap, gapl = in->gapl, max_gap = in->max_gap;


    int I = -99, J = -99; /* Coordinates of the maximum score. */
    int smax;             /* The optimum score. */
    int score;            /* Current score. */

#ifdef DPAL_PRINT_COVERAGE
    fprintf(stderr, "_dpal_long_nopath_generic called\n");
#endif

    out->score = DPAL_ERROR_SCORE;
    out->path_length = 0;
    out->msg = NULL;

    S = (int **) malloc(sizeof(*S)*(max_gap+2));
    if (!S) { DPAL_OOM_ERROR; }
    /* calloc() also checks that the product is not too large */
    P = (int *) calloc(max_gap+2, sizeof(*P)*xlen);
    if (!P) {
      free(S);
      DPAL_OOM_ERROR;
    }
    for(i=0; i<max_gap+2; i++) S[i] = P + (size_t) i * xlen;

    /* Initialize the 0th column of the score matrix. */
    smax = INT_MIN;
    for(i=0; i < xlen; i++) {
        score = in->ssm[X[i]][Y[0]]; 
        if (DPAL_LOCAL == in->flag) {
            if (score < 0) score = 0;
            if(score > smax) {
                smax = score;
                I=i; J=0;
            }
        }
        else if (DPAL_LOCAL_END == in->flag) {if (score < 0) score = 0;}
        S[0][i] = score;
    }   
    /* Move code for find global-alignment and end-anchored
       alignment below? */
    if (DPAL_LOCAL != in->flag) {
        /* 
         * Every kind but DPAL_LOCAL ends at the last base of X, DPAL_GLOBAL
         * also at that of Y. Start with the pair X[xlen-1], Y[0].
         */
        smax = S[0][xlen-1]; I=xlen-1; J=0;
    }
    /* With one base in Y, column 0 is the last column: every cell of it
       is an end point for DPAL_GLOBAL */
    if (DPAL_GLOBAL == in->flag && ylen == 1) {
        for (i = 0; i < xlen; i++) {
            if (S[0][i] > smax) {
                smax = S[0][i]; I = i; J = 0;
            }
        }
    }
           
    /* Further is the solution for dynamic programming problem. */
    for(j=1; j<ylen; j++) {
        mgy=(max_gap+1>j||max_gap<0)?j:max_gap+1;
        score = in->ssm[X[0]][Y[j]];
         if (DPAL_LOCAL == in->flag) {
             if (score < 0) score = 0;
             if (score > smax) {
                 smax = score; I = 0; J = j;
             }
         }    
         else if (DPAL_LOCAL_END == in->flag) { if (score < 0) score = 0;}
         else if (DPAL_GLOBAL == in->flag && j == ylen-1 && score > smax) {
             smax = score; I = 0; J = j;
         }
         /* With one base in X, row 0 is the last row: every cell of it is
            an end point of a non-local alignment */
         if (DPAL_LOCAL != in->flag && xlen == 1 && score > smax) {
             smax = score; I = 0; J = j;
         }
        S[mgy][0] = score;
        for(i=1; i<xlen; i++) {

            score=S[mgy-1][i-1];

                mg=(max_gap+1>i||max_gap<0)?i:max_gap+1;
                for(k=2; k<=mg; k++) 
                    if((c = S[mgy-1][i-k] + gap + gapl*(k-2)) > score)score = c;

                for(k=2;k<=mgy;k++) 
                    if((c = S[mgy-k][i-1] + gap + gapl*(k-2)) > score)score=c;

                score += in->ssm[X[i]][Y[j]];

            if (score >= smax)
                /* 
                 * Because of comparison '>=' immediately above, dpal reports
                 * the last of several optimum alignments. Among those with
                 * the same end it prefers ungapped (i.e. diagonal) steps.
                 */
                /* Move code to get 'g' and 'e' maxima to a separate loop ? */
                if (DPAL_LOCAL == in->flag 
                    || ((DPAL_GLOBAL_END == in->flag
                         || DPAL_LOCAL_END == in->flag) 
                        && i == xlen-1)
                    || (DPAL_GLOBAL == in->flag&& (i==xlen-1||j==ylen-1))) {
                    /*
                     * Where an alignment may end: with DPAL_LOCAL at any
                     * pair, with DPAL_GLOBAL_END and DPAL_LOCAL_END at the
                     * last base of X, with DPAL_GLOBAL at the last base of X
                     * or Y.
                     */
                    smax = score;
                    I = i;
                    J = j;
            } /*  put else here ? */
            if (score < 0 && (DPAL_LOCAL == in->flag
                              || DPAL_LOCAL_END == in->flag))
                /* 
                 * For a local alignment, 0 is the lowest score that we record
                 * in S.
                 */
                score = 0;

            S[mgy][i]=score;
        }
        if(mgy == max_gap + 1){
            SI = S[0];
            for(i=0; i<mgy; i++)S[i] = S[i+1];
            S[mgy] = SI;
        }
    }
    /* I and J now specify the last pair of an optimum alignment. */

    if ((DPAL_LOCAL == in->flag || DPAL_LOCAL_END == in->flag) && smax <= 0) {
        /* There is no alignment at all (as in _dpal_generic()) */
        out->score = 0;
        out->path_length = 0;
    } else {
        out->score = smax;
        out->align_end_1 = I;
        out->align_end_2 = J;
    }
    free(S);
    free(P);
    return;
 FAIL:
    fail_action(out);
} /* _dpal_long_nopath_generic */

/* Return only the score of the best DPAL_LOCAL alignment, for max_gap == 1.
   With gaps of one base two earlier rows are enough: S2 is the row of X[i],
   S1 that of X[i-1] and S0 that of X[i-2]; the index in a row is the base of
   Y. */
static void
_dpal_long_nopath_maxgap1_local(const unsigned char *X,
                                const unsigned char *Y,
                                const int xlen, 
                                const int ylen,
                                const dpal_args *in,
                                dpal_results *out)
{
    /* The "score matrix" (matrix of best scores). */
    int *S0, *S1, *S2; 
    int *P; /* The block that holds the three rows */
    int *S;

    register int i, j;
    register int gap = in->gap;
    register int smax;           /* The optimum score. */
    register int score;          /* Current score. */
    register int a;

#ifdef DPAL_PRINT_COVERAGE
    fprintf(stderr, "_dpal_long_nopath_maxgap1_local called\n");
#endif

    CHECK_ERROR(ylen < 3,
                "_dpal_long_nopath_maxgap1_local requires ylen >= 3\n");
    /* The cells 0 and 1 of each row are calculated without a loop and need
       Y[1]; dpal() gives shorter sequences to the generic versions. */

    P = (int *) malloc(3*sizeof(*P)*ylen);
    if (!P) { DPAL_OOM_ERROR; }

    S0 = P; S1 = S0 + ylen; S2 = S1 + ylen;

    smax = 0; /* For local alignment score can never be less than 0. */

    /* Initialize the 0th row of the score matrix. */
    for(j=0; j < ylen; j++) { 
        score = in->ssm[X[0]][Y[j]]; 
        if (score < 0) score = 0;
        else if (score > smax) smax = score;
        S0[j] = score;
    }   

    /* Set the 1st row of the score matrix. */
    score = in->ssm[X[1]][Y[0]];
    if(score < 0) score = 0;
    else if (score > smax) smax = score;
    S1[0] = score;
    for(j=1; j < ylen; j++) {
        score = S0[j-1];
        if(j>1 && (a=S0[j-2] + gap) > score)score = a;
        score += in->ssm[X[1]][Y[j]];
        if (score < 0) score = 0;
        else if(score > smax) smax = score;
        S1[j] = score;
    }

    for(i=2; i < xlen; i++) {
        score = in->ssm[X[i]][Y[0]];
        if (score < 0) score = 0;
        else if (score > smax) smax = score;
        S2[0] = score;
        score = S1[0];
        if((a=S0[0] + gap) > score) score = a;
        score += in->ssm[X[i]][Y[1]];
        if(score < 0) score = 0;
        else if (score > smax) smax = score;
        S2[1] = score;
        for(j=2; j < ylen; j++) {
            score = S0[j-1];
            if((a=S1[j-2])>score) score = a;
            score +=gap;
            if((a=S1[j-1]) >score) score = a;

            score += in->ssm[X[i]][Y[j]];       
            if (score < 0 ) score = 0;
            else if (score > smax) smax = score;
            S2[j]=score;
        }
        S = S0; S0 = S1; S1 = S2; S2 = S;
    }
    out->score = smax;
    out->path_length=0;
    free(P);
    return;
 FAIL:
    fail_action(out);
} /* _dpal_long_nopath_maxgap1_local */

/* Return only the score of the best DPAL_GLOBAL_END alignment, for max_gap ==
   1 and xlen >= 4. The table is turned: S2 is the row of Y[j], S1 that of
   Y[j-1] and S0 that of Y[j-2]; the index in a row is the base of X. An
   alignment ends at the last base of X, that is in the last column. */
static void
_dpal_long_nopath_maxgap1_global_end(const unsigned char *X,
                                     const unsigned char *Y,
                                     const int xlen, 
                                     const int ylen,
                                     const dpal_args *in,
                                     dpal_results *out)
{
  /* The "score matrix" (matrix of best scores). */
  int *S0, *S1, *S2, *S; 
  int *P; /* The block that holds the three rows */

  register int i, j, k;
  register int gap = in->gap;
  register int smax;           /* The optimum score. */
  register int score;          /* Current score. */
  register int a, t;

#ifdef DPAL_PRINT_COVERAGE
  fprintf(stderr, "_dpal_long_nopath_maxgap1_global_end called\n");
#endif

  P = (int *) malloc(3*sizeof(*P)*xlen);
  if (!P) { DPAL_OOM_ERROR; }

  S0 = P; S1 = S0 + xlen; S2 = S1 + xlen;

  smax = in->ssm[X[xlen-1]][Y[0]];
           
  /* Set the 0th row of the score matrix. */
  for(j=0; j<xlen; j++) S0[j] = in->ssm[X[j]][Y[0]]; 

  /* Set the 1st row of the score matrix. */
  S1[0] = in->ssm[X[0]][Y[1]];
  for(j=1; j < xlen; j++){
    score = S0[j-1];
    if(j>1 && (a=S0[j-2] + gap)> score)score = a;
    score += in->ssm[X[j]][Y[1]];
    if(score > smax && j == xlen-1) smax = score;
    S1[j] = score;
  }

  /* With each row an alignment gets at most two columns further: one pair and
     one skipped base of X. Near the end of Y the cells on the left can
     therefore no longer reach the last column and are left out. k is the last
     row with all columns; each row after it starts two columns later (t). */
  k = ylen - (int)(xlen / 2) + 1;
  if (k<1) k = 1;

  /* The rows with all columns */
  for(j=2; j<k+1; j++) {
    S2[0] = in->ssm[X[0]][Y[j]];
    score = S1[0];
    if((a=S0[0]+gap) > score) score = a;
    score += in->ssm[X[1]][Y[j]];
    S2[1] = score;
    for(i=2; i<xlen-1; i++) {
      score = S1[i-2];
      if((a=S0[i-1]) > score)score = a;
      score += gap;
      if((a=S1[i-1]) > score)score = a;
      score += in->ssm[X[i]][Y[j]];
      S2[i] = score;
    }
    score = S1[xlen-3];
    if((a=S0[xlen-2]) > score)score = a;
    score += gap;
    if((a=S1[xlen-2]) > score)score = a;
    score += in->ssm[X[xlen-1]][Y[j]];
    S2[xlen-1] = score;
    if(score > smax) smax = score;
    S = S0; S0 = S1; S1 = S2; S2 = S;
  }

  /* The rows that start later */
  t = 2;
  for(j=k+1; j<ylen; j++) {
    for(i=t; i<xlen-1; i++) {
      score = S1[i-2];
      if((a=S0[i-1]) > score) score = a;
      score += gap;
      if((a=S1[i-1]) > score) score = a;
      score += in->ssm[X[i]][Y[j]];
      S2[i] = score;
    }
    t += 2;
    score = S1[xlen-3];
    if((a=S0[xlen-2]) > score)score = a;
    score += gap;
    if((a=S1[xlen-2]) > score)score = a;
    score += in->ssm[X[xlen-1]][Y[j]];
    S2[xlen-1] = score;
    if(score > smax) smax = score;
    S = S0; S0 = S1; S1 = S2; S2 = S;
  }

  free(P);
  out->score = smax;
  out->path_length=0;
  return;
 FAIL:
  fail_action(out);
} /* _dpal_long_nopath_maxgap1_global_end */


/* Write the alignment that ends at X[I] and Y[J] as three lines: X, a '|' for
   each pair with a positive score, and Y, with '-' for gaps. P is the path
   matrix of the calculation. DPM_DEBUG prints them to stderr in pieces of 70
   characters and returns NULL. DPM_STRUCT returns a drawing, which the caller
   frees, or NULL if memory runs out. */
char *
print_align(const unsigned char *X,
            const unsigned char *Y,
            int P[DPAL_MAX_ALIGN][DPAL_MAX_ALIGN][3],
            int I,
            int J,
            const dpal_args *dargs,
            const dpal_mode mode,
            dpal_results *out)
{
  /* k below can be max(I, J) + 1 = DPAL_MAX_ALIGN */
  int JX[DPAL_MAX_ALIGN + 1],JY[DPAL_MAX_ALIGN + 1];
  int k,i,j,n,m,ret_nr,ret_pr_once;
  char sx[3*DPAL_MAX_ALIGN],sy[3*DPAL_MAX_ALIGN],sxy[3*DPAL_MAX_ALIGN];
  char ret_str[9*(DPAL_MAX_ALIGN + 10)];
  char *ret_ptr = NULL;

  for (i=0; i < 3*DPAL_MAX_ALIGN; i++) {
    sx[i] = ' '; sy[i] = ' '; sxy[i] = ' ';
  }
  if(I>J)k=I+1;
  else k=J+1;

  n=k;
  JX[k] = I;
  JY[k] = J;
  /* A local alignment can start before row 0 or column 0 is reached;
     path_length counts only its own base pairs */
  while(JX[k]!=0&&JY[k]!=0 && n - k + 1 < out->path_length){
    JX[k-1] = P[JX[k]][JY[k]][1];
    JY[k-1] = P[JX[k]][JY[k]][2];
    k--;
  }
  if(JX[k]>JY[k]){
    for(i=0;i<JX[k];i++)sx[i] = X[i];
    for(i=0;i<JX[k]-JY[k];i++)sy[i] = ' ';
    j = JX[k]-JY[k];
    for(i=JX[k]-JY[k];i<JX[k];i++)sy[i] = Y[i-j];
    m = JX[k];
  }
  else{
    for(i=0;i<JY[k];i++)sy[i] = Y[i];
    for(i=0;i<JY[k]-JX[k];i++)sx[i] = ' ';
    j= JY[k]-JX[k];
    for(i=j;i<JY[k];i++)sx[i] = X[i-j];
    m = JY[k];
  }
  for(i=0;i<m;i++)sxy[i] = ' ';
  for(i=k;i<n;i++){
    sx[m] = X[JX[i]];
    sy[m] = Y[JY[i]];
    if (dargs->ssm[(unsigned char)sx[m]][(unsigned char)sy[m]] > 0)
      sxy[m] = '|';
    else sxy[m]=' ';
    if(JX[i+1]-JX[i]>JY[i+1]-JY[i]){
      for(j=1;j<JX[i+1]-JX[i];j++){
        sy[m+j] = '-';
        sx[m+j] = X[JX[i]+j];
        sxy[m+j] = ' ';
      }
      m += JX[i+1]-JX[i]-1;
    }
    if(JY[i+1]-JY[i]>JX[i+1]-JX[i]){
      for(j=1;j<JY[i+1]-JY[i];j++){
        sx[m+j] = '-';
        sy[m+j] = Y[JY[i]+j];
        sxy[m+j] = ' ';
      }
      m += JY[i+1]-JY[i]-1;
    }
    m++;
  }
  sx[m] = X[I];
  sy[m] = Y[J];
  for (i=m+1; i < (signed) (m + strlen((char *) X) - I); i++) 
    sx[i]=X[i-m+I];
  for (i=m+1; i < (signed) (m + strlen((char *) Y) - J); i++) 
    sy[i]=Y[i-m+J];

  if (dargs->ssm[(unsigned char)sx[m]][(unsigned char)sy[m]] > 0)
    sxy[m] = '|';
  else sxy[m]=' ';
  m++;
  if (strlen((char *) X) - I > strlen((char *) Y)-J) {
    k = m + strlen((char *) X) - I - 1;
  } else {
    k = m + strlen((char *) Y) - J - 1;
  }
  if (mode == DPM_DEBUG) {
    j=0;
    while(j<k){
      for(i=j;i<j+70;i++) fprintf(stderr, "%c",sx[i]);
      fprintf(stderr, "\n");
      for(i=j;i<j+70;i++) fprintf(stderr, "%c",sxy[i]);
      fprintf(stderr, "\n");
      for(i=j;i<j+70;i++) fprintf(stderr, "%c",sy[i]);
      fprintf(stderr,"\n");
      for(i=0;i<70;i++)   fprintf(stderr, "_");
      fprintf(stderr, "\n");
      j +=70;
    }
    return NULL;
  }
  if (mode == DPM_STRUCT) {
    /* One block without line breaks, as thal() draws it */
    j=0;
    ret_nr = 0;
    while(j<k){
      strcpy(ret_str + ret_nr, "   ");
      ret_nr += 3;
      ret_pr_once = -1;
      for(i=j;i<k;i++) {
        if (ret_pr_once < 0 && sx[i] != ' ') {
          ret_str[ret_nr - 3] = '5';
          ret_str[ret_nr - 2] = '\'';
          ret_pr_once = 1;
        }
        ret_str[ret_nr++] = sx[i];
      }
      while (ret_nr > 0 && ret_str[ret_nr - 1] == ' ') {
        ret_nr--;
      }
      strcpy(ret_str + ret_nr, " 3\'\\n   ");
      ret_nr += 8;
      for(i=j;i<k;i++) {
        ret_str[ret_nr++] = sxy[i];
      }
      while (ret_nr > 0 && ret_str[ret_nr - 1] == ' ') {
        ret_nr--;
      }
      strcpy(ret_str + ret_nr, "\\n   ");
      ret_nr += 5;
      ret_pr_once = -1;
      /* The callers pass the reverse complement of the second oligo as Y. The
         complement of Y is this oligo itself, written from its 3' to its 5'
         end: the drawing shows the two oligos as they bind. */
      for(i=j;i<k;i++) {
        if (ret_pr_once < 0 && sy[i] != ' ') {
          ret_str[ret_nr - 3] = '3';
          ret_str[ret_nr - 2] = '\'';
          ret_pr_once = 1;
        }
        if (sy[i] == 'A') {
          ret_str[ret_nr++] = 'T';
        } else if (sy[i] == 'T') {
          ret_str[ret_nr++] = 'A';
        } else if (sy[i] == 'C') {
          ret_str[ret_nr++] = 'G';
        } else if (sy[i] == 'G') {
          ret_str[ret_nr++] = 'C';
        } else {
          ret_str[ret_nr++] = sy[i];
        }
      }
      while (ret_nr > 0 && ret_str[ret_nr - 1] == ' ') {
        ret_nr--;
      }
      strcpy(ret_str + ret_nr, " 5\'\\n");
      ret_nr += 5;
      j = k;
    }
    ret_str[ret_nr++] = '\0';
    ret_ptr = (char *) malloc(strlen(ret_str) + 1);
    if (!ret_ptr) { 
      out->msg = "Out of memory";
      errno=ENOMEM;
      return NULL;
    }
    strcpy(ret_ptr, ret_str);
    return ret_ptr;
  }
  return NULL;
}  /* print_align(X,Y,P,I,J, dargs) */

/* Return 1 and the character in *out if X has one without a score in ssm,
   otherwise 0 */
static int
illegal_char(const unsigned char *X,
             const dpal_ssm ssm,
             char *out)
{
  register const unsigned char *p;
  for (p = X; *p != '\0' && ssm[*p][*p] != INT_MIN; p++);
  if (*p == '\0')
    return 0;
  else {
    *out = *p;
    return 1;
  }
}

/* As _dpal_long_nopath_maxgap1_local(), but for DPAL_LOCAL_END: an alignment
   ends at the last base of X, so only the last row counts for smax. */
static void
_dpal_long_nopath_maxgap1_local_end(const unsigned char *X,
                                    const unsigned char *Y,
                                    const int xlen, 
                                    const int ylen,
                                    const dpal_args *in,
                                    dpal_results *out)
{
  /* The "score matrix" (matrix of best scores). */
  int *S0, *S1, *S2; 
  int *P; /* The block that holds the three rows */
  int *S;

  register int i, j;
  register int gap = in->gap;
  register int smax;           /* The optimum score. */
  register int score;          /* Current score. */
  register int a;

#ifdef DPAL_PRINT_COVERAGE
  fprintf(stderr, "_dpal_long_nopath_maxgap1_local_end called\n");
#endif

  CHECK_ERROR(ylen < 3,
              "_dpal_long_nopath_maxgap1_local_end requires ylen >= 3\n");
  /* The cells 0 and 1 of each row are calculated without a loop and need
     Y[1]; dpal() gives shorter sequences to the generic versions. */

  P = (int *) malloc(3*sizeof(*P)*ylen);
  if (!P) { DPAL_OOM_ERROR; }

  S0 = P; S1 = S0 + ylen; S2 = S1 + ylen;

  smax = 0; /* For local alignment score can never be less than 0. */

  /* Initialize the 0th row of the score matrix. */
  for(j=0; j < ylen; j++) { 
    score = in->ssm[X[0]][Y[j]]; 
    if (score < 0) score = 0;
    S0[j] = score;
  }   

  /* Set the 1st row of the score matrix. */
  score = in->ssm[X[1]][Y[0]];
  if(score < 0) score = 0;
  S1[0] = score;
  for(j=1; j < ylen; j++) {
    score = S0[j-1];
    if(j>1 && (a=S0[j-2] + gap) > score)score = a;
    score += in->ssm[X[1]][Y[j]];
    if (score < 0) score = 0;
    S1[j] = score;
  }

  for(i=2; i < xlen - 1; i++) {
    score = in->ssm[X[i]][Y[0]];
    if (score < 0) score = 0;
    S2[0] = score;
    score = S1[0];
    if((a=S0[0] + gap) > score) score = a;
    score += in->ssm[X[i]][Y[1]];
    if(score < 0) score = 0;
    S2[1] = score;
    for(j=2; j < ylen; j++) {
      score = S0[j-1];
      if((a=S1[j-2])>score) score = a;
      score +=gap;
      if((a=S1[j-1]) >score) score = a;

      score += in->ssm[X[i]][Y[j]];       
      if (score < 0 ) score = 0;
      S2[j]=score;
    }
    S = S0; S0 = S1; S1 = S2; S2 = S;
  }
  /* Calculate scores for last row (i = xlen-1) and find smax */
  i = xlen - 1;
  score = in->ssm[X[i]][Y[0]];
  if (score < 0) score = 0;
  else if (score > smax) smax = score;
  S2[0] = score;
  score = S1[0];
  if((a=S0[0] + gap) > score) score = a;
  score += in->ssm[X[i]][Y[1]];
  if(score < 0) score = 0;
  else if (score > smax) smax = score;
  S2[1] = score;
  for(j=2; j < ylen; j++) {
    score = S0[j-1];
    if((a=S1[j-2])>score) score = a;
    score +=gap;
    if((a=S1[j-1]) >score) score = a;
    score += in->ssm[X[i]][Y[j]];
    if (score < 0 ) score = 0;
    else if (score > smax) smax = score;
    S2[j]=score;
  }
  out->score = smax;
  out->path_length=0;
  free(P);
  return;
 FAIL:
  fail_action(out);
} /* _dpal_long_nopath_maxgap1_local_end */
