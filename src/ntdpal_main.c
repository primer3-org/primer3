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

#include "dpal.h"
#include "p3_exit_codes.h"
#include "p3_version.h"
#include <string.h>

/* Limits of the options; larger values overflow the scores */
#define MAX_GAP_PENALTY 10000
#define STR(X) #X
#define XSTR(X) STR(X)
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>

/* End the program after the output of --help or --version */
static void
exit_ok_after_output(void)
{
    if (fflush(stdout) == EOF || ferror(stdout)) {
        perror("writing stdout failed");
        exit(P3_EXIT_OUTPUT_ERROR);
    }
    exit(P3_EXIT_OK);
}

int
main(int argc, const char**argv)
{
    dpal_args a;
    dpal_results r;
    const unsigned char *s1, *s2;
    int i;
    int print_align_end = 0; /* 
                              * Print align_end_1 and align_end_2 from
                              * dpal_results.
                              */
    int use_ambiguity_codes = 0;
    int use_h_matrix = 0;
    char mode;
    dpal_mode dp_mode = DPM_GENERAL;
    int dpal_debug = 0;
    int dpal_only = 0;
    char *endptr;
    double gap_value;
    long max_gap;
    const char *msg = 
      "\nUsage: %s [-g <gval>] [-l <lval>] [-m <mval>] [-a] [-h]\n"
      "                 [-f1|-f2] [-p] [-s] [-e] <seq1> <seq2> <mode>"
      "\n\nwhere\n\n"
      "<gval> and <lval> are floats from 0 to " XSTR(MAX_GAP_PENALTY) " (.01 precision)\n"
      "       specifying penalties for creating or lengthening a gap\n"
      "       respectively (the penalties are subtracted from the\n"
      "       output score).  Both default to 1.  A gap of length L\n"
      "       costs <gval> + <lval> * (L - 1).\n\n"
      "-a causes the scoring matrix to be modified by\n"
      "       dpal_set_ambiguity_code_matrix().\n\n"
      "-e causes the end position of the alignment in both sequences to\n"
      "       be printed.  Do not confuse with the 'e' <mode>.\n\n"
      "-f1, -f2\n"
      "       force specific implementations.\n"
      "       -f1 forces the implementation that also computes the\n"
      "       alignment path.\n"
      "       -f2 forces use an implementation that might provide more\n"
      "       informative error messages, possibly at the expense\n"
      "       of some speed.  It has an effect only with -s.\n\n"
      "-h use a different scoring matrix: G and C matches = 3, A and T = 2,\n"
      "       and mismatches = -0.5, also with N.\n"
      "      (The default scoring matrix assigns 1 to a match,\n"
      "       -1 to a mismatch and -0.25 to any base with N.)\n\n"
      "-p causes the alignment to be displayed on stderr.\n\n"
      "-s causes _only_ the score to be printed (with -e also the end\n"
      "       position, on a second line).\n\n"
      "--help prints this help and exits.\n\n"
      "-v, --version prints the version and exits.\n\n"
      "<mval> is the maximum allowed gap length, from 0 (no gaps) to\n"
      "       " XSTR(DPAL_MAX_ALIGN) " (default is 3).\n\n"
      "<seq1> and <seq2> are the sequences to be aligned.  They must be\n"
      "       in upper case (A, C, G, T, N; with -a also IUPAC ambiguity\n"
      "       codes).\n\n"
      "<mode> is one of g, G, l, or L specifying a global,\n"
      "       global end-anchored, local, or local end-anchored\n"
      "       alignment respectively.  For backward compatibility\n"
      "       e is equivalent to G.\n\n"
      "       g and G are not Needleman-Wunsch alignments: bases\n"
      "       before the start and after the end of the alignment\n"
      "       are not aligned and cost no penalty.  The alignment\n"
      "       starts at the first base of <seq1> or <seq2>.  With g\n"
      "       it must end at the last base of <seq1> or <seq2>, with\n"
      "       G at the last base of <seq1>.  For example,\n"
      "       ACCCCTTTTTTTTTTTTT AT g aligns only the last two bases\n"
      "       (score 0) instead of A----------------T (score -14).\n\n";

    dpal_set_default_nt_args(&a);
    for (i=1; i < argc; ++i) {
        if (!strcmp("--help", argv[i])) {
            printf(msg, argv[0]);
            exit_ok_after_output();
        } else if (!strcmp("-v", argv[i]) || !strcmp("--version", argv[i])) {
            fputs(P3_VERSION_LINE("ntdpal"), stdout);
            exit_ok_after_output();
        } else if (!strcmp("-p", argv[i])) {
            dpal_debug = 1;
        } else if (!strcmp("-l", argv[i])) {
          if (i+1 >= argc) {
            /* Missing value */
            fprintf(stderr, msg, argv[0]);
            exit(P3_EXIT_USAGE);
          }
          gap_value = strtod(argv[i+1], &endptr);
          /* endptr == argv[i+1]: empty value, no number read */
          if (endptr == argv[i+1] || '\0' != *endptr
              || !(gap_value >= 0 && gap_value <= MAX_GAP_PENALTY)) {
            fprintf(stderr, msg, argv[0]);
            exit(P3_EXIT_USAGE);
          }
          /* Round: 0.29 * 100 is 28.999... in floating point */
          a.gapl = -(int) (gap_value * 100 + 0.5);
          i++;
        } else if (!strcmp("-e", argv[i])) {
          print_align_end = 1;
        } else if (!strcmp("-a", argv[i])) {
          use_ambiguity_codes = 1;
        } else if (!strcmp("-h", argv[i])) {
          use_h_matrix = 1;
        } else if (!strcmp("-g", argv[i])) {
          if (i+1 >= argc) {
            /* Missing value */
            fprintf(stderr, msg, argv[0]);
            exit(P3_EXIT_USAGE);
          }
          gap_value = strtod(argv[i+1], &endptr);
          /* endptr == argv[i+1]: empty value, no number read */
          if (endptr == argv[i+1] || '\0' != *endptr
              || !(gap_value >= 0 && gap_value <= MAX_GAP_PENALTY)) {
            fprintf(stderr, msg, argv[0]);
            exit(P3_EXIT_USAGE);
          }
          /* Round: 0.29 * 100 is 28.999... in floating point */
          a.gap = -(int) (gap_value * 100 + 0.5);
          i++;
        } else if (!strcmp("-m", argv[i])) {
          if (i+1 >= argc) {
            /* Missing value */
            fprintf(stderr, msg, argv[0]);
            exit(P3_EXIT_USAGE);
          }
          max_gap = strtol(argv[i+1], &endptr, 10);
          /* endptr == argv[i+1]: empty value, no number read */
          if (endptr == argv[i+1] || '\0' != *endptr
              || max_gap < 0 || max_gap > DPAL_MAX_ALIGN) {
            fprintf(stderr, msg, argv[0]);
            exit(P3_EXIT_USAGE);
          }
          a.max_gap = (int) max_gap;
          i++;
        } else if (!strcmp("-s", argv[i])) {
           dpal_only = 1;
        } else if (!strcmp("-f1", argv[i])) {
          a.force_generic = 1;
        } else if (!strcmp("-f2", argv[i])) {
          a.force_long_generic = 1;
        } else if (!strncmp("-", argv[i], 1)) {
          /* Unknown option. */
          fprintf(stderr, msg, argv[0]);
          exit(P3_EXIT_USAGE);
        } else
          break;                /* all args processed. go on to sequences. */
    }
    if (use_h_matrix) dpal_set_h_nt_matrix(&a);
    if (use_ambiguity_codes) dpal_set_ambiguity_code_matrix(&a);
    if (dpal_debug && dpal_only) {
        fprintf(stderr, msg, argv[0]);
        exit(P3_EXIT_USAGE);
    } else {
      if (dpal_debug) {
        dp_mode = DPM_DEBUG;
      } else if (dpal_only) {
        dp_mode = DPM_FAST;
      } else {
        dp_mode = DPM_GENERAL;
      } 
    }
    a.flag = -1;
    
    if ((argc - i) != 3){
      /* Not enough remaining arguments. */
      fprintf(stderr, msg, argv[0]);
      exit(P3_EXIT_USAGE);
    }
    s1 = (unsigned char *) argv[i];
    s2 = (unsigned char *) argv[i+1];
    mode = *argv[i+2];
    if (strlen(argv[i+2]) != 1) {
        /* Only the letters themselves, not words that begin with one */
        fprintf(stderr, msg, argv[0]);
        exit(P3_EXIT_USAGE);
    }
    if ('l' == mode)
        a.flag = DPAL_LOCAL;
    else if ('e' == mode || 'G' == mode)
        a.flag = DPAL_GLOBAL_END;
    else if ('g' == mode)
        a.flag = DPAL_GLOBAL;
    else if ('L' == mode)
        a.flag = DPAL_LOCAL_END;
    else {
        fprintf(stderr, msg, argv[0]);
        exit(P3_EXIT_USAGE);
    }
    /* The fast versions that dpal() chooses with -s do not return the end of
       the alignment; this one does */
    if(print_align_end == 1) a.force_long_generic = 1;

    errno = 0;
    dpal(s1, s2, &a, dp_mode, &r);
    if (r.score == DPAL_ERROR_SCORE) {
      int dpal_errno = errno; /* fprintf may change errno */
      fprintf(stderr, "Error: %s\n", r.msg);
      if (dpal_errno == ENOMEM) {
        exit(P3_EXIT_OUT_OF_MEMORY);
      }
      exit(P3_EXIT_INPUT_ERROR);
    }
    if (dp_mode == DPM_FAST) {
      printf("%.2f\n", 0.01 * r.score);
      if (print_align_end) {
        if(r.align_end_1 >= 0) printf("align_end_1=%d ",r.align_end_1);
        if(r.align_end_2 >= 0) printf("align_end_2=%d\n",r.align_end_2);
      }
    } else {
      printf("|%s|  |%s| %c ", s1, s2, mode); 
      printf("score=%.2f len=%d ", (0.01 * r.score), r.path_length);
      if (print_align_end) {
        if(r.align_end_1 >= 0) printf("align_end_1=%d ",r.align_end_1);
        if(r.align_end_2 >= 0) printf("align_end_2=%d ",r.align_end_2);
      }
      for (i=0; i<r.path_length; i++)
        printf("|%d,%d", r.path[i][0],r.path[i][1]);
      printf("|\n");
    }
    if (fflush(stdout) == EOF || ferror(stdout)) {
      perror("writing stdout failed");
      exit(P3_EXIT_OUTPUT_ERROR);
    }
    return 0;
}
