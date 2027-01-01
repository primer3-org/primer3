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
 DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY
 OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
 OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */

#include <limits.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <setjmp.h>
#include <ctype.h>
#include <math.h>
#include <unistd.h>
#include <sys/types.h>
#include <sys/stat.h>

#include "thal.h"

#include "p3_exit_codes.h"
#include "p3_version.h"

/* Reads the whole string number_text as a finite number into *double_val.
   Returns 1 on success, 0 for an empty string, trailing characters, nan or
   inf. */
static int
parse_finite(const char *number_text, double *double_val)
{
  char *rest;
  *double_val = strtod(number_text, &rest);
  if (rest == number_text || *rest != '\0' || !isfinite(*double_val)) {
    return 0;
  }
  return 1;
}

char *endptr; /* reading input */
int i; /* index */
const unsigned char *seq1, *seq2;     /* inserted oligo sequences */
char *params_dir = NULL; /* path to the parameter files */
int interactive = 0;

/* Return 0 for a non-empty sequence of A, C, G, T and N (any case),
   otherwise print the problem and return 1. */
static int
check_sequence(const unsigned char *seq)
{
   const unsigned char *base_ptr;
   if (seq == NULL) return 0;
   if (*seq == '\0') {
      fprintf(stderr, "Error: empty sequence\n");
      return 1;
   }
   for (base_ptr = seq; *base_ptr != '\0'; base_ptr++) {
      if (!strchr("ACGTNacgtn", *base_ptr)) {
         fprintf(stderr, "Error: illegal character in sequence: '%c'\n", *base_ptr);
         return 1;
      }
   }
   return 0;
}

/* Print the error of a failed thal() call and exit. thal() sets errno
   to ENOMEM if it ran out of memory. */
static void
exit_on_thal_error(const thal_results *thal_res)
{
   int saved_errno = errno; /* fprintf may change errno */
   fprintf(stderr, "Error: %s\n", thal_res->msg);
   if (saved_errno == ENOMEM) {
      exit(P3_EXIT_OUT_OF_MEMORY);
   }
   exit(P3_EXIT_INPUT_ERROR);
}

/* thal() prints a message if there is no hairpin, but not for a dimer */
static void
report_missing_dimer(const thal_args *thal_args, const thal_results *thal_res)
{
   if (thal_args->dimer != 0 && thal_res->align_end_1 == -1) {
      fputs("No secondary structure could be calculated\n", stderr);
   }
}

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

int main(int argc, char** argv) 
{   
   const char* usage;
   thal_args thal_args;
   thal_results thal_res;
   thal_res.sec_struct=NULL;
   set_thal_default_args(&thal_args);
   thal_mode thal_mode = THL_GENERAL; /* by default thal() prints the values and
                                         the structure; with -r only the melting
                                         temperature is printed */
   int tm_only = 0;

   usage = "USAGE: %s OPTIONS\n"
     "-mv monovalent_conc  - concentration of monovalent cations in mM, by default 50 mM\n"
     "\n"
     "-dv divalent_conc    - concentration of divalent cations in mM, by default 1.5 mM\n"
     "\n"
     "-n  dNTP_conc        - concentration of deoxynucleotide triphosphate in mM, by default 0.6 mM\n"
     "\n"
     "-d  dna_conc         - concentration of DNA strands in nM, by default 50 nM\n"
     "\n"
     "-dm dmso_conc        - concentration of DMSO in %%, by default 0\n"
     "\n"
     "-df dmso_factor      - correction factor for DMSO (0 to 10), by default 0.6\n"
     "\n"
     "-fo formamide_conc   - concentration of formamide in mol/l, by default 0 mol/l\n"
     "                       DMSO and formamide correct the Tm as in oligotm; for\n"
     "                       formamide with the GC fraction of the paired bases.\n"
     "\n"
     "-a  mode             - alignment type, END1, END2, ANY and HAIRPIN, by default ANY (when duplex)\n"
     "\n"
     "-t  temp             - temperature for the reported dG, by default 37C.\n"
     "                       The structure is always chosen at 37C.\n"
     "\n"
     "-r                   - causes the alignment NOT to be displayed on stdout, _only_ Tm is printed\n"
     "\n"
     "-maxloop size        - the maximum size of bulges and internal loops, not of the\n"
     "                       loop of a hairpin.\n"
     "                       Default is 30 (this is maximum allowed length, currently).\n"
     "\n"
     "-path <path>         - the path to the thermodynamic parameter files\n"
     "\n"
     "-s1 DNA_oligomer\n"
     "\n"
     "-s2 DNA_oligomer\n"
     "\n"
     "-i                   - run in an interactive mode, each line is an oligo. Pairs oligos to test \n"
     "                       should be provided on one line separated by a comma (dimer only).\n"
     "\n"
     "-h, --help           - print this help and exit\n"
     "\n"
     "-v, --version        - print the version and exit\n"
     "\n";
   if(argc < 2) {
      fprintf(stderr, usage, argv[0]);
      return P3_EXIT_USAGE;
   }
   /* BEGIN: READ the INPUT */
   for(i = 1; i < argc; ++i) {
      if (!strcmp("-h", argv[i]) || !strcmp("--help", argv[i])) {
         printf(usage, argv[0]);
         exit_ok_after_output();
      } else if (!strcmp("-v", argv[i]) || !strcmp("--version", argv[i])) {
         fputs(P3_VERSION_LINE("ntthal"), stdout);
         exit_ok_after_output();
      } else if (!strcmp("-mv", argv[i])) { /* conc of monovalent cations */
         if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         if (!parse_finite(argv[i+1], &thal_args.salt_conc) || thal_args.salt_conc < 0.0) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         i++;
      } else if (!strcmp("-dv", argv[i])) { /* conc of divalent cations */
         if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         if (!parse_finite(argv[i+1], &thal_args.divalent_conc) || thal_args.divalent_conc < 0.0) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         i++;
      } else if (!strcmp("-path", argv[i])) {
        if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         params_dir = (char*)argv[i+1];
         i++;
      } else if (!strcmp("-s1", argv[i])) { /* first sequence in 5'->3' direction */
         if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         seq1 = (const unsigned char*)argv[i+1];
         i++;         
      } else if (!strcmp("-s2", argv[i])) { /* second sequence in 5'->3' direction */
         if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         seq2 = (const unsigned char*)argv[i+1];
         i++;
      } else if (!strcmp("-a", argv[i])) {          /* annealing type END1, END2, ANY, considered only when duplexes;
                                                  by default ANY  */
         if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         if(strcmp(argv[i+1],"END1")==0) {
            thal_args.align_type = thal_end1;
            thal_args.dimer = 1;
         } else if(strcmp(argv[i+1],"END2")==0) {
            thal_args.align_type = thal_end2;
            thal_args.dimer = 1;
         } else if(strcmp(argv[i+1],"HAIRPIN")==0) {
            thal_args.align_type = thal_hairpin;
            thal_args.dimer = 0;
         } else if (strcmp(argv[i+1], "ANY")==0) {
            thal_args.align_type = thal_any; /* ANY */
            thal_args.dimer = 1;
         } else {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         i++;
      } else if (!strcmp("-d", argv[i])) { /* dna conc */
         if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         if (!parse_finite(argv[i+1], &thal_args.dna_conc) || thal_args.dna_conc <= 0.0) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         i++;
      } else if (!strcmp("-dm", argv[i])) { /* DMSO in percent */
         if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         /* Limits as in oligotm */
         if (!parse_finite(argv[i+1], &thal_args.dmso_conc)
             || thal_args.dmso_conc < 0.0 || thal_args.dmso_conc > 100.0) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         i++;
      } else if (!strcmp("-df", argv[i])) { /* DMSO correction factor */
         if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         /* Limits as in oligotm */
         if (!parse_finite(argv[i+1], &thal_args.dmso_fact)
             || thal_args.dmso_fact < 0.0 || thal_args.dmso_fact > 10.0) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         i++;
      } else if (!strcmp("-fo", argv[i])) { /* formamide in mol/l */
         if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         /* Pure formamide is about 25.1 mol/l, as in oligotm */
         if (!parse_finite(argv[i+1], &thal_args.formamide_conc)
             || thal_args.formamide_conc < 0.0 || thal_args.formamide_conc > 25.1) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         i++;
      } else if (!strcmp("-r", argv[i])) { /* only temp is calculated */
         tm_only = 1;
      } else if (!strcmp("-t", argv[i])) { /* temperature for the reported dG */
         if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         double temp_c;
         /* The temperature must be above absolute zero */
         if (!parse_finite(argv[i+1], &temp_c) || temp_c <= -KELVIN_OFFSET) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         thal_args.temp_kelvin = temp_c + KELVIN_OFFSET;
         i++;
      } else if (!strcmp("-n", argv[i])) { /* concentration of dNTPs */
         if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         if (!parse_finite(argv[i+1], &thal_args.dntp_conc) || thal_args.dntp_conc < 0.0) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         i++;
      } else if (!strcmp("-maxloop", argv[i])) { /* maximum size of loop calculated; 
                                                      this value can not be larger than 30 */
         if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         double double_val;
         /* Check the value before the conversion to int, which is
            undefined for values that do not fit into an int */
         if (!parse_finite(argv[i+1], &double_val)) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         if (double_val > MAX_LOOP) {
            thal_args.maxLoop = MAX_LOOP;
            fputs("Warning: the maximum size of secondary structures loop is set to default (30)\n", stderr);
         } else if (double_val < MIN_LOOP) {
            thal_args.maxLoop = MIN_LOOP;
            fputs("Warning: the maximum size of secondary structures loop was set to minimum size of allowed loop length (0)\n", stderr);
         } else {
            thal_args.maxLoop = (int) double_val;
         }
         i++;
      } else if (!strcmp("-i", argv[i])) { /* interactive mode */
         interactive = 1;
      } else if (argv[i][0] == '-') { /* Unknown option. */
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
      } else {
         break;
      }
   }
   /* Sequences are given only with -s1 and -s2, so any other
      argument is an error */
   if (i < argc) {
      fprintf(stderr, usage, argv[0]);
      exit(P3_EXIT_USAGE);
   }
   /* END reading INPUT */
   /* check the input correctness */
   if(interactive) {
     if(seq1!=NULL || seq2!=NULL) {
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
     }
   } else {
      if(thal_args.dimer!=0 && (seq2==NULL || seq1==NULL)) { /* if user wants to calculate structure 
                                                 of dimer then two sequences must be defined*/
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      if(thal_args.dimer==0 && (seq2==NULL && seq1==NULL)) { /* if user wants to calculate structure
                                                 of monomer then only one sequence must be defined */
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
   }
   if (thal_args.temp_kelvin <= 0.0) {
      fprintf(stderr, "Error: the temperature must be above -273.15 C\n");
      exit(P3_EXIT_USAGE);
   }
   /* Without monovalent cations and without divalent cations that are
      not bound by dNTPs the salt correction takes the log of 0; thal()
      checks the same, but this is an error in the options */
   if (thal_args.salt_conc <= 0.0 && thal_args.divalent_conc <= thal_args.dntp_conc) {
      fprintf(stderr, "Error: Salt concentration too low for the salt correction\n");
      exit(P3_EXIT_USAGE);
   }
   if (check_sequence(seq1) || check_sequence(seq2)) {
      exit(P3_EXIT_INPUT_ERROR);
   }
   /* Load the files of -path; without it thal() uses the built-in values */
   thal_parameters thal_parameters;
   thal_set_null_parameters(&thal_parameters);

   /* Stop with the reason if the parameter files cannot be loaded. */
   if (params_dir != NULL) {
      errno = 0;
      if (thal_load_parameters(params_dir, &thal_parameters, &thal_res) == -1
          || get_thermodynamic_values(&thal_parameters, &thal_res) != 0) {
         int saved_errno = errno; /* fprintf may change errno */
         fprintf(stderr, "Error: %s\n", thal_res.msg);
         thal_free_parameters(&thal_parameters);
         if (saved_errno == ENOMEM) {
            exit(P3_EXIT_OUT_OF_MEMORY);
         }
         exit(P3_EXIT_INPUT_ERROR);
      }
   }

   /* Set the correct mode */
   if (tm_only) {
      thal_mode = THL_FAST;
   } else {
      thal_mode = THL_GENERAL;
   }

   if(interactive) {
     size_t storage_size = 16384;
     char *input_line = (char*)malloc(sizeof(char)*storage_size);
     if (input_line == NULL) {
       fprintf(stderr, "Error: out of memory\n");
       exit(P3_EXIT_OUT_OF_MEMORY);
     }

     while(NULL != fgets(input_line, storage_size, stdin)) {
       /* Skip the UTF-8 byte order mark that some Windows editors write */
       if (!strncmp(input_line, "\xEF\xBB\xBF", 3)) {
         memmove(input_line, input_line + 3, strlen(input_line + 3) + 1);
       }
       /* remove "\n" or "\r\n"; the last line may have neither. Text
          behind a "\r" are further lines that fgets() did not split. */
       size_t line_len = strcspn(input_line, "\r\n");
       size_t next_line_pos = line_len + strspn(input_line + line_len, "\r\n");
       if (input_line[next_line_pos] != '\0') {
         fprintf(stderr, "Error: line ends with a carriage return only; "
                 "use LF or CRLF line ends\n");
         exit(P3_EXIT_INPUT_ERROR);
       }
       input_line[line_len] = '\0';
       seq1 = (const unsigned char*)input_line;
       if(thal_args.dimer==0) {
         if (check_sequence(seq1)) {
           exit(P3_EXIT_INPUT_ERROR);
         }
         thal(seq1,seq1,&thal_args,thal_mode,&thal_res);
       } else {
         char *comma = strchr(input_line, ',');
         if (comma != NULL) {
           seq2 = (const unsigned char*)comma;
           seq2++;
           *comma = '\0';
           if (check_sequence(seq1) || check_sequence(seq2)) {
             exit(P3_EXIT_INPUT_ERROR);
           }
           thal(seq1,seq2,&thal_args,thal_mode,&thal_res);
         } else {
           /* A dimer needs two sequences, as on the command line */
           fprintf(stderr, usage, argv[0]);
           exit(P3_EXIT_USAGE);
         }
       }
       /* encountered error during thermodynamical calc */
       if (thal_res.tm == THAL_ERROR_SCORE) {
         exit_on_thal_error(&thal_res);
       }
       if (thal_mode == THL_FAST) {
         printf("%f\n",thal_res.tm);
       } else {
         report_missing_dimer(&thal_args, &thal_res);
       }
       free(thal_res.sec_struct);
       thal_res.sec_struct=NULL;
       if (fflush(stdout) == EOF || ferror(stdout)) {
         perror("writing stdout failed");
         exit(P3_EXIT_OUTPUT_ERROR);
       }
     }
     /* A read error looks like the end of the input */
     if (ferror(stdin)) {
       fprintf(stderr, "Error: cannot read the input\n");
       exit(P3_EXIT_INPUT_ERROR);
     }
     free((void*)input_line);
   } else {
     /* execute thermodynamical alignment */
     if(thal_args.dimer==0 && seq1!=NULL){
       thal(seq1,seq1,&thal_args,thal_mode,&thal_res);
     } else if(thal_args.dimer==0 && seq1==NULL && seq2!=NULL) {
       thal(seq2,seq2,&thal_args,thal_mode,&thal_res);
     } else {
       thal(seq1,seq2,&thal_args,thal_mode,&thal_res);
     }
     /* encountered error during thermodynamical calc */
     if (thal_res.tm == THAL_ERROR_SCORE) {
       exit_on_thal_error(&thal_res);
     }
     if (thal_mode == THL_FAST) {
       printf("%f\n",thal_res.tm);
     } else {
       report_missing_dimer(&thal_args, &thal_res);
     }
     free(thal_res.sec_struct);
   }
   /* cleanup */
   destroy_thal_structures();
   thal_free_parameters(&thal_parameters);
   if (fflush(stdout) == EOF || ferror(stdout)) {
     perror("writing stdout failed");
     exit(P3_EXIT_OUTPUT_ERROR);
   }
   return EXIT_SUCCESS;
}
