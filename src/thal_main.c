/*
 Copyright (c) 1996,1997,1998,1999,2000,2001,2004,2006,2007,2008,2009
 Whitehead Institute for Biomedical Research, Steve Rozen
 (http://purl.com/STEVEROZEN/), and Helen Skaletsky
 All rights reserved.
 
       This file is part of primer3 software suite.
   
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
       along with this software (file gpl-2.0.txt in the source
       distribution); if not, write to the Free Software
       Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA
 
 THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
 "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
 LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
 A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
 OWNERS OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
 SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
 LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
 DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON A THEORY 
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

/* Reads the whole string s as a finite number into *out. Returns 1 on
   success, 0 for an empty string, trailing characters, nan or inf. */
static int
parse_finite(const char *s, double *out)
{
  char *end;
  *out = strtod(s, &end);
  if (end == s || *end != '\0' || !isfinite(*out)) {
    return 0;
  }
  return 1;
}

char *endptr; /* reading input */
int i; /* index */
const unsigned char *oligo1, *oligo2; /* inserted oligo sequences */
char *path = NULL; /* path to the parameter files */
int interactive = 0;

/* Return 0 for a non-empty sequence of A, C, G, T and N (any case),
   otherwise print the problem and return 1. */
static int
check_sequence(const unsigned char *seq)
{
   const unsigned char *p;
   if (seq == NULL) return 0;
   if (*seq == '\0') {
      fprintf(stderr, "Error: empty sequence\n");
      return 1;
   }
   for (p = seq; *p != '\0'; p++) {
      if (!strchr("ACGTNacgtn", *p)) {
         fprintf(stderr, "Error: illegal character in sequence: '%c'\n", *p);
         return 1;
      }
   }
   return 0;
}

/* Beginning of main */
/* Print the error of a failed thal() call and exit. thal() sets errno
   to ENOMEM if it ran out of memory. */
static void
exit_on_thal_error(const thal_results *o)
{
   int thal_errno = errno; /* fprintf may change errno */
   fprintf(stderr, "Error: %s\n", o->msg);
   if (thal_errno == ENOMEM) {
      exit(P3_EXIT_OUT_OF_MEMORY);
   }
   exit(P3_EXIT_INPUT_ERROR);
}

/* thal() prints a message if there is no hairpin, but not for a dimer */
static void
report_missing_dimer(const thal_args *a, const thal_results *o)
{
   if (a->dimer != 0 && o->align_end_1 == -1) {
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
   thal_args a;
   thal_results o;
   o.sec_struct=NULL;
   set_thal_default_args(&a);
   thal_mode mode = THL_GENERAL; /* by default thal() prints the values and
                                    the structure; with -r only the melting
                                    temperature is printed */
   int thal_only = 0;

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
         if (!parse_finite(argv[i+1], &a.mv) || a.mv < 0.0) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         i++;
      } else if (!strcmp("-dv", argv[i])) { /* conc of divalent cations */
         if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         if (!parse_finite(argv[i+1], &a.dv) || a.dv < 0.0) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         i++;
      } else if (!strcmp("-path", argv[i])) {
        if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         path = (char*)argv[i+1];
         i++;
      } else if (!strcmp("-s1", argv[i])) { /* first sequence in 5'->3' direction */
         if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         oligo1 = (const unsigned char*)argv[i+1];
         i++;         
      } else if (!strcmp("-s2", argv[i])) { /* second sequence in 5'->3' direction */
         if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         oligo2 = (const unsigned char*)argv[i+1];
         i++;
      } else if (!strcmp("-a", argv[i])) {          /* annealing type END1, END2, ANY, considered only when duplexes;
                                                  by default ANY  */
         if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         if(strcmp(argv[i+1],"END1")==0) {
            a.type = thal_end1;
            a.dimer = 1;
         } else if(strcmp(argv[i+1],"END2")==0) {
            a.type = thal_end2;
            a.dimer = 1;
         } else if(strcmp(argv[i+1],"HAIRPIN")==0) {
            a.type = thal_hairpin;
            a.dimer = 0;
         } else if (strcmp(argv[i+1], "ANY")==0) {
            a.type = thal_any; /* ANY */
            a.dimer = 1;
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
         if (!parse_finite(argv[i+1], &a.dna_conc) || a.dna_conc <= 0.0) {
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
         if (!parse_finite(argv[i+1], &a.dmso_conc)
             || a.dmso_conc < 0.0 || a.dmso_conc > 100.0) {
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
         if (!parse_finite(argv[i+1], &a.dmso_fact)
             || a.dmso_fact < 0.0 || a.dmso_fact > 10.0) {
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
         if (!parse_finite(argv[i+1], &a.formamide_conc)
             || a.formamide_conc < 0.0 || a.formamide_conc > 25.1) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         i++;
      } else if (!strcmp("-r", argv[i])) { /* only temp is calculated */
         thal_only = 1;
      } else if (!strcmp("-t", argv[i])) { /* temperature for the reported dG */
         if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         double temp_c;
         /* The temperature must be above absolute zero */
         if (!parse_finite(argv[i+1], &temp_c) || temp_c <= -ABSOLUTE_ZERO) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         a.temp = temp_c + ABSOLUTE_ZERO;
         i++;
      } else if (!strcmp("-n", argv[i])) { /* concentration of dNTPs */
         if(argv[i+1]==NULL) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         if (!parse_finite(argv[i+1], &a.dntp) || a.dntp < 0.0) {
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
         double max_loop;
         /* Check the value before the conversion to int, which is
            undefined for values that do not fit into an int */
         if (!parse_finite(argv[i+1], &max_loop)) {
            fprintf(stderr, usage, argv[0]);
            exit(P3_EXIT_USAGE);
         }
         if (max_loop > MAX_LOOP) {
            a.maxLoop = MAX_LOOP;
            fputs("Warning: the maximum size of secondary structures loop is set to default (30)\n", stderr);
         } else if (max_loop < MIN_LOOP) {
            a.maxLoop = MIN_LOOP;
            fputs("Warning: the maximum size of secondary structures loop was set to minimum size of allowed loop length (0)\n", stderr);
         } else {
            a.maxLoop = (int) max_loop;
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
     if(oligo1!=NULL || oligo2!=NULL) {
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
     }
   } else {
      if(a.dimer!=0 && (oligo2==NULL || oligo1==NULL)) { /* if user wants to calculate structure 
                                             of dimer then two sequences must be defined*/
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      if(a.dimer==0 && (oligo2==NULL && oligo1==NULL)) { /* if user wants to calculate structure
                                             of monomer then only one sequence must be defined */
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
   }
   if (a.temp <= 0.0) {
      fprintf(stderr, "Error: the temperature must be above -273.15 C\n");
      exit(P3_EXIT_USAGE);
   }
   /* Without monovalent cations and without divalent cations that are
      not bound by dNTPs the salt correction takes the log of 0; thal()
      checks the same, but this is an error in the options */
   if (a.mv <= 0.0 && a.dv <= a.dntp) {
      fprintf(stderr, "Error: Salt concentration too low for the salt correction\n");
      exit(P3_EXIT_USAGE);
   }
   if (check_sequence(oligo1) || check_sequence(oligo2)) {
      exit(P3_EXIT_INPUT_ERROR);
   }
   /* read default thermodynamic parameters */
   thal_parameters thermodynamic_parameters;
   thal_set_null_parameters(&thermodynamic_parameters);

   /* Stop with the reason if the parameter files cannot be loaded. */
   if (path != NULL) {
      errno = 0;
      if (thal_load_parameters(path, &thermodynamic_parameters, &o) == -1
          || get_thermodynamic_values(&thermodynamic_parameters, &o) != 0) {
         int load_errno = errno; /* fprintf may change errno */
         fprintf(stderr, "Error: %s\n", o.msg);
         thal_free_parameters(&thermodynamic_parameters);
         if (load_errno == ENOMEM) {
            exit(P3_EXIT_OUT_OF_MEMORY);
         }
         exit(P3_EXIT_INPUT_ERROR);
      }
   }

   /* Set the correct mode */
   if (thal_only) {
      mode = THL_FAST;
   } else {
      mode = THL_GENERAL;
   }

   if(interactive) {
     size_t buffer_size = 16384;
     char *oligo_str = (char*)malloc(sizeof(char)*buffer_size);
     if (oligo_str == NULL) {
       fprintf(stderr, "Error: out of memory\n");
       exit(P3_EXIT_OUT_OF_MEMORY);
     }

     while(NULL != fgets(oligo_str, buffer_size, stdin)) {
       /* Skip the UTF-8 byte order mark that some Windows editors write */
       if (!strncmp(oligo_str, "\xEF\xBB\xBF", 3)) {
         memmove(oligo_str, oligo_str + 3, strlen(oligo_str + 3) + 1);
       }
       /* remove "\n" or "\r\n"; the last line may have neither. Text
          behind a "\r" are further lines that fgets() did not split. */
       size_t line_end = strcspn(oligo_str, "\r\n");
       size_t rest = line_end + strspn(oligo_str + line_end, "\r\n");
       if (oligo_str[rest] != '\0') {
         fprintf(stderr, "Error: line ends with a carriage return only; "
                 "use LF or CRLF line ends\n");
         exit(P3_EXIT_INPUT_ERROR);
       }
       oligo_str[line_end] = '\0';
       oligo1 = (const unsigned char*)oligo_str;
       if(a.dimer==0) {
         if (check_sequence(oligo1)) {
           exit(P3_EXIT_INPUT_ERROR);
         }
         thal(oligo1,oligo1,&a,mode,&o);
       } else {
         char *sep = strchr(oligo_str, ',');
         if (sep != NULL) {
           oligo2 = (const unsigned char*)sep;
           oligo2++;
           *sep = '\0';
           if (check_sequence(oligo1) || check_sequence(oligo2)) {
             exit(P3_EXIT_INPUT_ERROR);
           }
           thal(oligo1,oligo2,&a,mode,&o);
         } else {
           /* A dimer needs two sequences, as on the command line */
           fprintf(stderr, usage, argv[0]);
           exit(P3_EXIT_USAGE);
         }
       }
       /* encountered error during thermodynamical calc */
       if (o.temp == THAL_ERROR_SCORE) {
         exit_on_thal_error(&o);
       }
       if (mode == THL_FAST) {
         printf("%f\n",o.temp);
       } else {
         report_missing_dimer(&a, &o);
       }
       free(o.sec_struct);
       o.sec_struct=NULL;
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
     free((void*)oligo_str);
   } else {
     /* execute thermodynamical alignment */
     if(a.dimer==0 && oligo1!=NULL){
       thal(oligo1,oligo1,&a,mode,&o);
     } else if(a.dimer==0 && oligo1==NULL && oligo2!=NULL) {
       thal(oligo2,oligo2,&a,mode,&o);
     } else {
       thal(oligo1,oligo2,&a,mode,&o);
     }
     /* encountered error during thermodynamical calc */
     if (o.temp == THAL_ERROR_SCORE) {
       exit_on_thal_error(&o);
     }
     if (mode == THL_FAST) {
       printf("%f\n",o.temp);
     } else {
       report_missing_dimer(&a, &o);
     }
     free(o.sec_struct);
   }
   /* cleanup */
   destroy_thal_structures();
   thal_free_parameters(&thermodynamic_parameters);
   if (fflush(stdout) == EOF || ferror(stdout)) {
     perror("writing stdout failed");
     exit(P3_EXIT_OUTPUT_ERROR);
   }
   return EXIT_SUCCESS;
}
