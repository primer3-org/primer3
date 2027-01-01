/*
    Amplicon3 calculates melting temperatures for amplicons.
    Copyright (c) 2021-2027 Andreas Untergasser

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <https://www.gnu.org/licenses/>.

    ----------------------------------------------------------------

    Amplicon3 is based on MeltPolymer.c from the DECIPHER package
    created by Erik Wright. DECIPHER is GPL-3 licensed.
*/

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <ctype.h>
#include "amplicontm.h"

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

/* Reads the whole string number_text as an integer in
   [min_allowed, max_allowed] into *int_val. Returns 1 on success, 0 for an
   empty string, trailing characters or a value out of range. The range is
   checked on the long, so that a large value is not cut off by the conversion
   to int. */
static int
parse_int_range(const char *number_text, long min_allowed, long max_allowed, int *int_val)
{
  char *rest;
  long long_val;
  errno = 0;
  long_val = strtol(number_text, &rest, 10);
  if (rest == number_text || *rest != '\0' || errno == ERANGE || long_val < min_allowed || long_val > max_allowed) {
    return 0;
  }
  *int_val = (int) long_val;
  return 1;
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

/* Command line interface to amplicontm() and ampliconfindsalt(): prints the
   melting points of a PCR product, its melting curve or the probabilities of
   all positions on stdout. */
int
main(int argc, char **argv)
{
  amplicon_result amp_res;
  int no_melt_point = 0;

  const char *usage = "USAGE: %s OPTIONS amplicon\n"
    "\n"
    "where amplicon is a DNA sequence of at least 20 bases.\n"
    "Characters other than A, C, G and T (also N and IUPAC codes)\n"
    "are removed from the sequence before the calculation.\n"
    "With -mf 1 the melting curve is calculated from 60 to 100 C and\n"
    "melting points are searched in this range.\n"
    "\n"
    "and\n"
    "\n"
    "OPTIONS can include any of the following:\n"
    "\n"
    "-mv monovalent_conc     - concentration of monovalent cations in mM, by default 50mM\n"
    "\n"
    "-dv divalent_conc       - concentration of divalent cations in mM, by default 1.5mM\n"
    "\n"
    "-n  dNTP_conc           - concentration of deoxynucleotide triphosphate in mM, by default 0.6mM\n"
    "\n"
    "-dmso dmso_conc         - concentration of DMSO in percent, by default 0%%\n"
    "\n"
    "-dmso_fact dmso_fact    - DMSO correction factor (0 to 10), by default 0.6\n"
    "\n"
    "-formamid formamid_conc - concentration of formamide in mol/l, by default 0 mol/l\n"
    "\n"
    "-fs find_salt_conc  - provide a measured Tm (0 to 100) and obtain a suitable salt concentration (experimental);\n"
    "                      -mv, -dv and -n have no effect\n"
    "\n"

    "-tp [0|1]     - Specifies the table of thermodynamic parameters and\n"
    "                the method of melting temperature calculation:\n"
    "                 0  Breslauer et al., 1986 and Rychlik et al., 1990\n"
    "                    (not supported by amplicon3)\n"
    "                 1  Use nearest neighbor parameters from SantaLucia 1998\n"
    "                    *This is the default and recommended value*\n"
    "\n"
    "-sc [0..2]    - Specifies salt correction formula for the melting \n"
    "                 temperature calculation (only with -mf 1)\n"
    "                  0  Schildkraut and Lifson 1965, used by primer3 up to \n"
    "                     and including release 1.0.1.\n"
    "                  1  SantaLucia 1998\n"
    "                     *This is the default and recommended value*\n"
    "                  2  Owczarzy et al., 2008 (not supported by amplicon3)\n"
    "\n"
    "-mf [0..1]    - Specifies the formula for the melting temperature\n"
    "                 calculation\n"
    "                  0  Bolton and McCarthy 1962, the formula of\n"
    "                     PRIMER_PAIR_n_PRODUCT_TM in primer3_core\n"
    "                  1  Wright and Vetsigian 2016\n"
    "                     *This is the default and recommended value*\n"
    "\n"
    "-o [0..2]     - Specifies the output format on stdout\n"
    "                  0  A table of helicities.\n"
    "                  1  A short list of the calculated parameters \n"
    "                     *This is the default*\n"
    "                  2  A long list of the calculated parameters including \n"
    "                     the melting curve and the derivative curve \n"
    "\n"
    "-h, --help     - print this help and exit\n"
    "\n"
    "-v, --version  - print the version and exit\n"
    "\n";

   const char *copyright = 
"    Amplicon3 calculates melting temperatures for amplicons.\n"
"    Copyright (c) 2021-2027 Andreas Untergasser\n"
"\n"
"    This program is free software: you can redistribute it and/or modify\n"
"    it under the terms of the GNU General Public License as published by\n"
"    the Free Software Foundation, either version 3 of the License, or\n"
"    (at your option) any later version.\n"
"\n"
"    This program is distributed in the hope that it will be useful,\n"
"    but WITHOUT ANY WARRANTY; without even the implied warranty of\n"
"    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the\n"
"    GNU General Public License for more details.\n"
"\n"
"    You should have received a copy of the GNU General Public License\n"
"    along with this program.  If not, see <https://www.gnu.org/licenses/>.\n"
"\n"
"    ----------------------------------------------------------------\n"
"\n"
"    Amplicon3 is based on MeltPolymer.c from the DECIPHER package\n"
"    created by Erik Wright. DECIPHER is GPL-3 licensed.\n"
"\n";

   char *given_seq;
   double salt_conc = 50.0, divalent_conc = 1.5, dntp_conc = 0.6, wanted_tm = -10.0;
   double dmso_conc = 0.0, dmso_fact = 0.6, formamide_conc = 0.0;

   int tm_method=1, salt_corrections=1, tm_formula=1, output_format=1;
   int i, j, k;
   if (argc < 2 || argc > 24) {
     fprintf(stderr, usage, argv[0]);       
     fprintf(stderr, "%s", copyright);
     return P3_EXIT_USAGE;
   }

   for (i=1; i < argc; ++i) {
     if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
       printf(usage, argv[0]);
       printf("%s", copyright);
       exit_ok_after_output();
     } else if (strcmp(argv[i], "-v") == 0 || strcmp(argv[i], "--version") == 0) {
       fputs(P3_VERSION_LINE("amplicon3_core"), stdout);
       exit_ok_after_output();
     } else if (strcmp(argv[i], "-mv") == 0) { /* conc of monovalent cations */
       if (i+1 >= argc) {
         /* Missing value */
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       if (!parse_finite(argv[i+1], &salt_conc) || salt_conc < 0.0) {
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       i++;
     } else if (strcmp(argv[i], "-dv") == 0) { /* conc of divalent cations */
       if (i+1 >= argc) {
         /* Missing value */
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       if (!parse_finite(argv[i+1], &divalent_conc) || divalent_conc < 0.0) {
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       i++;
     } else if (strcmp(argv[i], "-n") == 0) { /* conc of dNTP */
       if (i+1 >= argc) {
         /* Missing value */
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       if (!parse_finite(argv[i+1], &dntp_conc) || dntp_conc < 0.0) {
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       i++;
     } else if (strcmp(argv[i], "-dmso_fact") == 0) { /* DMSO correction factor */
       if (i+1 >= argc) {
         /* Missing value */
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       /* Limits as in oligotm */
       if (!parse_finite(argv[i+1], &dmso_fact) || dmso_fact < 0.0 || dmso_fact > 10.0) {
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       i++;
     } else if (strcmp(argv[i], "-dmso") == 0) { /* concentration of DMSO */
       if (i+1 >= argc) {
         /* Missing value */
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       if (!parse_finite(argv[i+1], &dmso_conc) || dmso_conc < 0.0 || dmso_conc > 100.0) {
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       i++;
     } else if (strcmp(argv[i], "-formamid") == 0) { /* concentration of formamid */
       if (i+1 >= argc) {
         /* Missing value */
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       /* Pure formamide is about 25.1 mol/l */
       if (!parse_finite(argv[i+1], &formamide_conc) || formamide_conc < 0.0 || formamide_conc > 25.1) {
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       i++;
     } else if (strcmp(argv[i], "-tp") == 0) { /* parameters for melting temperature calculation */
       if (i+1 >= argc) {
         /* Missing value */
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       if (!parse_int_range(argv[i+1], 0, 1, &tm_method)) {
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       i++;
     } else if (strcmp(argv[i], "-sc") == 0) { /* method of salt correction */
       if (i+1 >= argc) {
         /* Missing value */
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       if (!parse_int_range(argv[i+1], 0, 2, &salt_corrections)) {
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       i++;
     } else if (strcmp(argv[i], "-mf") == 0) { /* formula for melting temperature calculation */
       if (i+1 >= argc) {
         /* Missing value */
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       if (!parse_int_range(argv[i+1], 0, 1, &tm_formula)) {
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       i++;
     } else if (strcmp(argv[i], "-fs") == 0) { /* find salt concentration */
       if (i+1 >= argc) {
         /* Missing value */
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       if (!parse_finite(argv[i+1], &wanted_tm) || wanted_tm < 0.0 || wanted_tm > 100.0) {
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       i++;
     } else if (strcmp(argv[i], "-o") == 0) { /* output helicities table or list */
       if (i+1 >= argc) {
         /* Missing value */
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       if (!parse_int_range(argv[i+1], 0, 2, &output_format)) {
         fprintf(stderr, usage, argv[0]);
         exit(P3_EXIT_USAGE);
       }
       i++;
     } else if (!strncmp("-", argv[i], 1)) {
       /* Unknown option. */
       fprintf(stderr, usage, argv[0]);
       exit(P3_EXIT_USAGE);
     } else
       break;                /* all args processed. go on to sequences. */
   }
   
  if(!argv[i]) { /* if no oligonucleotide sequence is specified */
    fprintf(stderr, usage, argv[0]);
    exit(P3_EXIT_USAGE);
  }
  /* Options after the sequence or a second sequence would be ignored */
  if (i + 1 < argc) {
    fprintf(stderr, usage, argv[0]);
    exit(P3_EXIT_USAGE);
  }
  /* amplicontm() converts the sequence to uppercase */
  given_seq = argv[i];

  if (wanted_tm < 0.0) {
    amp_res = amplicontm(given_seq,
                     salt_conc,
                     divalent_conc,
                     dntp_conc,
                     dmso_conc,
                     dmso_fact,
                     formamide_conc,
                     (amp_tm_parameters_type) tm_method,
                     (amp_salt_correction_type) salt_corrections,
                     (amp_tm_formula_type) tm_formula,
                     output_format);
  } else {
    amp_res = ampliconfindsalt(given_seq,
                           wanted_tm,
                           dmso_conc,
                           dmso_fact,
                           formamide_conc,
                           (amp_tm_parameters_type) tm_method,
                           (amp_salt_correction_type) salt_corrections,
                           (amp_tm_formula_type) tm_formula,
                           output_format);
  }

  /* With -o 2 the curves are printed even without a melting point,
     they show why there is none; the program still fails at the end */
  if (amp_res.amp_error == 3 && output_format == 2 &&
      amp_res.temps != NULL && amp_res.melt != NULL && amp_res.deriv != NULL) {
      no_melt_point = 1;
      amp_res.amp_error = 0;
  }

  /* Free the result on every error path before returning; the output
     below uses it only without an error */
  int amp_error = amp_res.amp_error;
  if (amp_error == 0 && (output_format != 1) && (tm_formula == 0)) {
      amp_error = -1;  /* -mf 0 requires -o 1 */
  }
  if (amp_error != 0) {
      free_amplicon_result(&amp_res);
  }

  if (amp_error == 1) {
      fprintf(stderr, "%s ERROR: out of memory\n", argv[0]);
      return P3_EXIT_OUT_OF_MEMORY;
  } else if (amp_error == 2) {
      fprintf(stderr, "%s ERROR: input is corrupted. Sodium equivalent concentration must be at least 0.01M.\n", argv[0]);
      return P3_EXIT_USAGE;
  } else if (amp_error == 3) {
      fprintf(stderr, "%s ERROR: no melting temperature found between 60 and 100 C.\n", argv[0]);
      return P3_EXIT_INPUT_ERROR;
  } else if (amp_error == 4) {
      fprintf(stderr, "%s ERROR: -sc 2 salt_corrections==owczarzy is not supported.\n", argv[0]);
      return P3_EXIT_USAGE;
  } else if (amp_error == 5) {
      fprintf(stderr, "%s ERROR: -tp 0 breslauer parameters for melting temperature calculation are not supported.\n", argv[0]);
      return P3_EXIT_USAGE;
  } else if (amp_error == 6) {
      fprintf(stderr, "%s ERROR: the sequence contains no A, C, G or T.\n", argv[0]);
      return P3_EXIT_INPUT_ERROR;
  } else if (amp_error == 7) {
      fprintf(stderr, "%s ERROR: the sequence has fewer than %d A, C, G or T.\n", argv[0], AMP_MIN_LENGTH);
      return P3_EXIT_INPUT_ERROR;
  } else if (amp_error == 8) {
      fprintf(stderr, "%s ERROR: unknown parameters for melting temperature calculation or salt correction.\n", argv[0]);
      return P3_EXIT_USAGE;
  } else if (amp_error == 9) {
      fprintf(stderr, "%s ERROR: concentrations of salt, divalent cations and dNTPs must not be negative.\n", argv[0]);
      return P3_EXIT_USAGE;
  } else if (amp_error == 11) {
      fprintf(stderr, "%s ERROR: the melting temperature is below %.1f C even at the highest sodium concentration of about 1 M.\n", argv[0], wanted_tm);
      return P3_EXIT_INPUT_ERROR;
  } else if (amp_error == 10) {
      fprintf(stderr, "%s ERROR: the melting temperature is above %.1f C even at the lowest sodium concentration of 10 mM.\n", argv[0], wanted_tm);
      return P3_EXIT_INPUT_ERROR;
  } else if ((output_format != 1) && (tm_formula == 0)) {
      fprintf(stderr, "%s ERROR: -mf 0 requires -o 1.\n", argv[0]);
      return P3_EXIT_USAGE;
  } else {
      if (output_format == 0) {
           printf("\t");
           for (j = 0; j < amp_res.seq_len; j++) {
               if (j == amp_res.seq_len - 1) {
                   printf("%d\n", j + 1);
               } else {
                   printf("%d\t", j + 1);
               }
           }
           printf("\t");
           for (j = 0; j < amp_res.seq_len; j++) {
               if (j == amp_res.seq_len - 1) {
                   printf("%c\n", amp_res.seq[j]);
               } else {
                   printf("%c\t", amp_res.seq[j]);
               }
           }
           for (j = 0; j < amp_res.num_temps; j++) {
               printf("%.1f\t", amp_res.temps[j]);
               for (k = 0; k < amp_res.seq_len; k++) {
                   if (k == amp_res.seq_len - 1) {
                       printf("%.6f\n", *(amp_res.pos_prob + j + k * amp_res.num_temps));
                   } else {
                       printf("%.6f\t", *(amp_res.pos_prob + j + k * amp_res.num_temps));
                   }
               }
           }
      } else {
           printf("AMPLICON_MONOVALENT=%.1f\n", amp_res.salt_conc);
           printf("AMPLICON_DIVALENT=%.1f\n", amp_res.divalent_conc);
           printf("AMPLICON_DNTPS=%.1f\n", amp_res.dntp_conc);
           printf("AMPLICON_DMSO=%.1f\n", amp_res.dmso_conc);
           printf("AMPLICON_DMSO_CORRECTION=%.1f\n", amp_res.dmso_fact);
           printf("AMPLICON_FORMAMID=%.1f\n", amp_res.formamide_conc);
           printf("AMPLICON_PRODUCT_SIZE=%d\n", amp_res.seq_len);
           if (output_format == 2) {
               printf("AMPLICON_SEQUENCE=%s\n", amp_res.seq);
           }
           printf("AMPLICON_GC_PERCENT=%.1f\n", amp_res.gc_content);
           if (amp_res.num_melt_points > 0) {
               printf("AMPLICON_MELTPOINTS=");
               for (j = 0; j < amp_res.num_melt_points; j++) {
                   if (j == amp_res.num_melt_points - 1) {
                       printf("%.1f\n", amp_res.melt_points[j]);
                   } else {
                       printf("%.1f,", amp_res.melt_points[j]);
                   }
               }
           }
           if (output_format == 2) {
               printf("AMPLICON_TEMPERATURES=");
               for (j = 0; j < amp_res.num_temps; j++) {
                   if (j == amp_res.num_temps - 1) {
                       printf("%.1f\n", amp_res.temps[j]);
                   } else {
                       printf("%.1f,", amp_res.temps[j]);
                   }
               }
               printf("AMPLICON_MELT_CURVE=");
               for (j = 0; j < amp_res.num_temps; j++) {
                   if (j == amp_res.num_temps - 1) {
                       printf("%.6e\n", amp_res.melt[j]);
                   } else {
                       printf("%.6e,", amp_res.melt[j]);
                   }
               }
               printf("AMPLICON_DERIVATIVE_CURVE=");
               for (j = 0; j < amp_res.num_temps; j++) {
                   if (j == amp_res.num_temps - 1) {
                       printf("%.6e\n", amp_res.deriv[j]);
                   } else {
                       printf("%.6e,", amp_res.deriv[j]);
                   }
               }
           }
      }
  }

  free_amplicon_result(&amp_res);
  if (no_melt_point == 1) {
      fprintf(stderr, "%s ERROR: no melting temperature found between 60 and 100 C.\n", argv[0]);
      return P3_EXIT_INPUT_ERROR;
  }
  if (fflush(stdout) == EOF || ferror(stdout)) {
      perror("writing stdout failed");
      exit(P3_EXIT_OUTPUT_ERROR);
  }
  return 0;
}
