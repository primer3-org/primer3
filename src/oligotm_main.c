/*
Copyright (c) 1996-2027
Whitehead Institute for Biomedical Research, Steve Rozen
(http://purl.com/STEVEROZEN/), Andreas Untergasser and Helen Skaletsky.
All rights reserved.

    This file is part of the primer3 suite and libraries.

    The primer3 suite and libraries are free software;
    you can redistribute them and/or modify them under the terms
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

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <ctype.h>
#include "oligotm.h"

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
  if (rest == number_text || *rest != '\0' || errno == ERANGE || long_val < min_allowed
      || long_val > max_allowed) {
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

/* Command line interface to oligotm(): prints the melting temperature of an
   oligo on stdout. */
int
main(int argc, char **argv)
{
  double tm;

  const char *usage
      = "USAGE: %s OPTIONS oligo\n"
        "\n"
        "where oligo is a DNA sequence of between 2 and 36 bases\n"
        "\n"
        "and\n"
        "\n"
        "OPTIONS can include any of the following:\n"
        "\n"
        "-mv monovalent_conc - concentration of monovalent cations in mM, by default 50mM\n"
        "\n"
        "-dv divalent_conc   - concentration of divalent cations in mM, by default 1.5mM\n"
        "\n"
        "-n  dNTP_conc       - concentration of deoxynucleotide triphosphate in mM, by default 0.6mM\n"
        "\n"
        "-d  dna_conc        - concentration of DNA strands in nM, by default 50nM\n"
        "\n"
        "-dm dmso_conc       - concentration of DMSO in %%, by default 0\n"
        "\n"
        "-df dmso_factor     - correction factor for DMSO (0 to 10), by default 0.6\n"
        "\n"
        "-fo formamide_conc  - concentration of formamide in mol/l, by default 0 mol/l\n"
        "\n"

        "-tp [0..2]     - Specifies the table of thermodynamic parameters and\n"
        "                the method of melting temperature calculation:\n"
        "                 0  Breslauer et al., 1986 and Rychlik et al., 1990\n"
        "                    (used by primer3 up to and including release 1.0.1).\n"
        "                 1  Use nearest neighbor parameters from SantaLucia 1998\n"
        "                    *This is the default and recommended value*\n"
        "                 2  Use nearest neighbor parameters from SantaLucia 2004\n"
        "\n"
        "-sc [0..2]    - Specifies salt correction formula for the melting \n"
        "                 temperature calculation\n"
        "                  0  Schildkraut and Lifson 1965, used by primer3 up to \n"
        "                     and including release 1.0.1.\n"
        "                  1  SantaLucia 1998\n"
        "                     *This is the default and recommended value*\n"
        "                  2  Owczarzy et al., 2008 (Owczarzy et al., 2004 without\n"
        "                     relevant magnesium)\n\n"
        "-h, --help     - print this help and exit\n"
        "\n"
        "-v, --version  - print the version and exit\n"
        "\n\n"
        "Prints oligo's melting temperature on stdout.\n";

  const char *copyright
      = "Copyright (c) 1996-2027\n"
        "Whitehead Institute for Biomedical Research, Steve Rozen\n"
        "(http://purl.com/STEVEROZEN/), Andreas Untergasser and Helen Skaletsky\n"
        "All rights reserved.\n"
        "\n"
        "    This file is part of the oligotm library.\n"
        "\n"
        "    The oligotm library is free software; you can redistribute it and/or modify\n"
        "    it under the terms of the GNU General Public License as published by\n"
        "    the Free Software Foundation; either version 2 of the License, or\n"
        "    (at your option) any later version.\n"
        "\n"
        "    The oligotm library is distributed in the hope that it will be useful,\n"
        "    but WITHOUT ANY WARRANTY; without even the implied warranty of\n"
        "    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the\n"
        "    GNU General Public License for more details.\n"
        "\n"
        "    You should have received a copy of the GNU General Public License\n"
        "    along with the oligotm library (file LICENSE in the source\n"
        "    distribution).  If not, see http://www.gnu.org/licenses/old-licenses/gpl-2.0.txt;\n"
        "    or write to the Free Software Foundation, Inc.,\n"
        "    51 Franklin St, Fifth Floor, Boston, MA  02110-1301  USA\n";

  char *oligo_seq;
  tm_ret tm_res; /* structure with Tm and bound (primer fraction) */
  double salt_conc = 50, dna_conc = 50;
  double divalent_conc = 1.5, dntp_conc = 0.6;
  double dmso_conc = 0.0, dmso_fact = 0.6, formamide_conc = 0.0;
  int tm_method = 1, salt_corrections = 1;
  int i, j, seq_len;
  if (argc < 2 || argc > 20) {
    fprintf(stderr, usage, argv[0]);
    fprintf(stderr, "%s", copyright);
    return P3_EXIT_USAGE;
  }

  for (i = 1; i < argc; ++i) {
    if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
      printf(usage, argv[0]);
      printf("%s", copyright);
      exit_ok_after_output();
    } else if (strcmp(argv[i], "-v") == 0 || strcmp(argv[i], "--version") == 0) {
      fputs(P3_VERSION_LINE("oligotm"), stdout);
      exit_ok_after_output();
    } else if (strcmp(argv[i], "-mv") == 0) { /* conc of monovalent cations */
      if (i + 1 >= argc) {
        /* Missing value */
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      if (!parse_finite(argv[i + 1], &salt_conc) || salt_conc < 0.0) {
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      i++;
    } else if (strcmp(argv[i], "-dv") == 0) { /* conc of divalent cations; added by T.Koressaar */
      if (i + 1 >= argc) {
        /* Missing value */
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      if (!parse_finite(argv[i + 1], &divalent_conc) || divalent_conc < 0.0) {
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      i++;
    } else if (strcmp(argv[i], "-n") == 0) { /* conc of dNTP; added by T.Koressaar */
      if (i + 1 >= argc) {
        /* Missing value */
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      if (!parse_finite(argv[i + 1], &dntp_conc) || dntp_conc < 0.0) {
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      i++;
    } else if (strcmp(argv[i], "-d") == 0) {
      if (i + 1 >= argc) {
        /* Missing value */
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      if (!parse_finite(argv[i + 1], &dna_conc) || dna_conc <= 0.0) {
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      i++;
    } else if (strcmp(argv[i], "-dm") == 0) {
      if (i + 1 >= argc) {
        /* Missing value */
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      if (!parse_finite(argv[i + 1], &dmso_conc) || dmso_conc < 0.0 || dmso_conc > 100.0) {
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      i++;
    } else if (strcmp(argv[i], "-df") == 0) {
      if (i + 1 >= argc) {
        /* Missing value */
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      /* Published factors are 0.5 to 0.75; a limit keeps the Tm finite */
      if (!parse_finite(argv[i + 1], &dmso_fact) || dmso_fact < 0.0 || dmso_fact > 10.0) {
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      i++;
    } else if (strcmp(argv[i], "-fo") == 0) {
      if (i + 1 >= argc) {
        /* Missing value */
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      /* Pure formamide is about 25.1 mol/l */
      if (!parse_finite(argv[i + 1], &formamide_conc) || formamide_conc < 0.0
          || formamide_conc > 25.1) {
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      i++;
    } else if (strcmp(argv[i], "-tp") == 0) { /* added by T.Koressaar */
      if (i + 1 >= argc) {
        /* Missing value */
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      if (!parse_int_range(argv[i + 1], 0, 2, &tm_method)) {
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      i++;
    } else if (strcmp(argv[i], "-sc") == 0) { /* added by T.Koressaar */
      if (i + 1 >= argc) {
        /* Missing value */
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      if (!parse_int_range(argv[i + 1], 0, 2, &salt_corrections)) {
        fprintf(stderr, usage, argv[0]);
        exit(P3_EXIT_USAGE);
      }
      i++;
    } else if (!strncmp("-", argv[i], 1)) {
      /* Unknown option. */
      fprintf(stderr, usage, argv[0]);
      exit(P3_EXIT_USAGE);
    } else {
      break; /* all args processed. go on to sequences. */
    }
  }

  /* Without monovalent cations and without divalent cations that are
     not bound by dNTPs the salt correction takes the log of 0 */
  if (salt_conc / 1000.0 <= 0.0 && divalent_conc <= dntp_conc) { /* the log needs mol/l */
    fprintf(stderr, "%s ERROR: salt concentration too low for the salt correction\n", argv[0]);
    exit(P3_EXIT_USAGE);
  }
  if (!argv[i]) { /* if no oligonucleotide sequence is specified */
    fprintf(stderr, usage, argv[0]);
    exit(P3_EXIT_USAGE);
  }
  /* Options after the sequence or a second sequence would be ignored */
  if (i + 1 < argc) {
    fprintf(stderr, usage, argv[0]);
    exit(P3_EXIT_USAGE);
  }
  /* input sequence to uppercase */
  oligo_seq = argv[i];
  seq_len = strlen(oligo_seq);
  for (j = 0; j < seq_len; j++) {
    oligo_seq[j] = (char) toupper((unsigned char) oligo_seq[j]);
  }

  tm_res = oligotm(oligo_seq, dna_conc, salt_conc, divalent_conc, dntp_conc, dmso_conc, dmso_fact,
                   formamide_conc, (tm_method_type) tm_method,
                   (salt_correction_type) salt_corrections, -10.0);
  tm = tm_res.tm;

  if (OLIGOTM_ERROR == tm) {
    fprintf(stderr,
            "%s ERROR: length of sequence %s is not between 2 and 36 or\n"
            "             the sequence contains an illegal character\n",
            argv[0], argv[i]);
    return P3_EXIT_INPUT_ERROR;
  }
  fprintf(stdout, "%f\n", tm);
  if (fflush(stdout) == EOF || ferror(stdout)) {
    perror("writing stdout failed");
    exit(P3_EXIT_OUTPUT_ERROR);
  }
  return 0;
}
