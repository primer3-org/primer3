/*
Copyright (c) 1996-2027
Whitehead Institute for Biomedical Research, Steve Rozen
(http://purl.com/STEVEROZEN/), Andreas Untergasser and Helen Skaletsky
All rights reserved.

    This file is part of primer3 and the primer3 software suite.

    Primer3 and the primer3 software suite are free software;
    you can redistribute them and/or modify them under the terms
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

#ifndef P3_SEQ_LIB_H
#define P3_SEQ_LIB_H

/* WARNING -- #include libprimer3.h, not this file */

/* The seq_lib struct represents a library of sequences. */
/* Clients do not need to know the details of this structure. */
typedef struct seq_lib {
  char **names;             /* An array of sequence names. */
  char **seqs;              /* An array of sequences. */
  char **seqs_revcomp;      /* An array of reversed-complemented sequences.
                               x->seqs_revcomp[i] is the reverse complement
                               of x->seqs[i], which lets us keep track of pairwise
                               mispriming.  See add_revcomp_to_seq_lib(). */
  double *weights;          /* An array of weights. */
  char *library_path;       /* The path of the file, or "given as sequences" after
                               p3_init_library(). The report prints it. */
  pr_append_str error_text; /* Global error message if any.  */
  pr_append_str warnings;   /* Warning message. */

  /* The number of names, sequences, and weights. */
  int num_seqs;

  /* The size of storage allocated for names, sequences, and weights */
  int storage_size;
} seq_lib;

/* ======================================================= */
/* Functions for creating and destroying a seq_lib object. */
/* ======================================================= */

/*
 * Reads any file in fasta format and returns a newly allocated
 * seq_lib.  Sets its error_text to a non-empty string on any error
 * other than ENOMEM.  Returns NULL on ENOMEM.
 */
seq_lib *read_and_create_seq_lib(const char *library_path, const char *library_name);

void destroy_seq_lib(seq_lib *seq_lib);

/*
 * A library without a file. The next three functions are for
 * p3_init_library() and p3_add_library_sequence() in read_boulder.h,
 * which programs should call instead.
 *
 * Create an empty library. Returns NULL if memory runs out.
 */
seq_lib *create_empty_seq_lib(void);

/*
 * Add a sequence. library_seq_name can end with a weight ("ALU*2.5");
 * library_name names the library in a warning. Returns P3_EXIT_OK,
 * P3_EXIT_OUT_OF_MEMORY or, for a wrong entry, P3_EXIT_INPUT_ERROR; then the
 * message is in seq_lib->error_text, and the entry is not added.
 */
int seq_lib_add_seq(seq_lib *seq_lib, const char *library_seq_name, const char *library_seq,
                    const char *library_name);

/*
 * Add the reverse complements after the last sequence; choose_primers()
 * needs them. Returns P3_EXIT_OK or P3_EXIT_OUT_OF_MEMORY.
 */
int seq_lib_add_revcomp(seq_lib *seq_lib);

/* number of sequences in a seq_lib* */
int seq_lib_num_seqs(const seq_lib *seq_lib);

char *seq_lib_warning_data(const seq_lib *seq_lib);

#endif
