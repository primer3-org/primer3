/*
Copyright (c) 1996,1997,1998,1999,2000,2001,2004,2006,2007,2008,2009,2010
Whitehead Institute for Biomedical Research, Steve Rozen
(http://purl.com/STEVEROZEN/), Andreas Untergasser and Helen Skaletsky
All rights reserved.

    This file is part of primer3.

    Primer3 and the libprimer3 library are free software;
    you can redistribute them and/or modify them under the terms
    of the GNU General Public License as published by the Free
    Software Foundation; either version 2 of the License, or (at
    your option) any later version.

    This software is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this file (file gpl-2.0.txt in the source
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

#ifndef BOULDER_INPUT_H
#define BOULDER_INPUT_H 1
#include "libprimer3.h"
#include "p3_exit_codes.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef enum p3_file_type {
        all_parameters    = 0,
        sequence          = 1,
        settings          = 2,
} p3_file_type;

typedef struct read_boulder_record_results {
  int explain_flag;
  int file_flag;
} read_boulder_record_results;

extern char *kmer_lists_path; /* path to kmer lists files */

/* 
 * Read data from file_input until a "=" line occurs.  Assign
 * parameter values for primer picking to pa and sarg. Perform initial
 * data checking. Return 0 if no records or no _more_ records were
 * found, and 1 otherwise.  If nonfatal_err or fatal_err is not empty
 * (see pr_is_empty()) then the data is erroneous and should
 * not be processed. Echo the input lines to stdout.
 * Return P3_EXIT_OUT_OF_MEMORY (2) if memory runs out. The values are
 * incomplete then: destroy pa and sarg, and do not read on.
 */
int read_boulder_record(FILE *file_input,
                        const int *strict_tags,
                        int echo_output,
                        const p3_file_type read_file_type,
                        p3_global_settings *pa, 
                        seq_args *sarg,
                        pr_append_str *fatal_err,
                        pr_append_str *nonfatal_err,
                        pr_append_str *warnings,
                        read_boulder_record_results *);

/* Read the header lines and the first record of file_name. Return 1
   if a record was read, otherwise 0. Errors are reported in fatal_err
   and nonfatal_err. Return P3_EXIT_OUT_OF_MEMORY if memory runs out, as
   read_boulder_record() does. */
/* pr_append_str is an append-only string ADT. */
int read_p3_file(const char *file_name,
                 const p3_file_type file_type,
                 int echo_output,
                 int strict_tags,
                 p3_global_settings *pa, 
                 seq_args *sarg,
                 pr_append_str *fatal_err,
                 pr_append_str *nonfatal_err,
                 pr_append_str *warnings,
                 read_boulder_record_results *read_boulder_record_res);

/* ============================================================ */
/* Input without a file: one tag with its value at a time       */
/* ============================================================ */

/*
 * For a program that has the input in memory, for example as pairs of
 * key and value in a dictionary:
 *
 *   rec = p3_begin_record(pa, sa, NULL, NULL);
 *   p3_set_tag(rec, "PRIMER_OPT_SIZE", "20");      (for each tag)
 *   retval = p3_run_record(rec);
 *   p3_destroy_record(rec);
 *   status = p3_output_tags(pa, sa, retval, ...);  (see print_boulder.h)
 *   destroy_p3retval(retval);
 *
 * Tags and values are the same as in a Boulder-IO record (see the
 * manual); the order of the tags does not matter. PRIMER_... tags are
 * stored in pa and apply to later records, too. SEQUENCE_... tags are
 * stored in sa, which must be new for each record (create_seq_arg()).
 * The strings are not changed and can be freed after the call. They are
 * bytes: names, comments and file names can be UTF-8 and come back
 * unchanged; tags, numbers and sequences must be ASCII.
 *
 * The errors of all tags are in the result of p3_run_record(). A program
 * that wants to look at them earlier gives two texts to p3_begin_record(),
 * fatal_err and nonfatal_err, which must be empty at the start of a record
 * (pr_set_empty()).
 *
 * p3_set_tag() and p3_end_record() return one of these values:
 *   P3_EXIT_OK (0)
 *   P3_UNKNOWN_TAG (1)         only p3_set_tag(); nothing was stored
 *   P3_EXIT_OUT_OF_MEMORY (2)  so do all further calls for this record;
 *                              destroy pa and sa
 *   P3_EXIT_INPUT_ERROR (4)    a wrong value; the message was appended
 *                              to fatal_err for PRIMER_... tags (do not
 *                              use pa any more) and to nonfatal_err for
 *                              SEQUENCE_... tags
 *
 * PRIMER_THERMODYNAMIC_PARAMETERS_PATH changes the tables of the whole
 * process, and PRIMER_MASK_KMERLIST_PATH the path for all settings
 * (kmer_lists_path). For several threads see choose_primers() in
 * libprimer3.h.
 */
#define P3_UNKNOWN_TAG 1

/* What is kept between the calls for one record */
typedef struct p3_record_state p3_record_state;

/* Return NULL if memory runs out. The other functions accept this NULL:
   p3_run_record() returns NULL, too, and those with a status
   P3_EXIT_OUT_OF_MEMORY. */
p3_record_state *p3_begin_record(p3_global_settings *pa,
                                 seq_args *sa,
                                 pr_append_str *fatal_err,
                                 pr_append_str *nonfatal_err);

int  p3_set_tag(p3_record_state *rec, const char *tag, const char *value);

/* A mispriming library without a file; tag is "PRIMER_MISPRIMING_LIBRARY" or
   "PRIMER_INTERNAL_MISHYB_LIBRARY".
   p3_init_library() deletes the old library and creates an empty one.
   p3_add_library_sequence() adds a sequence to it. name is what follows
   '>' in a file and can have a weight ("ALU*2.5"). p3_end_record() adds
   the reverse complements. As with a file, the library also applies to
   later records.
   p3_delete_library() deletes the library, so that there is none.
   All return P3_EXIT_OK, P3_EXIT_OUT_OF_MEMORY or P3_EXIT_INPUT_ERROR; the
   message is appended to fatal_err. */
int  p3_init_library(p3_record_state *rec, const char *tag);
int  p3_delete_library(p3_record_state *rec, const char *tag);
int  p3_add_library_sequence(p3_record_state *rec,
                             const char *tag,
                             const char *name,
                             const char *sequence);

/* The same from a file: read the lines up to "=" and call p3_set_tag() for
   each. Return 0 if there was no record any more, 1 otherwise (also after
   an error, which p3_run_record() reports) and P3_EXIT_OUT_OF_MEMORY (2).
   With strict_tags=1 an unknown tag is an error. With echo_input=1 the
   lines are printed to stdout. */
int  p3_read_record(FILE *file_input,
                    p3_record_state *rec,
                    int strict_tags,
                    int echo_input);

/* Do what primer3_core does between reading and printing a record: call
   p3_end_record(), load the k-mer lists for PRIMER_MASK_TEMPLATE=1, call
   choose_primers() and with P3_FILE_FLAG=1 write the list files.

   Returns NULL if memory runs out; destroy pa and sa then. Otherwise the
   result also holds the errors of the tags, see p3_get_rv_error_code()
   and p3_output_tags(). After a message in glob_err do not use pa any
   more. Free the result with destroy_p3retval(). */
p3retval *p3_run_record(p3_record_state *rec);

/* Apply PRIMER_TASK and load the libraries, after the last tag. Only for
   a program that wants to look at the errors before p3_run_record(), or
   calls choose_primers() itself. Returns P3_EXIT_INPUT_ERROR if there is
   a message from any tag. */
int  p3_end_record(p3_record_state *rec);

/* Free rec, but not pa, sa, the result and the error texts of the caller */
void p3_destroy_record(p3_record_state *rec);

#ifdef __cplusplus
}
#endif

#endif
