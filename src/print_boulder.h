/*
Copyright (c) 1996-2027
Whitehead Institute for Biomedical Research, Steve Rozen
(http://purl.com/STEVEROZEN/), Andreas Untergasser and Helen Skaletsky
All rights reserved.

    This file is part of primer3 and the primer3 suite.

    Primer3 and the primer3 suite are free software;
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

#ifndef BOULDER_OUTPUT_H
#define BOULDER_OUTPUT_H 1
#include "libprimer3.h"
#include "p3_exit_codes.h"

#ifdef __cplusplus
extern "C" {
#endif

/* These functions print to stdout. They return P3_EXIT_OK (0) or, if the
   output cannot be written, P3_EXIT_OUTPUT_ERROR (5; errno tells the
   reason), see p3_exit_codes.h. print_boulder() can also return the errors
   2, 4 and 6 of p3_output_tags(). They print no message for an error. */

/* Print the output tags of one record and the line "=". The
   PRIMER_..._EXPLAIN tags are printed if explain_flag is not 0, whatever
   pa->explain_flag is. */
int    print_boulder(const p3_global_settings *,
                     const seq_args *, 
                     const p3retval *,
                     int   explain_flag);

/* Print PRIMER_ERROR and the line "=", as a record of its own */
int    print_boulder_error(const char *error_msg);

/* Print PRIMER_WARNING without the line "=": it belongs to the record whose
   tags are printed next */
int    print_boulder_warning(const char *warning_msg);

/* ============================================================ */
/* Output without printing: one tag with its value at a time    */
/* ============================================================ */

/*
 * For a program that needs the results in memory, for example in a
 * dictionary. p3_output_tags() goes through the tags that print_boulder()
 * prints, in the same order, and calls a function of the program for each
 * of them. There is one function for each type of value:
 *
 *   text         a text, such as PRIMER_LEFT_0_SEQUENCE
 *   integer      such as PRIMER_PAIR_0_PRODUCT_SIZE
 *   number       not rounded, such as PRIMER_LEFT_0_TM
 *   position     start and length of an oligo, such as PRIMER_LEFT_0
 *   library_hit  score and name of the best match in a library, such as
 *                PRIMER_LEFT_0_LIBRARY_MISPRIMING
 *
 * Only text must be set. If another function is NULL, text gets its values
 * as print_boulder() prints them, such as "59.023" or "3,20".
 *
 * The tag comes in three parts, which the manual writes with '_' between
 * them: "PRIMER_LEFT", 0 and "TM" are PRIMER_LEFT_0_TM. A tag without a
 * number, such as PRIMER_WARNING, is in tag_group, with P3_NO_NUMBER and "".
 * tag_field is also "" for the position, PRIMER_LEFT_0.
 *
 * callback_data is the last argument of p3_output_tags(), for example the
 * dictionary. The strings are valid only during the call. Each function
 * returns 0; any other value stops the output.
 */
#define P3_NO_NUMBER (-1)

typedef struct p3_output_functions {
  int (*text)(void *callback_data, const char *tag_group, int tag_number,
              const char *tag_field, const char *tag_val);
  int (*integer)(void *callback_data, const char *tag_group, int tag_number,
                 const char *tag_field, int int_val);
  int (*number)(void *callback_data, const char *tag_group, int tag_number,
                const char *tag_field, double double_val);
  int (*position)(void *callback_data, const char *tag_group, int tag_number,
                  const char *tag_field, int printed_start, int length);
  int (*library_hit)(void *callback_data, const char *tag_group, int tag_number,
                     const char *tag_field, double repeat_sim, const char *library_seq_name);
} p3_output_functions;

/*
 * Call it with the return value of p3_run_record() or choose_primers(),
 * before destroy_p3retval(). Returns one of these values:
 *   P3_EXIT_OK (0)             all tags were given to the functions. If
 *                              there was an error, the last one is
 *                              PRIMER_ERROR
 *   P3_OUTPUT_STOPPED (1)      a function returned another value than 0
 *   P3_EXIT_OUT_OF_MEMORY (2)  also if retval is NULL, because
 *                              choose_primers() ran out of memory
 *   P3_EXIT_INPUT_ERROR (4)    another argument or the function text is NULL
 *   P3_EXIT_PROGRAM_ERROR (6)  an oligo does not lie in the sequence, for
 *                              example because sa belongs to another result
 * The PRIMER_..._EXPLAIN tags are left out if pa->explain_flag is 0.
 */
#define P3_OUTPUT_STOPPED 1

int    p3_output_tags(const p3_global_settings *pa,
                      const seq_args *sa,
                      const p3retval *retval,
                      const p3_output_functions *output_functions,
                      void *callback_data);

/* The same output as one string, with the line "=" at the end, as
   print_boulder() prints it. The caller frees it. Returns NULL after each
   error of p3_output_tags(). */
char  *p3_get_boulder_text(const p3_global_settings *pa,
                           const seq_args *sa,
                           const p3retval *retval);

#ifdef __cplusplus
}
#endif

#endif
