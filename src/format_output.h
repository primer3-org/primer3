/*
Copyright (c) 1996-2027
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

#ifndef PR_FORMAT_OUTPUT_H
#define PR_FORMAT_OUTPUT_H 1

#include "libprimer3.h"
/* 
 * Write the result of choose_primers() for one record as a readable
 * report (--format_output) to report_file. With explain_flag the statistics
 * follow and, as the last line, the release (fifth argument, see
 * libprimer3_release()). Returns one of these values (see p3_exit_codes.h) and
 * prints no message for an error:
 *   P3_EXIT_OK (0)
 *   P3_EXIT_OUT_OF_MEMORY (2)  also if retval is NULL, because
 *                              choose_primers() ran out of memory
 *   P3_EXIT_INPUT_ERROR (4)    report_file, pa or sa is NULL
 *   P3_EXIT_OUTPUT_ERROR (5)   report_file cannot be written; errno tells the
 *                              reason
 */

int print_format_output(FILE *report_file, 
                        const p3_global_settings *pa,
                        const seq_args *sa, 
                        const p3retval *, 
                        const char *,
                        int   explain_flag);

/* Write an error that ends a record. Returns P3_EXIT_OK or
   P3_EXIT_OUTPUT_ERROR, as print_format_output(). */
int format_error(FILE *report_file, const char* sequence_name, const char *error_msg);

/* Write warnings. The next call of one of the functions above finds write
   errors. */
void format_warning(FILE *report_file, const char* sequence_name, const char *warning_msg);

#endif
