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

#include <ctype.h>       /* toupper() ... */
#include <string.h>      /* memset(), ... */
#include <setjmp.h>      /* longjmp(), ... */
#include <errno.h>
#include "libprimer3.h"  /* Must include libprimer3.h, which
                            includes p3_seq_lib.h */
#include "p3_threads.h"

static void *p3sl_safe_malloc(size_t num_bytes);
static void *p3sl_safe_realloc(void *old_memory_block, size_t num_bytes);
static void  p3sl_append_new_chunk(pr_append_str *append_str, const char *new_text);
static void  p3sl_append(pr_append_str *append_str, const char *new_text);
static int   add_seq_to_seq_lib(seq_lib *seq_lib,
                                const char *library_seq,
                                const char *library_seq_name,
                                const char *library_name);

/* Where the p3sl_...() functions jump to if memory runs out (not the _jmp_buf
   in libprimer3.cc). Every function that other files can call needs its own
   setjmp() before it uses them. */
static P3_THREAD_LOCAL jmp_buf _jmp_buf;

#define P3SL_INIT_BUF_SIZE 1024

#define INIT_LIB_SIZE  500
#define PR_MAX_LIBRARY_WT 100.0

static double parse_weight(char *library_seq_name);
static char   upcase_and_check_seq(char *seq);
static void   add_revcomp_to_seq_lib(seq_lib  *seq_lib);

/* Appends an entry, without its reverse complement. library_seq_name is the
   header line without '>', library_name the name of the library for a warning.
   Returns 0, or 1 for a wrong weight or an empty sequence; then the message is
   in seq_lib->error_text, and the last entry of seq_lib is incomplete. */
static int
add_seq_to_seq_lib(seq_lib *seq_lib,
                   const char *library_seq,
                   const char *library_seq_name,
                   const char *library_name) {

  int  new_index = seq_lib->num_seqs;
  int  storage_size = seq_lib->storage_size;
  char unrecognized_base;
  char new_text[2];

  /* We need to allocate more storage */
  if (new_index >= storage_size) {
    storage_size += INIT_LIB_SIZE;
    seq_lib->storage_size = storage_size;
    seq_lib->names = (char**) p3sl_safe_realloc(seq_lib->names, storage_size*sizeof(*seq_lib->names));
    seq_lib->seqs  = (char**) p3sl_safe_realloc(seq_lib->seqs , storage_size*sizeof(*seq_lib->seqs));
    seq_lib->weights= (double*) p3sl_safe_realloc(seq_lib->weights,
                                   storage_size*sizeof(*seq_lib->weights));
  }
  seq_lib->num_seqs = new_index + 1;
  /* destroy_seq_lib() frees these even if we return early */
  seq_lib->names[new_index] = NULL;
  seq_lib->seqs[new_index]  = NULL;

  seq_lib->names[new_index] = (char*) p3sl_safe_malloc(strlen(library_seq_name) + 1);
  strcpy(seq_lib->names[new_index], library_seq_name);
  seq_lib->weights[new_index] = parse_weight(seq_lib->names[new_index]);
  if(seq_lib->weights[new_index] < 0) {
    p3sl_append_new_chunk(&seq_lib->error_text, "Illegal weight");
    return 1;
  }

  seq_lib->seqs[new_index] = (char*) p3sl_safe_malloc(strlen(library_seq) + 1);
  strcpy(seq_lib->seqs[new_index], library_seq);

  /* Removes whitespace, so check for an empty sequence afterwards */
  unrecognized_base = upcase_and_check_seq(seq_lib->seqs[new_index]);
  if (strlen(seq_lib->seqs[new_index]) == 0) {
    p3sl_append_new_chunk(&seq_lib->error_text, "Empty sequence");
    return 1;
  }
  if ('\0' != unrecognized_base) {
    new_text[0] = unrecognized_base;
    new_text[1] = '\0';
    p3sl_append_new_chunk(&seq_lib->warnings, "Unrecognized character (");
    p3sl_append(&seq_lib->warnings, new_text);

    p3sl_append(&seq_lib->warnings, ") in ");
    p3sl_append(&seq_lib->warnings, library_name);
    p3sl_append(&seq_lib->warnings, ", entry ");
    p3sl_append(&seq_lib->warnings, library_seq_name);
  }
    
  return 0;
}

/* See comments in p3_seq_lib.h */
seq_lib *
create_empty_seq_lib(void) {
  seq_lib *seq_lib = (struct seq_lib *) malloc(sizeof(*seq_lib));

  if (NULL == seq_lib) {
    return NULL;
  }
  memset(seq_lib, 0, sizeof(*seq_lib));
  seq_lib->names          = (char**) malloc(INIT_LIB_SIZE*sizeof(*seq_lib->names));
  seq_lib->seqs           = (char**) malloc(INIT_LIB_SIZE*sizeof(*seq_lib->seqs));
  /* seqs_revcomp stays NULL until add_revcomp_to_seq_lib(). This marks
     a library that is not complete, see p3_add_library_sequence(). */
  seq_lib->weights         = (double*) malloc(INIT_LIB_SIZE*sizeof(*seq_lib->weights));
  seq_lib->storage_size   = INIT_LIB_SIZE;
  if (NULL == seq_lib->names || NULL == seq_lib->seqs || NULL == seq_lib->weights) {
    destroy_seq_lib(seq_lib);
    return NULL;
  }
  return seq_lib;
}

/* See comments in p3_seq_lib.h */
seq_lib *
read_and_create_seq_lib(const char * library_path, const char *library_name) {
    char  *input_line;
    FILE *library_file;
    /* volatile, because they are needed after longjmp() */
    char *volatile library_seq_name = NULL;
    char *volatile library_seq = NULL;
    size_t library_seq_storage_size;
    size_t library_seq_len;

    seq_lib *seq_lib = create_empty_seq_lib();
    if (NULL == seq_lib) return NULL; /* ENOMEM */

    library_file = fopen(library_path, "r");
    if (NULL == library_file && ENOMEM == errno) {
      destroy_seq_lib(seq_lib);
      return NULL;
    }

    if (setjmp(_jmp_buf) != 0) {
      /* If we get here, there was an error in p3sl_safe_malloc or
         p3sl_safe_realloc. */
      free(library_seq);
      free(library_seq_name);
      if (library_file) {
        fclose(library_file);
      }
      destroy_seq_lib(seq_lib);
      return NULL;
    }

    seq_lib->library_path = (char*) p3sl_safe_malloc(strlen(library_path) + 1);
    strcpy(seq_lib->library_path, library_path);

    if (NULL == library_file) {
        p3sl_append_new_chunk(&seq_lib->error_text,
                            "Cannot open ");
        goto ERROR;
    }

    library_seq = (char*) p3sl_safe_malloc(P3SL_INIT_BUF_SIZE);
    library_seq_storage_size = P3SL_INIT_BUF_SIZE;
    library_seq_len = 0;
    *library_seq = '\0';

    /* Read in the lines from the file */
    while(1) {
      input_line = p3_read_line(library_file);

      if (NULL == input_line && 0 != errno) {
        /* Read error, see p3_read_line() */
        int saved_errno = errno;
        if (ENOMEM == saved_errno) {
          longjmp(_jmp_buf, 1);
        }
        if (EOVERFLOW == saved_errno) {
          p3sl_append_new_chunk(&seq_lib->error_text, "Line too long in ");
        } else if (EILSEQ == saved_errno) {
          p3sl_append_new_chunk(&seq_lib->error_text, "NUL byte in ");
        } else {
          p3sl_append_new_chunk(&seq_lib->error_text, "Error reading ");
        }
        goto ERROR;
      }

      if (NULL == input_line) {
        /* End of file */
        if (library_seq_name != NULL) {
            if (library_seq_len == 0) {
              p3sl_append_new_chunk(&seq_lib->error_text,
                                    "Empty sequence in ");
              goto ERROR;
            } else {
              if (add_seq_to_seq_lib(seq_lib, library_seq, library_seq_name, library_name)) {
                p3sl_append(&seq_lib->error_text, " in ");
                goto ERROR;
              }
            }
            free(library_seq_name);
            library_seq_name = NULL;
        }
        break;
      }

      if ('>' == *input_line) {
        /* We found an id line */
        /* There are two possibilities */
        if (library_seq_name == NULL) {
          /* 1. This is the first id line in the file,
             in which case library_seq_name == NULL 
             (and library_seq_len == 0). */
          library_seq_name = (char*) p3sl_safe_malloc(strlen(input_line) + 1);
          input_line++;  /* skip past the '>' */
          strcpy(library_seq_name, input_line); 
        } else {
          /* 2. This is NOT the first id line in the
             file, in which case library_seq_name != NULL */
          if (library_seq_name != NULL) {
            if (library_seq_len == 0) {
              p3sl_append_new_chunk(&seq_lib->error_text,
                                    "Empty sequence in ");
              goto ERROR;
            } else {
              if (add_seq_to_seq_lib(seq_lib, library_seq, library_seq_name, library_name)) {
                p3sl_append(&seq_lib->error_text, " in ");
                goto ERROR;
              }
              /* Empty the buffer */
              library_seq_len = 0;
              *library_seq = '\0';
            }
            free(library_seq_name);
            library_seq_name = NULL;  /* The next line may leave by longjmp() */
            library_seq_name = (char*) p3sl_safe_malloc(strlen(input_line));
            input_line++;  /* skip past the '>' */
            strcpy(library_seq_name, input_line); 
          }
        }
      } else {
        /* A sequence line */
        if (library_seq_name == NULL) {
          p3sl_append_new_chunk(&seq_lib->error_text,
                                    "Missing id line (expected '>') in ");
          goto ERROR;
        }
        while ( strlen(input_line)+ library_seq_len + 1 > library_seq_storage_size ) {
          library_seq_storage_size *= 2;
          library_seq = (char*) p3sl_safe_realloc(library_seq, library_seq_storage_size);
        }
        /* library_seq_len is the length of library_seq: append without
           scanning it */
        strcpy(library_seq + library_seq_len, input_line);
        library_seq_len += strlen(input_line);
      }
    }

    if (seq_lib->num_seqs == 0) {
              p3sl_append_new_chunk(&seq_lib->error_text, "Empty ");
        goto ERROR;
    }
      
    add_revcomp_to_seq_lib(seq_lib);

    if (library_file) fclose(library_file);
    free(library_seq);
    free(library_seq_name);
    return seq_lib;

 ERROR:
    p3sl_append(&seq_lib->error_text, library_name);
    p3sl_append(&seq_lib->error_text, " ");
    p3sl_append(&seq_lib->error_text, seq_lib->library_path);
    free(library_seq);
    free(library_seq_name);
    if (library_file) fclose(library_file);
    return seq_lib;
}


/* 
 * Free a seq_lib and all its storage.  Silently ignore NULL.
 */
void
destroy_seq_lib(seq_lib *seq_lib)
{
  int i;
  if (NULL == seq_lib) return;

  free(seq_lib->library_path);
  if (NULL != seq_lib->seqs) { 
    for(i = 0; i < seq_lib->num_seqs; i++)
      if (NULL != seq_lib->seqs[i]) free(seq_lib->seqs[i]);
    free(seq_lib->seqs);
  }
  if (NULL != seq_lib->names) {
    for(i = 0; i < seq_lib->num_seqs; i++)
      if (NULL != seq_lib->names[i]) free(seq_lib->names[i]);
    free(seq_lib->names);
  }
  free(seq_lib->weights);
  free(seq_lib->error_text.data);
  free(seq_lib->warnings.data);
  free(seq_lib->seqs_revcomp);
  free(seq_lib);
}

/* Completes the library: doubles its entries, so that entry num_given + i is
   the reverse complement of entry i. seqs_revcomp[i] is the other strand of
   seqs[i] and points into seqs. A left primer is compared with seqs[i], a right
   primer with seqs_revcomp[i], so for each i the scores of a pair belong to the
   same sequence and can be added. */
static void
add_revcomp_to_seq_lib(seq_lib  *seq_lib)
{
    int i, num_given, library_seq_name_len;
    if((num_given = seq_lib->num_seqs) == 0) return;
    else {
        seq_lib->names = (char**) p3sl_safe_realloc(seq_lib->names, 2*num_given*sizeof(*seq_lib->names));
        seq_lib->seqs = (char**) p3sl_safe_realloc(seq_lib->seqs, 2*num_given*sizeof(*seq_lib->seqs));
        seq_lib->weights = (double*) p3sl_safe_realloc(seq_lib->weights, 2*num_given*sizeof(*seq_lib->weights));
        seq_lib->seqs_revcomp = (char**) p3sl_safe_malloc(2*num_given*sizeof(*seq_lib->seqs));

        /* destroy_seq_lib() frees these also if memory runs out below */
        for (i = num_given; i < 2*num_given; i++) {
            seq_lib->names[i] = NULL;
            seq_lib->seqs[i] = NULL;
        }
        seq_lib->num_seqs *= 2;
        seq_lib->storage_size = seq_lib->num_seqs;
        for(i=num_given; i<seq_lib->num_seqs; i++){
            library_seq_name_len = strlen(seq_lib->names[i-num_given]);
            seq_lib->names[i] = (char*) p3sl_safe_malloc(library_seq_name_len + 9);
            strcpy(seq_lib->names[i], "reverse ");
            strcat(seq_lib->names[i], seq_lib->names[i-num_given]);
            seq_lib->seqs[i] = (char*) p3sl_safe_malloc(strlen(seq_lib->seqs[i-num_given]) + 1);
            p3_reverse_complement(seq_lib->seqs[i-num_given], seq_lib->seqs[i]);
            seq_lib->weights[i] = seq_lib->weights[i-num_given];
            seq_lib->seqs_revcomp[i-num_given] = seq_lib->seqs[i];
            seq_lib->seqs_revcomp[i] = seq_lib->seqs[i-num_given];
       }
    }
    return;
}

/* See comments in p3_seq_lib.h. If memory runs out, add_seq_to_seq_lib() and
   add_revcomp_to_seq_lib() leave through longjmp(); this function and the
   next one return a code. */
int
seq_lib_add_seq(seq_lib *seq_lib, const char *library_seq_name, const char *library_seq,
                const char *library_name)
{
  if (setjmp(_jmp_buf) != 0) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  if (add_seq_to_seq_lib(seq_lib, library_seq, library_seq_name, library_name)) {
    seq_lib->num_seqs--;
    free(seq_lib->names[seq_lib->num_seqs]);
    free(seq_lib->seqs[seq_lib->num_seqs]);
    return P3_EXIT_INPUT_ERROR;
  }
  return P3_EXIT_OK;
}

int
seq_lib_add_revcomp(seq_lib *seq_lib)
{
  if (setjmp(_jmp_buf) != 0) {
    return P3_EXIT_OUT_OF_MEMORY;
  }
  add_revcomp_to_seq_lib(seq_lib);
  return P3_EXIT_OK;
}

int
seq_lib_num_seqs(const seq_lib* seq_lib) {
  if (NULL == seq_lib) return 0;
  else return seq_lib->num_seqs;
}

char *
seq_lib_warning_data(const seq_lib *seq_lib) {
  if (NULL == seq_lib) return NULL;
  else return seq_lib->warnings.data;
}

/* Returns the weight behind the first '*' in the header line library_seq_name,
   1 without a '*' and -1 if it is no number from 0 to PR_MAX_LIBRARY_WT.
   library_seq_name is not changed: the weight stays in the name. */
static double
parse_weight(char *library_seq_name)
{
    char *number_text, *rest;
    double library_seq_weight;

    number_text = library_seq_name;
    while( *number_text != '*' && *number_text != '\0' ) number_text++;
    if (*number_text == '\0' ) return 1;
    else {
         number_text++;
         library_seq_weight = strtod( number_text, &rest );
         /* Written so that NaN is rejected, too */
         if (rest == number_text || !(library_seq_weight >= 0.0 && library_seq_weight <= PR_MAX_LIBRARY_WT)) {
           return -1;
         }
         /* Only white space may follow the number: a decimal comma as
            in "*1,5" is an error, not a weight of 1 */
         while (isspace((unsigned char) *rest)) {
           rest++;
         }
         if (*rest != '\0') {
           return -1;
         }
    }
    if (library_seq_weight == 0.0) {
      library_seq_weight = 0.0; /* turn "-0" into 0 */
    }

    return library_seq_weight;
}

/* 
 * Removes spaces and "end-of-line" characters
 * from the sequence, replaces all other
 * characters except A, T, G, C and IUB/IUPAC
 * codes with N.  Returns 0 if there were no such
 * replacements and the first non-ACGT, non-IUB
 * character otherwise. 
 */
static char
upcase_and_check_seq(char *seq)
{
    int i, num_removed, seq_len, unrecognized_base;

    num_removed = 0; unrecognized_base = 0;
    seq_len = strlen(seq);
    for(i=0; i<seq_len; i++){
      
        switch(seq[i])
        {
        case 'a' : seq[i-num_removed] = 'A'; break;
        case 'g' : seq[i-num_removed] = 'G'; break;
        case 'c' : seq[i-num_removed] = 'C'; break;
        case 't' : seq[i-num_removed] = 'T'; break;
        case 'n' : seq[i-num_removed] = 'N'; break;
        case 'A' : seq[i-num_removed] = 'A'; break;
        case 'G' : seq[i-num_removed] = 'G'; break;
        case 'C' : seq[i-num_removed] = 'C'; break;
        case 'T' : seq[i-num_removed] = 'T'; break;
        case 'N' : seq[i-num_removed] = 'N'; break;

        case 'b' : case 'B': 
        case 'd' : case 'D':
        case 'h' : case 'H':
        case 'v' : case 'V':
        case 'r' : case 'R':
        case 'y' : case 'Y':
        case 'k' : case 'K':
        case 'm' : case 'M':
        case 's' : case 'S':
        case 'w' : case 'W':
          seq[i-num_removed] = toupper(seq[i]); break;

        case '\n': num_removed++;          break;
        case ' ' : num_removed++;          break;
        case '\t': num_removed++;          break;
        case '\r': num_removed++;          break;
        default  : if (!unrecognized_base) unrecognized_base = seq[i]; seq[i-num_removed] = 'N'; 
        }
    }
    seq[seq_len-num_removed] = '\0';
    return unrecognized_base;
}

#undef INIT_LIB_SIZE
#undef PR_MAX_LIBRARY_WT

/* =========================================================== */
/* Malloc and realloc wrappers that longjmp() on failure       */
/* =========================================================== */
static void *
p3sl_safe_malloc(size_t num_bytes)
{
    void *memory_block = malloc(num_bytes);
    if (NULL == memory_block) longjmp(_jmp_buf, 1);
    return memory_block;
}

static void *
p3sl_safe_realloc(void *old_memory_block, size_t num_bytes)
{
    void *memory_block = realloc(old_memory_block, num_bytes);
    if (NULL == memory_block) longjmp(_jmp_buf, 1);
    return memory_block;
}

static void
p3sl_append_new_chunk(pr_append_str *append_str, const char *new_text)
{
  int out_of_memory = pr_append_new_chunk_external(append_str, new_text);
  if (out_of_memory) longjmp(_jmp_buf, 1);
}

static void
p3sl_append(pr_append_str *append_str, const char *new_text)
{
  int out_of_memory = pr_append_external(append_str, new_text);
  if (out_of_memory) longjmp(_jmp_buf, 1);
}
