#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <sys/stat.h>
#ifdef _WIN32
/* Windows has no mmap(): the k-mer lists are mapped with
   CreateFileMapping() and MapViewOfFile() */
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#include <io.h>     /* access() */
#else
#include <sys/mman.h>
#include <unistd.h> /* access(), close() */
#endif
#include <fcntl.h>
#include <math.h>
#include <errno.h>

#include "libprimer3.h"

/* The first 4 bytes of a k-mer list of GenomeTester4 are "C4TG" */
static const unsigned int glistmaker_code_match = 'G' << 24 | 'T' << 16 | '4' << 8 | 'C';

/*==================================================================================
 * 
 * Input wrapper functions:
 * 
 *==================================================================================*/ 

input_sequence *
create_input_sequence_from_file_name (const char *input_file_name, pr_append_str *parse_err) 
{
  input_sequence *input_seq = (input_sequence *) malloc (sizeof(input_sequence));
  if (input_seq == NULL) {
    pr_append_new_chunk_external (parse_err, "Memory allocation for input sequence failed!");
    return NULL;
  }
  memset (input_seq, 0, sizeof(input_sequence));
  /* Binary mode, so that the output keeps the line ends of the input:
     in text mode, Windows would remove the CR of CRLF and stop reading
     at a Ctrl-Z. The caller sets the mode of stdin. */
  if (!input_file_name) {
    input_seq->sequence_file = stdin;
  } else {
    input_seq->sequence_file = fopen(input_file_name, "rb");
  }
  if (!input_seq->sequence_file) {
    if (errno == ENOMEM) {
      pr_append_new_chunk_external (parse_err, "Memory allocation for input file failed!");
    } else {
      pr_append_new_chunk_external (parse_err, "Cannot open input file: ");
      pr_append_external (parse_err, input_file_name);
    }
    free (input_seq);
    return NULL;
  }
  return input_seq;
}

input_sequence *
create_input_sequence_from_string (char *input_string, pr_append_str *parse_err) 
{
  input_sequence *input_seq = (input_sequence *) malloc (sizeof(input_sequence));
  if (input_seq == NULL) {
    pr_append_new_chunk_external (parse_err, "Memory allocation for input sequence failed!");
    return NULL;
  }
  memset (input_seq, 0, sizeof(input_sequence));
  input_seq->sequence_string = input_string;
  input_seq->input_size = strlen(input_string);
  input_seq->current_pos = 0;
  return input_seq;
}

/* Skip the UTF-8 byte order mark that some Windows editors write at the
   start of a file. Call it before the first character is read. */
static void
skip_byte_order_mark (FILE *file)
{
  int c = fgetc (file);

  if (c != 0xEF) {
    ungetc (c, file);
    return;
  }
  c = fgetc (file);
  if (c == 0xBB) {
    c = fgetc (file);
    if (c == 0xBF) {
      return;
    }
    ungetc (c, file);
    c = 0xBB;
  }
  /* Another character that starts with the same byte */
  ungetc (c, file);
  ungetc (0xEF, file);
}

int
get_next_char_from_input (input_sequence *input_seq, unsigned long long *current_pos) 
{
  int c = 0;
  /* The position is counted, not taken from ftell(), because the
     file can be a pipe (stdin). */
  if (input_seq->sequence_file) {
    if (input_seq->current_pos == 0) {
      skip_byte_order_mark (input_seq->sequence_file);
    }
    *current_pos = input_seq->current_pos;
    c = fgetc (input_seq->sequence_file);
    if (c != EOF) {
      input_seq->current_pos += 1;
    }
  } else if (input_seq->sequence_string) {
    if (input_seq->current_pos >= input_seq->input_size) return -1;
    *current_pos = input_seq->current_pos;
    c = (int) (unsigned char) input_seq->sequence_string[input_seq->current_pos];
    input_seq->current_pos += 1;
  }
  return c;
}

/* Appends c to the NUL-terminated header *buf of length *len and
   grows the buffer (*size bytes) as needed. The header is collected
   while it is read, because a pipe can't be read a second time.
   Returns 0 if memory runs out. */
static int
append_char_to_header (char **buf, size_t *len, size_t *size, int c)
{
  if (*len + 2 > *size) {
    size_t new_size = (*size == 0) ? 128 : 2 * *size;
    char *tmp = (char *) realloc (*buf, new_size);
    if (tmp == NULL) {
      return 0;
    }
    *buf = tmp;
    *size = new_size;
  }
  (*buf)[*len] = (char) c;
  *len += 1;
  (*buf)[*len] = '\0';
  return 1;
}

void
delete_input_sequence (input_sequence *input_seq)
{
  if (!input_seq) return;
  if (input_seq->sequence_file && input_seq->sequence_file != stdin) {
    fclose (input_seq->sequence_file);
  }
  free ((void *) input_seq);
  return;
}

/*==================================================================================
 * 
 * Formula parameters functions:
 * 
 *==================================================================================*/

/* Unmaps a list file mapped by mmap_by_filename() */
static void
unmap_list_file (const char *data, size_t size)
{
#ifdef _WIN32
  (void) size;
  UnmapViewOfFile (data);
#else
  munmap ((void *) data, size);
#endif
}

/* Unmaps the list file and frees fp */
static void
delete_one_formula_parameters (formula_parameters *fp)
{
  if (!fp) return;
  if (fp->pointer) {
    unmap_list_file (fp->pointer, fp->size);
  }
  free ((void *) fp);
}

formula_parameters *
create_formula_parameters_from_list_file_name (const char *list_file_name, pr_append_str *parse_err)
{
  const char *data;
  size_t size;
  unsigned long long header_size;
  unsigned int magic;
  formula_parameters *fp = (formula_parameters *) malloc (sizeof (formula_parameters));
  if (fp == NULL) {
    pr_append_new_chunk_external (parse_err, "Memory allocation for formula parameters failed!");
    return NULL;
  }
  memset (fp, 0, sizeof(formula_parameters));
  if (strlen(list_file_name) >= sizeof(fp->list_file_name)) {
    pr_append_new_chunk_external (parse_err, "List file name too long: ");
    pr_append_external (parse_err, list_file_name);
    free(fp);
    return NULL;
  }
  strcpy(fp->list_file_name, list_file_name);
  errno = 0;
  data = mmap_by_filename (fp->list_file_name, &size);
  if (!data) {
    if (errno == ENOMEM) {
      pr_append_new_chunk_external (parse_err, "Memory allocation for list file failed: ");
      pr_append_external (parse_err, fp->list_file_name);
    } else {
      pr_append_new_chunk_external (parse_err, "Cannot read list file: ");
      pr_append_external (parse_err, fp->list_file_name);
    }
    free(fp);
    return NULL;
  }
  /* The header has 40 bytes: magic number (offset 0), k-mer length (12),
     number of k-mers (16, 8 bytes) and header size (32, 8 bytes).
     Each k-mer record has 12 bytes: the k-mer (8) and its count (4).
     All numbers are little-endian. The records must be sorted by k-mer for
     binary_search(); this is not checked. */
  if (size < 40) {
    pr_append_new_chunk_external (parse_err, "List file too short: ");
    pr_append_external (parse_err, fp->list_file_name);
    goto error;
  }
  memcpy (&magic, data, sizeof(unsigned int));
  if (magic != glistmaker_code_match) {
    pr_append_new_chunk_external (parse_err, "Given file is not a list file: ");
    pr_append_external (parse_err, fp->list_file_name);
    goto error;
  }
  
  memcpy (&fp->oligo_length, data + 12, sizeof(unsigned int));
  memcpy (&fp->words_in_list, data + 16, sizeof(unsigned long long));
  memcpy (&header_size, data + 32, sizeof(unsigned long long));
  if (!fp->words_in_list){
     pr_append_new_chunk_external (parse_err, "List file contains no kmers: ");
           pr_append_external (parse_err, fp->list_file_name);
     goto error;
  }
  /* GenomeTester4 does not read this field in lists of version 4.0, and
     some of them, such as mus_musculus_16.list, have 0 here */
  if (header_size == 0) {
    header_size = 40;
  }
  if (header_size < 40) {
    pr_append_new_chunk_external (parse_err, "Invalid header in list file: ");
    pr_append_external (parse_err, fp->list_file_name);
    goto error;
  }
  if (header_size > size
      || fp->words_in_list > (size - header_size) / (sizeof(unsigned long long) + sizeof(unsigned int))) {
    pr_append_new_chunk_external (parse_err, "List file is truncated: ");
    pr_append_external (parse_err, fp->list_file_name);
    goto error;
  }
  if (fp->oligo_length < 1 || fp->oligo_length > MAX_KMER_LENGTH) {
    pr_append_new_chunk_external (parse_err, "Unsupported k-mer length in list file: ");
    pr_append_external (parse_err, fp->list_file_name);
    goto error;
  }
  fp->word_list = data + header_size;
        fp->pointer = data;
  fp->size = size;
  fp->binary_mask = create_binary_mask (fp->oligo_length);
  return fp;

 error:
  unmap_list_file (data, size);
  free(fp);
  return NULL;
}

formula_parameters *
create_formula_parameters_from_list_file_prefix (const char *list_name_prefix, const char *kmer_lists_path, unsigned int word_length, pr_append_str *parse_err)
{
  char list_file_name[300];
  formula_parameters *fp;
  /* Add the directory separator if the path does not end with one;
     on Windows, a backslash also separates directories */
  size_t path_len = strlen(kmer_lists_path);
  const char *sep = "";
#ifdef _WIN32
  const char *dir_separators = "/\\";
#else
  const char *dir_separators = "/";
#endif
  if (path_len > 0 && !strchr(dir_separators, kmer_lists_path[path_len - 1])) {
    sep = "/";
  }
  int n = snprintf(list_file_name, sizeof(list_file_name), "%s%s%s_%u.list",
                   kmer_lists_path, sep, list_name_prefix, word_length);
  if (n < 0 || (size_t) n >= sizeof(list_file_name)) {
    pr_append_new_chunk_external (parse_err, "List file name too long: ");
    pr_append_external (parse_err, kmer_lists_path);
    pr_append_external (parse_err, sep);
    pr_append_external (parse_err, list_name_prefix);
    return NULL;
  }
  if(0 != access(list_file_name,0)){
    pr_append_new_chunk_external (parse_err, "Cannot find list file: ");
    pr_append_external (parse_err, list_file_name);
    return NULL;
  }
  fp = create_formula_parameters_from_list_file_name (list_file_name, parse_err);
  /* The default formula is made for this k-mer length */
  if (fp != NULL && fp->oligo_length != word_length) {
    pr_append_new_chunk_external (parse_err, "k-mer length in list file differs from its name: ");
    pr_append_external (parse_err, list_file_name);
    delete_one_formula_parameters (fp);
    return NULL;
  }
  return fp;
}

int
add_variable_to_formula_parameters (char **list_values, unsigned int nvalues, parameters_builder *pbuilder, pr_append_str *parse_err)
{
  unsigned int i = 0;
  char *list_name = NULL;
  formula_parameters *fp = NULL;
  int add_parameters_to_existing_list = 0;
  unsigned int add_position;
  
  list_name = list_values[0];
  for (i = 0; i < pbuilder->nfp; i++) {
    if (!strcmp (list_name, pbuilder->used_lists[i])) {
      add_parameters_to_existing_list = 1;
      add_position = i;
      break;
    }
  }
  
  if (!add_parameters_to_existing_list) {
    fp = create_formula_parameters_from_list_file_name (list_name, parse_err);
    if (!fp) return 1;
    if (pbuilder->nfp >= pbuilder->nslots) {
      /* On failure the old arrays stay valid, the caller frees them */
      unsigned int nslots = (pbuilder->nslots + 1) * 2;
      char **used_lists = (char **) realloc (pbuilder->used_lists, nslots * sizeof(char *));
      formula_parameters **fp_array;
      if (used_lists) pbuilder->used_lists = used_lists;
      fp_array = (formula_parameters **) realloc (pbuilder->fp_array, nslots * sizeof(formula_parameters *));
      if (fp_array) pbuilder->fp_array = fp_array;
      if (!used_lists || !fp_array) {
        pr_append_new_chunk_external (parse_err, "Memory allocation for parameters builder failed!");
        delete_one_formula_parameters (fp);
        return 1;
      }
      pbuilder->nslots = nslots;
    }
    
    /* fp keeps a copy of the name, list_name may be freed by the caller */
    pbuilder->used_lists[pbuilder->nfp] = fp->list_file_name;
    pbuilder->fp_array[pbuilder->nfp] = fp;
    add_position = pbuilder->nfp;
    pbuilder->nfp += 1;
  }
  
  if (fp || add_parameters_to_existing_list) {
    int squared = 0;
    unsigned int mm = 0;
    double coef = DEFAULT_COEF;
    char *end = NULL;
    if (nvalues > 1) {
      coef = strtod (list_values[1], &end);
      if (end == list_values[1] || *end != 0 || !isfinite (coef)) {
        pr_append_new_chunk_external (parse_err, "Invalid coefficient value: ");
        pr_append_external (parse_err, list_values[1]);
        return 2;
      }
    }
    if (nvalues > 2) {
      /* Checked as long: a large value could become 0, 1 or 2 in mm */
      long m = strtol (list_values[2], &end, 10);
      if (end == list_values[2] || *end != 0 || m < 0 || m > 2) {
        pr_append_new_chunk_external (parse_err, "Invalid mismatches value specified: ");
        pr_append_external (parse_err, list_values[2]);
        pr_append_external (parse_err, ". Must be 0, 1 or 2.");
        return 3;
      }
      mm = (unsigned int) m;
    }
    if (nvalues > 3) {
      if (strcmp (list_values[3], "sq")) {
        pr_append_new_chunk_external (parse_err, "Invalid value in formula term: ");
        pr_append_external (parse_err, list_values[3]);
        return 4;
      }
      squared = 1;
    }
    if (nvalues > 4) {
      pr_append_new_chunk_external (parse_err, "Too many values in formula term: ");
      pr_append_external (parse_err, list_values[4]);
      return 4;
    }
    switch (mm) {
      case 0:
        if (squared) pbuilder->fp_array[add_position]->mm0_2 = coef;
        else pbuilder->fp_array[add_position]->mm0 = coef;
        break;
      case 1:
        if (squared) pbuilder->fp_array[add_position]->mm1_2 = coef;
        else pbuilder->fp_array[add_position]->mm1 = coef;
        break;
      case 2:
        if (squared) pbuilder->fp_array[add_position]->mm2_2 = coef;
        else pbuilder->fp_array[add_position]->mm2 = coef;
        break;
    }
    
  }  
  return 0;
}

formula_parameters **
create_default_formula_parameters (const char *list_name_prefix, const char *kmer_lists_path, pr_append_str *parse_err)
{
  formula_parameters *fp1 = create_formula_parameters_from_list_file_prefix (list_name_prefix, kmer_lists_path, DEFAULT_WORD_LEN_1, parse_err);
  formula_parameters *fp2 = create_formula_parameters_from_list_file_prefix (list_name_prefix, kmer_lists_path, DEFAULT_WORD_LEN_2, parse_err);
  formula_parameters **fp = NULL;
  if (!fp1 || !fp2) {
    delete_one_formula_parameters (fp1);
    delete_one_formula_parameters (fp2);
    return NULL;
  }
  fp = (formula_parameters **) malloc (2 * sizeof (formula_parameters *));
  if (fp == NULL) {
    pr_append_new_chunk_external (parse_err, "Memory allocation for formula parameters failed!");
    delete_one_formula_parameters (fp1);
    delete_one_formula_parameters (fp2);
    return NULL;
  }
  
  fp[0] = fp1;
  fp[1] = fp2;
    
  fp1->mm0 = DEFAULT_COEF_1;
  fp2->mm0 = DEFAULT_COEF_2;
  
  return fp;
}

/* Reads one line with its line end into *line (*size bytes, grown as
   needed), like POSIX getline(), which Windows lacks. Returns 1 for a
   line, 0 at the end of the file and -1 if memory runs out. */
static int
read_line (FILE *f, char **line, size_t *size)
{
  size_t len = 0;
  int c;
  while ((c = fgetc (f)) != EOF) {
    if (!append_char_to_header (line, &len, size, c)) {
      return -1;
    }
    if (c == '\n') {
      break;
    }
  }
  if (len == 0) {
    return 0;
  }
  return 1;
}

formula_parameters ** 
read_formula_parameters_from_file (const char *lists_file_name, unsigned int *nlist_parameters, parameters_builder *pbuilder, double *intercept, pr_append_str *parse_err)
{
  /* Binary mode, as for the sequence: strip_string() removes the CR of
     CRLF line ends on every platform */
  FILE *lists = fopen (lists_file_name, "rb");
  char *line = NULL;
  size_t line_length = 0;
  int v;
  int line_read;
  
  if (!lists) {
    if (errno == ENOMEM) {
      pr_append_new_chunk_external (parse_err, "Memory allocation for lists file failed!");
    } else {
      pr_append_new_chunk_external (parse_err, "File not found: ");
      pr_append_external (parse_err, lists_file_name);
    }
    return NULL;
  }
  skip_byte_order_mark (lists);

  /* Read until the end of the file, empty lines are skipped */
  while ((line_read = read_line(lists, &line, &line_length)) > 0) {
    char **values = NULL;
    unsigned int nvalues = 0;
    
    strip_string(line);
    if (line[0] == '\0') continue;
    /* Tabs separate the values like spaces */
    for (char *c = line; *c != '\0'; c++) {
      if (*c == '\t') {
        *c = ' ';
      }
    }
    values = split_string(line, ' ', &nvalues);
    if (!values) {
      if (nvalues > MAX_SPLITS) {
        pr_append_new_chunk_external (parse_err, "Too many values in lists file line: ");
        pr_append_external (parse_err, line);
      } else {
        pr_append_new_chunk_external (parse_err, "Memory allocation for lists file line failed!");
      }
      goto error;
    }
    if (nvalues == 0) {
      /* line with spaces only */
      free_split_string(values, nvalues);
      continue;
    }
    if (nvalues == 1) {
      char *end = NULL;
      double ic = strtod (values[0], &end);
      if (end != values[0] && *end == 0 && isfinite (ic)) {
        *intercept = ic;
        free_split_string(values, nvalues);
        continue;
      }
    }
    
    v = add_variable_to_formula_parameters (values, nvalues, pbuilder, parse_err);
    free_split_string(values, nvalues);
    if (v) goto error;
    *nlist_parameters += 1;
  }
  if (line_read < 0) {
    pr_append_new_chunk_external (parse_err, "Memory allocation for lists file line failed!");
    goto error;
  }
  /* A read error, for example of a directory, looks like the end of the file */
  if (ferror(lists)) {
    pr_append_new_chunk_external (parse_err, "Cannot read lists file: ");
    pr_append_external (parse_err, lists_file_name);
    goto error;
  }
  free(line);
  fclose(lists);
  return pbuilder->fp_array;

 error:
  free(line);
  fclose(lists);
  /* Free the lists read so far and leave an empty builder, so that lists
     given on the command line can still be added */
  delete_formula_parameters (pbuilder->fp_array, pbuilder->nfp);
  free(pbuilder->used_lists);
  pbuilder->fp_array = NULL;
  pbuilder->used_lists = NULL;
  pbuilder->nfp = 0;
  pbuilder->nslots = 0;
  return NULL;
}

void
delete_formula_parameters (formula_parameters **fp, unsigned int nlists)
{
  unsigned int i;
  if (!fp) return;
  for (i = 0; i < nlists; i++) {
    delete_one_formula_parameters (fp[i]);
  }
  free ((void *) fp);
  return;
}

/*==================================================================================
 * 
 * Output function:
 * 
 *==================================================================================*/


output_sequence *
create_output_sequence (unsigned long long seq_len, masking_direction mdir, pr_append_str *parse_err) 
{
  output_sequence *output_seq = (output_sequence *) malloc (sizeof (output_sequence));
  if (output_seq == NULL) {
    pr_append_new_chunk_external (parse_err, "Memory allocation for output sequence failed!");
    return NULL;
  }
  memset (output_seq, 0, sizeof (output_sequence));
  if (mdir == both_separately) {
    output_seq->sequence_fwd = (char *) malloc (seq_len + 1);
    if (output_seq->sequence_fwd == NULL) {
      pr_append_new_chunk_external (parse_err, "Memory allocation for output sequence failed!");
      free (output_seq);
      return NULL;
    }
    memset (output_seq->sequence_fwd, 0, seq_len + 1);
    output_seq->sequence_rev = (char *) malloc (seq_len + 1);
    if (output_seq->sequence_rev == NULL) {
      if (output_seq->sequence_fwd) free ((void *) output_seq->sequence_fwd);
      pr_append_new_chunk_external (parse_err, "Memory allocation for output sequence failed!");
      free (output_seq);
      return NULL;
    }
    memset (output_seq->sequence_rev, 0, seq_len + 1);
  } else {
    output_seq->sequence = (char *) malloc (seq_len + 1);
    if (output_seq->sequence == NULL) {
      if (output_seq->sequence_fwd) free ((void *) output_seq->sequence_fwd);
      if (output_seq->sequence_rev) free ((void *) output_seq->sequence_rev);
      pr_append_new_chunk_external (parse_err, "Memory allocation for output sequence failed!");
      free (output_seq);
      return NULL;
    }
    memset (output_seq->sequence, 0, seq_len + 1);
  }
  output_seq->pos = 0;
  return output_seq;
}

void 
delete_output_sequence (output_sequence *output_seq) 
{
  if (!output_seq) return;
  if (output_seq->sequence) free ((void *) output_seq->sequence);
  if (output_seq->sequence_fwd) free ((void *) output_seq->sequence_fwd);
  if (output_seq->sequence_rev) free ((void *) output_seq->sequence_rev);
  if (output_seq) free ((void* ) output_seq);
  return;
}

/* Writes all header_len bytes: a damaged header may contain a NUL */
void 
write_header_to_output (output_sequence *output_seq, const char *header_name, size_t header_len, const masker_parameters *mp, pr_append_str *parse_err)
{
  if (mp->print_sequence) {
    fwrite (header_name, 1, header_len, stdout);
  } else if (output_seq) {
    if (mp->mdir == both_separately) {
      memcpy (output_seq->sequence_fwd + output_seq->pos, header_name, header_len);
      memcpy (output_seq->sequence_rev + output_seq->pos, header_name, header_len);
    } else {
      memcpy (output_seq->sequence + output_seq->pos, header_name, header_len);
    }
    output_seq->pos += header_len;
  }
  return;
}

void 
write_char_to_output (output_sequence *output_seq, char c, char c_other, const masker_parameters *mp, pr_append_str *parse_err)
{
  if (mp->print_sequence) {
    fprintf (stdout, "%c", c);
  } else if (output_seq) {
    if (mp->mdir == both_separately) {
      output_seq->sequence_fwd[output_seq->pos] = c;
      output_seq->sequence_rev[output_seq->pos] = c_other;
    } else {
      output_seq->sequence[output_seq->pos] = c;
    }
    output_seq->pos += 1;
  }
  return;
}



/*==================================================================================
 * 
 * Masking buffer functions:
 * 
 *==================================================================================*/

masking_buffer *
create_masking_buffer (unsigned int word_length, pr_append_str *parse_err)
{
  masking_buffer *mbuffer = (masking_buffer *) malloc (sizeof(masking_buffer));
  if (mbuffer == NULL) {
    pr_append_new_chunk_external (parse_err, "Memory allocation for masking buffer failed!");
    return mbuffer;
  }  
  initialize_masking_buffer (mbuffer, word_length);
  return mbuffer;
}

void 
initialize_masking_buffer (masking_buffer *mbuffer, unsigned int word_length)
{
  memset (mbuffer, 0, sizeof (masking_buffer));
  /* As if word_length - 1 bases had been read before the first one, so that
     ei has the right distance to wi from the start */
  mbuffer->ei = (MAX_BUFFER_SIZE - word_length + 1) % MAX_BUFFER_SIZE;
  return;
}

void 
delete_masking_buffer (masking_buffer *mbuffer)
{
  if (mbuffer) {
    free ((void *) mbuffer);
  }
  return;
}

void
add_char_to_buffer (char c, masking_buffer *mbuffer, int char_type)
{
  mbuffer->buffer[mbuffer->wi] = c;
  mbuffer->mask_positions_fwd[mbuffer->wi] = 0;
  mbuffer->mask_positions_rev[mbuffer->wi] = 0;
  mbuffer->non_nucleotide_positions[mbuffer->wi] = 0;
  
  if (char_type != WHITESPACE) {
    /* A masked character counts as masked on both strands, also while
       the 3' extension of a forward mask is running */
    if (char_type == MASKED_CHAR) {
      mbuffer->mask_positions_rev[mbuffer->wi] = 1;
      mbuffer->mask_positions_fwd[mbuffer->wi] = 1;
    }
    if (mbuffer->mi > 0) {
      mbuffer->mask_positions_fwd[mbuffer->wi] = 1;
      mbuffer->mi -= 1;
    }
    /* ei moves on by one base with each base that is added, so that ei - 1 is
       always the leftmost base that this k-mer can mask. White space on the
       way is skipped: only it has non_nucleotide_positions = 1 and
       mask_positions_fwd = 0. */
    while (mbuffer->non_nucleotide_positions[mbuffer->ei] && !(mbuffer->mask_positions_fwd[mbuffer->ei])) {
      mbuffer->ei = TAKE_STEP_FORWARD(mbuffer->ei);
    }
    mbuffer->ei = TAKE_STEP_FORWARD(mbuffer->ei);
  } 
  if (char_type == WHITESPACE || char_type == MASKED_CHAR) {
    mbuffer->non_nucleotide_positions[mbuffer->wi] = 1;
  }
  
  mbuffer->wi = TAKE_STEP_FORWARD(mbuffer->wi);
  return;
}

/* next character is not nucleotide, or if nucleotide then already masked */
#define COND0(i) (mbuffer->non_nucleotide_positions[i] || \
  (mp->do_soft_masking && mbuffer->buffer[i] >= 'a'))

/* output contains only one sequence and the next character is masked or
 * output contains two sequences and the next character is masked on the forward strand */
#define COND1(i) ((mp->mdir != both_separately && (mbuffer->mask_positions_fwd[i] || \
  mbuffer->mask_positions_rev[i])) || (mp->mdir == both_separately && mbuffer->mask_positions_fwd[i]))
  
/* output contains two sequences and the next character is masked on the reverse strand */
#define COND2(i) (mp->mdir == both_separately && mbuffer->mask_positions_rev[i])
  
void
empty_buffer (output_sequence *output_seq, const masker_parameters *mp, masking_buffer *mbuffer, int flush_all, pr_append_str *parse_err)
{
  unsigned int end = mbuffer->ei;
  /* A full buffer has wi == ri: go once around it */
  int full = (flush_all == FLUSH_FULL_BUFFER);
  if (flush_all) end = mbuffer->wi;
  while (full || mbuffer->ri != end) {
    full = 0;
    if (COND0(mbuffer->ri)) {
      write_char_to_output (output_seq, mbuffer->buffer[mbuffer->ri], mbuffer->buffer[mbuffer->ri], mp, parse_err);
    } else {
      if (mp->do_soft_masking) {
        write_char_to_output (output_seq, COND1(mbuffer->ri) ? mbuffer->buffer[mbuffer->ri] + 32 : mbuffer->buffer[mbuffer->ri], 
                  COND2(mbuffer->ri) ? mbuffer->buffer[mbuffer->ri] + 32 : mbuffer->buffer[mbuffer->ri], mp, parse_err);
      } else {
        write_char_to_output (output_seq, COND1(mbuffer->ri) ? mp->masking_char : mbuffer->buffer[mbuffer->ri], 
                  COND2(mbuffer->ri) ? mp->masking_char : mbuffer->buffer[mbuffer->ri], mp, parse_err);        
      }
    }
    mbuffer->ri = TAKE_STEP_FORWARD(mbuffer->ri);
  }
  return;
}

#undef COND0
#undef COND1
#undef COND2

/*==================================================================================
 * 
 * K-mer searching functions:
 * 
 *==================================================================================*/


/* Returns the count of word in the list, or 0 if it is missing. word has
   fp->oligo_length bases; its reverse complement is not looked up. */
unsigned int 
binary_search (formula_parameters *fp, unsigned long long word)
{
  unsigned long long current_word, low, high, mid;
  unsigned int freq;
  low = 0;
  high = fp->words_in_list - 1;
  mid = (low + high) / 2;
  while (low <= high) {
    /* Records have 12 bytes, so every second one is not 8-byte aligned:
       copy the bytes instead of reading through a cast pointer */
    const char *rec = fp->word_list + mid * (sizeof (unsigned long long) + sizeof (unsigned int));
    memcpy (&current_word, rec, sizeof (current_word));
    if (current_word < word) {
      low = mid + 1;
    } else if (current_word > word) {
      if (mid == 0) break;
      high = mid - 1;
    } else {
      memcpy (&freq, rec + sizeof (unsigned long long), sizeof (freq));
      return freq;
    }
    mid = (low + high) / 2;
  }
  return 0;
}


/* Returns the count of word or of its reverse complement; the list has only
   one of the two. The result is never 0: lists usually leave out the k-mers
   that occur once, so a missing k-mer counts as 1. */
unsigned int 
get_frequency_of_canonical_oligo (formula_parameters *fp, unsigned long long word)
{
  unsigned int freq_fwd = 0, freq_rev = 0;
  freq_fwd = binary_search (fp, word);
  if (!freq_fwd) {
    freq_rev = binary_search (fp, get_reverse_complement (word, fp->oligo_length));
    if(freq_rev==0){
       freq_rev=1;
    }
    return freq_rev;
  }
  
  return freq_fwd;
}

void
get_oligo_frequencies (oligo_counts *oc, formula_parameters *fp, unsigned long long word, unsigned int mm, int strand)
{
  unsigned int i, j;
  unsigned int count_0mm = 0;
  unsigned int count_1mm = 0;
  unsigned int count_2mm = 0;
  unsigned int mismatch;
  
  word &= fp->binary_mask;
  count_0mm = get_frequency_of_canonical_oligo (fp, word);
  
  if (mm > 0) {
    for (i = 0; i < fp->oligo_length; i++) {
      /* XOR with 1, 2 or 3 turns a base into each of the three others */
      for (mismatch = 1; mismatch < 4; mismatch++) {
        unsigned long long mask = (unsigned long long) mismatch << (2 * i);
        count_1mm += get_frequency_of_canonical_oligo (fp, word ^ mask);
        if (mm > 1) {
          /* The same change in both places: only 3 of the 9 combinations, as
             the usage text of -l in masker_main.c says */
          for (j = i + 1; j < fp->oligo_length; j++) {
            unsigned long long mask2 = (unsigned long long) mismatch << (2 * j);
            count_2mm += get_frequency_of_canonical_oligo (fp, word ^ mask ^ mask2);
          }
        }
      }
    }
    
  }
  count_1mm += count_0mm;
  count_2mm += count_1mm;
  
  if (strand != REV) {
    oc->count_mm0_fwd = count_0mm;
    oc->count_mm1_fwd = count_1mm;
    oc->count_mm2_fwd = count_2mm;
  }
  if (strand != FWD) {
    oc->count_mm0_rev = count_0mm;
    oc->count_mm1_rev = count_1mm;
    oc->count_mm2_rev = count_2mm;    
  }
  return;
}




/*==================================================================================
 * 
 * Masking functions:
 * 
 *==================================================================================*/

void
calculate_scores (oligo_pair *h, const masker_parameters *mp, unsigned int word_length)
{
  formula_parameters **fp_array = mp->fp;
  unsigned int nlists = mp->nlists;
  unsigned int i;
  
  for (i = 0; i < nlists; i++) {
    oligo_counts oc = {0};
    formula_parameters *fp = fp_array[i];
    unsigned int mm = (fp->mm2 || fp->mm2_2) ? 2 : ((fp->mm1 || fp->mm1_2) ? 1 : 0);
    
    
    /* In the longest list both words have the same count, because h->rev is
       the reverse complement of h->fwd: one lookup is enough for both
       strands. A shorter list uses the last bases of both words, the two ends
       of the window, so each strand needs its own lookup. */
    if ((mp->mdir == both_on_same || mp->mdir == both_separately || mp->abs_cutoff) && word_length == fp->oligo_length) {
      double score = 0.0;
      unsigned int abs_score = 0;
      
      if (mp->mdir == rev) get_oligo_frequencies (&oc, fp, h->rev, mm, BOTH);
      else get_oligo_frequencies (&oc, fp, h->fwd, mm, BOTH);
      
      if (oc.count_mm0_fwd || oc.count_mm0_rev) {
        unsigned int count = oc.count_mm0_fwd ? oc.count_mm0_fwd : oc.count_mm0_rev;
        score += fp->mm0 * log(oc.count_mm0_fwd) + fp->mm0_2 * log(oc.count_mm0_fwd) * log(oc.count_mm0_fwd);
        abs_score = count;
      }
      if (oc.count_mm1_fwd) {
        score += fp->mm1 * log(oc.count_mm1_fwd) + fp->mm1_2 * log(oc.count_mm1_fwd) * log(oc.count_mm1_fwd);
        abs_score = oc.count_mm1_fwd;
      }  
      if (oc.count_mm2_fwd) {
        score += fp->mm2 * log(oc.count_mm2_fwd) + fp->mm2_2 * log(oc.count_mm2_fwd) * log(oc.count_mm2_fwd);
        abs_score = oc.count_mm2_fwd;
      }
      if (mp->abs_cutoff) {
        h->abs_score = abs_score;
      } else {
        h->score_fwd += score;
        h->score_rev += score;
      }
    } else {
      if (mp->mdir != rev) {
        get_oligo_frequencies (&oc, fp, h->fwd, mm, FWD);
        if (oc.count_mm0_fwd) h->score_fwd += fp->mm0 * log(oc.count_mm0_fwd) + fp->mm0_2 * log(oc.count_mm0_fwd) * log(oc.count_mm0_fwd);
        if (oc.count_mm1_fwd) h->score_fwd += fp->mm1 * log(oc.count_mm1_fwd) + fp->mm1_2 * log(oc.count_mm1_fwd) * log(oc.count_mm1_fwd);
        if (oc.count_mm2_fwd) h->score_fwd += fp->mm2 * log(oc.count_mm2_fwd) + fp->mm2_2 * log(oc.count_mm2_fwd) * log(oc.count_mm2_fwd);
      }
      if (mp->mdir != fwd) {
        get_oligo_frequencies (&oc, fp, h->rev, mm, REV);
        if (oc.count_mm0_rev) h->score_rev += fp->mm0 * log(oc.count_mm0_rev) + fp->mm0_2 * log(oc.count_mm0_rev) * log(oc.count_mm0_rev);
        if (oc.count_mm1_rev) h->score_rev += fp->mm1 * log(oc.count_mm1_rev) + fp->mm1_2 * log(oc.count_mm1_rev) * log(oc.count_mm1_rev);
        if (oc.count_mm2_rev) h->score_rev += fp->mm2 * log(oc.count_mm2_rev) + fp->mm2_2 * log(oc.count_mm2_rev) * log(oc.count_mm2_rev);
      }
    }
  }
  /* A sum of 0 means that all counts are 1 (ln(1) is 0) or that the strand is
     not scored. The result stays 0 then, so that the place is never masked.
     Not as exp(x) / (1 + exp(x)), which is NaN if exp(x) overflows */
  if (h->score_fwd) {
    h->score_fwd = 1.0 / (1.0 + exp(-(h->score_fwd + mp->formula_intercept)));
  }
  if (h->score_rev) {
    h->score_rev = 1.0 / (1.0 + exp(-(h->score_rev + mp->formula_intercept)));
  }
  
  return;
}

void 
mask_oligo_region (oligo_pair *h, const masker_parameters *mp, masking_buffer *mbuffer, unsigned int word_length, int debug)
{
  calculate_scores (h, mp, word_length);
  
  if (debug > 1) {
    fprintf (stderr, "score-fwd: %f score-rev: %f\n", h->score_fwd, h->score_rev);
  }
  
  if (mp->mdir != rev && ((mp->failure_rate && h->score_fwd > mp->failure_rate) || 
    (mp->abs_cutoff && h->abs_score >= mp->abs_cutoff))) {
    /* From the last base, the 3' end of a left primer, to the left. Bases
       that are masked already count, white space does not.
       add_char_to_buffer() marks the bases that follow (mi). */
    int masked = 0, i = TAKE_STEP_BACK(mbuffer->wi);
    while (masked < mp->nucl_masked_in_5p_direction) {
      if (!mbuffer->non_nucleotide_positions[i] && !mbuffer->mask_positions_fwd[i]) {
        mbuffer->mask_positions_fwd[i] = 1;
        masked += 1;
      } else if (mbuffer->mask_positions_fwd[i]) {
        masked += 1;
      }
      i = TAKE_STEP_BACK(i);
    }
    mbuffer->mi = mp->nucl_masked_in_3p_direction;
  }
  
  if (mp->mdir != fwd && ((mp->failure_rate && h->score_rev > mp->failure_rate) || 
    (mp->abs_cutoff && h->abs_score >= mp->abs_cutoff))) {
    /* From ei - 1, nucl_masked_in_3p_direction bases before the first base of
       the k-mer (the 3' end of a right primer), to the right */
    int masked = 0, i = TAKE_STEP_BACK(mbuffer->ei);    
    while (masked < mp->nucl_masked_in_5p_direction + mp->nucl_masked_in_3p_direction) {
      if (!mbuffer->non_nucleotide_positions[i] && !mbuffer->mask_positions_rev[i]) {
        mbuffer->mask_positions_rev[i] = 1;
        masked += 1;
      } else if (mbuffer->mask_positions_rev[i]) {
        masked += 1;
      }
      i = TAKE_STEP_FORWARD(i);
    }
    
  }
  return;
}

void
read_and_mask_sequence (input_sequence *input_seq, output_sequence *output_seq, const masker_parameters *mp, 
      pr_append_str *parse_err, int debug)
{
  int is_header = 0, init_round = 1;
  unsigned long long word_fwd = 0, word_rev = 0, nucl_value;
  unsigned int current_length = 0;
  unsigned int word_length = 0;
  unsigned long long binary_mask = 0;
  masking_buffer *mbuffer;
  unsigned long long current_pos = 0;
  char *header = NULL;
  size_t header_len = 0, header_size = 0;
  unsigned int i;

  /* size of window is the length of the longest k-mers that we use */
  for (i = 0; i < mp->nlists; i++) {
    if (mp->fp[i]->oligo_length > word_length) {
      binary_mask = mp->fp[i]->binary_mask;
      word_length = mp->fp[i]->oligo_length;
    }
  }

  if (word_length == 0) {
    pr_append_new_chunk_external(parse_err, "No k-mer list given");
    return;
  }
  /* The masking buffer needs a window of at least 2 characters */
  if (word_length + mp->nucl_masked_in_3p_direction < 2) {
    pr_append_new_chunk_external(parse_err,
        "k-mer length plus nucleotides masked in 3' direction must be at least 2");
    return;
  }
  /* mask_oligo_region() counts the bases to mask within the longest k-mer:
     those before it may be written already, those after it are not read
     yet */
  if (mp->nucl_masked_in_5p_direction > (int) word_length) {
    pr_append_new_chunk_external(parse_err,
        "Nucleotides masked in 5' direction must not exceed the longest k-mer length");
    return;
  }

  /* buffer for masking*/
  mbuffer = create_masking_buffer (word_length + mp->nucl_masked_in_3p_direction, parse_err);
  if (mbuffer == NULL) {
    return;
  }
  
  while (1) {
    oligo_pair h = {0};
    int c = get_next_char_from_input (input_seq, &current_pos);
    /* EOF or end of string */
    if (c < 0) break;
    
    if (debug > 1) {
      fprintf (stderr, "pos: %llu, input: %c\n", current_pos, c);
    }
    
    /* In case it is a FASTA file we need to consider
     * the headers separately. String input (the template from
     * primer3_core) has no headers, there '>' is a masked character.
     * A '>' inside a header does not start a new header. */
    if (c == '>' && !is_header && input_seq->sequence_file) {
      word_fwd = word_rev = 0;
      current_length = 0;
      header_len = 0;
      is_header = 1;
    }
    /* collect the header up to and including the line end */
    if (is_header) {
      if (!append_char_to_header (&header, &header_len, &header_size, c)) {
        pr_append_new_chunk_external (parse_err, "Memory allocation for header name failed!");
        break;
      }
      if (c == 10 || c == 13) {
        /* wi == ri means a full buffer once a character was added */
        if (!init_round && mbuffer->wi == mbuffer->ri) {
          empty_buffer (output_seq, mp, mbuffer, FLUSH_FULL_BUFFER, parse_err);
        } else {
          empty_buffer (output_seq, mp, mbuffer, FLUSH_ALL, parse_err);
        }
        write_header_to_output (output_seq, header, header_len, mp, parse_err);
        initialize_masking_buffer (mbuffer, word_length + mp->nucl_masked_in_3p_direction);
        init_round = 1;
        is_header = 0;
      }
    } else {
      if (!init_round && mbuffer->wi == mbuffer->ri) {
        empty_buffer (output_seq, mp, mbuffer, KEEP_UNCERTAIN_REGION, parse_err);
        if (mbuffer->wi == mbuffer->ri) {
          /* Nothing written: the buffer is full of whitespace behind the
             last k-mer. Write all of it, or the next character would
             overwrite the oldest one. A k-mer does not continue across
             this much whitespace, so start a new word. */
          empty_buffer (output_seq, mp, mbuffer, FLUSH_FULL_BUFFER, parse_err);
          initialize_masking_buffer (mbuffer, word_length + mp->nucl_masked_in_3p_direction);
          word_fwd = word_rev = 0;
          current_length = 0;
        }
      }
      init_round = 0;
      
      if (!strchr(ALPHABET, c) && c > ' ') {
        add_char_to_buffer (c, mbuffer, MASKED_CHAR);
        word_fwd = word_rev = 0;
        current_length = 0;
        continue;
      } else if (c <= ' ') {
        add_char_to_buffer (c, mbuffer, WHITESPACE);
        continue;
      } else {
        add_char_to_buffer (c, mbuffer, NUCLEOTIDE);
      }
      
      /* add next nucleotide to the word */
      nucl_value = get_nucl_value (c);
      if (mp->mdir != rev) {
        word_fwd <<= 2;
        word_fwd |= nucl_value;
      }
      /* The complement of the new base becomes the first base (highest bits)
         of the reverse complement */
      if (mp->mdir != fwd) {
        word_rev >>= 2;
        word_rev |= ((~nucl_value & 3) << ((word_length - 1) * 2));
      }
      current_length += 1;
      
      if (current_length > word_length) {
        word_fwd &= binary_mask;
        word_rev &= binary_mask;
        current_length = word_length;
      }
      if (current_length == word_length) {
        h.fwd = word_fwd;
        h.rev = word_rev;
        
        if (debug > 1) {
          fprintf (stderr, "%llu %llu\n", h.fwd, h.rev);
        }
        mask_oligo_region (&h, mp, mbuffer, word_length, debug);
      }
    }
  }

  /* A read error looks like the end of the file */
  if (input_seq->sequence_file && ferror (input_seq->sequence_file)) {
    pr_append_new_chunk_external (parse_err, "Cannot read the input sequence");
  }

  /* wi == ri means a full buffer once a character was added */
  if (!init_round && mbuffer->wi == mbuffer->ri) {
    empty_buffer (output_seq, mp, mbuffer, FLUSH_FULL_BUFFER, parse_err);
  } else {
    empty_buffer (output_seq, mp, mbuffer, FLUSH_ALL, parse_err);
  }
  if (is_header && header_len > 0) {
    write_header_to_output (output_seq, header, header_len, mp, parse_err);
  }
  delete_masking_buffer (mbuffer);
  free (header);
  return;
}

/*==================================================================================
 * 
 * Helping functions:
 * 
 *==================================================================================*/

#ifdef _WIN32
/* Maps the whole file read-only, like the mmap() version below. The
   size comes from GetFileSizeEx(): on Windows, stat() has only a 32-bit
   st_size, too small for the 16-mer lists of several GB. */
const char *
mmap_by_filename (const char *filename, size_t *size)
{
  HANDLE file, mapping;
  LARGE_INTEGER file_size;
  const char *data;

  /* Other programs may read and write the file meanwhile, as with open() */
  file = CreateFileA (filename, GENERIC_READ, FILE_SHARE_READ | FILE_SHARE_WRITE,
                      NULL, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, NULL);
  if (file == INVALID_HANDLE_VALUE) {
    return NULL;
  }
  if (!GetFileSizeEx (file, &file_size)
      || (unsigned long long) file_size.QuadPart > (size_t) -1) {
    CloseHandle (file);
    return NULL;
  }
  /* The view keeps the file and the mapping open until it is unmapped */
  mapping = CreateFileMappingA (file, NULL, PAGE_READONLY, 0, 0, NULL);
  CloseHandle (file);
  if (mapping == NULL) {
    return NULL;
  }
  data = (const char *) MapViewOfFile (mapping, FILE_MAP_READ, 0, 0, 0);
  if (data == NULL && GetLastError () == ERROR_NOT_ENOUGH_MEMORY) {
    errno = ENOMEM;
  }
  CloseHandle (mapping);
  if (data == NULL) {
    return NULL;
  }
  *size = (size_t) file_size.QuadPart;
  return data;
}
#else
const char *
mmap_by_filename (const char *filename, size_t *size)
{
  struct stat st;
  int status, handle, mmap_errno;
  const char *data;

  status = stat (filename, &st);
  if (status < 0) {
    return NULL;
  }

  handle = open (filename, O_RDONLY);
  if (handle < 0) {
    return NULL;
  }

  data = (const char *) mmap (NULL, st.st_size, PROT_READ, MAP_PRIVATE, handle, 0);
  if (data == (const char *) -1) {
    mmap_errno = errno;
    close (handle);
    errno = mmap_errno;
    return NULL;
  } else {
    *size = (size_t)st.st_size;
  }

  close (handle);
  return data;
}
#endif

unsigned long long 
create_binary_mask (unsigned int word_length)
{
  unsigned int i;
  unsigned long long mask = 0L;

  for (i = 0; i < 2 * word_length; i++) {
    mask = (mask << 1) | 1;
  }
  return mask;
}


unsigned long long 
get_nucl_value (char nucl)
{
  /* Bit 2 of the character is 0 in A and C and 1 in G, T and U. Bit 1 then
     tells A from C, bit 4 tells G from T and U. Upper and lower case give the
     same value. Other characters are not detected: N gives 2, like G. */
  static unsigned long long bit1 = 1 << 2;
  static unsigned long long bit2 = 3 << 1;
  if (nucl & bit1) {
    return ((nucl >> 4) | 2) & 3;
  }
  return (nucl & bit2) >> 1;
}

unsigned long long 
get_reverse_complement (unsigned long long word, unsigned int word_length)
{
  unsigned int i;
  unsigned long long mask, v, revcompl = 0L;

  word = ~word;
  mask = 3;
  for (i = 0; i < word_length; i++) {
    v = word & mask;
    revcompl <<= 2;
    revcompl |= v;
    word >>= 2;
  }
  return revcompl;
}

unsigned long long 
string_to_word (const char *s, unsigned int string_length, unsigned int word_length)
{
  unsigned int i;
  unsigned long long word = 0L;

  for (i = string_length - word_length; i < string_length; i++) {
    word <<= 2;
    word |= get_nucl_value (s[i]);
  }
  return word;
}

char **
split_string (char string[], char c, unsigned int *nchunks)
{
  char **string_chunks  = (char **) malloc (MAX_SPLITS * sizeof(char *));
  char *p;
  unsigned int i = 0;
  size_t l;

  *nchunks = 0;
  if (string_chunks == NULL) {
    return NULL;
  }
  
  while (1) {
    p = strchr (string, c);
    /* length of substring to copy, the last one ends at the end of string */
    l = p ? (size_t) (p - string) : strlen(string);

    /* add substring to the output */
    if (l > 0) {
      if (i == MAX_SPLITS) {
        free_split_string (string_chunks, i);
        *nchunks = MAX_SPLITS + 1;
        return NULL;
      }
      string_chunks[i] = (char *) malloc (l + 1);
      if (string_chunks[i] == NULL) {
        free_split_string (string_chunks, i);
        return NULL;
      }
      memcpy (string_chunks[i], string, l);
      string_chunks[i][l] = '\0';
      i += 1;
    }
    if (!p) break;
    string = p + 1;
  }
  *nchunks = i;
  return string_chunks;
}

void
free_split_string (char **string_chunks, unsigned int nchunks)
{
  unsigned int i;
  if (!string_chunks) return;
  for (i = 0; i < nchunks; i++) free (string_chunks[i]);
  free (string_chunks);
}


void
strip_string (char string[])
{
  size_t l = strlen(string);
  if (l > 0 && string[l - 1] == '\n') {
    string[l - 1] = '\0';
    l -= 1;
  }
  if (l > 0 && string[l - 1] == '\r') {
    string[l - 1] = '\0';
  }
  return;
  
}


