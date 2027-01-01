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
#include <io.h> /* access() */
#else
#include <sys/mman.h>
#include <unistd.h> /* access(), close() */
#endif
#include <fcntl.h>
#include <math.h>
#include <errno.h>

#include "libprimer3.h"

/* The first 4 bytes of a k-mer list of GenomeTester4 are "C4TG" */
static const unsigned int list_file_magic = 'G' << 24 | 'T' << 16 | '4' << 8 | 'C';

/*==================================================================================
 *
 * Input wrapper functions:
 *
 *==================================================================================*/

input_sequence *
create_input_sequence_from_file_name(const char *sequence_file_name, pr_append_str *error_text)
{
  input_sequence *input_seq = (input_sequence *) malloc(sizeof(input_sequence));
  if (input_seq == NULL) {
    pr_append_new_chunk_external(error_text, "Memory allocation for input sequence failed!");
    return NULL;
  }
  memset(input_seq, 0, sizeof(input_sequence));
  /* Binary mode, so that the output keeps the line ends of the input:
     in text mode, Windows would remove the CR of CRLF and stop reading
     at a Ctrl-Z. The caller sets the mode of stdin. */
  if (!sequence_file_name) {
    input_seq->sequence_file = stdin;
  } else {
    input_seq->sequence_file = fopen(sequence_file_name, "rb");
  }
  if (!input_seq->sequence_file) {
    if (errno == ENOMEM) {
      pr_append_new_chunk_external(error_text, "Memory allocation for input file failed!");
    } else {
      pr_append_new_chunk_external(error_text, "Cannot open input file: ");
      pr_append_external(error_text, sequence_file_name);
    }
    free(input_seq);
    return NULL;
  }
  return input_seq;
}

input_sequence *
create_input_sequence_from_string(char *seq, pr_append_str *error_text)
{
  input_sequence *input_seq = (input_sequence *) malloc(sizeof(input_sequence));
  if (input_seq == NULL) {
    pr_append_new_chunk_external(error_text, "Memory allocation for input sequence failed!");
    return NULL;
  }
  memset(input_seq, 0, sizeof(input_sequence));
  input_seq->sequence_string = seq;
  input_seq->seq_len = strlen(seq);
  input_seq->read_pos = 0;
  return input_seq;
}

/* Skip the UTF-8 byte order mark that some Windows editors write at the
   start of a file. Call it before the first character is read. */
static void
skip_byte_order_mark(FILE *input_file)
{
  int next_char = fgetc(input_file);

  if (next_char != 0xEF) {
    ungetc(next_char, input_file);
    return;
  }
  next_char = fgetc(input_file);
  if (next_char == 0xBB) {
    next_char = fgetc(input_file);
    if (next_char == 0xBF) {
      return;
    }
    ungetc(next_char, input_file);
    next_char = 0xBB;
  }
  /* Another character that starts with the same byte */
  ungetc(next_char, input_file);
  ungetc(0xEF, input_file);
}

int
get_next_char_from_input(input_sequence *input_seq, unsigned long long *current_pos)
{
  int next_char = 0;
  /* The position is counted, not taken from ftell(), because the
     file can be a pipe (stdin). */
  if (input_seq->sequence_file) {
    if (input_seq->read_pos == 0) {
      skip_byte_order_mark(input_seq->sequence_file);
    }
    *current_pos = input_seq->read_pos;
    next_char = fgetc(input_seq->sequence_file);
    if (next_char != EOF) {
      input_seq->read_pos += 1;
    }
  } else if (input_seq->sequence_string) {
    if (input_seq->read_pos >= input_seq->seq_len) {
      return -1;
    }
    *current_pos = input_seq->read_pos;
    next_char = (int) (unsigned char) input_seq->sequence_string[input_seq->read_pos];
    input_seq->read_pos += 1;
  }
  return next_char;
}

/* Appends new_char to the NUL-terminated header *text_so_far of length
   *text_len and grows the buffer (*storage_size bytes) as needed. The header is
   collected while it is read, because a pipe can't be read a second time.
   Returns 0 if memory runs out. */
static int
append_char_to_text(char **text_so_far, size_t *text_len, size_t *storage_size, int new_char)
{
  if (*text_len + 2 > *storage_size) {
    size_t new_size = (*storage_size == 0) ? 128 : 2 * *storage_size;
    char *new_data = (char *) realloc(*text_so_far, new_size);
    if (new_data == NULL) {
      return 0;
    }
    *text_so_far = new_data;
    *storage_size = new_size;
  }
  (*text_so_far)[*text_len] = (char) new_char;
  *text_len += 1;
  (*text_so_far)[*text_len] = '\0';
  return 1;
}

void
delete_input_sequence(input_sequence *input_seq)
{
  if (!input_seq) {
    return;
  }
  if (input_seq->sequence_file && input_seq->sequence_file != stdin) {
    fclose(input_seq->sequence_file);
  }
  free((void *) input_seq);
  return;
}

/*==================================================================================
 *
 * Formula parameters functions:
 *
 *==================================================================================*/

/* Unmaps a list file mapped by map_list_file() */
static void
unmap_list_file(const char *mapped_data, size_t mapped_size)
{
#ifdef _WIN32
  (void) mapped_size;
  UnmapViewOfFile(mapped_data);
#else
  munmap((void *) mapped_data, mapped_size);
#endif
}

/* Unmaps the list file and frees kmer_list */
static void
delete_kmer_list(kmer_list *kmer_list)
{
  if (!kmer_list) {
    return;
  }
  if (kmer_list->mapped_data) {
    unmap_list_file(kmer_list->mapped_data, kmer_list->mapped_size);
  }
  free((void *) kmer_list);
}

kmer_list *
create_kmer_list_from_file_name(const char *list_file_name, pr_append_str *error_text)
{
  const char *mapped_data;
  size_t mapped_size;
  unsigned long long header_size;
  unsigned int magic;
  kmer_list *kmer_list = (struct kmer_list *) malloc(sizeof(*kmer_list));
  if (kmer_list == NULL) {
    pr_append_new_chunk_external(error_text, "Memory allocation for formula parameters failed!");
    return NULL;
  }
  memset(kmer_list, 0, sizeof(*kmer_list));
  if (strlen(list_file_name) >= sizeof(kmer_list->list_file_name)) {
    pr_append_new_chunk_external(error_text, "List file name too long: ");
    pr_append_external(error_text, list_file_name);
    free(kmer_list);
    return NULL;
  }
  strcpy(kmer_list->list_file_name, list_file_name);
  errno = 0;
  mapped_data = map_list_file(kmer_list->list_file_name, &mapped_size);
  if (!mapped_data) {
    if (errno == ENOMEM) {
      pr_append_new_chunk_external(error_text, "Memory allocation for list file failed: ");
      pr_append_external(error_text, kmer_list->list_file_name);
    } else {
      pr_append_new_chunk_external(error_text, "Cannot read list file: ");
      pr_append_external(error_text, kmer_list->list_file_name);
    }
    free(kmer_list);
    return NULL;
  }
  /* The header has 40 bytes: magic number (offset 0), k-mer length (12),
     number of k-mers (16, 8 bytes) and header size (32, 8 bytes).
     Each k-mer record has 12 bytes: the k-mer (8) and its count (4).
     All numbers are little-endian. The records must be sorted by k-mer for
     get_count_in_list(); this is not checked. */
  if (mapped_size < 40) {
    pr_append_new_chunk_external(error_text, "List file too short: ");
    pr_append_external(error_text, kmer_list->list_file_name);
    goto error;
  }
  memcpy(&magic, mapped_data, sizeof(unsigned int));
  if (magic != list_file_magic) {
    pr_append_new_chunk_external(error_text, "Given file is not a list file: ");
    pr_append_external(error_text, kmer_list->list_file_name);
    goto error;
  }

  memcpy(&kmer_list->kmer_length, mapped_data + 12, sizeof(unsigned int));
  memcpy(&kmer_list->num_kmers, mapped_data + 16, sizeof(unsigned long long));
  memcpy(&header_size, mapped_data + 32, sizeof(unsigned long long));
  if (!kmer_list->num_kmers) {
    pr_append_new_chunk_external(error_text, "List file contains no kmers: ");
    pr_append_external(error_text, kmer_list->list_file_name);
    goto error;
  }
  /* GenomeTester4 does not read this field in lists of version 4.0, and
     some of them, such as mus_musculus_16.list, have 0 here */
  if (header_size == 0) {
    header_size = 40;
  }
  if (header_size < 40) {
    pr_append_new_chunk_external(error_text, "Invalid header in list file: ");
    pr_append_external(error_text, kmer_list->list_file_name);
    goto error;
  }
  if (header_size > mapped_size
      || kmer_list->num_kmers
             > (mapped_size - header_size) / (sizeof(unsigned long long) + sizeof(unsigned int))) {
    pr_append_new_chunk_external(error_text, "List file is truncated: ");
    pr_append_external(error_text, kmer_list->list_file_name);
    goto error;
  }
  if (kmer_list->kmer_length < 1 || kmer_list->kmer_length > MAX_KMER_LENGTH) {
    pr_append_new_chunk_external(error_text, "Unsupported k-mer length in list file: ");
    pr_append_external(error_text, kmer_list->list_file_name);
    goto error;
  }
  kmer_list->kmer_records = mapped_data + header_size;
  kmer_list->mapped_data = mapped_data;
  kmer_list->mapped_size = mapped_size;
  kmer_list->binary_mask = create_binary_mask(kmer_list->kmer_length);
  return kmer_list;

error:
  unmap_list_file(mapped_data, mapped_size);
  free(kmer_list);
  return NULL;
}

kmer_list *
create_kmer_list_from_prefix(const char *list_prefix, const char *kmer_lists_path,
                             unsigned int kmer_length, pr_append_str *error_text)
{
  char list_file_name[300];
  kmer_list *kmer_list;
  /* Add the directory separator if the path does not end with one;
     on Windows, a backslash also separates directories */
  size_t dir_len = strlen(kmer_lists_path);
  const char *separator_text = "";
#ifdef _WIN32
  const char *dir_separators = "/\\";
#else
  const char *dir_separators = "/";
#endif
  if (dir_len > 0 && !strchr(dir_separators, kmer_lists_path[dir_len - 1])) {
    separator_text = "/";
  }
  int num_written = snprintf(list_file_name, sizeof(list_file_name), "%s%s%s_%u.list",
                             kmer_lists_path, separator_text, list_prefix, kmer_length);
  if (num_written < 0 || (size_t) num_written >= sizeof(list_file_name)) {
    pr_append_new_chunk_external(error_text, "List file name too long: ");
    pr_append_external(error_text, kmer_lists_path);
    pr_append_external(error_text, separator_text);
    pr_append_external(error_text, list_prefix);
    return NULL;
  }
  if (0 != access(list_file_name, 0)) {
    pr_append_new_chunk_external(error_text, "Cannot find list file: ");
    pr_append_external(error_text, list_file_name);
    return NULL;
  }
  kmer_list = create_kmer_list_from_file_name(list_file_name, error_text);
  /* The default formula is made for this k-mer length */
  if (kmer_list != NULL && kmer_list->kmer_length != kmer_length) {
    pr_append_new_chunk_external(error_text, "k-mer length in list file differs from its name: ");
    pr_append_external(error_text, list_file_name);
    delete_kmer_list(kmer_list);
    return NULL;
  }
  return kmer_list;
}

int
add_term_to_formula(char **term_vals, unsigned int num_vals, parameters_builder *parameters_builder,
                    pr_append_str *error_text)
{
  unsigned int i = 0;
  char *list_file_name = NULL;
  kmer_list *kmer_list = NULL;
  int list_is_loaded = 0;
  unsigned int list_index;

  list_file_name = term_vals[0];
  for (i = 0; i < parameters_builder->num_lists; i++) {
    if (!strcmp(list_file_name, parameters_builder->list_file_names[i])) {
      list_is_loaded = 1;
      list_index = i;
      break;
    }
  }

  if (!list_is_loaded) {
    kmer_list = create_kmer_list_from_file_name(list_file_name, error_text);
    if (!kmer_list) {
      return 1;
    }
    if (parameters_builder->num_lists >= parameters_builder->storage_size) {
      /* On failure the old arrays stay valid, the caller frees them */
      unsigned int storage_size = (parameters_builder->storage_size + 1) * 2;
      char **list_file_names
          = (char **) realloc(parameters_builder->list_file_names, storage_size * sizeof(char *));
      struct kmer_list **kmer_lists;
      if (list_file_names) {
        parameters_builder->list_file_names = list_file_names;
      }
      kmer_lists = (struct kmer_list **) realloc(parameters_builder->kmer_lists,
                                                 storage_size * sizeof(struct kmer_list *));
      if (kmer_lists) {
        parameters_builder->kmer_lists = kmer_lists;
      }
      if (!list_file_names || !kmer_lists) {
        pr_append_new_chunk_external(error_text,
                                     "Memory allocation for parameters builder failed!");
        delete_kmer_list(kmer_list);
        return 1;
      }
      parameters_builder->storage_size = storage_size;
    }

    /* kmer_list keeps a copy of the name, list_file_name may be freed by the
       caller */
    parameters_builder->list_file_names[parameters_builder->num_lists] = kmer_list->list_file_name;
    parameters_builder->kmer_lists[parameters_builder->num_lists] = kmer_list;
    list_index = parameters_builder->num_lists;
    parameters_builder->num_lists += 1;
  }

  if (kmer_list || list_is_loaded) {
    int squared = 0;
    unsigned int max_mismatches = 0;
    double coefficient = DEFAULT_COEF;
    char *rest = NULL;
    if (num_vals > 1) {
      coefficient = strtod(term_vals[1], &rest);
      if (rest == term_vals[1] || *rest != 0 || !isfinite(coefficient)) {
        pr_append_new_chunk_external(error_text, "Invalid coefficient value: ");
        pr_append_external(error_text, term_vals[1]);
        return 2;
      }
    }
    if (num_vals > 2) {
      /* Checked as long: a large value could become 0, 1 or 2 in
         max_mismatches */
      long long_val = strtol(term_vals[2], &rest, 10);
      if (rest == term_vals[2] || *rest != 0 || long_val < 0 || long_val > 2) {
        pr_append_new_chunk_external(error_text, "Invalid mismatches value specified: ");
        pr_append_external(error_text, term_vals[2]);
        pr_append_external(error_text, ". Must be 0, 1 or 2.");
        return 3;
      }
      max_mismatches = (unsigned int) long_val;
    }
    if (num_vals > 3) {
      if (strcmp(term_vals[3], "sq")) {
        pr_append_new_chunk_external(error_text, "Invalid value in formula term: ");
        pr_append_external(error_text, term_vals[3]);
        return 4;
      }
      squared = 1;
    }
    if (num_vals > 4) {
      pr_append_new_chunk_external(error_text, "Too many values in formula term: ");
      pr_append_external(error_text, term_vals[4]);
      return 4;
    }
    switch (max_mismatches) {
      case 0:
        if (squared) {
          parameters_builder->kmer_lists[list_index]->coefficient_mm0_squared = coefficient;
        } else {
          parameters_builder->kmer_lists[list_index]->coefficient_mm0 = coefficient;
        }
        break;
      case 1:
        if (squared) {
          parameters_builder->kmer_lists[list_index]->coefficient_mm1_squared = coefficient;
        } else {
          parameters_builder->kmer_lists[list_index]->coefficient_mm1 = coefficient;
        }
        break;
      case 2:
        if (squared) {
          parameters_builder->kmer_lists[list_index]->coefficient_mm2_squared = coefficient;
        } else {
          parameters_builder->kmer_lists[list_index]->coefficient_mm2 = coefficient;
        }
        break;
    }
  }
  return 0;
}

kmer_list **
create_default_kmer_lists(const char *list_prefix, const char *kmer_lists_path,
                          pr_append_str *error_text)
{
  kmer_list *kmer_list_11 = create_kmer_list_from_prefix(list_prefix, kmer_lists_path,
                                                         DEFAULT_KMER_LENGTH_1, error_text);
  kmer_list *kmer_list_16 = create_kmer_list_from_prefix(list_prefix, kmer_lists_path,
                                                         DEFAULT_KMER_LENGTH_2, error_text);
  kmer_list **kmer_lists = NULL;
  if (!kmer_list_11 || !kmer_list_16) {
    delete_kmer_list(kmer_list_11);
    delete_kmer_list(kmer_list_16);
    return NULL;
  }
  kmer_lists = (kmer_list **) malloc(2 * sizeof(kmer_list *));
  if (kmer_lists == NULL) {
    pr_append_new_chunk_external(error_text, "Memory allocation for formula parameters failed!");
    delete_kmer_list(kmer_list_11);
    delete_kmer_list(kmer_list_16);
    return NULL;
  }

  kmer_lists[0] = kmer_list_11;
  kmer_lists[1] = kmer_list_16;

  kmer_list_11->coefficient_mm0 = DEFAULT_COEF_1;
  kmer_list_16->coefficient_mm0 = DEFAULT_COEF_2;

  return kmer_lists;
}

/* Reads one line with its line end into *input_line (*storage_size bytes, grown
   as needed), like POSIX getline(), which Windows lacks. Returns 1 for a line,
   0 at the end of the file and -1 if memory runs out. */
static int
read_line(FILE *input_file, char **input_line, size_t *storage_size)
{
  size_t line_len = 0;
  int next_char;
  while ((next_char = fgetc(input_file)) != EOF) {
    if (!append_char_to_text(input_line, &line_len, storage_size, next_char)) {
      return -1;
    }
    if (next_char == '\n') {
      break;
    }
  }
  if (line_len == 0) {
    return 0;
  }
  return 1;
}

kmer_list **
read_formula_from_file(const char *lists_file_name, unsigned int *num_terms,
                       parameters_builder *parameters_builder, double *formula_intercept,
                       pr_append_str *error_text)
{
  /* Binary mode, as for the sequence: strip_line_end() removes the CR of
     CRLF line ends on every platform */
  FILE *lists_file = fopen(lists_file_name, "rb");
  char *input_line = NULL;
  size_t storage_size = 0;
  int term_status;
  int line_status;

  if (!lists_file) {
    if (errno == ENOMEM) {
      pr_append_new_chunk_external(error_text, "Memory allocation for lists file failed!");
    } else {
      pr_append_new_chunk_external(error_text, "File not found: ");
      pr_append_external(error_text, lists_file_name);
    }
    return NULL;
  }
  skip_byte_order_mark(lists_file);

  /* Read until the end of the file, empty lines are skipped */
  while ((line_status = read_line(lists_file, &input_line, &storage_size)) > 0) {
    char **term_vals = NULL;
    unsigned int num_vals = 0;

    strip_line_end(input_line);
    if (input_line[0] == '\0') {
      continue;
    }
    /* Tabs separate the values like spaces */
    for (char *char_ptr = input_line; *char_ptr != '\0'; char_ptr++) {
      if (*char_ptr == '\t') {
        *char_ptr = ' ';
      }
    }
    term_vals = split_string(input_line, ' ', &num_vals);
    if (!term_vals) {
      if (num_vals > MAX_SPLITS) {
        pr_append_new_chunk_external(error_text, "Too many values in lists file line: ");
        pr_append_external(error_text, input_line);
      } else {
        pr_append_new_chunk_external(error_text, "Memory allocation for lists file line failed!");
      }
      goto error;
    }
    if (num_vals == 0) {
      /* line with spaces only */
      free_split_string(term_vals, num_vals);
      continue;
    }
    if (num_vals == 1) {
      char *rest = NULL;
      double double_val = strtod(term_vals[0], &rest);
      if (rest != term_vals[0] && *rest == 0 && isfinite(double_val)) {
        *formula_intercept = double_val;
        free_split_string(term_vals, num_vals);
        continue;
      }
    }

    term_status = add_term_to_formula(term_vals, num_vals, parameters_builder, error_text);
    free_split_string(term_vals, num_vals);
    if (term_status) {
      goto error;
    }
    *num_terms += 1;
  }
  if (line_status < 0) {
    pr_append_new_chunk_external(error_text, "Memory allocation for lists file line failed!");
    goto error;
  }
  /* A read error, for example of a directory, looks like the end of the file */
  if (ferror(lists_file)) {
    pr_append_new_chunk_external(error_text, "Cannot read lists file: ");
    pr_append_external(error_text, lists_file_name);
    goto error;
  }
  free(input_line);
  fclose(lists_file);
  return parameters_builder->kmer_lists;

error:
  free(input_line);
  fclose(lists_file);
  /* Free the lists read so far and leave an empty builder, so that lists
     given on the command line can still be added */
  delete_kmer_lists(parameters_builder->kmer_lists, parameters_builder->num_lists);
  free(parameters_builder->list_file_names);
  parameters_builder->kmer_lists = NULL;
  parameters_builder->list_file_names = NULL;
  parameters_builder->num_lists = 0;
  parameters_builder->storage_size = 0;
  return NULL;
}

void
delete_kmer_lists(kmer_list **kmer_lists, unsigned int num_lists)
{
  unsigned int i;
  if (!kmer_lists) {
    return;
  }
  for (i = 0; i < num_lists; i++) {
    delete_kmer_list(kmer_lists[i]);
  }
  free((void *) kmer_lists);
  return;
}

/*==================================================================================
 *
 * Output function:
 *
 *==================================================================================*/

output_sequence *
create_output_sequence(unsigned long long seq_len, masking_direction masking_direction,
                       pr_append_str *error_text)
{
  output_sequence *output_seq = (output_sequence *) malloc(sizeof(output_sequence));
  if (output_seq == NULL) {
    pr_append_new_chunk_external(error_text, "Memory allocation for output sequence failed!");
    return NULL;
  }
  memset(output_seq, 0, sizeof(output_sequence));
  if (masking_direction == both_separately) {
    output_seq->masked_seq_fwd = (char *) malloc(seq_len + 1);
    if (output_seq->masked_seq_fwd == NULL) {
      pr_append_new_chunk_external(error_text, "Memory allocation for output sequence failed!");
      free(output_seq);
      return NULL;
    }
    memset(output_seq->masked_seq_fwd, 0, seq_len + 1);
    output_seq->masked_seq_rev = (char *) malloc(seq_len + 1);
    if (output_seq->masked_seq_rev == NULL) {
      if (output_seq->masked_seq_fwd) {
        free((void *) output_seq->masked_seq_fwd);
      }
      pr_append_new_chunk_external(error_text, "Memory allocation for output sequence failed!");
      free(output_seq);
      return NULL;
    }
    memset(output_seq->masked_seq_rev, 0, seq_len + 1);
  } else {
    output_seq->masked_seq = (char *) malloc(seq_len + 1);
    if (output_seq->masked_seq == NULL) {
      if (output_seq->masked_seq_fwd) {
        free((void *) output_seq->masked_seq_fwd);
      }
      if (output_seq->masked_seq_rev) {
        free((void *) output_seq->masked_seq_rev);
      }
      pr_append_new_chunk_external(error_text, "Memory allocation for output sequence failed!");
      free(output_seq);
      return NULL;
    }
    memset(output_seq->masked_seq, 0, seq_len + 1);
  }
  output_seq->write_pos = 0;
  return output_seq;
}

void
delete_output_sequence(output_sequence *output_seq)
{
  if (!output_seq) {
    return;
  }
  if (output_seq->masked_seq) {
    free((void *) output_seq->masked_seq);
  }
  if (output_seq->masked_seq_fwd) {
    free((void *) output_seq->masked_seq_fwd);
  }
  if (output_seq->masked_seq_rev) {
    free((void *) output_seq->masked_seq_rev);
  }
  if (output_seq) {
    free((void *) output_seq);
  }
  return;
}

/* Writes all fasta_header_len bytes: a damaged header may contain a NUL */
void
write_header_to_output(output_sequence *output_seq, const char *fasta_header,
                       size_t fasta_header_len, const masker_parameters *mp,
                       pr_append_str *error_text)
{
  if (mp->print_sequence) {
    fwrite(fasta_header, 1, fasta_header_len, stdout);
  } else if (output_seq) {
    if (mp->masking_direction == both_separately) {
      memcpy(output_seq->masked_seq_fwd + output_seq->write_pos, fasta_header, fasta_header_len);
      memcpy(output_seq->masked_seq_rev + output_seq->write_pos, fasta_header, fasta_header_len);
    } else {
      memcpy(output_seq->masked_seq + output_seq->write_pos, fasta_header, fasta_header_len);
    }
    output_seq->write_pos += fasta_header_len;
  }
  return;
}

void
write_char_to_output(output_sequence *output_seq, char char_fwd, char char_rev,
                     const masker_parameters *mp, pr_append_str *error_text)
{
  if (mp->print_sequence) {
    fprintf(stdout, "%c", char_fwd);
  } else if (output_seq) {
    if (mp->masking_direction == both_separately) {
      output_seq->masked_seq_fwd[output_seq->write_pos] = char_fwd;
      output_seq->masked_seq_rev[output_seq->write_pos] = char_rev;
    } else {
      output_seq->masked_seq[output_seq->write_pos] = char_fwd;
    }
    output_seq->write_pos += 1;
  }
  return;
}

/*==================================================================================
 *
 * Masking buffer functions:
 *
 *==================================================================================*/

masking_buffer *
create_masking_buffer(unsigned int mask_reg_length, pr_append_str *error_text)
{
  masking_buffer *masking_buffer = (struct masking_buffer *) malloc(sizeof(*masking_buffer));
  if (masking_buffer == NULL) {
    pr_append_new_chunk_external(error_text, "Memory allocation for masking buffer failed!");
    return masking_buffer;
  }
  initialize_masking_buffer(masking_buffer, mask_reg_length);
  return masking_buffer;
}

void
initialize_masking_buffer(masking_buffer *masking_buffer, unsigned int mask_reg_length)
{
  memset(masking_buffer, 0, sizeof(*masking_buffer));
  /* As if mask_reg_length - 1 bases had been read before the first one, so
     that keep_index has the right distance to write_index from the start */
  masking_buffer->keep_index = (MAX_BUFFER_SIZE - mask_reg_length + 1) % MAX_BUFFER_SIZE;
  return;
}

void
delete_masking_buffer(masking_buffer *masking_buffer)
{
  if (masking_buffer) {
    free((void *) masking_buffer);
  }
  return;
}

void
add_char_to_buffer(char new_char, masking_buffer *masking_buffer, int char_kind)
{
  masking_buffer->buffer[masking_buffer->write_index] = new_char;
  masking_buffer->is_masked_fwd[masking_buffer->write_index] = 0;
  masking_buffer->is_masked_rev[masking_buffer->write_index] = 0;
  masking_buffer->is_non_nucleotide[masking_buffer->write_index] = 0;

  if (char_kind != WHITESPACE) {
    /* A masked character counts as masked on both strands, also while
       the 3' extension of a forward mask is running */
    if (char_kind == OTHER_CHAR) {
      masking_buffer->is_masked_rev[masking_buffer->write_index] = 1;
      masking_buffer->is_masked_fwd[masking_buffer->write_index] = 1;
    }
    if (masking_buffer->num_to_mask_3p > 0) {
      masking_buffer->is_masked_fwd[masking_buffer->write_index] = 1;
      masking_buffer->num_to_mask_3p -= 1;
    }
    /* keep_index moves on by one base with each base that is added, so that
       keep_index - 1 is always the leftmost base that this k-mer can mask.
       White space on the way is skipped: only it has is_non_nucleotide = 1
       and is_masked_fwd = 0. */
    while (masking_buffer->is_non_nucleotide[masking_buffer->keep_index]
           && !(masking_buffer->is_masked_fwd[masking_buffer->keep_index])) {
      masking_buffer->keep_index = TAKE_STEP_FORWARD(masking_buffer->keep_index);
    }
    masking_buffer->keep_index = TAKE_STEP_FORWARD(masking_buffer->keep_index);
  }
  if (char_kind == WHITESPACE || char_kind == OTHER_CHAR) {
    masking_buffer->is_non_nucleotide[masking_buffer->write_index] = 1;
  }

  masking_buffer->write_index = TAKE_STEP_FORWARD(masking_buffer->write_index);
  return;
}

/* next character is not nucleotide, or if nucleotide then already masked */
#define WRITE_UNCHANGED(i)              \
  (masking_buffer->is_non_nucleotide[i] \
   || (mp->do_soft_masking && masking_buffer->buffer[i] >= 'a'))

/* output contains only one sequence and the next character is masked or
 * output contains two sequences and the next character is masked on the forward strand */
#define IS_MASKED(i)                                                           \
  ((mp->masking_direction != both_separately                                   \
    && (masking_buffer->is_masked_fwd[i] || masking_buffer->is_masked_rev[i])) \
   || (mp->masking_direction == both_separately && masking_buffer->is_masked_fwd[i]))

/* output contains two sequences and the next character is masked on the reverse strand */
#define IS_MASKED_REV(i) \
  (mp->masking_direction == both_separately && masking_buffer->is_masked_rev[i])

void
write_buffer(output_sequence *output_seq, const masker_parameters *mp,
             masking_buffer *masking_buffer, int flush_mode, pr_append_str *error_text)
{
  unsigned int end_index = masking_buffer->keep_index;
  /* A full buffer has write_index == read_index: go once around it */
  int is_full = (flush_mode == FLUSH_FULL_BUFFER);
  if (flush_mode) {
    end_index = masking_buffer->write_index;
  }
  while (is_full || masking_buffer->read_index != end_index) {
    is_full = 0;
    if (WRITE_UNCHANGED(masking_buffer->read_index)) {
      write_char_to_output(output_seq, masking_buffer->buffer[masking_buffer->read_index],
                           masking_buffer->buffer[masking_buffer->read_index], mp, error_text);
    } else {
      if (mp->do_soft_masking) {
        write_char_to_output(output_seq,
                             IS_MASKED(masking_buffer->read_index)
                                 ? masking_buffer->buffer[masking_buffer->read_index] + 32
                                 : masking_buffer->buffer[masking_buffer->read_index],
                             IS_MASKED_REV(masking_buffer->read_index)
                                 ? masking_buffer->buffer[masking_buffer->read_index] + 32
                                 : masking_buffer->buffer[masking_buffer->read_index],
                             mp, error_text);
      } else {
        write_char_to_output(output_seq,
                             IS_MASKED(masking_buffer->read_index)
                                 ? mp->masking_char
                                 : masking_buffer->buffer[masking_buffer->read_index],
                             IS_MASKED_REV(masking_buffer->read_index)
                                 ? mp->masking_char
                                 : masking_buffer->buffer[masking_buffer->read_index],
                             mp, error_text);
      }
    }
    masking_buffer->read_index = TAKE_STEP_FORWARD(masking_buffer->read_index);
  }
  return;
}

#undef WRITE_UNCHANGED
#undef IS_MASKED
#undef IS_MASKED_REV

/*==================================================================================
 *
 * K-mer searching functions:
 *
 *==================================================================================*/

/* Returns the count of kmer_word in the list, or 0 if it is missing. kmer_word
   has kmer_list->kmer_length bases; its reverse complement is not looked up. */
unsigned int
get_count_in_list(kmer_list *kmer_list, unsigned long long kmer_word)
{
  unsigned long long kmer_current_word, index_low, index_high, index_mid;
  unsigned int kmer_count;
  index_low = 0;
  index_high = kmer_list->num_kmers - 1;
  index_mid = (index_low + index_high) / 2;
  while (index_low <= index_high) {
    /* Records have 12 bytes, so every second one is not 8-byte aligned:
       copy the bytes instead of reading through a cast pointer */
    const char *kmer_record
        = kmer_list->kmer_records + index_mid * (sizeof(unsigned long long) + sizeof(unsigned int));
    memcpy(&kmer_current_word, kmer_record, sizeof(kmer_current_word));
    if (kmer_current_word < kmer_word) {
      index_low = index_mid + 1;
    } else if (kmer_current_word > kmer_word) {
      if (index_mid == 0) {
        break;
      }
      index_high = index_mid - 1;
    } else {
      memcpy(&kmer_count, kmer_record + sizeof(unsigned long long), sizeof(kmer_count));
      return kmer_count;
    }
    index_mid = (index_low + index_high) / 2;
  }
  return 0;
}

/* Returns the count of kmer_word or of its reverse complement; the list has
   only one of the two. The result is never 0: lists usually leave out the
   k-mers that occur once, so a missing k-mer counts as 1. */
unsigned int
get_kmer_count(kmer_list *kmer_list, unsigned long long kmer_word)
{
  unsigned int kmer_count = 0, kmer_count_revcomp = 0;
  kmer_count = get_count_in_list(kmer_list, kmer_word);
  if (!kmer_count) {
    kmer_count_revcomp
        = get_count_in_list(kmer_list, get_reverse_complement(kmer_word, kmer_list->kmer_length));
    if (kmer_count_revcomp == 0) {
      kmer_count_revcomp = 1;
    }
    return kmer_count_revcomp;
  }

  return kmer_count;
}

void
get_kmer_counts(kmer_counts *kmer_counts, kmer_list *kmer_list, unsigned long long kmer_word,
                unsigned int max_mismatches, int strand)
{
  unsigned int i, j;
  unsigned int count_mm0 = 0;
  unsigned int count_mm1 = 0;
  unsigned int count_mm2 = 0;
  unsigned int base_change;

  kmer_word &= kmer_list->binary_mask;
  count_mm0 = get_kmer_count(kmer_list, kmer_word);

  if (max_mismatches > 0) {
    for (i = 0; i < kmer_list->kmer_length; i++) {
      /* XOR with 1, 2 or 3 turns a base into each of the three others */
      for (base_change = 1; base_change < 4; base_change++) {
        unsigned long long change1 = (unsigned long long) base_change << (2 * i);
        count_mm1 += get_kmer_count(kmer_list, kmer_word ^ change1);
        if (max_mismatches > 1) {
          /* The same change in both places: only 3 of the 9 combinations, as
             the usage text of -l in masker_main.c says */
          for (j = i + 1; j < kmer_list->kmer_length; j++) {
            unsigned long long change2 = (unsigned long long) base_change << (2 * j);
            count_mm2 += get_kmer_count(kmer_list, kmer_word ^ change1 ^ change2);
          }
        }
      }
    }
  }
  count_mm1 += count_mm0;
  count_mm2 += count_mm1;

  if (strand != STRAND_REV) {
    kmer_counts->count_mm0_fwd = count_mm0;
    kmer_counts->count_mm1_fwd = count_mm1;
    kmer_counts->count_mm2_fwd = count_mm2;
  }
  if (strand != STRAND_FWD) {
    kmer_counts->count_mm0_rev = count_mm0;
    kmer_counts->count_mm1_rev = count_mm1;
    kmer_counts->count_mm2_rev = count_mm2;
  }
  return;
}

/*==================================================================================
 *
 * Masking functions:
 *
 *==================================================================================*/

void
calculate_failure_rates(kmer_pair *kmer_pair, const masker_parameters *mp, unsigned int window_size)
{
  kmer_list **kmer_lists = mp->kmer_lists;
  unsigned int num_lists = mp->num_lists;
  unsigned int i;
  /* The sums of the terms of all lists, x in masker.h without the intercept */
  double term_sum_fwd = 0.0, term_sum_rev = 0.0;

  for (i = 0; i < num_lists; i++) {
    kmer_counts kmer_counts = {0};
    kmer_list *kmer_list = kmer_lists[i];
    unsigned int max_mismatches
        = (kmer_list->coefficient_mm2 || kmer_list->coefficient_mm2_squared)
              ? 2
              : ((kmer_list->coefficient_mm1 || kmer_list->coefficient_mm1_squared) ? 1 : 0);

    /* In the longest list both words have the same count, because
       kmer_pair->kmer_word_rev is the reverse complement of
       kmer_pair->kmer_word_fwd: one lookup is enough for both strands. A
       shorter list uses the last bases of both words, the two ends of the
       window, so each strand needs its own lookup. */
    if ((mp->masking_direction == both_on_same || mp->masking_direction == both_separately
         || mp->kmer_count_cutoff)
        && window_size == kmer_list->kmer_length) {
      double term_sum = 0.0;
      unsigned int kmer_count = 0;

      if (mp->masking_direction == rev) {
        get_kmer_counts(&kmer_counts, kmer_list, kmer_pair->kmer_word_rev, max_mismatches,
                        STRAND_BOTH);
      } else {
        get_kmer_counts(&kmer_counts, kmer_list, kmer_pair->kmer_word_fwd, max_mismatches,
                        STRAND_BOTH);
      }

      if (kmer_counts.count_mm0_fwd || kmer_counts.count_mm0_rev) {
        unsigned int count_mm0
            = kmer_counts.count_mm0_fwd ? kmer_counts.count_mm0_fwd : kmer_counts.count_mm0_rev;
        term_sum += kmer_list->coefficient_mm0 * log(kmer_counts.count_mm0_fwd)
                    + kmer_list->coefficient_mm0_squared * log(kmer_counts.count_mm0_fwd)
                          * log(kmer_counts.count_mm0_fwd);
        kmer_count = count_mm0;
      }
      if (kmer_counts.count_mm1_fwd) {
        term_sum += kmer_list->coefficient_mm1 * log(kmer_counts.count_mm1_fwd)
                    + kmer_list->coefficient_mm1_squared * log(kmer_counts.count_mm1_fwd)
                          * log(kmer_counts.count_mm1_fwd);
        kmer_count = kmer_counts.count_mm1_fwd;
      }
      if (kmer_counts.count_mm2_fwd) {
        term_sum += kmer_list->coefficient_mm2 * log(kmer_counts.count_mm2_fwd)
                    + kmer_list->coefficient_mm2_squared * log(kmer_counts.count_mm2_fwd)
                          * log(kmer_counts.count_mm2_fwd);
        kmer_count = kmer_counts.count_mm2_fwd;
      }
      if (mp->kmer_count_cutoff) {
        kmer_pair->kmer_count = kmer_count;
      } else {
        term_sum_fwd += term_sum;
        term_sum_rev += term_sum;
      }
    } else {
      if (mp->masking_direction != rev) {
        get_kmer_counts(&kmer_counts, kmer_list, kmer_pair->kmer_word_fwd, max_mismatches,
                        STRAND_FWD);
        if (kmer_counts.count_mm0_fwd) {
          term_sum_fwd += kmer_list->coefficient_mm0 * log(kmer_counts.count_mm0_fwd)
                          + kmer_list->coefficient_mm0_squared * log(kmer_counts.count_mm0_fwd)
                                * log(kmer_counts.count_mm0_fwd);
        }
        if (kmer_counts.count_mm1_fwd) {
          term_sum_fwd += kmer_list->coefficient_mm1 * log(kmer_counts.count_mm1_fwd)
                          + kmer_list->coefficient_mm1_squared * log(kmer_counts.count_mm1_fwd)
                                * log(kmer_counts.count_mm1_fwd);
        }
        if (kmer_counts.count_mm2_fwd) {
          term_sum_fwd += kmer_list->coefficient_mm2 * log(kmer_counts.count_mm2_fwd)
                          + kmer_list->coefficient_mm2_squared * log(kmer_counts.count_mm2_fwd)
                                * log(kmer_counts.count_mm2_fwd);
        }
      }
      if (mp->masking_direction != fwd) {
        get_kmer_counts(&kmer_counts, kmer_list, kmer_pair->kmer_word_rev, max_mismatches,
                        STRAND_REV);
        if (kmer_counts.count_mm0_rev) {
          term_sum_rev += kmer_list->coefficient_mm0 * log(kmer_counts.count_mm0_rev)
                          + kmer_list->coefficient_mm0_squared * log(kmer_counts.count_mm0_rev)
                                * log(kmer_counts.count_mm0_rev);
        }
        if (kmer_counts.count_mm1_rev) {
          term_sum_rev += kmer_list->coefficient_mm1 * log(kmer_counts.count_mm1_rev)
                          + kmer_list->coefficient_mm1_squared * log(kmer_counts.count_mm1_rev)
                                * log(kmer_counts.count_mm1_rev);
        }
        if (kmer_counts.count_mm2_rev) {
          term_sum_rev += kmer_list->coefficient_mm2 * log(kmer_counts.count_mm2_rev)
                          + kmer_list->coefficient_mm2_squared * log(kmer_counts.count_mm2_rev)
                                * log(kmer_counts.count_mm2_rev);
        }
      }
    }
  }
  /* A sum of 0 means that all counts are 1 (ln(1) is 0) or that the strand is
     not scored. The result stays 0 then, so that the place is never masked.
     Not as exp(x) / (1 + exp(x)), which is NaN if exp(x) overflows */
  if (term_sum_fwd) {
    kmer_pair->failure_rate_fwd = 1.0 / (1.0 + exp(-(term_sum_fwd + mp->formula_intercept)));
  }
  if (term_sum_rev) {
    kmer_pair->failure_rate_rev = 1.0 / (1.0 + exp(-(term_sum_rev + mp->formula_intercept)));
  }

  return;
}

void
mask_kmer_reg(kmer_pair *kmer_pair, const masker_parameters *mp, masking_buffer *masking_buffer,
              unsigned int window_size, int debug_level)
{
  calculate_failure_rates(kmer_pair, mp, window_size);

  if (debug_level > 1) {
    fprintf(stderr, "failure_rate_fwd: %f failure_rate_rev: %f\n", kmer_pair->failure_rate_fwd,
            kmer_pair->failure_rate_rev);
  }

  if (mp->masking_direction != rev
      && ((mp->failure_rate_cutoff && kmer_pair->failure_rate_fwd > mp->failure_rate_cutoff)
          || (mp->kmer_count_cutoff && kmer_pair->kmer_count >= mp->kmer_count_cutoff))) {
    /* From the last base, the 3' end of a left primer, to the left. Bases
       that are masked already count, white space does not.
       add_char_to_buffer() marks the bases that follow
       (num_to_mask_3p). */
    int num_masked = 0, buffer_index = TAKE_STEP_BACK(masking_buffer->write_index);
    while (num_masked < mp->num_masked_5p) {
      if (!masking_buffer->is_non_nucleotide[buffer_index]
          && !masking_buffer->is_masked_fwd[buffer_index]) {
        masking_buffer->is_masked_fwd[buffer_index] = 1;
        num_masked += 1;
      } else if (masking_buffer->is_masked_fwd[buffer_index]) {
        num_masked += 1;
      }
      buffer_index = TAKE_STEP_BACK(buffer_index);
    }
    masking_buffer->num_to_mask_3p = mp->num_masked_3p;
  }

  if (mp->masking_direction != fwd
      && ((mp->failure_rate_cutoff && kmer_pair->failure_rate_rev > mp->failure_rate_cutoff)
          || (mp->kmer_count_cutoff && kmer_pair->kmer_count >= mp->kmer_count_cutoff))) {
    /* From keep_index - 1, num_masked_3p bases before the first base of
       the k-mer (the 3' end of a right primer), to the right */
    int num_masked = 0, buffer_index = TAKE_STEP_BACK(masking_buffer->keep_index);
    while (num_masked < mp->num_masked_5p + mp->num_masked_3p) {
      if (!masking_buffer->is_non_nucleotide[buffer_index]
          && !masking_buffer->is_masked_rev[buffer_index]) {
        masking_buffer->is_masked_rev[buffer_index] = 1;
        num_masked += 1;
      } else if (masking_buffer->is_masked_rev[buffer_index]) {
        num_masked += 1;
      }
      buffer_index = TAKE_STEP_FORWARD(buffer_index);
    }
  }
  return;
}

void
read_and_mask_sequence(input_sequence *input_seq, output_sequence *output_seq,
                       const masker_parameters *mp, pr_append_str *error_text, int debug_level)
{
  int in_header = 0, buffer_is_empty = 1;
  unsigned long long kmer_word_fwd = 0, kmer_word_rev = 0, nucl_val;
  unsigned int num_bases_in_window = 0;
  unsigned int window_size = 0;
  unsigned long long binary_mask = 0;
  masking_buffer *masking_buffer;
  unsigned long long current_pos = 0;
  char *fasta_header = NULL;
  size_t fasta_header_len = 0, storage_size = 0;
  unsigned int i;

  /* size of window is the length of the longest k-mers that we use */
  for (i = 0; i < mp->num_lists; i++) {
    if (mp->kmer_lists[i]->kmer_length > window_size) {
      binary_mask = mp->kmer_lists[i]->binary_mask;
      window_size = mp->kmer_lists[i]->kmer_length;
    }
  }

  if (window_size == 0) {
    pr_append_new_chunk_external(error_text, "No k-mer list given");
    return;
  }
  /* The masking buffer needs a window of at least 2 characters */
  if (window_size + mp->num_masked_3p < 2) {
    pr_append_new_chunk_external(
        error_text, "k-mer length plus nucleotides masked in 3' direction must be at least 2");
    return;
  }
  /* mask_kmer_reg() counts the bases to mask within the longest k-mer:
     those before it may be written already, those after it are not read
     yet */
  if (mp->num_masked_5p > (int) window_size) {
    pr_append_new_chunk_external(
        error_text, "Nucleotides masked in 5' direction must not exceed the longest k-mer length");
    return;
  }

  /* buffer for masking*/
  masking_buffer = create_masking_buffer(window_size + mp->num_masked_3p, error_text);
  if (masking_buffer == NULL) {
    return;
  }

  while (1) {
    kmer_pair kmer_pair = {0};
    int next_char = get_next_char_from_input(input_seq, &current_pos);
    /* EOF or end of string */
    if (next_char < 0) {
      break;
    }

    if (debug_level > 1) {
      fprintf(stderr, "pos: %llu, input: %c\n", current_pos, next_char);
    }

    /* In case it is a FASTA file we need to consider
     * the headers separately. String input (the template from
     * primer3_core) has no headers, there '>' is a masked character.
     * A '>' inside a header does not start a new header. */
    if (next_char == '>' && !in_header && input_seq->sequence_file) {
      kmer_word_fwd = kmer_word_rev = 0;
      num_bases_in_window = 0;
      fasta_header_len = 0;
      in_header = 1;
    }
    /* collect the header up to and including the line end */
    if (in_header) {
      if (!append_char_to_text(&fasta_header, &fasta_header_len, &storage_size, next_char)) {
        pr_append_new_chunk_external(error_text, "Memory allocation for header name failed!");
        break;
      }
      if (next_char == 10 || next_char == 13) {
        /* write_index == read_index means a full buffer once a character was
           added */
        if (!buffer_is_empty && masking_buffer->write_index == masking_buffer->read_index) {
          write_buffer(output_seq, mp, masking_buffer, FLUSH_FULL_BUFFER, error_text);
        } else {
          write_buffer(output_seq, mp, masking_buffer, FLUSH_ALL, error_text);
        }
        write_header_to_output(output_seq, fasta_header, fasta_header_len, mp, error_text);
        initialize_masking_buffer(masking_buffer, window_size + mp->num_masked_3p);
        buffer_is_empty = 1;
        in_header = 0;
      }
    } else {
      if (!buffer_is_empty && masking_buffer->write_index == masking_buffer->read_index) {
        write_buffer(output_seq, mp, masking_buffer, KEEP_UNCERTAIN_REG, error_text);
        if (masking_buffer->write_index == masking_buffer->read_index) {
          /* Nothing written: the buffer is full of whitespace behind the
             last k-mer. Write all of it, or the next character would
             overwrite the oldest one. A k-mer does not continue across
             this much whitespace, so start a new word. */
          write_buffer(output_seq, mp, masking_buffer, FLUSH_FULL_BUFFER, error_text);
          initialize_masking_buffer(masking_buffer, window_size + mp->num_masked_3p);
          kmer_word_fwd = kmer_word_rev = 0;
          num_bases_in_window = 0;
        }
      }
      buffer_is_empty = 0;

      if (!strchr(ALPHABET, next_char) && next_char > ' ') {
        add_char_to_buffer(next_char, masking_buffer, OTHER_CHAR);
        kmer_word_fwd = kmer_word_rev = 0;
        num_bases_in_window = 0;
        continue;
      } else if (next_char <= ' ') {
        add_char_to_buffer(next_char, masking_buffer, WHITESPACE);
        continue;
      } else {
        add_char_to_buffer(next_char, masking_buffer, NUCLEOTIDE);
      }

      /* add next nucleotide to the word */
      nucl_val = get_nucl_val(next_char);
      if (mp->masking_direction != rev) {
        kmer_word_fwd <<= 2;
        kmer_word_fwd |= nucl_val;
      }
      /* The complement of the new base becomes the first base (highest bits)
         of the reverse complement */
      if (mp->masking_direction != fwd) {
        kmer_word_rev >>= 2;
        kmer_word_rev |= ((~nucl_val & 3) << ((window_size - 1) * 2));
      }
      num_bases_in_window += 1;

      if (num_bases_in_window > window_size) {
        kmer_word_fwd &= binary_mask;
        kmer_word_rev &= binary_mask;
        num_bases_in_window = window_size;
      }
      if (num_bases_in_window == window_size) {
        kmer_pair.kmer_word_fwd = kmer_word_fwd;
        kmer_pair.kmer_word_rev = kmer_word_rev;

        if (debug_level > 1) {
          fprintf(stderr, "%llu %llu\n", kmer_pair.kmer_word_fwd, kmer_pair.kmer_word_rev);
        }
        mask_kmer_reg(&kmer_pair, mp, masking_buffer, window_size, debug_level);
      }
    }
  }

  /* A read error looks like the end of the file */
  if (input_seq->sequence_file && ferror(input_seq->sequence_file)) {
    pr_append_new_chunk_external(error_text, "Cannot read the input sequence");
  }

  /* write_index == read_index means a full buffer once a character was
     added */
  if (!buffer_is_empty && masking_buffer->write_index == masking_buffer->read_index) {
    write_buffer(output_seq, mp, masking_buffer, FLUSH_FULL_BUFFER, error_text);
  } else {
    write_buffer(output_seq, mp, masking_buffer, FLUSH_ALL, error_text);
  }
  if (in_header && fasta_header_len > 0) {
    write_header_to_output(output_seq, fasta_header, fasta_header_len, mp, error_text);
  }
  delete_masking_buffer(masking_buffer);
  free(fasta_header);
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
map_list_file(const char *list_file_name, size_t *mapped_size)
{
  HANDLE list_file_handle, mapping_handle;
  LARGE_INTEGER file_size;
  const char *mapped_data;

  /* Other programs may read and write the file meanwhile, as with open() */
  list_file_handle = CreateFileA(list_file_name, GENERIC_READ, FILE_SHARE_READ | FILE_SHARE_WRITE,
                                 NULL, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, NULL);
  if (list_file_handle == INVALID_HANDLE_VALUE) {
    return NULL;
  }
  if (!GetFileSizeEx(list_file_handle, &file_size)
      || (unsigned long long) file_size.QuadPart > (size_t) -1) {
    CloseHandle(list_file_handle);
    return NULL;
  }
  /* The view keeps the file and the mapping open until it is unmapped */
  mapping_handle = CreateFileMappingA(list_file_handle, NULL, PAGE_READONLY, 0, 0, NULL);
  CloseHandle(list_file_handle);
  if (mapping_handle == NULL) {
    return NULL;
  }
  mapped_data = (const char *) MapViewOfFile(mapping_handle, FILE_MAP_READ, 0, 0, 0);
  if (mapped_data == NULL && GetLastError() == ERROR_NOT_ENOUGH_MEMORY) {
    errno = ENOMEM;
  }
  CloseHandle(mapping_handle);
  if (mapped_data == NULL) {
    return NULL;
  }
  *mapped_size = (size_t) file_size.QuadPart;
  return mapped_data;
}
#else
const char *
map_list_file(const char *list_file_name, size_t *mapped_size)
{
  struct stat file_status;
  int stat_status, list_file_handle, saved_errno;
  const char *mapped_data;

  stat_status = stat(list_file_name, &file_status);
  if (stat_status < 0) {
    return NULL;
  }

  list_file_handle = open(list_file_name, O_RDONLY);
  if (list_file_handle < 0) {
    return NULL;
  }

  mapped_data
      = (const char *) mmap(NULL, file_status.st_size, PROT_READ, MAP_PRIVATE, list_file_handle, 0);
  if (mapped_data == (const char *) -1) {
    saved_errno = errno;
    close(list_file_handle);
    errno = saved_errno;
    return NULL;
  } else {
    *mapped_size = (size_t) file_status.st_size;
  }

  close(list_file_handle);
  return mapped_data;
}
#endif

unsigned long long
create_binary_mask(unsigned int kmer_length)
{
  unsigned int i;
  unsigned long long binary_mask = 0L;

  for (i = 0; i < 2 * kmer_length; i++) {
    binary_mask = (binary_mask << 1) | 1;
  }
  return binary_mask;
}

unsigned long long
get_nucl_val(char base)
{
  /* Bit 2 of the character is 0 in A and C and 1 in G, T and U. Bit 1 then
     tells A from C, bit 4 tells G from T and U. Upper and lower case give the
     same value. Other characters are not detected: N gives 2, like G. */
  static unsigned long long gtu_bit = 1 << 2;
  static unsigned long long ac_bits = 3 << 1;
  if (base & gtu_bit) {
    return ((base >> 4) | 2) & 3;
  }
  return (base & ac_bits) >> 1;
}

unsigned long long
get_reverse_complement(unsigned long long kmer_word, unsigned int kmer_length)
{
  unsigned int i;
  unsigned long long base_mask, nucl_val, kmer_word_revcomp = 0L;

  kmer_word = ~kmer_word;
  base_mask = 3;
  for (i = 0; i < kmer_length; i++) {
    nucl_val = kmer_word & base_mask;
    kmer_word_revcomp <<= 2;
    kmer_word_revcomp |= nucl_val;
    kmer_word >>= 2;
  }
  return kmer_word_revcomp;
}

unsigned long long
string_to_word(const char *seq, unsigned int seq_len, unsigned int kmer_length)
{
  unsigned int i;
  unsigned long long kmer_word = 0L;

  for (i = seq_len - kmer_length; i < seq_len; i++) {
    kmer_word <<= 2;
    kmer_word |= get_nucl_val(seq[i]);
  }
  return kmer_word;
}

char **
split_string(char input_line[], char separator, unsigned int *num_chunks)
{
  char **chunks = (char **) malloc(MAX_SPLITS * sizeof(char *));
  char *separator_ptr;
  unsigned int i = 0;
  size_t chunk_len;

  *num_chunks = 0;
  if (chunks == NULL) {
    return NULL;
  }

  while (1) {
    separator_ptr = strchr(input_line, separator);
    /* length of substring to copy, the last one ends at the end of
       input_line */
    chunk_len = separator_ptr ? (size_t) (separator_ptr - input_line) : strlen(input_line);

    /* add substring to the output */
    if (chunk_len > 0) {
      if (i == MAX_SPLITS) {
        free_split_string(chunks, i);
        *num_chunks = MAX_SPLITS + 1;
        return NULL;
      }
      chunks[i] = (char *) malloc(chunk_len + 1);
      if (chunks[i] == NULL) {
        free_split_string(chunks, i);
        return NULL;
      }
      memcpy(chunks[i], input_line, chunk_len);
      chunks[i][chunk_len] = '\0';
      i += 1;
    }
    if (!separator_ptr) {
      break;
    }
    input_line = separator_ptr + 1;
  }
  *num_chunks = i;
  return chunks;
}

void
free_split_string(char **chunks, unsigned int num_chunks)
{
  unsigned int i;
  if (!chunks) {
    return;
  }
  for (i = 0; i < num_chunks; i++) {
    free(chunks[i]);
  }
  free(chunks);
}

void
strip_line_end(char input_line[])
{
  size_t line_len = strlen(input_line);
  if (line_len > 0 && input_line[line_len - 1] == '\n') {
    input_line[line_len - 1] = '\0';
    line_len -= 1;
  }
  if (line_len > 0 && input_line[line_len - 1] == '\r') {
    input_line[line_len - 1] = '\0';
  }
  return;
}
