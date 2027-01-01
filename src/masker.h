#ifndef MASKER_H
#define MASKER_H

#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ALPHABET defines which characters are considered as nucleotides */
#define ALPHABET "ACGTUacgtu"

#define STRAND_FWD  1
#define STRAND_REV  2
#define STRAND_BOTH 3

/* The buffer holds the bases whose mask can still change (at most
   MAX_KMER_LENGTH + MAX_NUM_MASKED_3P) and the line ends between them.
   About half of it is left for the line ends. */
#define MAX_BUFFER_SIZE 10000
#define MAX_KMER_LENGTH 32
/* Most nucleotides masked in 5' direction: the masking window is the
   longest k-mer, so at most that many bases can be masked */
#define MAX_NUM_MASKED_5P MAX_KMER_LENGTH
/* Most nucleotides masked in 3' direction */
#define MAX_NUM_MASKED_3P 5000
#define MAX_SPLITS        10

/* char_kind in add_char_to_buffer(). OTHER_CHAR is any other character, such
   as N: it is written unchanged, ends the k-mer and counts as a masked base
   on both strands. */
#define NUCLEOTIDE 0
#define WHITESPACE 1
#define OTHER_CHAR 2

#define FLUSH_ALL 1
/* Like FLUSH_ALL, for a full buffer (write_index == read_index, which
   otherwise means empty) */
#define FLUSH_FULL_BUFFER  2
#define KEEP_UNCERTAIN_REG 0

#define DEFAULT_COEF 1.0

/* default formula parameter coefficients */
#define DEFAULT_NUM_LISTS         2
#define DEFAULT_NUM_TERMS         2
#define DEFAULT_KMER_LENGTH_1     11
#define DEFAULT_KMER_LENGTH_2     16
#define DEFAULT_COEF_1            0.1772
#define DEFAULT_COEF_2            0.239
#define DEFAULT_FORMULA_INTERCEPT -4.336

/* default masking parameter values */
#define PRINT_SEQUENCE              1 /* used only for commandline tool */
#define DEFAULT_FAILURE_RATE_CUTOFF 0.1
#define DEFAULT_KMER_COUNT_CUTOFF   0
#define DEFAULT_MASKING_CHAR        'N'
#define DEFAULT_MASKING_DIRECTION   both_on_same /* used only for commandline tool */
#define DEFAULT_NUM_MASKED_5P       1
#define DEFAULT_NUM_MASKED_3P       0
#define DEFAULT_LIST_PREFIX         (char *) "homo_sapiens"

/* macros for moving forward and backward in masking buffer */
#define TAKE_STEP_BACK(i) (((i) == 0) ? (MAX_BUFFER_SIZE - 1) : ((i) - 1))

#define TAKE_STEP_FORWARD(i) (((i) == MAX_BUFFER_SIZE - 1) ? 0 : ((i) + 1))

struct pr_append_str;

/*
 * masking_direction: One can mask the forward, reverse or both strands.
 * both_on_same outputs one sequence that contains masked nucleotides according to both strands.
 * both_separately outputs two masked sequences separately.
 */
typedef enum masking_direction {
  both_on_same = 0,
  both_separately = 1,
  fwd = 2,
  rev = 3
} masking_direction;

/*
 * input_sequence: A wrapper for input sequence. Input can be either a stream or a
 * string variable
 */
typedef struct input_sequence {
  FILE *sequence_file;
  const char *sequence_string;
  size_t seq_len;
  size_t read_pos;
} input_sequence;

/*
 * output_sequence: A wrapper for output sequence in case the output is given in a
 * string variable
 */
typedef struct output_sequence {
  char *masked_seq;
  unsigned int write_pos;

  /* These will be used instead of char *masked_seq
   * in case of both_separately masking direction */
  char *masked_seq_fwd;
  char *masked_seq_rev;
} output_sequence;

/*
 * kmer_list: All parameters concerning one input k-mer list
 */
typedef struct kmer_list {
  /* If the list is created with GenomeTester4,
   * 210 char should be enough to contain the full list name */
  char list_file_name[210];
  unsigned int kmer_length;

  /* binary mask is used for cutting the k-mer into the size of kmer_length */
  unsigned long long binary_mask;

  /* number of unique k-mers in the given k-mer list */
  unsigned long long num_kmers;

  /* the first record of the list, behind the header of the file */
  const char *kmer_records;

  /* the whole mapped file and its size in bytes, needed to unmap it */
  const char *mapped_data;
  size_t mapped_size;

  /* coefficients of the terms with this list, 0 without the term:
   * coefficient_mm0, coefficient_mm1 and coefficient_mm2 for the logarithm of
   * the count with at most 0, 1 and 2 mismatches, coefficient_mm0_squared,
   * coefficient_mm1_squared and coefficient_mm2_squared for its square */
  double coefficient_mm0;
  double coefficient_mm1;
  double coefficient_mm2;
  double coefficient_mm0_squared;
  double coefficient_mm1_squared;
  double coefficient_mm2_squared;
} kmer_list;

/*
 * parameters_builder: The lists that are collected while the formula is read.
 * kmer_lists and list_file_names have storage_size places, num_lists of them
 * are used. list_file_names[i] is the name of the list kmer_lists[i] and
 * belongs to it: free only the array list_file_names, and kmer_lists with
 * delete_kmer_lists().
 */
typedef struct parameters_builder {
  kmer_list **kmer_lists;
  double formula_intercept;
  char **list_file_names;
  unsigned int storage_size;
  unsigned int num_lists;
} parameters_builder;

/*
 * masker_parameters: Masker parameters contain all the user specified
 * (otherwise default) parameter values
 */
typedef struct masker_parameters {
  /* strand to mask */
  enum masking_direction masking_direction;

  /* primer failure rate cutoff used in primer design,
   * potential locations in a sequence for primers with PCR
   * failure rate over the given cutoff are masked
   *(see function calculate_failure_rates() from masker.c) */
  double failure_rate_cutoff;

  /* absolute value cutoff: masks the k-mers with a count of at least
   * kmer_count_cutoff, without the formula; 0 means not used. Only with one
   * list */
  unsigned int kmer_count_cutoff;

  /* number of nucleotides masked at the 3' end of a primer: the last base and
   * those before it (5' direction), and those after it (3' direction) */
  int num_masked_5p;
  int num_masked_3p;

  /* If masker is used as a separate application then always print_sequence=1,
   * i.e the output is sent to stdout.
   * If print_sequence=0 the output is written in a string variable and can be forwarded
   * to the next function */
  int print_sequence;

  /* if do_soft_masking=1, masked nucleotides are converted to lower-case, else
   * masked nucleotides are converted to masking_char ('N' by default) */
  int do_soft_masking;
  char masking_char;

  /* length of the longest k-mer. Only libprimer3.cc uses it, for the failure
   * rate of a primer; read_and_mask_sequence() takes the length from
   * kmer_lists */
  int window_size;

  /* number of k-mer lists used in the masking formula */
  unsigned int num_lists;
  /* k-mer lists and all their parameters which are used in the masking formula */
  char *list_prefix;
  kmer_list **kmer_lists;
  double formula_intercept;
} masker_parameters;

/*
 * masking_buffer: A ring buffer for the characters that are read but not
 * written yet, because a later k-mer can still mask them. The four arrays
 * have the same index. write_index == read_index means that the buffer is empty
 * or full.
 */
typedef struct masking_buffer {
  /* the main array containing the characters that are read
   * from the sequence input */
  char buffer[MAX_BUFFER_SIZE];

  /* 1 for white space and for other characters that are no bases, such as N;
   * they are written unchanged */
  int is_non_nucleotide[MAX_BUFFER_SIZE];

  /* 1 for a character that is masked on this strand. An N or the like has 1
   * on both strands, white space 0: add_char_to_buffer() tells them apart by
   * it */
  int is_masked_fwd[MAX_BUFFER_SIZE];
  int is_masked_rev[MAX_BUFFER_SIZE];

  /* indices for reading from the buffer and
   writing to the buffer */
  unsigned int read_index;
  unsigned int write_index;

  /* index of the first character that a later k-mer can still mask; only the
   * characters before it can be written out. keep_index - 1 is the leftmost
   * base that the last k-mer can mask, see mask_kmer_reg() */
  unsigned int keep_index;

  /* num_to_mask_3p indicates the number of nucleotides that are
   * yet to be masked in 3' direction */
  unsigned int num_to_mask_3p;
} masking_buffer;

/*
 * kmer_pair: the last bases read as a k-mer of each strand (not a pair of
 * primers), with their scores
 */
typedef struct kmer_pair {
  /* the k-mer and its reverse complement */
  unsigned long long kmer_word_fwd;
  unsigned long long kmer_word_rev;

  /* a k-mer score is a failure rate of such a primer that
   *contains a given k-mer in its 3' end */
  double failure_rate_fwd;
  double failure_rate_rev;

  /* the count of the k-mer in the list, only set with kmer_count_cutoff */
  unsigned int kmer_count;
} kmer_pair;

/*
 * kmer_counts: contains all k-mer frequencies (for both forward and reverse
 * strand) retrieved from the k-mer lists
 */
typedef struct kmer_counts {
  unsigned int kmer_length;
  unsigned int count_mm0_fwd;
  unsigned int count_mm1_fwd;
  unsigned int count_mm2_fwd;
  unsigned int count_mm0_rev;
  unsigned int count_mm1_rev;
  unsigned int count_mm2_rev;
} kmer_counts;

/*
 * The functions below append error messages to error_text. If memory runs out,
 * the message must contain "Memory allocation": masker_main.c, read_boulder.c
 * and libprimer3.cc search for these words to tell it from other errors.
 */

/*
 * Open the input: a file, stdin for NULL, or a string. The string is not
 * copied: free it only after delete_input_sequence(). Return NULL after an
 * error.
 */
input_sequence *create_input_sequence_from_file_name(const char *sequence_file_name,
                                                     pr_append_str *error_text);
input_sequence *create_input_sequence_from_string(char *seq, pr_append_str *error_text);
void delete_input_sequence(input_sequence *input_seq);

int get_next_char_from_input(input_sequence *input_seq, unsigned long long *current_pos);

/*
 * Map the k-mer list in a file into memory; all coefficients are 0. The
 * second function builds the file name
 * <kmer_lists_path>/<list_prefix>_<kmer_length>.list. Return NULL after
 * an error.
 */
kmer_list *create_kmer_list_from_file_name(const char *list_file_name, pr_append_str *error_text);
kmer_list *create_kmer_list_from_prefix(const char *list_prefix, const char *kmer_lists_path,
                                        unsigned int kmer_length, pr_append_str *error_text);

/*
 * Loads the two lists of the default formula (k-mer lengths 11 and 16) and
 * sets their coefficients. Returns an array of DEFAULT_NUM_LISTS lists for
 * mp->kmer_lists, or NULL after an error. The caller sets mp->num_lists and
 * mp->formula_intercept.
 */
kmer_list **create_default_kmer_lists(const char *list_prefix, const char *kmer_lists_path,
                                      pr_append_str *error_text);

/*
 * Reads the formula from a text file into parameters_builder, which must be
 * empty. A line has the values for add_term_to_formula(), separated by spaces
 * or tabs, or only a number, the intercept, for *formula_intercept. The number
 * of terms is added to *num_terms. Returns parameters_builder->kmer_lists: NULL
 * after an error (then with a message) and for a file without a list. The
 * coefficients have a '.' as decimal point and are read with strtod(), so
 * LC_NUMERIC must be "C" (see choose_primers() in libprimer3.h). The k-mer
 * lists themselves are binary and do not depend on it.
 */
kmer_list **read_formula_from_file(const char *lists_file_name, unsigned int *num_terms,
                                   parameters_builder *parameters_builder,
                                   double *formula_intercept, pr_append_str *error_text);

/*
 * Adds a term to the formula in parameters_builder and loads its k-mer list if
 * no earlier term uses it. term_vals has num_vals strings (at least 1): file
 * name of the list, coefficient (default 1), mismatches (0, 1 or 2, default 0)
 * and "sq" for the square of the logarithm. A second term with the same list,
 * mismatches and square replaces the first. Returns 0, or 1 if the list cannot
 * be used or memory runs out, or 2, 3 or 4 for a wrong value.
 */
int add_term_to_formula(char **term_vals, unsigned int num_vals,
                        parameters_builder *parameters_builder, pr_append_str *error_text);

/* Frees num_lists lists and the array kmer_lists itself */
void delete_kmer_lists(kmer_list **kmer_lists, unsigned int num_lists);

/*
 * Allocates memory for the output, for mp->print_sequence = 0. seq_len is the
 * length of the whole input; writing does not check it. The result is in
 * masked_seq or, for both_separately, in masked_seq_fwd and masked_seq_rev; to
 * keep it, set the pointer to NULL before delete_output_sequence(). Returns
 * NULL if memory runs out.
 */
output_sequence *create_output_sequence(unsigned long long seq_len,
                                        masking_direction masking_direction,
                                        pr_append_str *error_text);
void delete_output_sequence(output_sequence *output_seq);

void write_header_to_output(output_sequence *output_seq, const char *fasta_header,
                            size_t fasta_header_len, const masker_parameters *mp,
                            pr_append_str *error_text);

/* Appends a character to the output. char_fwd is for stdout, masked_seq and
   masked_seq_fwd, char_rev only for masked_seq_rev (both_separately). */
void write_char_to_output(output_sequence *output_seq, char char_fwd, char char_rev,
                          const masker_parameters *mp, pr_append_str *error_text);

/*
 * Create or reset an empty buffer. mask_reg_length is the length of the longest
 * k-mer plus num_masked_3p. create_masking_buffer() returns
 * NULL if memory runs out.
 */
masking_buffer *create_masking_buffer(unsigned int mask_reg_length, pr_append_str *error_text);
void initialize_masking_buffer(masking_buffer *masking_buffer, unsigned int mask_reg_length);
void delete_masking_buffer(masking_buffer *masking_buffer);

/*
 * Appends new_char to the buffer. A full buffer (write_index == read_index) is
 * not detected: call write_buffer() before, or the characters in it are lost.
 */
void add_char_to_buffer(char new_char, masking_buffer *masking_buffer, int char_kind);

/*
 * Writes the characters of the buffer to the output, the marked ones masked,
 * and removes them. flush_mode is KEEP_UNCERTAIN_REG to stop at keep_index,
 * from where a later k-mer can still mask, FLUSH_ALL to write everything or, if
 * the buffer is full, FLUSH_FULL_BUFFER.
 */
void write_buffer(output_sequence *output_seq, const masker_parameters *mp,
                  masking_buffer *masking_buffer, int flush_mode, pr_append_str *error_text);

/*
 * Sets the counts in kmer_counts for the last kmer_list->kmer_length bases of
 * kmer_word: count_mm0 for this k-mer alone, count_mm1 and count_mm2 including
 * the k-mers that differ in up to 1 or 2 bases, with 2 only if both mismatches
 * are of the same kind (A<->C/G<->T, A<->G/C<->T or A<->T/C<->G). Only up to
 * max_mismatches mismatches are looked up; the counts above are equal to the
 * one for max_mismatches. strand (STRAND_FWD, STRAND_REV or STRAND_BOTH) only
 * selects the fields to set: a list counts a k-mer and its reverse complement
 * together.
 */
void get_kmer_counts(kmer_counts *kmer_counts, kmer_list *kmer_list, unsigned long long kmer_word,
                     unsigned int max_mismatches, int strand);

/*
 * Calculates the failure rate (0 to 1) of a primer whose 3' end is the k-mer
 * kmer_pair->kmer_word_fwd (failure_rate_fwd) or kmer_pair->kmer_word_rev
 * (failure_rate_rev), for the strands in mp->masking_direction:
 *   x = formula_intercept + the sum of coefficient * ln(count) or
 *       coefficient * ln(count)^2 over the terms of all lists
 *   failure rate = 1 / (1 + exp(-x))
 * With mp->kmer_count_cutoff it only sets kmer_pair->kmer_count, to the count.
 * Both k-mers have window_size bases, the length of the longest list; shorter
 * lists use their last bases. The scores in kmer_pair must be 0 before the
 * call.
 */
void calculate_failure_rates(kmer_pair *kmer_pair, const masker_parameters *mp,
                             unsigned int window_size);

/*
 * Scores the k-mer kmer_pair and, if a score is above the cutoff in mp, marks
 * the 3' end of the primer in masking_buffer: the last base of the k-mer for a
 * left primer, the first one for a right primer, and the bases next to it as
 * set in mp. Call it directly after add_char_to_buffer() for the last base of
 * the k-mer, with the scores in kmer_pair set to 0. debug_level > 1 prints the
 * scores to stderr.
 */
void mask_kmer_reg(kmer_pair *kmer_pair, const masker_parameters *mp,
                   masking_buffer *masking_buffer, unsigned int window_size, int debug_level);

/*
 * Reads the input to its end and writes it with the masked bases, to stdout
 * if mp->print_sequence is set, otherwise to output_seq. White space is
 * skipped; any other character outside of ALPHABET ends the k-mer. Both are
 * written unchanged, and so are the FASTA headers of a file. debug_level > 1
 * prints every character and k-mer to stderr.
 */
void read_and_mask_sequence(input_sequence *input_seq, output_sequence *output_seq,
                            const masker_parameters *mp, pr_append_str *error_text,
                            int debug_level);

/* Maps a file into memory, read-only, and sets *mapped_size to its length.
   Returns NULL if that fails, with errno ENOMEM if memory runs out. */
const char *map_list_file(const char *list_file_name, size_t *mapped_size);

/*
 * A k-mer is stored as a number ("word") with 2 bits for each base, the last
 * base in the lowest bits. The number does not contain the length.
 */

/* Returns the reverse complement of a word with kmer_length bases */
unsigned long long get_reverse_complement(unsigned long long kmer_word, unsigned int kmer_length);

/* Returns a number with the lowest 2 * kmer_length bits set; word & mask is
   the word of the last kmer_length bases */
unsigned long long create_binary_mask(unsigned int kmer_length);

/*
 * converts nucleotide character into a 2-bit integer as follows:
 * 'A' -> 0; 'C' -> 1; 'G' -> 2; 'T'/'U' -> 3
 */
unsigned long long get_nucl_val(char base);

/*
 * Returns the last kmer_length characters of seq as a word. seq_len is
 * the length of seq and at least kmer_length. Characters outside of ALPHABET
 * are not detected there, an N becomes a G.
 */
unsigned long long string_to_word(const char *seq, unsigned int seq_len, unsigned int kmer_length);

/* Removes the line end (LF or CR LF) of a line */
void strip_line_end(char input_line[]);

/*
 * Splits input_line at separator into at most MAX_SPLITS non-empty fields and
 * sets *num_chunks to their number. Returns NULL if memory allocation fails
 * (*num_chunks is then 0) or if there are more fields (*num_chunks is then
 * MAX_SPLITS + 1). Free the result with free_split_string().
 */
char **split_string(char input_line[], char separator, unsigned int *num_chunks);
void free_split_string(char **chunks, unsigned int num_chunks);

#ifdef __cplusplus
}
#endif

#endif
