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

#define FWD 1
#define REV 2
#define BOTH 3

/* The buffer holds the bases whose mask can still change (at most
   MAX_KMER_LENGTH + MAX_NUCL_MASKED) and the line ends between them.
   About half of it is left for the line ends. */
#define MAX_BUFFER_SIZE 10000
#define MAX_KMER_LENGTH 32
/* Most nucleotides masked in 5' direction: the masking window is the
   longest k-mer, so at most that many bases can be masked */
#define MAX_NUCL_MASKED_5P MAX_KMER_LENGTH
/* Most nucleotides masked in 3' direction */
#define MAX_NUCL_MASKED 5000
#define MAX_SPLITS 10

/* char_type in add_char_to_buffer(). MASKED_CHAR is any other character, such
   as N: it is written unchanged, ends the k-mer and counts as a masked base
   on both strands. */
#define NUCLEOTIDE 0
#define WHITESPACE 1
#define MASKED_CHAR 2

#define FLUSH_ALL 1
/* Like FLUSH_ALL, for a full buffer (wi == ri, which otherwise means empty) */
#define FLUSH_FULL_BUFFER 2
#define KEEP_UNCERTAIN_REGION 0

#define DEFAULT_COEF 1.0

/* default formula parameter coefficients */
#define DEFAULT_NLISTS 2
#define DEFAULT_NLIST_PARAMETERS 2
#define DEFAULT_WORD_LEN_1 11
#define DEFAULT_WORD_LEN_2 16
#define DEFAULT_COEF_1 0.1772
#define DEFAULT_COEF_2 0.239
#define DEFAULT_INTERCEPT -4.336

/* default masking parameter values */
#define PRINT_SEQUENCE 1 /* used only for commandline tool */
#define DEFAULT_FAILURE_RATE 0.1
#define DEFAULT_ABS_CUTOFF 0 
#define DEFAULT_MASK_CHAR 'N'
#define DEFAULT_MASKING_DIRECTION both_on_same /* used only for commandline tool */
#define DEFAULT_M5P 1
#define DEFAULT_M3P 0
#define DEFAULT_LIST_FILE_PREFIX (char *)"homo_sapiens"

/* macros for moving forward and backward in masking buffer */
#define TAKE_STEP_BACK(i) \
  (((i) == 0) ? (MAX_BUFFER_SIZE - 1) : ((i) - 1))
  
#define TAKE_STEP_FORWARD(i) \
  (((i) == MAX_BUFFER_SIZE - 1) ? 0 : ((i) + 1))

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
  size_t input_size;
  size_t current_pos;
} input_sequence;

/*
 * output_sequence: A wrapper for output sequence in case the output is given in a 
 * string variable
 */
typedef struct output_sequence {
  char *sequence;
  unsigned int pos;
  
  /* These will be used instead of char *sequence
   * in case of both_separately masking direction */
  char *sequence_fwd;
  char *sequence_rev;
} output_sequence;

/*
 * formula_parameters: All parameters concerning one input k-mer list 
 */
typedef struct formula_parameters {
  /* If the list is created with GenomeTester4, 
   * 210 char should be enough to contain the full list name */
  char list_file_name[210];
  unsigned int oligo_length;
  
  /* binary mask is used for cutting the k-mer into the size of oligo_length */
  unsigned long long binary_mask;
  
  /* number of unique k-mers in the given k-mer list */
  unsigned long long words_in_list;
  
  /* the first record of the list, behind the header of the file */
  const char *word_list;

  /* the whole mapped file and its size in bytes, needed to unmap it */
  const char *pointer;
  size_t size;
  
  /* coefficients of the terms with this list, 0 without the term: mm0, mm1
   * and mm2 for the logarithm of the count with at most 0, 1 and 2
   * mismatches, mm0_2, mm1_2 and mm2_2 for its square */
  double mm0;
  double mm1;
  double mm2;
  double mm0_2;
  double mm1_2;
  double mm2_2;
} formula_parameters;

/*
 * parameters_builder: The lists that are collected while the formula is read.
 * fp_array and used_lists have nslots places, nfp of them are used.
 * used_lists[i] is the name of the list fp_array[i] and belongs to it: free
 * only the array used_lists, and fp_array with delete_formula_parameters().
 */
typedef struct parameters_builder {
  formula_parameters **fp_array;
  double intercept;
  char **used_lists;
  unsigned int nslots;
  unsigned int nfp;
} parameters_builder;

/*
 * masker_parameters: Masker parameters contain all the user specified 
 * (otherwise default) parameter values 
 */
typedef struct masker_parameters {
  /* strand to mask */
  masking_direction mdir;
  
  /* primer failure rate cutoff used in primer design, 
   * potential locations in a sequence for primers with PCR 
   * failure rate over the given cutoff are masked
   *(see function calculate_scores() from masker.c) */
  double failure_rate;
  
  /* absolute value cutoff: masks the k-mers with a count of at least
   * abs_cutoff, without the formula; 0 means not used. Only with one list */
  unsigned int abs_cutoff;
  
  /* number of nucleotides masked at the 3' end of a primer: the last base and
   * those before it (5' direction), and those after it (3' direction) */
  int nucl_masked_in_5p_direction;
  int nucl_masked_in_3p_direction;
  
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
   * rate of a primer; read_and_mask_sequence() takes the length from fp */
  int window_size;
  
  /* number of k-mer lists used in the masking formula */
  unsigned int nlists;
  /* k-mer lists and all their parameters which are used in the masking formula */
  char *list_prefix;
  formula_parameters **fp;
  double formula_intercept;
} masker_parameters;

/*
 * masking_buffer: A ring buffer for the characters that are read but not
 * written yet, because a later k-mer can still mask them. The four arrays
 * have the same index. wi == ri means that the buffer is empty or full.
 */
typedef struct masking_buffer {
  /* the main array containing the characters that are read
   * from the sequence input */
  char buffer[MAX_BUFFER_SIZE];
  
  /* 1 for white space and for other characters that are no bases, such as N;
   * they are written unchanged */
  int non_nucleotide_positions[MAX_BUFFER_SIZE];
  
  /* 1 for a character that is masked on this strand. An N or the like has 1
   * on both strands, white space 0: add_char_to_buffer() tells them apart by
   * it */
  int mask_positions_fwd[MAX_BUFFER_SIZE];
  int mask_positions_rev[MAX_BUFFER_SIZE];
  
  /* indices for reading from the buffer and 
   writing to the buffer */
  unsigned int ri;
  unsigned int wi;
  
  /* index of the first character that a later k-mer can still mask; only the
   * characters before it can be written out. ei - 1 is the leftmost base that
   * the last k-mer can mask, see mask_oligo_region() */
  unsigned int ei;
  
  /* mi indicates the number of nucleotides that are
   * yet to be masked in 3' direction */
  unsigned int mi;
} masking_buffer;

/*
 * oligo_pair: the last bases read as a k-mer of each strand (not a pair of
 * primers), with their scores
 */
typedef struct oligo_pair {
  /* fwd and rev k-mers */
  unsigned long long fwd;
  unsigned long long rev;
  
  /* a k-mer score is a failure rate of such a primer that 
   *contains a given k-mer in its 3' end */
  double score_fwd;
  double score_rev;
  
  /* the count of the k-mer in the list, only set with abs_cutoff */
  unsigned int abs_score;
} oligo_pair;

/*
 * oligo_counts: contains all k-mer frequencies (for both forward and reverse strand) 
 * retrieved from the k-mer lists 
 */
typedef struct oligo_counts {
  unsigned int oligo_length;
  unsigned int count_mm0_fwd;
  unsigned int count_mm1_fwd;
  unsigned int count_mm2_fwd;
  unsigned int count_mm0_rev;
  unsigned int count_mm1_rev;
  unsigned int count_mm2_rev;
} oligo_counts;

/*
 * The functions below append error messages to parse_err. If memory runs out,
 * the message must contain "Memory allocation": masker_main.c, read_boulder.c
 * and libprimer3.cc search for these words to tell it from other errors.
 */

/*
 * Open the input: a file, stdin for NULL, or a string. The string is not
 * copied: free it only after delete_input_sequence(). Return NULL after an
 * error.
 */
input_sequence *create_input_sequence_from_file_name (const char *input_file_name, pr_append_str *parse_err);
input_sequence *create_input_sequence_from_string (char *input_string, pr_append_str *parse_err);
void delete_input_sequence (input_sequence *input_seq);

int get_next_char_from_input (input_sequence *input_seq, unsigned long long *current_pos);

/*
 * Map the k-mer list in a file into memory; all coefficients are 0. The
 * second function builds the file name
 * <kmer_lists_path>/<list_name_prefix>_<word_length>.list. Return NULL after
 * an error.
 */
formula_parameters *create_formula_parameters_from_list_file_name (const char *list_file_name, pr_append_str *parse_err);
formula_parameters *create_formula_parameters_from_list_file_prefix (const char *list_name_prefix, const char *kmer_lists_path, unsigned int word_length, pr_append_str *parse_err);

/*
 * Loads the two lists of the default formula (k-mer lengths 11 and 16) and
 * sets their coefficients. Returns an array of DEFAULT_NLISTS lists for
 * mp->fp, or NULL after an error. The caller sets mp->nlists and
 * mp->formula_intercept.
 */
formula_parameters **create_default_formula_parameters (const char *list_name_prefix, const char *kmer_lists_path, pr_append_str *parse_err);

/*
 * Reads the formula from a text file into pbuilder, which must be empty. A
 * line has the values for add_variable_to_formula_parameters(), separated by
 * spaces or tabs, or only a number, the intercept, for *intercept. The number
 * of terms is added to *nlist_parameters. Returns pbuilder->fp_array: NULL
 * after an error (then with a message) and for a file without a list. The
 * coefficients have a '.' as decimal point and are read with strtod(), so
 * LC_NUMERIC must be "C" (see choose_primers() in libprimer3.h). The k-mer
 * lists themselves are binary and do not depend on it.
 */
formula_parameters **read_formula_parameters_from_file (const char *lists_file_name, unsigned int *nlist_parameters, parameters_builder *pbuilder, double *intercept, pr_append_str *parse_err);

/*
 * Adds a term to the formula in pbuilder and loads its k-mer list if no
 * earlier term uses it. list_values has nvalues strings (at least 1): file
 * name of the list, coefficient (default 1), mismatches (0, 1 or 2, default
 * 0) and "sq" for the square of the logarithm. A second term with the same
 * list, mismatches and square replaces the first. Returns 0, or 1 if the list
 * cannot be used or memory runs out, or 2, 3 or 4 for a wrong value.
 */
int add_variable_to_formula_parameters (char **list_values, unsigned int nvalues, parameters_builder *pbuilder, pr_append_str *parse_err);

/* Frees nlists lists and the array fp itself */
void delete_formula_parameters (formula_parameters **fp, unsigned int nlists);

/*
 * Allocates memory for the output, for mp->print_sequence = 0. seq_len is the
 * length of the whole input; writing does not check it. The result is in
 * sequence or, for both_separately, in sequence_fwd and sequence_rev; to keep
 * it, set the pointer to NULL before delete_output_sequence(). Returns NULL
 * if memory runs out.
 */
output_sequence *create_output_sequence (unsigned long long seq_len, masking_direction mdir, pr_append_str *parse_err);
void delete_output_sequence (output_sequence *output_seq);

void write_header_to_output (output_sequence *output_seq, const char *header_name, size_t header_len, const masker_parameters *mp, pr_append_str *parse_err);

/* Appends a character to the output. c is for stdout, sequence and
   sequence_fwd, c_other only for sequence_rev (both_separately). */
void write_char_to_output (output_sequence *output_seq, char c, char c_other, const masker_parameters *mp, pr_append_str *parse_err);

/*
 * Create or reset an empty buffer. word_length is the length of the longest
 * k-mer plus nucl_masked_in_3p_direction. create_masking_buffer() returns
 * NULL if memory runs out.
 */
masking_buffer *create_masking_buffer (unsigned int word_length, pr_append_str *parse_err);
void initialize_masking_buffer (masking_buffer *mbuffer, unsigned int word_length);
void delete_masking_buffer (masking_buffer *mbuffer);

/*
 * Appends c to the buffer. A full buffer (wi == ri) is not detected: call
 * empty_buffer() before, or the characters in it are lost.
 */
void add_char_to_buffer (char c, masking_buffer *mbuffer, int char_type);

/*
 * Writes the characters of the buffer to the output, the marked ones masked,
 * and removes them. flush_all is KEEP_UNCERTAIN_REGION to stop at ei, from
 * where a later k-mer can still mask, FLUSH_ALL to write everything or, if
 * the buffer is full, FLUSH_FULL_BUFFER.
 */
void empty_buffer (output_sequence *output_seq, const masker_parameters *mp, masking_buffer *mbuffer, int flush_all, pr_append_str *parse_err);

/*
 * Sets the counts in oc for the last fp->oligo_length bases of word:
 * count_mm0 for this k-mer alone, count_mm1 and count_mm2 including the
 * k-mers that differ in up to 1 or 2 bases, with 2 only if both mismatches
 * are of the same kind (A<->C/G<->T, A<->G/C<->T or A<->T/C<->G). Only up to
 * mm mismatches are looked up; the counts above are equal to the one for mm.
 * strand (FWD, REV or BOTH) only selects the fields to set: a list counts a
 * k-mer and its reverse complement together.
 */
void get_oligo_frequencies (oligo_counts *oc, formula_parameters *fp, unsigned long long word, unsigned int mm, int strand);

/*
 * Calculates the failure rate (0 to 1) of a primer whose 3' end is the k-mer
 * h->fwd (score_fwd) or h->rev (score_rev), for the strands in mp->mdir:
 *   x = formula_intercept + the sum of coefficient * ln(count) or
 *       coefficient * ln(count)^2 over the terms of all lists
 *   failure rate = 1 / (1 + exp(-x))
 * With mp->abs_cutoff it only sets h->abs_score, to the count. Both k-mers
 * have word_length bases, the length of the longest list; shorter lists use
 * their last bases. The scores in h must be 0 before the call.
 */
void calculate_scores (oligo_pair *h, const masker_parameters *mp, unsigned int word_length);

/*
 * Scores the k-mer h and, if a score is above the cutoff in mp, marks the 3'
 * end of the primer in mbuffer: the last base of the k-mer for a left primer,
 * the first one for a right primer, and the bases next to it as set in mp.
 * Call it directly after add_char_to_buffer() for the last base of the k-mer,
 * with the scores in h set to 0. debug > 1 prints the scores to stderr.
 */
void mask_oligo_region (oligo_pair *h, const masker_parameters *mp, masking_buffer *mbuffer, unsigned int word_length, int debug);

/*
 * Reads the input to its end and writes it with the masked bases, to stdout
 * if mp->print_sequence is set, otherwise to output_seq. White space is
 * skipped; any other character outside of ALPHABET ends the k-mer. Both are
 * written unchanged, and so are the FASTA headers of a file. debug > 1 prints
 * every character and k-mer to stderr.
 */
void read_and_mask_sequence (input_sequence *input_seq, output_sequence *output_seq, const masker_parameters *mp, pr_append_str *parse_err, int debug);


/* Maps a file into memory, read-only, and sets *size to its length. Returns
   NULL if that fails, with errno ENOMEM if memory runs out. */
const char *mmap_by_filename (const char *filename, size_t *size);

/*
 * A k-mer is stored as a number ("word") with 2 bits for each base, the last
 * base in the lowest bits. The number does not contain the length.
 */

/* Returns the reverse complement of a word with word_length bases */
unsigned long long get_reverse_complement (unsigned long long word, unsigned int word_length);

/* Returns a number with the lowest 2 * word_length bits set; word & mask is
   the word of the last word_length bases */
unsigned long long create_binary_mask (unsigned int word_length);

/* 
 * converts nucleotide character into a 2-bit integer as follows:
 * 'A' -> 0; 'C' -> 1; 'G' -> 2; 'T'/'U' -> 3
 */
unsigned long long get_nucl_value (char nucl);

/*
 * Returns the last word_length characters of s as a word. string_length is
 * the length of s and at least word_length. Characters outside of ALPHABET
 * are not detected there, an N becomes a G.
 */
unsigned long long string_to_word (const char *s, unsigned int string_length, unsigned int word_length);

/* Removes the line end (LF or CR LF) of a line */
void strip_string (char string[]);

/*
 * Splits string at c into at most MAX_SPLITS non-empty fields and sets
 * *nchunks to their number. Returns NULL if memory allocation fails
 * (*nchunks is then 0) or if there are more fields (*nchunks is then
 * MAX_SPLITS + 1). Free the result with free_split_string().
 */
char **split_string (char string[], char c, unsigned int *nchunks);
void free_split_string (char **string_chunks, unsigned int nchunks);


#ifdef __cplusplus
    }
#endif

#endif









