/* Test of the input and output without a file (see read_boulder.h and
   print_boulder.h): sets tags with p3_begin_record(), p3_set_tag() and
   p3_end_record(), gets the results with p3_output_tags() and
   p3_get_boulder_text(), runs records with p3_run_record() and prints what
   the functions return and store.
   set_tag_test.pl compares the output with set_tag_output.

   Copyright (c) 2026-2027 Andreas Untergasser
   This file is part of primer3 and is distributed under the terms of
   the GNU General Public License, version 2 or (at your option) any
   later version.  See the file LICENSE in the source distribution. */

#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "read_boulder.h"
#include "print_boulder.h"

/* The strings are constants, so the test crashes if a function writes
   into one of them */
typedef struct tag_value {
  const char *tag;
  const char *value;
} tag_value;

#define TEMPLATE \
  "GCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCCTACATTTTAGCATCAGTGAGTACAGCATGCTTACTGGAAG" \
  "AGAGGGTCATGCAACAGATTAGGAGGTAAGTTTGCAAAGGCAGGCTAAGGAGGAGACGCACTGAATGCCATGGTAAGA" \
  "ACTCTGGACATAAAAATATTGGAAGTTGTTGAGCAAGTNAAAAAAATGTTTGGAAGTGTTACTTTAGCAATGGCAAG" \
  "ATGATAGTATGGAATAGATTGGCAGAATGAAGGCAAAATGATTAGACATATTGCATTAAGGTAAAAAATGATAACTG"

static pr_append_str fatal_err, nonfatal_err;

static void
fail(const char *message)
{
  printf("%s\n", message);
  exit(EXIT_FAILURE);
}

static p3_global_settings *
new_settings(void)
{
  p3_global_settings *pa = p3_create_global_settings();

  if (NULL == pa) {
    fail("out of memory");
  }
  return pa;
}

static seq_args *
new_sequence(void)
{
  seq_args *sa = create_seq_arg();

  if (NULL == sa) {
    fail("out of memory");
  }
  return sa;
}

/* Set the tags up to the first NULL as one record and print the result of
   each call. Returns that of p3_end_record(). */
static int
set_record(p3_global_settings *pa, seq_args *sa, const tag_value *tags)
{
  p3_record_state *rec;
  int i, status;

  pr_set_empty(&fatal_err);
  pr_set_empty(&nonfatal_err);
  rec = p3_begin_record(pa, sa, &fatal_err, &nonfatal_err);
  for (i = 0; tags[i].tag != NULL; i++) {
    status = p3_set_tag(rec, tags[i].tag, tags[i].value);
    printf("%d  %s=%.40s\n", status, tags[i].tag, tags[i].value);
  }
  status = p3_end_record(rec);
  printf("%d  end of record\n", status);
  if (!pr_is_empty(&fatal_err)) {
    printf("fatal: %s\n", pr_append_str_chars(&fatal_err));
  }
  if (!pr_is_empty(&nonfatal_err)) {
    printf("nonfatal: %s\n", pr_append_str_chars(&nonfatal_err));
  }
  p3_destroy_record(rec);
  return status;
}

static void
print_picking_flags(const char *when, const p3_global_settings *pa)
{
  printf("%s: left %d, right %d, internal %d\n", when, pa->pick_left_primer,
         pa->pick_right_primer, pa->pick_internal_oligo);
}

/* Right values are stored, and the functions do not write into them */
static void
test_values(void)
{
  static const tag_value tags[] = {
    { "SEQUENCE_ID", "a=b" },
    { "SEQUENCE_TARGET", "37,21 80,5" },
    { "SEQUENCE_QUALITY", "10 20 30" },
    { "SEQUENCE_OVERLAP_JUNCTION_LIST", "50 60" },
    { "SEQUENCE_PRIMER_PAIR_OK_REGION_LIST", "1,20,60,20 ; ,,70,9" },
    { "SEQUENCE_START_CODON_SEQUENCE", "gtg" },
    { "PRIMER_OPT_SIZE", "21" },
    { "PRIMER_OPT_TM", "59.5" },
    { "PRIMER_PRODUCT_SIZE_RANGE", "\"80-120 100-200\" ignored" },
    { "PRIMER_EXPLAIN_FLAG", "2" },
    { "P3_FILE_FLAG", "1" },
    { "P3_COMMENT", "ignored" },
    { NULL, NULL }
  };
  p3_global_settings *pa = new_settings();
  seq_args *sa = new_sequence();

  printf("--- values\n");
  set_record(pa, sa, tags);
  printf("id %s, targets %d, qualities %d, junctions %d, ok regions %d, "
         "start codon %.3s\n", sa->sequence_name, sa->tar2.count,
         sa->n_quality, sa->primer_overlap_junctions_count,
         sa->ok_regions.count, sa->start_codon_seq);
  printf("size %d, Tm %.1f, ranges %d: %d-%d %d-%d, explain %d, file %d\n",
         pa->p_args.opt_size, pa->p_args.opt_tm, pa->num_intervals,
         pa->pr_min[0], pa->pr_max[0], pa->pr_min[1], pa->pr_max[1],
         pa->explain_flag, pa->file_flag);
  destroy_seq_args(sa);
  p3_destroy_global_settings(pa);
}

/* Unknown tags and wrong values are reported */
static void
test_errors(void)
{
  static const tag_value wrong_tags[] = {
    { "PRIMER_NO_SUCH_TAG", "1" },
    { "primer_opt_size", "20" },
    { "", "" },
    { "SEQUENCE_ID", "x" },
    { "SEQUENCE_ID", "y" },
    { "SEQUENCE_TARGET", "x" },
    { "PRIMER_OPT_SIZE", "abc" },
    { "PRIMER_PICK_ANYWAY", "2" },
    { "PRIMER_PRODUCT_SIZE_RANGE", "\"80-120" },
    { "PRIMER_OPT_TM", "60.0" },
    { NULL, NULL }
  };
  /* These are found only at the end of the record */
  static const tag_value wrong_end[] = {
    { "PRIMER_TASK", "no_such_task" },
    { "PRIMER_MISPRIMING_LIBRARY", "no_such_file" },
    { NULL, NULL }
  };
  p3_global_settings *pa = new_settings();
  seq_args *sa = new_sequence();

  printf("--- unknown tags and wrong values\n");
  set_record(pa, sa, wrong_tags);
  destroy_seq_args(sa);

  printf("--- errors at the end of the record\n");
  sa = new_sequence();
  set_record(pa, sa, wrong_end);
  destroy_seq_args(sa);
  p3_destroy_global_settings(pa);
}

/* p3_begin_record() returns NULL if memory runs out */
static void
test_null(void)
{
  p3_global_settings *pa = new_settings();
  seq_args *sa = new_sequence();
  p3_record_state *rec;

  printf("--- NULL\n");
  printf("%d  tag without a record\n", p3_set_tag(NULL, "SEQUENCE_ID", "x"));
  printf("%d  end without a record\n", p3_end_record(NULL));
  p3_destroy_record(NULL);

  pr_set_empty(&fatal_err);
  pr_set_empty(&nonfatal_err);
  rec = p3_begin_record(pa, sa, &fatal_err, &nonfatal_err);
  printf("%d  no tag\n", p3_set_tag(rec, NULL, "1"));
  printf("%d  no value\n", p3_set_tag(rec, "SEQUENCE_ID", NULL));
  printf("%d  end of record\n", p3_end_record(rec));
  p3_destroy_record(rec);
  destroy_seq_args(sa);
  p3_destroy_global_settings(pa);
}

/* check_primers sets the picking flags for its record only, and never
   those of other settings */
static void
test_check_primers(void)
{
  static const tag_value check[] = {
    { "PRIMER_TASK", "check_primers" },
    { "PRIMER_PICK_RIGHT_PRIMER", "0" },
    { "SEQUENCE_INTERNAL_OLIGO", "ACGTACGTACGTACGTACGT" },
    { NULL, NULL }
  };
  static const tag_value generic[] = {
    { "PRIMER_TASK", "generic" },
    { NULL, NULL }
  };
  p3_global_settings *pa = new_settings();
  p3_global_settings *other = new_settings();
  seq_args *sa = new_sequence();

  printf("--- check_primers\n");
  set_record(pa, sa, check);
  print_picking_flags("during check_primers", pa);
  destroy_seq_args(sa);

  sa = new_sequence();
  set_record(other, sa, generic);
  print_picking_flags("other settings", other);
  destroy_seq_args(sa);

  sa = new_sequence();
  set_record(pa, sa, generic);
  print_picking_flags("next record", pa);
  destroy_seq_args(sa);
  p3_destroy_global_settings(other);
  p3_destroy_global_settings(pa);
}

static void
print_pairs(const seq_args *sa, const p3retval *retval)
{
  const pair_array_t *pairs = p3_get_rv_best_pairs(retval);
  int i;

  for (i = 0; i < pairs->num_pairs; i++) {
    printf("left %d,%d %s\n", pairs->pairs[i].left->start,
           pairs->pairs[i].left->length,
           pr_oligo_sequence(sa, pairs->pairs[i].left));
    printf("right %d,%d %s\n", pairs->pairs[i].right->start,
           pairs->pairs[i].right->length,
           pr_oligo_rev_c_sequence(sa, pairs->pairs[i].right));
  }
}

/* The whole way from tags to primers */
static void
test_primers(void)
{
  static const tag_value tags[] = {
    { "SEQUENCE_TEMPLATE", TEMPLATE },
    { "PRIMER_PRODUCT_SIZE_RANGE", "100-250" },
    { "PRIMER_NUM_RETURN", "1" },
    { NULL, NULL }
  };
  p3_global_settings *pa = new_settings();
  seq_args *sa = new_sequence();
  p3retval *retval;

  printf("--- primers\n");
  if (set_record(pa, sa, tags) != P3_EXIT_OK) {
    fail("the record was not accepted");
  }
  retval = choose_primers(pa, sa);
  if (NULL == retval) {
    fail("out of memory");
  }
  print_pairs(sa, retval);
  destroy_p3retval(retval);
  destroy_seq_args(sa);
  p3_destroy_global_settings(pa);
}

/* ============================================================ */
/* Output                                                       */
/* ============================================================ */

/* The output that the functions below expect: next_line points into the
   text of p3_get_boulder_text() */
typedef struct expected_output {
  const char *next_line;
  int texts, integers, numbers, positions, library_hits;
  int differences;
  int not_rounded;   /* 1 if a number has more digits than its text */
} expected_output;

/* Compare a tag and its value with the next line. The parts of the tag are
   joined as a program would do it that needs the names in the manual. */
static int
compare_line(expected_output *expected, const char *group, int number,
             const char *field, const char *value)
{
  char line[2000];
  size_t length;

  if (number == P3_NO_NUMBER) {
    snprintf(line, sizeof(line), "%s=%s\n", group, value);
  } else if (field[0] == '\0') {
    snprintf(line, sizeof(line), "%s_%d=%s\n", group, number, value);
  } else {
    snprintf(line, sizeof(line), "%s_%d_%s=%s\n", group, number, field,
             value);
  }
  length = strlen(line);
  if (strncmp(expected->next_line, line, length) != 0) {
    printf("different: %s", line);
    expected->differences++;
    return 1;
  }
  expected->next_line += length;
  return 0;
}

static int
compare_text(void *context, const char *group, int number,
             const char *field, const char *text)
{
  expected_output *expected = (expected_output *) context;

  expected->texts++;
  return compare_line(expected, group, number, field, text);
}

static int
compare_integer(void *context, const char *group, int number,
                const char *field, int value)
{
  expected_output *expected = (expected_output *) context;
  char text[50];

  expected->integers++;
  snprintf(text, sizeof(text), "%d", value);
  return compare_line(expected, group, number, field, text);
}

static int
compare_number(void *context, const char *group, int number,
               const char *field, double value)
{
  expected_output *expected = (expected_output *) context;
  const char *digit = strchr(expected->next_line, '.');
  char text[400];
  int decimals = 0;

  expected->numbers++;
  /* Round to as many decimals as the expected line has */
  if (digit != NULL) {
    for (digit++; isdigit((unsigned char) *digit); digit++) {
      decimals++;
    }
  }
  snprintf(text, sizeof(text), "%.*f", decimals, value);
  if (atof(text) != value) {
    expected->not_rounded = 1;
  }
  return compare_line(expected, group, number, field, text);
}

static int
compare_position(void *context, const char *group, int number,
                 const char *field, int start, int length)
{
  expected_output *expected = (expected_output *) context;
  char text[50];

  expected->positions++;
  snprintf(text, sizeof(text), "%d,%d", start, length);
  return compare_line(expected, group, number, field, text);
}

static int
compare_library_hit(void *context, const char *group, int number,
                    const char *field, double score, const char *name)
{
  expected_output *expected = (expected_output *) context;
  char text[500];

  expected->library_hits++;
  snprintf(text, sizeof(text), "%.2f, %s", score, name);
  return compare_line(expected, group, number, field, text);
}

/* Get the output with functions and compare it with text */
static void
compare_output(const char *title, const p3_output_functions *functions,
               const char *text, const p3_global_settings *pa,
               const seq_args *sa, const p3retval *retval)
{
  expected_output expected = {NULL, 0, 0, 0, 0, 0, 0, 0};
  int status;

  expected.next_line = text;
  status = p3_output_tags(pa, sa, retval, functions, &expected);
  if (strcmp(expected.next_line, "=\n") != 0) {
    printf("tags are missing before: %.40s\n", expected.next_line);
  }
  printf("%d  %s: %d text, %d integer, %d number, %d position, "
         "%d library_hit, %d different, more digits %d\n", status, title,
         expected.texts, expected.integers, expected.numbers,
         expected.positions, expected.library_hits, expected.differences,
         expected.not_rounded);
}

/* Print the output as text and compare it with what the functions get */
static void
check_output(const p3_global_settings *pa, const seq_args *sa,
             const p3retval *retval)
{
  static const p3_output_functions only_text = {
    compare_text, NULL, NULL, NULL, NULL
  };
  static const p3_output_functions all_types = {
    compare_text, compare_integer, compare_number, compare_position,
    compare_library_hit
  };
  char *text = p3_get_boulder_text(pa, sa, retval);

  if (NULL == text) {
    fail("out of memory");
  }
  printf("%d  error code of the result\n", p3_get_rv_error_code(retval));
  printf("%s", text);
  compare_output("only text", &only_text, text, pa, sa, retval);
  compare_output("all types", &all_types, text, pa, sa, retval);
  free(text);
}

/* Stops the output with the third tag. -1 is what functions in Python
   extensions return for an error. */
static int
stop_at_third_tag(void *context, const char *group, int number,
                  const char *field, const char *text)
{
  int *count = (int *) context;

  (*count)++;
  if (*count == 3) {
    return -1;
  }
  return 0;
}

/* Output that stops early, and calls with NULL */
static void
test_stop_and_null(const p3_global_settings *pa, const seq_args *sa,
                   const p3retval *retval)
{
  p3_output_functions functions = {
    stop_at_third_tag, NULL, NULL, NULL, NULL
  };
  int count = 0;
  int status;

  printf("--- output that stops early, and NULL\n");
  status = p3_output_tags(pa, sa, retval, &functions, &count);
  printf("%d  stopped after %d tags\n", status, count);
  printf("%d  no settings\n",
         p3_output_tags(NULL, sa, retval, &functions, &count));
  printf("%d  no sequence\n",
         p3_output_tags(pa, NULL, retval, &functions, &count));
  printf("%d  no result\n",
         p3_output_tags(pa, sa, NULL, &functions, &count));
  printf("%d  no functions\n",
         p3_output_tags(pa, sa, retval, NULL, &count));
  functions.text = NULL;
  printf("%d  no function for text\n",
         p3_output_tags(pa, sa, retval, &functions, &count));
  printf("%d  error code without a result\n", p3_get_rv_error_code(NULL));
  printf("%d  text without a result is NULL\n",
         p3_get_boulder_text(pa, sa, NULL) == NULL);
}

/* A pair with a tag of each type */
static void
test_output_pairs(void)
{
  static const tag_value tags[] = {
    { "SEQUENCE_TEMPLATE", TEMPLATE },
    { "PRIMER_PRODUCT_SIZE_RANGE", "100-250" },
    { "PRIMER_NUM_RETURN", "1" },
    { "PRIMER_PICK_INTERNAL_OLIGO", "1" },
    { "PRIMER_MISPRIMING_LIBRARY", "not_for_production.lib" },
    { "PRIMER_INTERNAL_MISHYB_LIBRARY", "not_for_production.lib" },
    { "PRIMER_SECONDARY_STRUCTURE_ALIGNMENT", "1" },
    { NULL, NULL }
  };
  p3_global_settings *pa = new_settings();
  seq_args *sa = new_sequence();
  p3retval *retval;

  printf("--- output of a pair\n");
  if (set_record(pa, sa, tags) != P3_EXIT_OK) {
    fail("the record was not accepted");
  }
  retval = choose_primers(pa, sa);
  if (NULL == retval) {
    fail("out of memory");
  }
  check_output(pa, sa, retval);
  test_stop_and_null(pa, sa, retval);
  destroy_p3retval(retval);
  destroy_seq_args(sa);
  p3_destroy_global_settings(pa);
}

/* Lists instead of pairs, with quality values, and an error */
static void
test_output_lists(void)
{
  static const tag_value lists[] = {
    { "SEQUENCE_TEMPLATE", "AGCCTTCCCACTAACCCAGTCAATTCACTTAA" },
    { "SEQUENCE_QUALITY", "40 41 42 43 44 45 46 47 48 49 50 51 52 53 54 55 "
      "40 41 42 43 44 45 46 47 48 49 50 51 52 53 54 55" },
    { "PRIMER_TASK", "pick_primer_list" },
    { "PRIMER_PICK_INTERNAL_OLIGO", "1" },
    { "PRIMER_NUM_RETURN", "2" },
    { NULL, NULL }
  };
  static const tag_value wrong_target[] = {
    { "SEQUENCE_TEMPLATE", "AGCCTTCCCACTAACCCAGTCAATTCACTTAA" },
    { "SEQUENCE_TARGET", "100,5" },
    { NULL, NULL }
  };
  p3_global_settings *pa = new_settings();
  seq_args *sa = new_sequence();
  p3retval *retval;

  printf("--- output of lists\n");
  set_record(pa, sa, lists);
  retval = choose_primers(pa, sa);
  check_output(pa, sa, retval);
  destroy_p3retval(retval);
  destroy_seq_args(sa);

  printf("--- output of an error\n");
  sa = new_sequence();
  set_record(pa, sa, wrong_target);
  retval = choose_primers(pa, sa);
  check_output(pa, sa, retval);

  printf("--- the functions that print\n");
  printf("%d  print_boulder()\n", print_boulder(pa, sa, retval, 1));
  printf("%d  print_boulder_warning()\n", print_boulder_warning("text"));
  printf("%d  print_boulder_error()\n", print_boulder_error("text"));
  destroy_p3retval(retval);
  destroy_seq_args(sa);
  p3_destroy_global_settings(pa);
}

/* ============================================================ */
/* One record with one function                                 */
/* ============================================================ */

/* Set the tags up to the first NULL, run the record with new settings and
   print the result, which also has to hold the errors of the tags */
static void
run_record(const char *title, const tag_value *tags)
{
  p3_global_settings *pa = new_settings();
  seq_args *sa = new_sequence();
  p3_record_state *rec = p3_begin_record(pa, sa, NULL, NULL);
  p3retval *retval;
  int i;

  for (i = 0; tags[i].tag != NULL; i++) {
    p3_set_tag(rec, tags[i].tag, tags[i].value);
  }
  retval = p3_run_record(rec);
  p3_destroy_record(rec);
  if (NULL == retval) {
    fail("out of memory");
  }
  printf("%d  %s: tag error %d, masked %d left and %d right\n",
         p3_get_rv_error_code(retval), title, retval->tag_error,
         retval->fwd.expl.gmasked, retval->rev.expl.gmasked);
  if (!pr_is_empty(&retval->glob_err)) {
    printf("fatal: %s\n", pr_append_str_chars(&retval->glob_err));
  }
  if (!pr_is_empty(&retval->per_sequence_err)) {
    printf("nonfatal: %s\n", pr_append_str_chars(&retval->per_sequence_err));
  }
  print_pairs(sa, retval);
  destroy_p3retval(retval);
  destroy_seq_args(sa);
  p3_destroy_global_settings(pa);
}

static void
test_run_record(void)
{
  /* As in test_primers() */
  static const tag_value good[] = {
    { "SEQUENCE_TEMPLATE", TEMPLATE },
    { "PRIMER_PRODUCT_SIZE_RANGE", "100-250" },
    { "PRIMER_NUM_RETURN", "1" },
    { NULL, NULL }
  };
  static const tag_value wrong_sequence_tag[] = {
    { "SEQUENCE_TEMPLATE", TEMPLATE },
    { "SEQUENCE_TARGET", "x" },
    { NULL, NULL }
  };
  /* The task is checked only at the end of the record */
  static const tag_value wrong_primer_tags[] = {
    { "SEQUENCE_TEMPLATE", TEMPLATE },
    { "PRIMER_OPT_SIZE", "abc" },
    { "PRIMER_TASK", "no_such_task" },
    { NULL, NULL }
  };
  static const tag_value files_without_id[] = {
    { "SEQUENCE_TEMPLATE", TEMPLATE },
    { "P3_FILE_FLAG", "1" },
    { NULL, NULL }
  };
  /* The lists in ../kmer_lists are small and mask nothing at the default
     failure rate. The weight changes the pair. */
  static const tag_value masked[] = {
    { "SEQUENCE_TEMPLATE", TEMPLATE },
    { "PRIMER_PRODUCT_SIZE_RANGE", "100-250" },
    { "PRIMER_NUM_RETURN", "1" },
    { "PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT", "0" },
    { "PRIMER_THERMODYNAMIC_TEMPLATE_ALIGNMENT", "0" },
    { "PRIMER_MASK_TEMPLATE", "1" },
    { "PRIMER_MASK_FAILURE_RATE", "0.02" },
    { "PRIMER_WT_MASK_FAILURE_RATE", "1000" },
    { NULL, NULL }
  };

  printf("--- p3_run_record()\n");
  run_record("good record", good);
  run_record("wrong SEQUENCE_ tag", wrong_sequence_tag);
  run_record("wrong PRIMER_ tags", wrong_primer_tags);
  run_record("list files without SEQUENCE_ID", files_without_id);
  run_record("masked template", masked);
}

/* ============================================================ */
/* A mispriming library without a file                          */
/* ============================================================ */

#define LIBRARY "PRIMER_MISPRIMING_LIBRARY"

static p3_record_state *
begin_library_record(p3_global_settings *pa, seq_args *sa)
{
  p3_record_state *rec = p3_begin_record(pa, sa, NULL, NULL);

  p3_set_tag(rec, "SEQUENCE_TEMPLATE", TEMPLATE);
  p3_set_tag(rec, "PRIMER_PRODUCT_SIZE_RANGE", "100-250");
  p3_set_tag(rec, "PRIMER_NUM_RETURN", "1");
  return rec;
}

/* Run the record and print the errors and the matches in the library */
static void
run_library_record(p3_global_settings *pa, seq_args *sa, p3_record_state *rec)
{
  p3retval *retval = p3_run_record(rec);
  char *text, *line;

  p3_destroy_record(rec);
  text = p3_get_boulder_text(pa, sa, retval);
  if (NULL == text) {
    fail("out of memory");
  }
  printf("%d  record, %d sequences with the reverse complements\n",
         p3_get_rv_error_code(retval),
         seq_lib_num_seq(pa->p_args.repeat_lib));
  for (line = strtok(text, "\n"); line != NULL; line = strtok(NULL, "\n")) {
    if (strstr(line, "LIBRARY") != NULL) {
      printf("%s\n", line);
    }
  }
  free(text);
  destroy_p3retval(retval);
}

static void
test_library(void)
{
  p3_global_settings *pa = new_settings();
  seq_args *sa = new_sequence();
  p3_record_state *rec;

  printf("--- library from sequences\n");
  rec = begin_library_record(pa, sa);
  printf("%d  init\n", p3_init_library(rec, LIBRARY));
  printf("%d  add\n",
         p3_add_library_sequence(rec, LIBRARY, "light", "agagga"));
  printf("%d  add the same with a weight\n",
         p3_add_library_sequence(rec, LIBRARY, "heavy*1.5", "agagga"));
  run_library_record(pa, sa, rec);
  destroy_seq_args(sa);

  /* The library would also apply to this record */
  sa = new_sequence();
  rec = begin_library_record(pa, sa);
  printf("%d  delete\n", p3_delete_library(rec, LIBRARY));
  run_library_record(pa, sa, rec);
  destroy_seq_args(sa);

  /* An empty library means no library */
  sa = new_sequence();
  rec = begin_library_record(pa, sa);
  printf("%d  init\n", p3_init_library(rec, LIBRARY));
  printf("%d  add\n", p3_add_library_sequence(rec, LIBRARY, "a", "ACGT"));
  printf("%d  init again\n", p3_init_library(rec, LIBRARY));
  run_library_record(pa, sa, rec);
  destroy_seq_args(sa);

  sa = new_sequence();
  rec = begin_library_record(pa, sa);
  printf("%d  add without init\n",
         p3_add_library_sequence(rec, LIBRARY, "a", "ACGT"));
  printf("%d  no tag\n", p3_init_library(rec, ""));
  printf("%d  wrong tag\n", p3_delete_library(rec, "PRIMER_OPT_SIZE"));
  printf("%d  init\n", p3_init_library(rec, LIBRARY));
  printf("%d  empty sequence\n",
         p3_add_library_sequence(rec, LIBRARY, "b", " "));
  printf("%d  wrong weight\n",
         p3_add_library_sequence(rec, LIBRARY, "c*-1", "ACGT"));
  run_library_record(pa, sa, rec);
  destroy_seq_args(sa);
  p3_destroy_global_settings(pa);

  pa = new_settings();
  sa = new_sequence();
  rec = begin_library_record(pa, sa);
  printf("%d  init\n", p3_init_library(rec, LIBRARY));
  printf("%d  also a file\n",
         p3_set_tag(rec, LIBRARY, "not_for_production.lib"));
  run_library_record(pa, sa, rec);
  destroy_seq_args(sa);
  p3_destroy_global_settings(pa);
}

int
main(void)
{
  init_pr_append_str(&fatal_err);
  init_pr_append_str(&nonfatal_err);

  test_values();
  test_errors();
  test_null();
  test_check_primers();
  test_primers();
  test_output_pairs();
  test_output_lists();
  test_run_record();
  test_library();

  /* Free everything, so that valgrind and AddressSanitizer find leaks */
  free(kmer_lists_path);
  destroy_pr_append_str_data(&fatal_err);
  destroy_pr_append_str_data(&nonfatal_err);
  destroy_dpal_thal_arg_holder();
  destroy_thal_structures();
  return EXIT_SUCCESS;
}
