/* Test of the input without a file (see read_boulder.h): sets tags with
   p3_begin_record(), p3_set_tag() and p3_end_record() and prints what the
   functions return and store. set_tag_test.pl compares the output with
   set_tag_output.

   This file is part of primer3 and is distributed under the terms of
   the GNU General Public License, version 2 or (at your option) any
   later version.  See the file gpl-2.0.txt in the source distribution. */

#include <stdio.h>
#include <stdlib.h>
#include "read_boulder.h"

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
  const pair_array_t *pairs;
  int i;

  printf("--- primers\n");
  if (set_record(pa, sa, tags) != P3_EXIT_OK) {
    fail("the record was not accepted");
  }
  retval = choose_primers(pa, sa);
  if (NULL == retval) {
    fail("out of memory");
  }
  pairs = p3_get_rv_best_pairs(retval);
  for (i = 0; i < pairs->num_pairs; i++) {
    printf("left %d,%d %s\n", pairs->pairs[i].left->start,
           pairs->pairs[i].left->length,
           pr_oligo_sequence(sa, pairs->pairs[i].left));
    printf("right %d,%d %s\n", pairs->pairs[i].right->start,
           pairs->pairs[i].right->length,
           pr_oligo_rev_c_sequence(sa, pairs->pairs[i].right));
  }
  destroy_p3retval(retval);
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

  /* Free everything, so that valgrind and AddressSanitizer find leaks */
  destroy_pr_append_str_data(&fatal_err);
  destroy_pr_append_str_data(&nonfatal_err);
  destroy_dpal_thal_arg_holder();
  destroy_thal_structures();
  return EXIT_SUCCESS;
}
