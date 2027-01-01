/* Primer3 for JavaScript: run() takes an object with the input tags and
   returns an object with the output tags. README.md explains how to build and
   use the module.

   Copyright (c) 2026-2027 Andreas Untergasser
   This file is part of primer3 and is distributed under the terms of
   the GNU General Public License, version 2 or (at your option) any
   later version.  See the file LICENSE in the source distribution. */

#include <string>
#include <emscripten/bind.h>
#include <emscripten/val.h>
#include "read_boulder.h"
#include "print_boulder.h"
#include "p3_version.h"

using emscripten::val;

/* ------------------------------------------------------------------ */
/* Output: the functions for p3_output_tags(), see print_boulder.h    */
/* ------------------------------------------------------------------ */

/* Set a property of the output tags (callback_data). Its name comes in three
   parts:
   "PRIMER_LEFT", 0 and "TM" are PRIMER_LEFT_0_TM. */
static int
store(void *callback_data, const char *tag_group, int tag_number, const char *tag_field,
      const val &js_val)
{
  val *output_tags = static_cast<val *>(callback_data);
  std::string tag(tag_group);

  if (tag_number != P3_NO_NUMBER) {
    tag += "_" + std::to_string(tag_number);
  }
  if (tag_field[0] != '\0') {
    tag += "_";
    tag += tag_field;
  }
  output_tags->set(tag, js_val);
  return 0;
}

static int
store_text(void *callback_data, const char *tag_group, int tag_number, const char *tag_field,
           const char *tag_val)
{
  return store(callback_data, tag_group, tag_number, tag_field, val::u8string(tag_val));
}

static int
store_integer(void *callback_data, const char *tag_group, int tag_number,
              const char *tag_field, int int_val)
{
  return store(callback_data, tag_group, tag_number, tag_field, val(int_val));
}

static int
store_number(void *callback_data, const char *tag_group, int tag_number, const char *tag_field,
             double double_val)
{
  return store(callback_data, tag_group, tag_number, tag_field, val(double_val));
}

static int
store_position(void *callback_data, const char *tag_group, int tag_number,
               const char *tag_field, int printed_start, int length)
{
  val start_and_length = val::array();

  start_and_length.set(0, printed_start);
  start_and_length.set(1, length);
  return store(callback_data, tag_group, tag_number, tag_field, start_and_length);
}

static int
store_library_hit(void *callback_data, const char *tag_group, int tag_number,
                  const char *tag_field, double repeat_sim, const char *library_seq_name)
{
  val library_hit = val::array();

  library_hit.set(0, repeat_sim);
  library_hit.set(1, val::u8string(library_seq_name));
  return store(callback_data, tag_group, tag_number, tag_field, library_hit);
}

/* ------------------------------------------------------------------ */
/* Input                                                              */
/* ------------------------------------------------------------------ */

static void
add_error(pr_append_str *error_text, const char *error_msg, const std::string &tag)
{
  std::string msg_with_tag = error_msg + tag;

  pr_append_new_chunk_external(error_text, msg_with_tag.c_str());
}

/* Set a library from a list of [name, sequence]. For a tag that takes no
   library, p3_init_library() adds the error. */
static void
set_library(p3_record_state *rec, pr_append_str *error_text, const std::string &tag,
            const val &library_seqs)
{
  int num_library_seqs = library_seqs["length"].as<int>();
  int i;

  if (p3_init_library(rec, tag.c_str()) != P3_EXIT_OK) {
    return;
  }
  for (i = 0; i < num_library_seqs; i++) {
    val library_entry = library_seqs[i];
    if (!library_entry.isArray() || !library_entry[0].isString() || !library_entry[1].isString()) {
      add_error(error_text, "Need a list of [name, sequence]: ", tag);
      return;
    }
    std::string library_seq_name = library_entry[0].as<std::string>();
    std::string library_seq = library_entry[1].as<std::string>();
    p3_add_library_sequence(rec, tag.c_str(), library_seq_name.c_str(),
                            library_seq.c_str());
  }
}

/* Set one tag. null and undefined leave it out, true and false are 1 and 0,
   and a list is a library. */
static void
set_tag(p3_record_state *rec, pr_append_str *error_text, const std::string &tag,
        const val &js_val)
{
  std::string tag_val;

  if (js_val.isUndefined() || js_val.isNull()) {
    return;
  }
  if (js_val.isArray()) {
    set_library(rec, error_text, tag, js_val);
    return;
  }
  if (js_val.isTrue()) {
    tag_val = "1";
  } else if (js_val.isFalse()) {
    tag_val = "0";
  } else if (js_val.isString() || js_val.isNumber()) {
    tag_val = js_val.call<std::string>("toString");
  } else {
    add_error(error_text, "Need a string, number or boolean: ", tag);
    return;
  }
  if (p3_set_tag(rec, tag.c_str(), tag_val.c_str()) == P3_UNKNOWN_TAG) {
    add_error(error_text, "Unrecognized tag: ", tag);
  }
}

/* ------------------------------------------------------------------ */
/* The functions of the module                                        */
/* ------------------------------------------------------------------ */

/* Calculate one record with the given tags; output_functions store the output
   in the returned object */
static val
calculate(const val &input_tags, const p3_output_functions *output_functions)
{
  /* A list of [tag, value]. It comes first, because reading the values can
     throw a JavaScript error. */
  val entries = val::global("Object").call<val>("entries", input_tags);
  int num_entries = entries["length"].as<int>();
  val output_tags = val::object();
  p3_global_settings *pa = p3_create_global_settings();
  seq_args *sa = create_seq_arg();
  p3_record_state *rec = NULL;
  p3retval *retval = NULL;
  pr_append_str error_text;
  int error_code = P3_EXIT_OUT_OF_MEMORY;
  int i;

  init_pr_append_str(&error_text);
  if (pa != NULL && sa != NULL) {
    /* If memory runs out, rec and retval are NULL. The functions accept that,
       and p3_output_tags() returns P3_EXIT_OUT_OF_MEMORY. */
    rec = p3_begin_record(pa, sa, &error_text, NULL);
    /* These two are kept outside of pa: undo what an earlier call set */
    p3_set_tag(rec, "PRIMER_THERMODYNAMIC_PARAMETERS_PATH", "");
    p3_set_tag(rec, "PRIMER_MASK_KMERLIST_PATH", "");
    for (i = 0; i < num_entries; i++) {
      set_tag(rec, &error_text, entries[i][0].as<std::string>(), entries[i][1]);
    }
    retval = p3_run_record(rec);
    error_code = p3_output_tags(pa, sa, retval, output_functions, &output_tags);
  }
  p3_destroy_record(rec);
  destroy_p3retval(retval);
  destroy_seq_args(sa);
  p3_destroy_global_settings(pa);
  destroy_pr_append_str_data(&error_text);

  if (error_code != P3_EXIT_OK) {
    output_tags = val::object();
    if (error_code == P3_EXIT_OUT_OF_MEMORY) {
      output_tags.set("PRIMER_ERROR", "Out of memory");
    } else {
      output_tags.set("PRIMER_ERROR", "Program error in the output");
    }
  }
  return output_tags;
}

static val
run(val input_tags)
{
  static const p3_output_functions output_functions = {
    store_text, store_integer, store_number, store_position,
    store_library_hit
  };

  return calculate(input_tags, &output_functions);
}

/* Like run(), but every value is text, as primer3_core prints it:
   p3_output_tags() passes the values without a function to store_text() */
static val
run_text(val input_tags)
{
  static const p3_output_functions output_functions = {
    store_text, NULL, NULL, NULL, NULL
  };

  return calculate(input_tags, &output_functions);
}

static std::string
version(void)
{
  return P3_RELEASE;
}

EMSCRIPTEN_BINDINGS(primer3)
{
  emscripten::function("run", &run);
  emscripten::function("runText", &run_text);
  emscripten::function("version", &version);
}
