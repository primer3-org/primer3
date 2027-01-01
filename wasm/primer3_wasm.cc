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

/* Set a property of the result (context). Its name comes in three parts:
   "PRIMER_LEFT", 0 and "TM" are PRIMER_LEFT_0_TM. */
static int
store(void *context, const char *group, int number, const char *field,
      const val &value)
{
  val *result = static_cast<val *>(context);
  std::string tag(group);

  if (number != P3_NO_NUMBER) {
    tag += "_" + std::to_string(number);
  }
  if (field[0] != '\0') {
    tag += "_";
    tag += field;
  }
  result->set(tag, value);
  return 0;
}

static int
store_text(void *context, const char *group, int number, const char *field,
           const char *text)
{
  return store(context, group, number, field, val::u8string(text));
}

static int
store_integer(void *context, const char *group, int number,
              const char *field, int value)
{
  return store(context, group, number, field, val(value));
}

static int
store_number(void *context, const char *group, int number, const char *field,
             double value)
{
  return store(context, group, number, field, val(value));
}

static int
store_position(void *context, const char *group, int number,
               const char *field, int start, int length)
{
  val position = val::array();

  position.set(0, start);
  position.set(1, length);
  return store(context, group, number, field, position);
}

static int
store_library_hit(void *context, const char *group, int number,
                  const char *field, double score, const char *name)
{
  val hit = val::array();

  hit.set(0, score);
  hit.set(1, val::u8string(name));
  return store(context, group, number, field, hit);
}

/* ------------------------------------------------------------------ */
/* Input                                                              */
/* ------------------------------------------------------------------ */

static void
add_error(pr_append_str *err, const char *message, const std::string &tag)
{
  std::string text = message + tag;

  pr_append_new_chunk_external(err, text.c_str());
}

/* Set a library from a list of [name, sequence]. For a tag that takes no
   library, p3_init_library() adds the error. */
static void
set_library(p3_record_state *rec, pr_append_str *err, const std::string &tag,
            const val &library)
{
  int count = library["length"].as<int>();
  int i;

  if (p3_init_library(rec, tag.c_str()) != P3_EXIT_OK) {
    return;
  }
  for (i = 0; i < count; i++) {
    val entry = library[i];
    if (!entry.isArray() || !entry[0].isString() || !entry[1].isString()) {
      add_error(err, "Need a list of [name, sequence]: ", tag);
      return;
    }
    std::string name = entry[0].as<std::string>();
    std::string sequence = entry[1].as<std::string>();
    p3_add_library_sequence(rec, tag.c_str(), name.c_str(),
                            sequence.c_str());
  }
}

/* Set one tag. null and undefined leave it out, true and false are 1 and 0,
   and a list is a library. */
static void
set_tag(p3_record_state *rec, pr_append_str *err, const std::string &tag,
        const val &value)
{
  std::string text;

  if (value.isUndefined() || value.isNull()) {
    return;
  }
  if (value.isArray()) {
    set_library(rec, err, tag, value);
    return;
  }
  if (value.isTrue()) {
    text = "1";
  } else if (value.isFalse()) {
    text = "0";
  } else if (value.isString() || value.isNumber()) {
    text = value.call<std::string>("toString");
  } else {
    add_error(err, "Need a string, number or boolean: ", tag);
    return;
  }
  if (p3_set_tag(rec, tag.c_str(), text.c_str()) == P3_UNKNOWN_TAG) {
    add_error(err, "Unrecognized tag: ", tag);
  }
}

/* ------------------------------------------------------------------ */
/* The functions of the module                                        */
/* ------------------------------------------------------------------ */

/* Calculate one record with the given tags; functions store the output in the
   returned object */
static val
calculate(const val &tags, const p3_output_functions *functions)
{
  /* A list of [tag, value]. It comes first, because reading the values can
     throw a JavaScript error. */
  val entries = val::global("Object").call<val>("entries", tags);
  int count = entries["length"].as<int>();
  val result = val::object();
  p3_global_settings *pa = p3_create_global_settings();
  seq_args *sa = create_seq_arg();
  p3_record_state *rec = NULL;
  p3retval *retval = NULL;
  pr_append_str err;
  int status = P3_EXIT_OUT_OF_MEMORY;
  int i;

  init_pr_append_str(&err);
  if (pa != NULL && sa != NULL) {
    /* If memory runs out, rec and retval are NULL. The functions accept that,
       and p3_output_tags() returns P3_EXIT_OUT_OF_MEMORY. */
    rec = p3_begin_record(pa, sa, &err, NULL);
    /* These two are kept outside of pa: undo what an earlier call set */
    p3_set_tag(rec, "PRIMER_THERMODYNAMIC_PARAMETERS_PATH", "");
    p3_set_tag(rec, "PRIMER_MASK_KMERLIST_PATH", "");
    for (i = 0; i < count; i++) {
      set_tag(rec, &err, entries[i][0].as<std::string>(), entries[i][1]);
    }
    retval = p3_run_record(rec);
    status = p3_output_tags(pa, sa, retval, functions, &result);
  }
  p3_destroy_record(rec);
  destroy_p3retval(retval);
  destroy_seq_args(sa);
  p3_destroy_global_settings(pa);
  destroy_pr_append_str_data(&err);

  if (status != P3_EXIT_OK) {
    result = val::object();
    if (status == P3_EXIT_OUT_OF_MEMORY) {
      result.set("PRIMER_ERROR", "Out of memory");
    } else {
      result.set("PRIMER_ERROR", "Program error in the output");
    }
  }
  return result;
}

static val
run(val tags)
{
  static const p3_output_functions functions = {
    store_text, store_integer, store_number, store_position,
    store_library_hit
  };

  return calculate(tags, &functions);
}

/* Like run(), but every value is text, as primer3_core prints it:
   p3_output_tags() passes the values without a function to store_text() */
static val
run_text(val tags)
{
  static const p3_output_functions functions = {
    store_text, NULL, NULL, NULL, NULL
  };

  return calculate(tags, &functions);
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
