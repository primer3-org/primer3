/*
    Amplicon3 for JavaScript: run() takes an object with the sequence and the
    options of amplicon3_core and returns an object with the results.
    README.md explains how to build and use the module.
    Copyright (c) 2026-2027 Andreas Untergasser

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <https://www.gnu.org/licenses/>.
*/

#include <float.h>
#include <math.h>
#include <string>
#include <emscripten/bind.h>
#include <emscripten/val.h>
#include "amplicontm.h"

using emscripten::val;

typedef struct option {
  const char *option_name;
  double min_allowed;
  double max_allowed;
  int whole_number;
  double option_val; /* the default, replaced by the value of the call */
} option;

/* The options in the order of those in run() */
enum {
  SALT_CONC,
  DIVALENT_CONC,
  DNTP_CONC,
  DMSO_CONC,
  DMSO_FACT,
  FORMAMIDE_CONC,
  WANTED_TM,
  TM_METHOD,
  SALT_CORRECTIONS,
  TM_FORMULA,
  NUM_OPTIONS
};

static val
error_res(const std::string &error_msg)
{
  val output_tags = val::object();

  output_tags.set("AMPLICON_ERROR", error_msg);
  return output_tags;
}

/* The errors of amplicon_result, see amplicontm.h */
static std::string
error_text(int amp_error)
{
  switch (amp_error) {
    case 1: return "out of memory";
    case 2: return "the sodium equivalent concentration must be at least 0.01 M";
    case 3: return "no melting temperature found between 60 and 100 C";
    case 4: return "sc: 2 (Owczarzy) is not supported";
    case 5: return "tp: 0 (Breslauer) is not supported";
    case 6: return "the sequence contains no A, C, G or T";
    case 7:
      return "the sequence has fewer than " + std::to_string(AMP_MIN_LENGTH) + " A, C, G or T";
    case 10: return "the melting temperature is above fs even with 10 mM sodium";
    case 11: return "the melting temperature is below fs even with 1 M sodium";
    default: return "wrong option";
  }
}

/* Store the value of one option. Returns an error text or "". */
static std::string
set_option(option *options, const std::string &option_name, const val &js_val)
{
  int i;

  for (i = 0; i < NUM_OPTIONS; i++) {
    if (option_name == options[i].option_name) {
      break;
    }
  }
  if (i == NUM_OPTIONS) {
    return "unknown option " + option_name;
  }
  if (js_val.isUndefined() || js_val.isNull()) {
    return "";
  }
  if (js_val.isNumber()) {
    double double_val = js_val.as<double>();
    /* A NaN fails the comparisons */
    if (double_val >= options[i].min_allowed && double_val <= options[i].max_allowed
        && (!options[i].whole_number || double_val == floor(double_val))) {
      options[i].option_val = double_val;
      return "";
    }
  }
  return "wrong value of " + option_name;
}

/* run() of the module: takes an object with the sequence and the options and
   returns one with the output tags, or with AMPLICON_ERROR */
static val
run(val input_options)
{
  /* Defaults and limits as in amplicontm_main.c: change both together. Pure
     formamide has about 25.1 mol/l. */
  /* clang-format off */
  option options[NUM_OPTIONS] = {
    { "mv",        0.0, DBL_MAX, 0, 50.0 },
    { "dv",        0.0, DBL_MAX, 0,  1.5 },
    { "n",         0.0, DBL_MAX, 0,  0.6 },
    { "dmso",      0.0, 100.0,   0,  0.0 },
    { "dmso_fact", 0.0, 10.0,    0,  0.6 },
    { "formamid",  0.0, 25.1,    0,  0.0 },
    { "fs",        0.0, 100.0,   0, -1.0 },   /* not set */
    { "tp",        0.0, 1.0,     1,  1.0 },
    { "sc",        0.0, 2.0,     1,  1.0 },
    { "mf",        0.0, 1.0,     1,  1.0 }
  };
  /* clang-format on */
  val entries = val::global("Object").call<val>("entries", input_options);
  int num_entries = entries["length"].as<int>();
  int output_format = 2; /* with curves */
  std::string given_seq;
  int i;

  for (i = 0; i < num_entries; i++) {
    std::string option_name = entries[i][0].as<std::string>();
    val js_val = entries[i][1];
    if (option_name == "sequence") {
      if (js_val.isString()) {
        given_seq = js_val.as<std::string>();
      }
      continue;
    }
    std::string error_msg = set_option(options, option_name, js_val);
    if (!error_msg.empty()) {
      return error_res(error_msg);
    }
  }

  amp_tm_parameters_type tm_method = (amp_tm_parameters_type) options[TM_METHOD].option_val;
  amp_salt_correction_type salt_corrections
      = (amp_salt_correction_type) options[SALT_CORRECTIONS].option_val;
  amp_tm_formula_type tm_formula = (amp_tm_formula_type) options[TM_FORMULA].option_val;
  amplicon_result amp_res;

  /* This formula gives a melting point, but no curves */
  if (tm_formula == bolton_amp) {
    output_format = 1;
  }
  if (options[WANTED_TM].option_val < 0.0) {
    amp_res = amplicontm(
        given_seq.c_str(), options[SALT_CONC].option_val, options[DIVALENT_CONC].option_val,
        options[DNTP_CONC].option_val, options[DMSO_CONC].option_val, options[DMSO_FACT].option_val,
        options[FORMAMIDE_CONC].option_val, tm_method, salt_corrections, tm_formula, output_format);
  } else {
    amp_res = ampliconfindsalt(given_seq.c_str(), options[WANTED_TM].option_val,
                               options[DMSO_CONC].option_val, options[DMSO_FACT].option_val,
                               options[FORMAMIDE_CONC].option_val, tm_method, salt_corrections,
                               tm_formula, output_format);
  }

  /* Without a melting point (error 3) there are still the curves, which
     show the reason */
  if (amp_res.amp_error != 0
      && !(amp_res.amp_error == 3 && amp_res.temps != NULL && amp_res.melt != NULL
           && amp_res.deriv != NULL)) {
    int amp_error = amp_res.amp_error;
    free_amplicon_result(&amp_res);
    return error_res(error_text(amp_error));
  }

  val output_tags = val::object();
  if (amp_res.amp_error != 0) {
    output_tags = error_res(error_text(amp_res.amp_error));
  }
  output_tags.set("AMPLICON_MONOVALENT", amp_res.salt_conc);
  output_tags.set("AMPLICON_DIVALENT", amp_res.divalent_conc);
  output_tags.set("AMPLICON_DNTPS", amp_res.dntp_conc);
  output_tags.set("AMPLICON_DMSO", amp_res.dmso_conc);
  output_tags.set("AMPLICON_DMSO_CORRECTION", amp_res.dmso_fact);
  output_tags.set("AMPLICON_FORMAMID", amp_res.formamide_conc);
  output_tags.set("AMPLICON_PRODUCT_SIZE", amp_res.seq_len);
  output_tags.set("AMPLICON_GC_PERCENT", amp_res.gc_content);
  if (amp_res.num_melt_points > 0) {
    output_tags.set("AMPLICON_MELTPOINTS",
                    val::array(amp_res.melt_points, amp_res.melt_points + amp_res.num_melt_points));
  }
  if (output_format == 2) {
    output_tags.set("AMPLICON_SEQUENCE", val::u8string(amp_res.seq));
    output_tags.set("AMPLICON_TEMPERATURES",
                    val::array(amp_res.temps, amp_res.temps + amp_res.num_temps));
    output_tags.set("AMPLICON_MELT_CURVE",
                    val::array(amp_res.melt, amp_res.melt + amp_res.num_temps));
    output_tags.set("AMPLICON_DERIVATIVE_CURVE",
                    val::array(amp_res.deriv, amp_res.deriv + amp_res.num_temps));
  }
  free_amplicon_result(&amp_res);
  return output_tags;
}

EMSCRIPTEN_BINDINGS(amplicon3)
{
  emscripten::function("run", &run);
}
