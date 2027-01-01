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
  const char *name;
  double min;
  double max;
  int whole_number;
  double value;       /* the default, replaced by the value of the call */
} option;

/* The options in the order of the table in run() */
enum { MV, DV, N, DMSO, DMSO_FACT, FORMAMID, FS, TP, SC, MF, OPTION_COUNT };

static val
error_result(const std::string &message)
{
  val result = val::object();

  result.set("AMPLICON_ERROR", message);
  return result;
}

/* The errors of amplicon_result, see amplicontm.h */
static std::string
error_text(int error)
{
  switch (error) {
    case 1:
      return "out of memory";
    case 2:
      return "the sodium equivalent concentration must be at least 0.01 M";
    case 3:
      return "no melting temperature found between 60 and 100 C";
    case 4:
      return "sc: 2 (Owczarzy) is not supported";
    case 5:
      return "tp: 0 (Breslauer) is not supported";
    case 6:
      return "the sequence contains no A, C, G or T";
    case 7:
      return "the sequence has fewer than " + std::to_string(AMP_MIN_LENGTH)
        + " A, C, G or T";
    case 10:
      return "the melting temperature is above fs even with 10 mM sodium";
    case 11:
      return "the melting temperature is below fs even with 1 M sodium";
    default:
      return "wrong option";
  }
}

/* Store the value of one option in the table. Returns an error text or "". */
static std::string
set_option(option *table, const std::string &name, const val &value)
{
  int i;

  for (i = 0; i < OPTION_COUNT; i++) {
    if (name == table[i].name) {
      break;
    }
  }
  if (i == OPTION_COUNT) {
    return "unknown option " + name;
  }
  if (value.isUndefined() || value.isNull()) {
    return "";
  }
  if (value.isNumber()) {
    double number = value.as<double>();
    /* A NaN fails the comparisons */
    if (number >= table[i].min && number <= table[i].max
        && (!table[i].whole_number || number == floor(number))) {
      table[i].value = number;
      return "";
    }
  }
  return "wrong value of " + name;
}

/* run() of the module: takes an object with the sequence and the options and
   returns one with the output tags, or with AMPLICON_ERROR */
static val
run(val input)
{
  /* Defaults and limits as in amplicontm_main.c: change both together. Pure
     formamide has about 25.1 mol/l. */
  option table[OPTION_COUNT] = {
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
  val entries = val::global("Object").call<val>("entries", input);
  int count = entries["length"].as<int>();
  int output = 2;     /* with curves */
  std::string sequence;
  int i;

  for (i = 0; i < count; i++) {
    std::string name = entries[i][0].as<std::string>();
    val value = entries[i][1];
    if (name == "sequence") {
      if (value.isString()) {
        sequence = value.as<std::string>();
      }
      continue;
    }
    std::string error = set_option(table, name, value);
    if (!error.empty()) {
      return error_result(error);
    }
  }

  amp_tm_parameters_type tp = (amp_tm_parameters_type) table[TP].value;
  amp_salt_correction_type sc = (amp_salt_correction_type) table[SC].value;
  amp_tm_method_type mf = (amp_tm_method_type) table[MF].value;
  amplicon_result ret;

  /* This formula gives a melting point, but no curves */
  if (mf == bolton_amp) {
    output = 1;
  }
  if (table[FS].value < 0.0) {
    ret = amplicontm(sequence.c_str(), table[MV].value, table[DV].value,
                     table[N].value, table[DMSO].value,
                     table[DMSO_FACT].value, table[FORMAMID].value,
                     tp, sc, mf, output);
  } else {
    ret = ampliconfindsalt(sequence.c_str(), table[FS].value,
                           table[DMSO].value, table[DMSO_FACT].value,
                           table[FORMAMID].value, tp, sc, mf, output);
  }

  /* Without a melting point (error 3) there are still the curves, which
     show the reason */
  if (ret.error != 0
      && !(ret.error == 3 && ret.temp != NULL && ret.melt != NULL
           && ret.deriv != NULL)) {
    int error = ret.error;
    free_amplicon_result(&ret);
    return error_result(error_text(error));
  }

  val result = val::object();
  if (ret.error != 0) {
    result = error_result(error_text(ret.error));
  }
  result.set("AMPLICON_MONOVALENT", ret.mv);
  result.set("AMPLICON_DIVALENT", ret.dv);
  result.set("AMPLICON_DNTPS", ret.dntp);
  result.set("AMPLICON_DMSO", ret.dmso);
  result.set("AMPLICON_DMSO_CORRECTION", ret.dmso_fact);
  result.set("AMPLICON_FORMAMID", ret.formamid);
  result.set("AMPLICON_PRODUCT_SIZE", ret.seq_len);
  result.set("AMPLICON_GC_PERCENT", ret.seq_gc);
  if (ret.melt_len > 0) {
    result.set("AMPLICON_MELTPOINTS",
               val::array(ret.melt_points, ret.melt_points + ret.melt_len));
  }
  if (output == 2) {
    result.set("AMPLICON_SEQUENCE", val::u8string(ret.seq));
    result.set("AMPLICON_TEMPERATURES",
               val::array(ret.temp, ret.temp + ret.temp_len));
    result.set("AMPLICON_MELT_CURVE",
               val::array(ret.melt, ret.melt + ret.temp_len));
    result.set("AMPLICON_DERIVATIVE_CURVE",
               val::array(ret.deriv, ret.deriv + ret.temp_len));
  }
  free_amplicon_result(&ret);
  return result;
}

EMSCRIPTEN_BINDINGS(amplicon3)
{
  emscripten::function("run", &run);
}
