/* DPT-dump instrumentation for thal.c.

   Enable by setting either env var before running:
     THAL_DPT_DUMP_MD=<path|->     markdown snapshots (- = stderr)
     THAL_DPT_DUMP_JSON=<path|->   JSON array of snapshots (- = stderr)

   The variables are read once per process. The files stay open for all
   thal() calls of the process, so a primer3_core run or several ntthal
   lines end up in one file; each call starts a new "call" with steps
   counted from 1. The closing bracket of the JSON array is written at
   process exit (atexit), so the JSON file is valid after a normal exit.

   When neither is set, every entry point here is a cheap no-op. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "thal_internal.h"
#include "p3_threads.h"

/* thal() uses these variables in every call, also without a dump. With
   P3_THREADS each thread would open the dump files again: dump only with
   one thread. */
static P3_THREAD_LOCAL FILE *dpt_dump_md_file   = NULL;
static P3_THREAD_LOCAL FILE *dpt_dump_json_file = NULL;
static P3_THREAD_LOCAL int   dpt_dump_init_done  = 0;
static P3_THREAD_LOCAL int   dpt_dump_step    = 0;  /* step within the current thal() call */
static P3_THREAD_LOCAL int   dpt_dump_call    = 0;  /* number of the current thal() call */
static P3_THREAD_LOCAL int   dpt_dump_call_started = 0;
static P3_THREAD_LOCAL int   dpt_dump_json_first = 1;

/* atexit handler: end the JSON array and close the files */
static void dpt_dump_finish(void) {
   if (dpt_dump_json_file) {
      fprintf(dpt_dump_json_file, "\n]\n");
      if (dpt_dump_json_file != stderr) {
         fclose(dpt_dump_json_file);
      } else {
         fflush(dpt_dump_json_file);
      }
      dpt_dump_json_file = NULL;
   }
   if (dpt_dump_md_file) {
      if (dpt_dump_md_file != stderr) {
         fclose(dpt_dump_md_file);
      } else {
         fflush(dpt_dump_md_file);
      }
      dpt_dump_md_file = NULL;
   }
}

/* Open the files that THAL_DPT_DUMP_MD and THAL_DPT_DUMP_JSON name, "-" for
   stderr; does nothing after the first call */
static void dpt_dump_init(void) {
   if (dpt_dump_init_done) {
      return;
   }
   dpt_dump_init_done = 1;
   const char *md_path = getenv("THAL_DPT_DUMP_MD");
   if (md_path) {
      if (strcmp(md_path, "-") == 0) {
         dpt_dump_md_file = stderr;
      } else {
         dpt_dump_md_file = fopen(md_path, "w");
      }
   }
   const char *json_path = getenv("THAL_DPT_DUMP_JSON");
   if (json_path) {
      if (strcmp(json_path, "-") == 0) {
         dpt_dump_json_file = stderr;
      } else {
         dpt_dump_json_file = fopen(json_path, "w");
      }
      if (dpt_dump_json_file) {
         fprintf(dpt_dump_json_file, "[\n");
      }
   }
   if (dpt_dump_md_file || dpt_dump_json_file) {
      atexit(dpt_dump_finish);
   }
}

/* Called at the start of each snapshot: count a new thal() call when
   this is its first snapshot, and write a heading for it */
static void dpt_dump_start_call(void) {
   if (dpt_dump_call_started) {
      return;
   }
   dpt_dump_call_started = 1;
   dpt_dump_call++;
   if (dpt_dump_md_file) {
      fprintf(dpt_dump_md_file, "\n## thal() call %d\n", dpt_dump_call);
   }
}

/* End of one thal() call. The files stay open for the next call. */
void dpt_dump_end_call(void) {
   if (dpt_dump_md_file) {
      fflush(dpt_dump_md_file);
   }
   if (dpt_dump_json_file) {
      fflush(dpt_dump_json_file);
   }
   dpt_dump_step = 0;
   dpt_dump_call_started = 0;
}

/* Print one (i,j) cell to the JSON stream. Helper for dpt_dump. A start cell
   (bases that can pair, no structure yet) gets the state "init" and no dG:
   its dG of about +1,000,000 cal/mol is not a result. */
static void dpt_cell_json(FILE *dump_file, int i, int j, double H, double S,
                          int prev_i, int prev_j, double temp_kelvin) {
   fprintf(dump_file, "{\"i\":%d,\"j\":%d", i, j);
   if (prev_i == -2) {
      fprintf(dump_file, ",\"state\":\"unvisited\",\"H\":null,\"S\":null,\"G\":null");
   } else if (!isFinite(H)) {
      fprintf(dump_file, ",\"state\":\"invalid\",\"H\":null,\"S\":%g,\"G\":null", S);
   } else if (H == 0.0 && S == START_ENTROPY) {
      fprintf(dump_file, ",\"state\":\"init\",\"H\":0,\"S\":%g,\"G\":null", S);
   } else {
      double G = H - temp_kelvin * S;
      fprintf(dump_file, ",\"state\":\"filled\",\"H\":%g,\"S\":%g,\"G\":%g", H, S, G);
   }
   fprintf(dump_file, ",\"prev_i\":%d,\"prev_j\":%d}", prev_i, prev_j);
}

/* dpt_dump: snapshot the DPT after some step. `is_hairpin` flips index
   semantics for visualization (hairpin: j > i only). */
void dpt_dump(struct dpt_entry **dpt, int num_rows, int num_columns,
              int is_hairpin, const char *dump_title) {
   if (!dpt_dump_init_done) dpt_dump_init();
   if (!dpt_dump_md_file && !dpt_dump_json_file) return;
   dpt_dump_start_call();
   int dump_step = ++dpt_dump_step;
   double temp_kelvin = TEMP_37C;

   if (dpt_dump_md_file) {
      FILE *dump_file = dpt_dump_md_file;
      fprintf(dump_file, "\n### Step %d: %s\n\n", dump_step, dump_title);
      fprintf(dump_file, "| i \\\\ j |");
      for (int j = 1; j <= num_columns; ++j) fprintf(dump_file, " **%d** |", j);
      fprintf(dump_file, "\n|---|");
      for (int j = 1; j <= num_columns; ++j) fprintf(dump_file, "---|");
      fprintf(dump_file, "\n");
      for (int i = 1; i <= num_rows; ++i) {
         fprintf(dump_file, "| **%d** |", i);
         for (int j = 1; j <= num_columns; ++j) {
            int valid_cell = is_hairpin ? (j > i) : 1;
            if (!valid_cell) {
               fprintf(dump_file, " · |");
               continue;
            }
            if (dpt[i][j].prev_i == -2) {
               /* unvisited */
               fprintf(dump_file, "   |");
            } else if (!isFinite(dpt[i][j].H)) {
               fprintf(dump_file, " ∞ |");
            } else if (dpt[i][j].H == 0.0 && dpt[i][j].S == START_ENTROPY) {
               /* hairpin init state (valid bp, no DP value yet) */
               fprintf(dump_file, " init |");
            } else {
               double G = dpt[i][j].H - temp_kelvin * dpt[i][j].S;
               if (dpt[i][j].prev_i >= 0)
                  fprintf(dump_file, " %.0f<br>prev=%d,%d |", G, dpt[i][j].prev_i, dpt[i][j].prev_j);
               else
                  fprintf(dump_file, " %.0f |", G);
            }
         }
         fprintf(dump_file, "\n");
      }
      fprintf(dump_file, "\n");
   }

   if (dpt_dump_json_file) {
      FILE *dump_file = dpt_dump_json_file;
      if (!dpt_dump_json_first) fprintf(dump_file, ",\n");
      dpt_dump_json_first = 0;
      fprintf(dump_file, "  {\"call\":%d,\"step\":%d,\"label\":\"%s\",\"is_hairpin\":%s,\"num_rows\":%d,\"num_columns\":%d,\"temp_kelvin\":%g,\"cells\":[\n",
              dpt_dump_call, dump_step, dump_title, is_hairpin ? "true" : "false", num_rows, num_columns, temp_kelvin);
      int is_first_cell = 1;
      for (int i = 1; i <= num_rows; ++i) {
         for (int j = 1; j <= num_columns; ++j) {
            int valid_cell = is_hairpin ? (j > i) : 1;
            if (!valid_cell) continue;
            if (!is_first_cell) fprintf(dump_file, ",\n");
            is_first_cell = 0;
            fprintf(dump_file, "    ");
            dpt_cell_json(dump_file, i, j, dpt[i][j].H, dpt[i][j].S,
                          dpt[i][j].prev_i, dpt[i][j].prev_j, temp_kelvin);
         }
      }
      fprintf(dump_file, "\n  ]}");
   }
}

/* Writes the free energy at 37 C of prefix_S and prefix_H, only to the Markdown
   dump */
void prefix_dump(double *prefix_S, double *prefix_H, int strand1_len, const char *dump_title) {
   if (!dpt_dump_init_done) dpt_dump_init();
   if (!dpt_dump_md_file) return;
   dpt_dump_start_call();
   FILE *dump_file = dpt_dump_md_file;
   int dump_step = ++dpt_dump_step;
   double temp_kelvin = TEMP_37C;
   fprintf(dump_file, "\n### Step %d: %s — prefix_S / prefix_H\n\n", dump_step, dump_title);
   fprintf(dump_file, "| i |");
   for (int i = 0; i <= strand1_len; ++i) fprintf(dump_file, " %d |", i);
   fprintf(dump_file, "\n|---|");
   for (int i = 0; i <= strand1_len; ++i) fprintf(dump_file, "---|");
   fprintf(dump_file, "\n| dG |");
   for (int i = 0; i <= strand1_len; ++i) {
      if (isFinite(prefix_H[i]) && prefix_H[i] <= 0.0) {
         double G = prefix_H[i] - temp_kelvin * prefix_S[i];
         fprintf(dump_file, " %.0f |", G);
      } else if (isFinite(prefix_H[i])) {
         fprintf(dump_file, " 0 |");
      } else {
         fprintf(dump_file, " ∞ |");
      }
   }
   fprintf(dump_file, "\n\n");
}
