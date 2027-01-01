/* thal_params.c: thermodynamic parameter tables of thal and their loaders.
   The default tables come from thal_default_params.h. */

#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <setjmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "thal_internal.h"
/* Parameter tables (default-initialized) live in this TU only. */
#include "thal_default_params.h"

#define INIT_BUF_SIZE 1024

/* Terminal AT penalty, used by fill_atpS/fill_atpH via
   get_thermodynamic_values. Together with dplx_init_H_dimer/dplx_init_S_dimer
   in thal.c it gives the duplex initiation of SantaLucia (1998). */
static const double AT_H = 2200.0;
static const double AT_S = 6.9;

/* ----- low-level line-reading helpers ----- */

/* Pop one '\n'-delimited line from `*text_ptr` (advancing *text_ptr past the
   newline) and return it as a heap-allocated null-terminated string.
   Returns NULL if no line remains. longjmps through `_jmp_buf` on
   allocation failure. */
static char *
next_params_line(char **text_ptr, jmp_buf _jmp_buf, thal_results *thal_res)
{
   if (*text_ptr == NULL) {
      return NULL;
   }
   char *line_end = *text_ptr;
   char *line_start = *text_ptr;
   char *next_line_pos;
   while (1) {
      if ((*line_end == '\n') || (*line_end == '\0')) {
         char *params_line = NULL;
         if (!(params_line = (char *) malloc(sizeof(char) * (line_end - line_start + 1)))) {
#ifdef DEBUG
            fputs("Error in malloc()\n", stderr);
#endif
            strcpy(thal_res->msg, "Out of memory");
            errno = ENOMEM;
            longjmp(_jmp_buf, 1);
         }
         strncpy(params_line, line_start, (line_end - line_start + 1));
         params_line[line_end - line_start] = '\0';

         next_line_pos = line_end;
         if (*line_end == '\n') {
            next_line_pos++;
         }
         if (*next_line_pos == '\0') {
            *text_ptr = NULL;
         } else {
            *text_ptr = next_line_pos;
         }
         /* Nothing left, not even an empty line */
         if (next_line_pos == line_start) {
            free(params_line);
            return NULL;
         }
         return params_line;
      }
      line_end++;
   }
}

/* Read the whole token as a finite number. Returns 0 if it is not one.
   A magnitude above 1e7 is no sensible parameter (enthalpies are below
   1e5 cal/mol, entropies below 1e4 cal/(mol K)), and the sums of such
   values in thal() could overflow to an infinite or NaN Tm. */
static int
read_number(const char *number_text, double *double_val)
{
   char *rest;
   *double_val = strtod(number_text, &rest);
   while (isspace((unsigned char) *rest)) {
      rest++;
   }
   if (rest == number_text || *rest != '\0' || !isfinite(*double_val) || fabs(*double_val) > 1e7) {
      return 0;
   }
   return 1;
}

/* Read one number from the next line of *text_ptr; "inf" becomes _INFINITY,
   because read_number() accepts only finite values. longjmps through
   `_jmp_buf` if there is no line left or no number in it. */
static double
readDouble(char **text_ptr, jmp_buf _jmp_buf, thal_results *thal_res)
{
   double double_val;
   char *params_line = next_params_line(text_ptr, _jmp_buf, thal_res);
   char *number_text;
   /* NULL: the file has fewer values than the table needs, or it was
      not loaded at all. */
   if (params_line == NULL) {
      strcpy(thal_res->msg, "Thermodynamic parameter file has too few values");
      longjmp(_jmp_buf, 1);
   }
   /* Skip leading spaces with number_text, so that params_line can still be
      freed. */
   number_text = params_line;
   while (isspace((unsigned char) *number_text)) number_text++;
   if (!strncmp(number_text, "inf", 3)) {
      free(params_line);
      return _INFINITY;
   }
   if (!read_number(number_text, &double_val)) {
      snprintf(thal_res->msg, 255, "Illegal value in thermodynamic parameter file: %.200s", number_text);
      free(params_line);
      longjmp(_jmp_buf, 1);
   }
   free(params_line);
   return double_val;
}

/* Read a line with three doubles (interior / bulge / hairpin loop entries). */
static void
readLoop(char **text_ptr, double *internal_val, double *bulge_val, double *hairpin_val, jmp_buf _jmp_buf, thal_results *thal_res)
{
   char *params_line = next_params_line(text_ptr, _jmp_buf, thal_res);
   char *column_start, *column_end;
   if (params_line == NULL) {
      strcpy(thal_res->msg, "Thermodynamic loop parameter file has too few lines");
      longjmp(_jmp_buf, 1);
   }
   column_start = params_line;
   while (isspace((unsigned char) *column_start)) column_start++;
   while (isdigit((unsigned char) *column_start)) column_start++;
   while (isspace((unsigned char) *column_start)) column_start++;
   column_end = column_start;
   /* Stop at the end of the line; a line with fewer than three values
      would otherwise be read past its end. */
   while (*column_end != '\0' && !isspace((unsigned char) *column_end)) column_end++;
   if (*column_end == '\0') {
      strcpy(thal_res->msg, "Thermodynamic loop parameter line has too few values");
      free(params_line);
      longjmp(_jmp_buf, 1);
   }
   *column_end = '\0';
   if (!strcmp(column_start, "inf")) {
      *internal_val = _INFINITY;
   } else if (!read_number(column_start, internal_val)) {
      snprintf(thal_res->msg, 255, "Illegal value in thermodynamic loop parameter file: %.200s", column_start);
      free(params_line);
      longjmp(_jmp_buf, 1);
   }
   column_start = column_end + 1;
   while (isspace((unsigned char) *column_start)) column_start++;
   column_end = column_start;
   while (*column_end != '\0' && !isspace((unsigned char) *column_end)) column_end++;
   if (*column_end == '\0') {
      strcpy(thal_res->msg, "Thermodynamic loop parameter line has too few values");
      free(params_line);
      longjmp(_jmp_buf, 1);
   }
   *column_end = '\0';
   if (!strcmp(column_start, "inf")) {
      *bulge_val = _INFINITY;
   } else if (!read_number(column_start, bulge_val)) {
      snprintf(thal_res->msg, 255, "Illegal value in thermodynamic loop parameter file: %.200s", column_start);
      free(params_line);
      longjmp(_jmp_buf, 1);
   }
   column_start = column_end + 1;
   while (isspace((unsigned char) *column_start)) column_start++;
   column_end = column_start;
   while (!isspace((unsigned char) *column_end) && (*column_end != '\0')) column_end++;
   *column_end = '\0';
   if (!strcmp(column_start, "inf")) {
      *hairpin_val = _INFINITY;
   } else if (!read_number(column_start, hairpin_val)) {
      snprintf(thal_res->msg, 255, "Illegal value in thermodynamic loop parameter file: %.200s", column_start);
      free(params_line);
      longjmp(_jmp_buf, 1);
   }
   if (params_line != NULL) {
      free(params_line);
   }
}

/* Read a triloop (5-char) or tetraloop (6-char) entry: short string + double. */
static int
readLoopBonus(char **text_ptr, char *loop_text, double *bonus, int is_triloop, jmp_buf _jmp_buf, thal_results *thal_res)
{
   char *params_line = next_params_line(text_ptr, _jmp_buf, thal_res);
   if (!params_line) return -1;
   char *column_start = params_line, *column_end;
   while (isspace((unsigned char) *column_start)) column_start++;
   column_end = column_start;
   while (isalpha((unsigned char) *column_end)) column_end++;
   /* The loop sequence must be followed by whitespace and a value;
      without this check column_start would move past the end of the line */
   if (!isspace((unsigned char) *column_end)) {
      snprintf(thal_res->msg, 255, "Illegal line in triloop/tetraloop parameter file: %.200s", column_start);
      free(params_line);
      longjmp(_jmp_buf, 1);
   }
   /* A loop with its closing pair has 5 (triloop) or 6 (tetraloop)
      bases; strncpy() below would cut a longer key or pad a shorter one */
   {
      int loop_len = 6;
      if (is_triloop) {
         loop_len = 5;
      }
      if (column_end - column_start != loop_len) {
         snprintf(thal_res->msg, 255, "Illegal loop length in triloop/tetraloop parameter file: %.190s", column_start);
         free(params_line);
         longjmp(_jmp_buf, 1);
      }
   }
   *column_end = '\0';
   if (is_triloop) {
      strncpy(loop_text, column_start, 5);
   } else {
      strncpy(loop_text, column_start, 6);
   }
   column_start = column_end + 1;
   while (isspace((unsigned char) *column_start)) column_start++;
   column_end = column_start;
   while (!isspace((unsigned char) *column_end) && (*column_end != '\0')) column_end++;
   *column_end = '\0';
   if (!strcmp(column_start, "inf")) {
      *bonus = _INFINITY;
   } else if (!read_number(column_start, bonus)) {
      snprintf(thal_res->msg, 255, "Illegal value in triloop/tetraloop parameter file: %.200s", column_start);
      free(params_line);
      longjmp(_jmp_buf, 1);
   }
   if (params_line != NULL) {
      free(params_line);
   }
   return 0;
}

/* Strip `#` comments, empty lines and the spaces and tabs at the start of
   lines from an in-memory parameter file. Operates in place. */
static void
removeComments(char *file_text)
{
   /* Remove # comments */
   int i = 0;
   int write_pos = 0;
   int in_comment = 0;
   while (1) {
      if (file_text[i] == '\0') {
         file_text[write_pos] = '\0';
         break;
      }
      /* A comment ends before the newline, which is kept; otherwise
         a comment after a value would join the next line to it */
      if (file_text[i] == '\n') {
         in_comment = 0;
      }
      if (file_text[i] == '#') {
         in_comment = 1;
      }
      if (in_comment == 0) {
         file_text[write_pos] = file_text[i];
         write_pos++;
      }
      i++;
   }
   /* Remove empty lines and spaces & tabs at the start of lines */
   i = 0;
   write_pos = 0;
   int at_line_start = 1;
   while (1) {
      if (file_text[i] == '\0') {
         file_text[write_pos] = '\0';
         return;
      }
      if (at_line_start == 0) {
         if (file_text[i] == '\n') {
            at_line_start = 1;
         }
         file_text[write_pos] = file_text[i];
         write_pos++;
      } else {
         switch (file_text[i]) {
         case ' ':
         case '\t':
         case '\n':
            break;
         default:
            at_line_start = 0;
            file_text[write_pos] = file_text[i];
            write_pos++;
         }
      }
      i++;
   }
}

/* Remove the labels of the lines (such as "AA_AT") from an in-memory
   parameter file, in place: drops every A, C, G, T, N, '_', space and tab,
   wherever it stands. The values (numbers or "inf") contain none of them. */
static void
removeFirstColumn(char *file_text)
{
   int i = 0;
   int write_pos = 0;
   while (1) {
      if (file_text[i] == '\0') {
         file_text[write_pos] = '\0';
         return;
      }
      switch (file_text[i]) {
      case 'A':
      case 'C':
      case 'T':
      case 'G':
      case 'N':
      case '_':
      case ' ':
      case '\t':
         break;
      default:
         file_text[write_pos] = file_text[i];
         write_pos++;
      }
      i++;
   }
}

/* Leave readParamFile() because its memory ran out */
static void
param_file_out_of_memory(FILE *params_file, char *file_text, jmp_buf _jmp_buf, thal_results *thal_res)
{
   free(file_text);
   fclose(params_file);
   strcpy(thal_res->msg, "Out of memory");
   errno = ENOMEM;
   longjmp(_jmp_buf, 1);
}

/* Slurp <params_dir>/<file_name> into a heap-allocated null-terminated
   string. */
static char *
readParamFile(const char *params_dir, const char *file_name, jmp_buf _jmp_buf, thal_results *thal_res)
{
   FILE *params_file;
   char *file_text = NULL;
   char *new_data;
   char *file_path = NULL;
   size_t dir_len = strlen(params_dir);
   file_path = (char *) safe_malloc(dir_len + strlen(file_name) + 2, _jmp_buf, thal_res);
   strcpy(file_path, params_dir);
   /* '/' also works as separator on Windows */
   if (dir_len > 0 && file_path[dir_len - 1] != '/') {
      strcat(file_path, "/\0");
   }
   strcat(file_path, file_name);
   if (!(params_file = fopen(file_path, "r"))) {
      snprintf(thal_res->msg, 255, "Unable to open file %s", file_path);
      if (file_path != NULL) {
         free(file_path);
         file_path = NULL;
      }
      longjmp(_jmp_buf, 1);
      return NULL;
   }
   if (file_path != NULL) {
      free(file_path);
      file_path = NULL;
   }
   /* fgetc() returns an int: storing it in a char would make the EOF
      marker look like byte 0xFF and append it to the text. */
   int next_char;
   size_t file_text_len = 0;
   size_t storage_size = INIT_BUF_SIZE;
   file_text = (char *) malloc(storage_size);
   if (file_text == NULL) {
      param_file_out_of_memory(params_file, NULL, _jmp_buf, thal_res);
   }
   while ((next_char = fgetc(params_file)) != EOF) {
      /* CRLF line ends, as text mode on Windows reads them; otherwise
         an empty line "\r\n" would remain as a line with an illegal
         value */
      if (next_char == '\n' && file_text_len > 0 && file_text[file_text_len - 1] == '\r') {
         file_text_len--;
      }
      /* Keep room for the terminating '\0'. */
      if (file_text_len + 1 >= storage_size) {
         if (storage_size >= INT_MAX / 2) {
            param_file_out_of_memory(params_file, file_text, _jmp_buf, thal_res);
         }
         storage_size += INIT_BUF_SIZE;
         new_data = (char *) realloc(file_text, storage_size);
         if (new_data == NULL) {
            param_file_out_of_memory(params_file, file_text, _jmp_buf, thal_res);
         }
         file_text = new_data;
      }
      file_text[file_text_len++] = (char) next_char;
   }
   file_text[file_text_len] = '\0';
   /* A read error looks like the end of the file */
   if (ferror(params_file)) {
      snprintf(thal_res->msg, 255, "Unable to read file %s", file_name);
      free(file_text);
      fclose(params_file);
      longjmp(_jmp_buf, 1);
   }
   fclose(params_file);
   /* Skip the UTF-8 byte order mark that some Windows editors write */
   if (!strncmp(file_text, "\xEF\xBB\xBF", 3)) {
      memmove(file_text, file_text + 3, file_text_len - 2);  /* with the '\0' */
   }
   removeComments(file_text);
   return file_text;
}

/* ----- top-level thal_parameters helpers (declared in thal.h) ----- */

int
thal_set_null_parameters(thal_parameters *thal_parameters)
{
   thal_parameters->dangle_dh = NULL;
   thal_parameters->dangle_ds = NULL;
   thal_parameters->loops_dh = NULL;
   thal_parameters->loops_ds = NULL;
   thal_parameters->stack_dh = NULL;
   thal_parameters->stack_ds = NULL;
   thal_parameters->stackmm_dh = NULL;
   thal_parameters->stackmm_ds = NULL;
   thal_parameters->tetraloop_dh = NULL;
   thal_parameters->tetraloop_ds = NULL;
   thal_parameters->triloop_dh = NULL;
   thal_parameters->triloop_ds = NULL;
   thal_parameters->tstack2_dh = NULL;
   thal_parameters->tstack2_ds = NULL;
   return 0;
}

int
thal_free_parameters(thal_parameters *thal_parameters)
{
   if (NULL != thal_parameters->dangle_dh) { free(thal_parameters->dangle_dh); thal_parameters->dangle_dh = NULL; }
   if (NULL != thal_parameters->dangle_ds) { free(thal_parameters->dangle_ds); thal_parameters->dangle_ds = NULL; }
   if (NULL != thal_parameters->loops_dh) { free(thal_parameters->loops_dh); thal_parameters->loops_dh = NULL; }
   if (NULL != thal_parameters->loops_ds) { free(thal_parameters->loops_ds); thal_parameters->loops_ds = NULL; }
   if (NULL != thal_parameters->stack_dh) { free(thal_parameters->stack_dh); thal_parameters->stack_dh = NULL; }
   if (NULL != thal_parameters->stack_ds) { free(thal_parameters->stack_ds); thal_parameters->stack_ds = NULL; }
   if (NULL != thal_parameters->stackmm_dh) { free(thal_parameters->stackmm_dh); thal_parameters->stackmm_dh = NULL; }
   if (NULL != thal_parameters->stackmm_ds) { free(thal_parameters->stackmm_ds); thal_parameters->stackmm_ds = NULL; }
   if (NULL != thal_parameters->tetraloop_dh) { free(thal_parameters->tetraloop_dh); thal_parameters->tetraloop_dh = NULL; }
   if (NULL != thal_parameters->tetraloop_ds) { free(thal_parameters->tetraloop_ds); thal_parameters->tetraloop_ds = NULL; }
   if (NULL != thal_parameters->triloop_dh) { free(thal_parameters->triloop_dh); thal_parameters->triloop_dh = NULL; }
   if (NULL != thal_parameters->triloop_ds) { free(thal_parameters->triloop_ds); thal_parameters->triloop_ds = NULL; }
   if (NULL != thal_parameters->tstack2_dh) { free(thal_parameters->tstack2_dh); thal_parameters->tstack2_dh = NULL; }
   if (NULL != thal_parameters->tstack2_ds) { free(thal_parameters->tstack2_ds); thal_parameters->tstack2_ds = NULL; }
   return 0;
}

int
thal_load_parameters(const char *params_dir, thal_parameters *thal_parameters, thal_results *thal_res)
{
   jmp_buf _jmp_buf;
   thal_free_parameters(thal_parameters);
   if (setjmp(_jmp_buf) != 0) {
      /* thal_res->msg holds the reason. Don't leave half-loaded tables
         behind. */
      thal_free_parameters(thal_parameters);
      return -1;
   }
   thal_parameters->dangle_dh = readParamFile(params_dir, "dangle.dh", _jmp_buf, thal_res);
   removeFirstColumn(thal_parameters->dangle_dh);
   thal_parameters->dangle_ds = readParamFile(params_dir, "dangle.ds", _jmp_buf, thal_res);
   removeFirstColumn(thal_parameters->dangle_ds);
   thal_parameters->loops_dh = readParamFile(params_dir, "loops.dh", _jmp_buf, thal_res);
   thal_parameters->loops_ds = readParamFile(params_dir, "loops.ds", _jmp_buf, thal_res);
   thal_parameters->stack_dh = readParamFile(params_dir, "stack.dh", _jmp_buf, thal_res);
   removeFirstColumn(thal_parameters->stack_dh);
   thal_parameters->stack_ds = readParamFile(params_dir, "stack.ds", _jmp_buf, thal_res);
   removeFirstColumn(thal_parameters->stack_ds);
   thal_parameters->stackmm_dh = readParamFile(params_dir, "stackmm.dh", _jmp_buf, thal_res);
   removeFirstColumn(thal_parameters->stackmm_dh);
   thal_parameters->stackmm_ds = readParamFile(params_dir, "stackmm.ds", _jmp_buf, thal_res);
   removeFirstColumn(thal_parameters->stackmm_ds);
   thal_parameters->tetraloop_dh = readParamFile(params_dir, "tetraloop.dh", _jmp_buf, thal_res);
   thal_parameters->tetraloop_ds = readParamFile(params_dir, "tetraloop.ds", _jmp_buf, thal_res);
   thal_parameters->triloop_dh = readParamFile(params_dir, "triloop.dh", _jmp_buf, thal_res);
   thal_parameters->triloop_ds = readParamFile(params_dir, "triloop.ds", _jmp_buf, thal_res);
   thal_parameters->tstack2_dh = readParamFile(params_dir, "tstack2.dh", _jmp_buf, thal_res);
   removeFirstColumn(thal_parameters->tstack2_dh);
   thal_parameters->tstack2_ds = readParamFile(params_dir, "tstack2.ds", _jmp_buf, thal_res);
   removeFirstColumn(thal_parameters->tstack2_ds);
   return 0;
}

/* ----- per-table loaders ----- */

void
getStack(double stackEntropies[5][5][5][5], double stackEnthalpies[5][5][5][5],
         const thal_parameters *thal_parameters, jmp_buf _jmp_buf, thal_results *thal_res)
{
   int i, j, ii, jj;
   char *ds_text_ptr = thal_parameters->stack_ds;
   char *dh_text_ptr = thal_parameters->stack_dh;
   for (i = 0; i < 5; ++i) {
      for (ii = 0; ii < 5; ++ii) {
         for (j = 0; j < 5; ++j) {
            for (jj = 0; jj < 5; ++jj) {
               if (i == 4 || j == 4 || ii == 4 || jj == 4) {
                  stackEntropies[i][ii][j][jj] = -1.0;
                  stackEnthalpies[i][ii][j][jj] = _INFINITY;
               } else {
                  stackEntropies[i][ii][j][jj] = readDouble(&ds_text_ptr, _jmp_buf, thal_res);
                  stackEnthalpies[i][ii][j][jj] = readDouble(&dh_text_ptr, _jmp_buf, thal_res);
                  if (!isFinite(stackEntropies[i][ii][j][jj]) || !isFinite(stackEnthalpies[i][ii][j][jj])) {
                     stackEntropies[i][ii][j][jj] = -1.0;
                     stackEnthalpies[i][ii][j][jj] = _INFINITY;
                  }
               }
            }
         }
      }
   }
}

void
getStackmm(double stackmmEntropies[5][5][5][5], double stackmmEnthalpies[5][5][5][5],
             const thal_parameters *thal_parameters, jmp_buf _jmp_buf, thal_results *thal_res)
{
   int i, j, ii, jj;
   char *ds_text_ptr = thal_parameters->stackmm_ds;
   char *dh_text_ptr = thal_parameters->stackmm_dh;
   for (i = 0; i < 5; ++i) {
      for (ii = 0; ii < 5; ++ii) {
         for (j = 0; j < 5; ++j) {
            for (jj = 0; jj < 5; ++jj) {
               if (i == 4 || j == 4 || ii == 4 || jj == 4) {
                  stackmmEntropies[i][ii][j][jj] = -1.0;
                  stackmmEnthalpies[i][ii][j][jj] = _INFINITY;
               } else {
                  stackmmEntropies[i][ii][j][jj] = readDouble(&ds_text_ptr, _jmp_buf, thal_res);
                  stackmmEnthalpies[i][ii][j][jj] = readDouble(&dh_text_ptr, _jmp_buf, thal_res);
                  if (!isFinite(stackmmEntropies[i][ii][j][jj]) || !isFinite(stackmmEnthalpies[i][ii][j][jj])) {
                     stackmmEntropies[i][ii][j][jj] = -1.0;
                     stackmmEnthalpies[i][ii][j][jj] = _INFINITY;
                  }
               }
            }
         }
      }
   }
}

void
getDangle(double dangleEntropies3[5][5][5], double dangleEnthalpies3[5][5][5],
          double dangleEntropies5[5][5][5], double dangleEnthalpies5[5][5][5],
          const thal_parameters *thal_parameters, jmp_buf _jmp_buf, thal_results *thal_res)
{
   int i, j, k;
   char *ds_text_ptr = thal_parameters->dangle_ds;
   char *dh_text_ptr = thal_parameters->dangle_dh;
   for (i = 0; i < 5; ++i)
     for (j = 0; j < 5; ++j)
       for (k = 0; k < 5; ++k) {
          if (i == 4 || j == 4) {
             dangleEntropies3[i][k][j] = -1.0;
             dangleEnthalpies3[i][k][j] = _INFINITY;
          } else if (k == 4) {
             dangleEntropies3[i][k][j] = -1.0;
             dangleEnthalpies3[i][k][j] = _INFINITY;
          } else {
             dangleEntropies3[i][k][j] = readDouble(&ds_text_ptr, _jmp_buf, thal_res);
             dangleEnthalpies3[i][k][j] = readDouble(&dh_text_ptr, _jmp_buf, thal_res);
             if (!isFinite(dangleEntropies3[i][k][j]) || !isFinite(dangleEnthalpies3[i][k][j])) {
                dangleEntropies3[i][k][j] = -1.0;
                dangleEnthalpies3[i][k][j] = _INFINITY;
             }
          }
       }

   for (i = 0; i < 5; ++i)
     for (j = 0; j < 5; ++j)
       for (k = 0; k < 5; ++k) {
          if (i == 4 || j == 4) {
             dangleEntropies5[i][j][k] = -1.0;
             dangleEnthalpies5[i][j][k] = _INFINITY;
          } else if (k == 4) {
             dangleEntropies5[i][j][k] = -1.0;
             dangleEnthalpies5[i][j][k] = _INFINITY;
          } else {
             dangleEntropies5[i][j][k] = readDouble(&ds_text_ptr, _jmp_buf, thal_res);
             dangleEnthalpies5[i][j][k] = readDouble(&dh_text_ptr, _jmp_buf, thal_res);
             if (!isFinite(dangleEntropies5[i][j][k]) || !isFinite(dangleEnthalpies5[i][j][k])) {
                dangleEntropies5[i][j][k] = -1.0;
                dangleEnthalpies5[i][j][k] = _INFINITY;
             }
          }
       }
}

void
getLoop(double hairpinLoopEntropies[30], double internalLoopEntropies[30], double bulgeLoopEntropies[30],
        double hairpinLoopEnthalpies[30], double internalLoopEnthalpies[30], double bulgeLoopEnthalpies[30],
        const thal_parameters *thal_parameters, jmp_buf _jmp_buf, thal_results *thal_res)
{
   int k;
   char *ds_text_ptr = thal_parameters->loops_ds;
   char *dh_text_ptr = thal_parameters->loops_dh;
   for (k = 0; k < 30; ++k) {
      readLoop(&ds_text_ptr, &internalLoopEntropies[k], &bulgeLoopEntropies[k], &hairpinLoopEntropies[k], _jmp_buf, thal_res);
      readLoop(&dh_text_ptr, &internalLoopEnthalpies[k], &bulgeLoopEnthalpies[k], &hairpinLoopEnthalpies[k], _jmp_buf, thal_res);
   }
}

void
getTstack2(double tstack2Entropies[5][5][5][5], double tstack2Enthalpies[5][5][5][5],
           const thal_parameters *thal_parameters, jmp_buf _jmp_buf, thal_results *thal_res)
{
   int i, j, ii, jj;
   char *ds_text_ptr = thal_parameters->tstack2_ds;
   char *dh_text_ptr = thal_parameters->tstack2_dh;
   for (i = 0; i < 5; ++i)
     for (ii = 0; ii < 5; ++ii)
       for (j = 0; j < 5; ++j)
         for (jj = 0; jj < 5; ++jj)
           if (i == 4 || j == 4) {
              tstack2Enthalpies[i][ii][j][jj] = _INFINITY;
              tstack2Entropies[i][ii][j][jj] = -1.0;
           } else if (ii == 4 || jj == 4) {
              tstack2Entropies[i][ii][j][jj] = 0.00000000001;
              tstack2Enthalpies[i][ii][j][jj] = 0.0;
           } else {
              tstack2Entropies[i][ii][j][jj] = readDouble(&ds_text_ptr, _jmp_buf, thal_res);
              tstack2Enthalpies[i][ii][j][jj] = readDouble(&dh_text_ptr, _jmp_buf, thal_res);
              if (!isFinite(tstack2Entropies[i][ii][j][jj]) || !isFinite(tstack2Enthalpies[i][ii][j][jj])) {
                 tstack2Entropies[i][ii][j][jj] = -1.0;
                 tstack2Enthalpies[i][ii][j][jj] = _INFINITY;
              }
           }
}

/* calc_hairpin_loop() looks the loop bonuses up with bsearch(), so the loop
   tables must be sorted by their loop. The bases are coded 0-4 by
   base2int(), so memcmp() orders them like compare_triloop_key() and
   compare_tetraloop_key(). The lines of a parameter file may be in any
   order. */
static int
compare_triloops(const void *element1, const void *element2)
{
   return memcmp(((const struct triloop *) element1)->loop_codes,
                 ((const struct triloop *) element2)->loop_codes, 5);
}

static int
compare_tetraloops(const void *element1, const void *element2)
{
   return memcmp(((const struct tetraloop *) element1)->loop_codes,
                 ((const struct tetraloop *) element2)->loop_codes, 6);
}

/* A loop given twice would make the bonus depend on which entry
   bsearch() finds */
static void
duplicate_loop_error(const char *loop_codes, int loop_len, const char *file_name,
              jmp_buf _jmp_buf, thal_results *thal_res)
{
   char loop_text[7];
   for (int i = 0; i < loop_len; i++) {
      loop_text[i] = "ACGTN"[(unsigned char) loop_codes[i]];
   }
   loop_text[loop_len] = '\0';
   snprintf(thal_res->msg, 255, "Duplicate entry %s in %s", loop_text, file_name);
   longjmp(_jmp_buf, 1);
}

/* The next two functions sort the loops of a file for bsearch(). A loop that
   appears twice is an error. */
static void
sortTriloops(struct triloop *triloops, int num_loops, const char *file_name,
             jmp_buf _jmp_buf, thal_results *thal_res)
{
   qsort(triloops, num_loops, sizeof(struct triloop), compare_triloops);
   for (int i = 1; i < num_loops; i++) {
      if (compare_triloops(&triloops[i - 1], &triloops[i]) == 0) {
         duplicate_loop_error(triloops[i].loop_codes, 5, file_name, _jmp_buf, thal_res);
      }
   }
}

static void
sortTetraloops(struct tetraloop *tetraloops, int num_loops, const char *file_name,
               jmp_buf _jmp_buf, thal_results *thal_res)
{
   qsort(tetraloops, num_loops, sizeof(struct tetraloop), compare_tetraloops);
   for (int i = 1; i < num_loops; i++) {
      if (compare_tetraloops(&tetraloops[i - 1], &tetraloops[i]) == 0) {
         duplicate_loop_error(tetraloops[i].loop_codes, 6, file_name, _jmp_buf, thal_res);
      }
   }
}

void
getTriloop(struct triloop **triloopEntropies, struct triloop **triloopEnthalpies,
           int *num_loops, const thal_parameters *thal_parameters, jmp_buf _jmp_buf, thal_results *thal_res)
{
   int i, storage_size;
   double bonus;
   char *ds_text_ptr = thal_parameters->triloop_ds;
   *num_loops = 0;
   storage_size = 16;
   if ((*triloopEntropies != NULL) && (*triloopEntropies != defaultTriloopEntropies)) {
      free(*triloopEntropies);
      *triloopEntropies = NULL;
   }
   *triloopEntropies = (struct triloop *) safe_calloc(16, sizeof(struct triloop), _jmp_buf, thal_res);
   while (readLoopBonus(&ds_text_ptr, (*triloopEntropies)[*num_loops].loop_codes, &bonus, 1, _jmp_buf, thal_res) != -1) {
      for (i = 0; i < 5; ++i)
        (*triloopEntropies)[*num_loops].loop_codes[i] = base2int((*triloopEntropies)[*num_loops].loop_codes[i]);
      (*triloopEntropies)[*num_loops].bonus = bonus;
      ++*num_loops;
      if (*num_loops == storage_size) {
         storage_size *= 2;
         *triloopEntropies = (struct triloop *) safe_realloc(*triloopEntropies, storage_size * sizeof(struct triloop), _jmp_buf, thal_res);
      }
   }
   /* realloc() to 0 bytes would free the block and return NULL */
   if (*num_loops > 0) {
      *triloopEntropies = (struct triloop *) safe_realloc(*triloopEntropies, *num_loops * sizeof(struct triloop), _jmp_buf, thal_res);
   }
   sortTriloops(*triloopEntropies, *num_loops, "triloop.ds", _jmp_buf, thal_res);
   int num_ds_loops = *num_loops;

   char *dh_text_ptr = thal_parameters->triloop_dh;
   *num_loops = 0;
   storage_size = 16;
   if ((*triloopEnthalpies != NULL) && (*triloopEnthalpies != defaultTriloopEnthalpies)) {
      free(*triloopEnthalpies);
      *triloopEnthalpies = NULL;
   }
   *triloopEnthalpies = (struct triloop *) safe_calloc(16, sizeof(struct triloop), _jmp_buf, thal_res);
   while (readLoopBonus(&dh_text_ptr, (*triloopEnthalpies)[*num_loops].loop_codes, &bonus, 1, _jmp_buf, thal_res) != -1) {
      for (i = 0; i < 5; ++i)
        (*triloopEnthalpies)[*num_loops].loop_codes[i] = base2int((*triloopEnthalpies)[*num_loops].loop_codes[i]);
      (*triloopEnthalpies)[*num_loops].bonus = bonus;
      ++*num_loops;
      if (*num_loops == storage_size) {
         storage_size *= 2;
         *triloopEnthalpies = (struct triloop *) safe_realloc(*triloopEnthalpies, storage_size * sizeof(struct triloop), _jmp_buf, thal_res);
      }
   }
   /* realloc() to 0 bytes would free the block and return NULL */
   if (*num_loops > 0) {
      *triloopEnthalpies = (struct triloop *) safe_realloc(*triloopEnthalpies, *num_loops * sizeof(struct triloop), _jmp_buf, thal_res);
   }
   sortTriloops(*triloopEnthalpies, *num_loops, "triloop.dh", _jmp_buf, thal_res);
   /* Both tables are searched with the same count */
   if (*num_loops != num_ds_loops) {
      strcpy(thal_res->msg, "triloop.ds and triloop.dh differ in the number of entries");
      longjmp(_jmp_buf, 1);
   }
}

void
getTetraloop(struct tetraloop **tetraloopEntropies, struct tetraloop **tetraloopEnthalpies,
             int *num_loops, const thal_parameters *thal_parameters, jmp_buf _jmp_buf, thal_results *thal_res)
{
   int i, storage_size;
   double bonus;
   char *ds_text_ptr = thal_parameters->tetraloop_ds;
   *num_loops = 0;
   storage_size = 16;
   if ((*tetraloopEntropies != NULL) && (*tetraloopEntropies != defaultTetraloopEntropies)) {
      free(*tetraloopEntropies);
      *tetraloopEntropies = NULL;
   }
   *tetraloopEntropies = (struct tetraloop *) safe_calloc(16, sizeof(struct tetraloop), _jmp_buf, thal_res);
   while (readLoopBonus(&ds_text_ptr, (*tetraloopEntropies)[*num_loops].loop_codes, &bonus, 0, _jmp_buf, thal_res) != -1) {
      for (i = 0; i < 6; ++i)
        (*tetraloopEntropies)[*num_loops].loop_codes[i] = base2int((*tetraloopEntropies)[*num_loops].loop_codes[i]);
      (*tetraloopEntropies)[*num_loops].bonus = bonus;
      ++*num_loops;
      if (*num_loops == storage_size) {
         storage_size *= 2;
         *tetraloopEntropies = (struct tetraloop *) safe_realloc(*tetraloopEntropies, storage_size * sizeof(struct tetraloop), _jmp_buf, thal_res);
      }
   }
   /* realloc() to 0 bytes would free the block and return NULL */
   if (*num_loops > 0) {
      *tetraloopEntropies = (struct tetraloop *) safe_realloc(*tetraloopEntropies, *num_loops * sizeof(struct tetraloop), _jmp_buf, thal_res);
   }
   sortTetraloops(*tetraloopEntropies, *num_loops, "tetraloop.ds", _jmp_buf, thal_res);
   int num_ds_loops = *num_loops;

   char *dh_text_ptr = thal_parameters->tetraloop_dh;
   *num_loops = 0;
   storage_size = 16;
   if ((*tetraloopEnthalpies != NULL) && (*tetraloopEnthalpies != defaultTetraloopEnthalpies)) {
      free(*tetraloopEnthalpies);
      *tetraloopEnthalpies = NULL;
   }
   *tetraloopEnthalpies = (struct tetraloop *) safe_calloc(16, sizeof(struct tetraloop), _jmp_buf, thal_res);
   while (readLoopBonus(&dh_text_ptr, (*tetraloopEnthalpies)[*num_loops].loop_codes, &bonus, 0, _jmp_buf, thal_res) != -1) {
      for (i = 0; i < 6; ++i)
        (*tetraloopEnthalpies)[*num_loops].loop_codes[i] = base2int((*tetraloopEnthalpies)[*num_loops].loop_codes[i]);
      (*tetraloopEnthalpies)[*num_loops].bonus = bonus;
      ++*num_loops;
      if (*num_loops == storage_size) {
         storage_size *= 2;
         *tetraloopEnthalpies = (struct tetraloop *) safe_realloc(*tetraloopEnthalpies, storage_size * sizeof(struct tetraloop), _jmp_buf, thal_res);
      }
   }
   /* realloc() to 0 bytes would free the block and return NULL */
   if (*num_loops > 0) {
      *tetraloopEnthalpies = (struct tetraloop *) safe_realloc(*tetraloopEnthalpies, *num_loops * sizeof(struct tetraloop), _jmp_buf, thal_res);
   }
   sortTetraloops(*tetraloopEnthalpies, *num_loops, "tetraloop.dh", _jmp_buf, thal_res);
   /* Both tables are searched with the same count */
   if (*num_loops != num_ds_loops) {
      strcpy(thal_res->msg, "tetraloop.ds and tetraloop.dh differ in the number of entries");
      longjmp(_jmp_buf, 1);
   }
}

void
fill_atpS(double at_penalty, double atpS[5][5])
{
   int i, j;
   for (i = 0; i < 5; ++i)
     for (j = 0; j < 5; ++j)
       atpS[i][j] = 0.00000000001;
   atpS[0][3] = atpS[3][0] = at_penalty;
}

void
fill_atpH(double at_penalty, double atpH[5][5])
{
   int i, j;
   for (i = 0; i < 5; ++i)
     for (j = 0; j < 5; ++j)
       atpH[i][j] = 0.0;
   atpH[0][3] = atpH[3][0] = at_penalty;
}

/* ----- top-level dispatch ----- */

/* Read the thermodynamic values (parameters) from the parameter strings
   in `thal_parameters` into the static parameter tables (defined in this TU via
   thal_default_params.h).  Return 0 on success and -1 on error. */
int
get_thermodynamic_values(const thal_parameters *thal_parameters, thal_results *thal_res)
{
   jmp_buf _jmp_buf;
   if (setjmp(_jmp_buf) != 0) {
      /* Don't leave loop tables behind whose sizes do not match the
         counts; thal() searches them with numTriloops/numTetraloops. */
      destroy_thal_structures();
      return -1;
   }
   getStack(stackEntropies, stackEnthalpies, thal_parameters, _jmp_buf, thal_res);
   getStackmm(stackmmEntropies, stackmmEnthalpies, thal_parameters, _jmp_buf, thal_res);
   getDangle(dangleEntropies3, dangleEnthalpies3, dangleEntropies5, dangleEnthalpies5, thal_parameters, _jmp_buf, thal_res);
   getLoop(hairpinLoopEntropies, internalLoopEntropies, bulgeLoopEntropies, hairpinLoopEnthalpies,
           internalLoopEnthalpies, bulgeLoopEnthalpies, thal_parameters, _jmp_buf, thal_res);
   getTstack2(tstack2Entropies, tstack2Enthalpies, thal_parameters, _jmp_buf, thal_res);
   getTriloop(&triloopEntropies, &triloopEnthalpies, &numTriloops, thal_parameters, _jmp_buf, thal_res);
   getTetraloop(&tetraloopEntropies, &tetraloopEnthalpies, &numTetraloops, thal_parameters, _jmp_buf, thal_res);
   fill_atpS(AT_S, atpS);
   fill_atpH(AT_H, atpH);
   return 0;
}

void
destroy_thal_structures(void)
{
   /* Free loaded loop tables and fall back to the built-in ones,
      together with their sizes: calc_hairpin_loop() searches the tables
      whenever numTriloops/numTetraloops is not 0, so thal() can still
      be called afterwards. */
   if ((triloopEntropies != NULL) && (triloopEntropies != defaultTriloopEntropies)) {
      free(triloopEntropies);
   }
   triloopEntropies = defaultTriloopEntropies;
   if ((triloopEnthalpies != NULL) && (triloopEnthalpies != defaultTriloopEnthalpies)) {
      free(triloopEnthalpies);
   }
   triloopEnthalpies = defaultTriloopEnthalpies;
   if ((tetraloopEntropies != NULL) && (tetraloopEntropies != defaultTetraloopEntropies)) {
      free(tetraloopEntropies);
   }
   tetraloopEntropies = defaultTetraloopEntropies;
   if ((tetraloopEnthalpies != NULL) && (tetraloopEnthalpies != defaultTetraloopEnthalpies)) {
      free(tetraloopEnthalpies);
   }
   tetraloopEnthalpies = defaultTetraloopEnthalpies;
   numTriloops = (int) (sizeof(defaultTriloopEntropies)
                        / sizeof(defaultTriloopEntropies[0]));
   numTetraloops = (int) (sizeof(defaultTetraloopEntropies)
                          / sizeof(defaultTetraloopEntropies[0]));
}

void
thal_restore_default_values(void)
{
   /* The tables that get_thermodynamic_values() overwrites get the
      built-in values back from their constant copies in
      thal_default_params.h */
   memcpy(stackEntropies, defaultStackEntropies, sizeof(stackEntropies));
   memcpy(stackEnthalpies, defaultStackEnthalpies, sizeof(stackEnthalpies));
   memcpy(stackmmEntropies, defaultStackmmEntropies, sizeof(stackmmEntropies));
   memcpy(stackmmEnthalpies, defaultStackmmEnthalpies, sizeof(stackmmEnthalpies));
   memcpy(tstack2Entropies, defaultTstack2Entropies, sizeof(tstack2Entropies));
   memcpy(tstack2Enthalpies, defaultTstack2Enthalpies, sizeof(tstack2Enthalpies));
   memcpy(dangleEntropies3, defaultDangleEntropies3, sizeof(dangleEntropies3));
   memcpy(dangleEnthalpies3, defaultDangleEnthalpies3, sizeof(dangleEnthalpies3));
   memcpy(dangleEntropies5, defaultDangleEntropies5, sizeof(dangleEntropies5));
   memcpy(dangleEnthalpies5, defaultDangleEnthalpies5, sizeof(dangleEnthalpies5));
   memcpy(internalLoopEntropies, defaultInternalLoopEntropies, sizeof(internalLoopEntropies));
   memcpy(internalLoopEnthalpies, defaultInternalLoopEnthalpies, sizeof(internalLoopEnthalpies));
   memcpy(bulgeLoopEntropies, defaultBulgeLoopEntropies, sizeof(bulgeLoopEntropies));
   memcpy(bulgeLoopEnthalpies, defaultBulgeLoopEnthalpies, sizeof(bulgeLoopEnthalpies));
   memcpy(hairpinLoopEntropies, defaultHairpinLoopEntropies, sizeof(hairpinLoopEntropies));
   memcpy(hairpinLoopEnthalpies, defaultHairpinLoopEnthalpies, sizeof(hairpinLoopEnthalpies));
   /* The built-in AT penalties are the values of fill_atpS() and fill_atpH() */
   fill_atpS(AT_S, atpS);
   fill_atpH(AT_H, atpH);
   /* Loaded loop tables are freed, the built-in ones are used again */
   destroy_thal_structures();
}
