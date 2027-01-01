/* thal_draw.c — secondary-structure text-art renderers for thal().
   Split out of thal.c.  thal() calls drawDimer() only when thal_mode !=
   THL_FAST, but report_hairpin() in every mode: it also sets the values of the
   hairpin in thal_results (tm, dg, ds and dh). */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "thal_internal.h"

/* String-builder helpers — only used by the drawDimer/report_hairpin output
   formatting below. */
static void
append_char(char *text_so_far, char new_char)
{
   text_so_far[strlen(text_so_far) + 1] = 0;
   text_so_far[strlen(text_so_far)] = new_char;
}

/* Append new_text to *drawing, which the first call allocates and later ones
   enlarge when it is full; *storage_size is its size */
static void
append_to_drawing(char **drawing, int *storage_size, thal_results *thal_res,
                   const char *new_text, jmp_buf _jmp_buf)
{
   int drawing_len, new_text_len;
   if (new_text == NULL) {
      return;
   }
   if (*drawing == NULL) {
      *drawing = (char *) thal_malloc(sizeof(char) * 500, _jmp_buf, thal_res);
      *drawing[0] = '\0';
      *storage_size = 500;
   }
   drawing_len = strlen(*drawing);
   new_text_len = strlen(new_text);
   if (drawing_len + new_text_len + 1 > *storage_size) {
      *storage_size += 4 * (new_text_len + 1);
      *drawing = (char *) thal_realloc(*drawing, *storage_size, _jmp_buf, thal_res);
   }
   strcpy(*drawing + drawing_len, new_text);
}

static void
append_char_to_drawing(char **drawing, int *storage_size, thal_results *thal_res,
                 const char new_char, jmp_buf _jmp_buf)
{
   char new_text[3];
   new_text[0] = new_char;
   new_text[1] = '\0';
   append_to_drawing(drawing, storage_size, thal_res, new_text, _jmp_buf);
}

/* Prints or draws a dimer, depending on thal_mode; its values must already be
   in thal_res. partner1, partner2: partner of each base of strand1 and strand2,
   counted from 1, 0 = unpaired; at least one pair is required. strand2 is the
   reversed copy (3' to 5'). Returns the drawing (THL_STRUCT), which the caller
   of thal() frees, or NULL. */
char *
drawDimer(int *partner1, int *partner2, const thal_mode thal_mode, double temp_kelvin,
          const unsigned char *strand1, const unsigned char *strand2,
          int strand1_len, int strand2_len, jmp_buf _jmp_buf, thal_results *thal_res)
{
   (void) temp_kelvin; /* not used, dG is already in thal_res */
   int  storage_size = 0;
   char *sec_struct = NULL;
   int column, label_missing;
   char vals_line[400];
   char* drawing_lines[4];
   int i, j, k, num_unpaired1, num_unpaired2;
   /* The four lines of the drawing, all of the same length: the unpaired and
      the paired bases of strand1, the paired and the unpaired ones of
      strand2 */
   char* duplex_lines[4];

   if (thal_mode != THL_STRUCT) {
      printf("Calculated thermodynamical parameters for dimer:\tdS = %g\tdH = %g\tdG = %g\tt = %g\n",
            (double) thal_res->ds, (double) thal_res->dh, (double) thal_res->dg, (double) thal_res->tm);
   } else {
      snprintf(vals_line, 400, "Tm: %.1f&deg;C  dG: %.0f cal/mol  dH: %.0f cal/mol  dS: %.0f cal/mol*K\\n",
               (double) thal_res->tm, (double) thal_res->dg, (double) thal_res->dh, (double) thal_res->ds);
   }

   duplex_lines[0] = (char*) thal_malloc(strand1_len + strand2_len + 1, _jmp_buf, thal_res);
   duplex_lines[1] = (char*) thal_malloc(strand1_len + strand2_len + 1, _jmp_buf, thal_res);
   duplex_lines[2] = (char*) thal_malloc(strand1_len + strand2_len + 1, _jmp_buf, thal_res);
   duplex_lines[3] = (char*) thal_malloc(strand1_len + strand2_len + 1, _jmp_buf, thal_res);
   duplex_lines[0][0] = duplex_lines[1][0] = duplex_lines[2][0] = duplex_lines[3][0] = 0;

   i = 0;
   num_unpaired1 = 0;
   while (partner1[i++] == 0) ++num_unpaired1;
   j = 0;
   num_unpaired2 = 0;
   while (partner2[j++] == 0) ++num_unpaired2;

   if (num_unpaired1 >= num_unpaired2){
      for (i = 0; i < num_unpaired1; ++i) {
         append_char(duplex_lines[0], strand1[i]);
         append_char(duplex_lines[1], ' ');
         append_char(duplex_lines[2], ' ');
      }
      for (j = 0; j < num_unpaired1 - num_unpaired2; ++j) append_char(duplex_lines[3], ' ');
      for (j = 0; j < num_unpaired2; ++j) append_char(duplex_lines[3], strand2[j]);
   } else {
      for (j = 0; j < num_unpaired2; ++j) {
         append_char(duplex_lines[3], strand2[j]);
         append_char(duplex_lines[1], ' ');
         append_char(duplex_lines[2], ' ');
      }
      for (i = 0; i < num_unpaired2 - num_unpaired1; ++i)
        append_char(duplex_lines[0], ' ');
      for (i = 0; i < num_unpaired1; ++i)
        append_char(duplex_lines[0], strand1[i]);
   }
   i = num_unpaired1 + 1;
   j = num_unpaired2 + 1;

   while (i <= strand1_len) {
      while (i <= strand1_len && partner1[i - 1] != 0 && j <= strand2_len && partner2[j - 1] != 0) {
         append_char(duplex_lines[0], ' ');
         append_char(duplex_lines[1], strand1[i - 1]);
         append_char(duplex_lines[2], strand2[j - 1]);
         append_char(duplex_lines[3], ' ');
         ++i;
         ++j;
      }
      num_unpaired1 = 0;
      while (i <= strand1_len && partner1[i - 1] == 0) {
         append_char(duplex_lines[0], strand1[i - 1]);
         append_char(duplex_lines[1], ' ');
         ++num_unpaired1;
         ++i;
      }
      num_unpaired2 = 0;
      while (j <= strand2_len && partner2[j - 1] == 0) {
         append_char(duplex_lines[2], ' ');
         append_char(duplex_lines[3], strand2[j - 1]);
         ++num_unpaired2;
         ++j;
      }
      if (num_unpaired1 < num_unpaired2)
        for (k = 0; k < num_unpaired2 - num_unpaired1; ++k) {
           append_char(duplex_lines[0], '-');
           append_char(duplex_lines[1], ' ');
        }
      else if (num_unpaired1 > num_unpaired2)
        for (k = 0; k < num_unpaired1 - num_unpaired2; ++k) {
           append_char(duplex_lines[2], ' ');
           append_char(duplex_lines[3], '-');
        }
   }
   if (thal_mode == THL_GENERAL) {
     printf("SEQ\t");
     printf("%s\n", duplex_lines[0]);
     printf("SEQ\t");
     printf("%s\n", duplex_lines[1]);
     printf("STR\t");
     printf("%s\n", duplex_lines[2]);
     printf("STR\t");
     printf("%s\n", duplex_lines[3]);
   }
   if (thal_mode == THL_STRUCT) {
     drawing_lines[3] = NULL;
     drawing_lines[0] = (char*) thal_malloc(strand1_len + strand2_len + 10, _jmp_buf, thal_res);
     drawing_lines[1] = (char*) thal_malloc(strand1_len + strand2_len + 10, _jmp_buf, thal_res);
     drawing_lines[2] = (char*) thal_malloc(strand1_len + strand2_len + 10, _jmp_buf, thal_res);
     drawing_lines[0][0] = drawing_lines[1][0] = drawing_lines[2][0] = '\0';

     /* Join top primer */
     strcpy(drawing_lines[0], "   ");
     strcat(drawing_lines[0], duplex_lines[0]);
     column = 0;
     while (duplex_lines[1][column] != '\0') {
       if (duplex_lines[1][column] != ' ') {
         drawing_lines[0][column + 3] = duplex_lines[1][column];
       }
       column++;
     }
     if (strlen(duplex_lines[1]) > strlen(duplex_lines[0])) {
       drawing_lines[0][strlen(duplex_lines[1]) + 3] = '\0';
     }
     /* Clean Ends */
     column = strlen(drawing_lines[0]) - 1;
     while (column > 0 && (drawing_lines[0][column] == ' ' || drawing_lines[0][column] == '-')) {
       drawing_lines[0][column--] = '\0';
     }
     /* Write the 5' */
     column = 3;
     label_missing = 1;
     while (drawing_lines[0][column] != '\0' && label_missing == 1) {
       if (drawing_lines[0][column] != ' ') {
         drawing_lines[0][column - 3] = '5';
         drawing_lines[0][column - 2] = '\'';
         label_missing = 0;
       }
       column++;
     }

     /* Create the align tics */
     strcpy(drawing_lines[1], "     ");
     for (i = 0 ; i < strlen(duplex_lines[1]) ; i++) {
       if (duplex_lines[1][i] != ' ' && duplex_lines[1][i] != '-') {
         drawing_lines[1][i + 3] = '|';
       } else {
         drawing_lines[1][i + 3] = ' ';
       }
       drawing_lines[1][i + 4] = '\0';
     }
     /* Clean Ends */
     column = strlen(drawing_lines[1]) - 1;
     while (column > 0 && drawing_lines[1][column] == ' ') {
       drawing_lines[1][column--] = '\0';
     }
     /* Join bottom primer */
     strcpy(drawing_lines[2], "   ");
     strcat(drawing_lines[2], duplex_lines[2]);
     column = 0;
     while (duplex_lines[3][column] != '\0') {
       if (duplex_lines[3][column] != ' ') {
         drawing_lines[2][column + 3] = duplex_lines[3][column];
       }
       column++;
     }
     if (strlen(duplex_lines[3]) > strlen(duplex_lines[2])) {
       drawing_lines[2][strlen(duplex_lines[3]) + 3] = '\0';
     }
     /* Clean Ends */
     column = strlen(drawing_lines[2]) - 1;
     while (column > 0 && (drawing_lines[2][column] == ' ' || drawing_lines[2][column] == '-')) {
       drawing_lines[2][column--] = '\0';
     }
     /* Write the 3' */
     column = 3;
     label_missing = 1;
     while (drawing_lines[2][column] != '\0' && label_missing == 1) {
       if (drawing_lines[2][column] != ' ') {
         drawing_lines[2][column - 3] = '3';
         drawing_lines[2][column - 2] = '\'';
         label_missing = 0;
       }
       column++;
     }

     append_to_drawing(&drawing_lines[3], &storage_size, thal_res, vals_line, _jmp_buf);
     append_to_drawing(&drawing_lines[3], &storage_size, thal_res, drawing_lines[0], _jmp_buf);
     append_to_drawing(&drawing_lines[3], &storage_size, thal_res, " 3\'\\n", _jmp_buf);
     append_to_drawing(&drawing_lines[3], &storage_size, thal_res, drawing_lines[1], _jmp_buf);
     append_to_drawing(&drawing_lines[3], &storage_size, thal_res, "\\n", _jmp_buf);
     append_to_drawing(&drawing_lines[3], &storage_size, thal_res, drawing_lines[2], _jmp_buf);
     append_to_drawing(&drawing_lines[3], &storage_size, thal_res, " 5\'\\n", _jmp_buf);

     /* The drawing outlives thal(), which frees its own memory at the end, so
        it gets a block of its own. This must be the last call that can jump,
        otherwise the block would be lost. */
     sec_struct = (char *) safe_malloc(strlen(drawing_lines[3]) + 1, _jmp_buf, thal_res);
     strcpy(sec_struct, drawing_lines[3]);
   }
   return sec_struct;
}

/* Calculates the melting temperature and dG of a hairpin from its H (dh) and
   S (ds) and stores all four values in thal_res, in every mode. Then prints or
   draws the hairpin, depending on thal_mode. partner: partner of each base,
   counted from 1, 0 = unpaired. temp_kelvin: temperature of dG in Kelvin.
   tm_corr is added to the melting temperature. Returns the drawing
   (THL_STRUCT), which the caller of thal() frees, or NULL. */
char *
report_hairpin(int *partner, double dh, double ds, const thal_mode thal_mode, double temp_kelvin,
            double tm_corr,
            const unsigned char *strand1, const unsigned char *strand2,
            int strand1_len, int strand2_len,
            jmp_buf _jmp_buf, thal_results *thal_res)
{
   (void) strand2;
   (void) strand2_len;
   int  storage_size = 0;
   char *sec_struct;
   int last_open, first_close, loop_span, top_loop_end, bottom_loop_start, top_len, bottom_len;
   int pair_left, pair_right, pair_next_left, pair_next_right, num_unpaired_left, num_unpaired_right, num_unpaired_max, in_stem;
   char *top_arm, *pair_line, *bottom_arm;
   int top_indent, bottom_indent;
   char turn_char;
   char vals_line[400];
   char* drawing;
   /* Plain text */
   int i;
   sec_struct = NULL;
   double dg, tm;
   if (!isFinite(ds) || !isFinite(dh)) {
      if((thal_mode != THL_FAST) && (thal_mode != THL_DEBUG_F)) {
        if (thal_mode != THL_STRUCT) {
          printf("0\tdS = %g\tdH = %g\tinf\tinf\n", (double) ds,(double) dh);
#ifdef DEBUG
          fputs("No temperature could be calculated\n",stderr);
#endif
        }
      } else {
         thal_res->tm = 0.0; /* lets use generalization here */
         strcpy(thal_res->msg, "No predicted sec struc for given seq\n");
      }
   } else {
      /* ds already holds the salt correction, see thal() */
      if (dh >= 0.0) {
         tm = 0.0; /* never forms, see thal() */
      } else {
         tm = (dh / ds) - KELVIN_OFFSET;
         if (tm_corr != 0.0) {
            tm += tm_corr; /* DMSO and formamide, see tm_correction() in thal.c */
         }
      }
      dg = dh - (temp_kelvin * ds);
      thal_res->dg = dg;
      thal_res->ds = ds;
      thal_res->dh = dh;
      thal_res->tm = (double) tm;
      if((thal_mode != THL_FAST) && (thal_mode != THL_DEBUG_F)) {
         if (thal_mode != THL_STRUCT) {
           printf("Calculated thermodynamical parameters for hairpin:\tdS = %g\tdH = %g\tdG = %g\tt = %g\n",
                  (double) ds, (double) dh, (double) dg, (double) tm);
         } else {
           snprintf(vals_line, 400, "Tm: %.1f&deg;C  dG: %.0f cal/mol  dH: %.0f cal/mol  dS: %.0f cal/mol*K\\n",
                   (double) tm, (double) dg, (double) dh, (double) ds);
         }
      } else {
         return NULL;
      }
   }
   /* plain-text output */
   char* pairing_marks;
   pairing_marks = (char*) thal_malloc(strand1_len, _jmp_buf, thal_res);
   for(i = 0; i < strand1_len; ++i) pairing_marks[i] = '0';
   for(i = 1; i < strand1_len+1; ++i) {
      if(partner[i-1] == 0) {
         pairing_marks[(i-1)] = '-';
      } else {
         if(partner[i-1] > (i-1)) {
            pairing_marks[(partner[i-1]-1)]='\\';
         } else  {
            pairing_marks[(partner[i-1]-1)]='/';
         }
      }
   }
   if ((thal_mode == THL_GENERAL) || (thal_mode == THL_DEBUG)) {
     printf("SEQ\t");
     for(i = 0; i < strand1_len; ++i) printf("%c",pairing_marks[i]);
     printf("\nSTR\t%s\n", strand1);
   }
   if (thal_mode == THL_STRUCT) {
     drawing = NULL;

     append_to_drawing(&drawing, &storage_size, thal_res, vals_line, _jmp_buf);

     last_open = -1;
     first_close = -1;
     turn_char = '|';
     for(i = 0; i < strand1_len; ++i) {
       if (pairing_marks[i] == '/') {
         last_open = i;
       }
       if ((first_close == -1) && (pairing_marks[i] == '\\')) {
         first_close = i;
       }
     }
     /* The folding below assumes one stem. With several stems (the
        first '\' before the last '/') print the sequence and the
        structure in dot-bracket notation instead of a wrong picture.
        Brackets instead of the '/' and '\' of ntthal, because a
        backslash could be taken for part of the "\n" escape. */
     if (first_close != -1 && first_close < last_open) {
       append_to_drawing(&drawing, &storage_size, thal_res, "5' ", _jmp_buf);
       for (i = 0 ; i < strand1_len ; i++) {
         append_char_to_drawing(&drawing, &storage_size, thal_res, (char) strand1[i], _jmp_buf);
       }
       append_to_drawing(&drawing, &storage_size, thal_res, " 3'\\n   ", _jmp_buf);
       for (i = 0 ; i < strand1_len ; i++) {
         if (pairing_marks[i] == '/') {
           append_char_to_drawing(&drawing, &storage_size, thal_res, '(', _jmp_buf);
         } else if (pairing_marks[i] == '\\') {
           append_char_to_drawing(&drawing, &storage_size, thal_res, ')', _jmp_buf);
         } else {
           append_char_to_drawing(&drawing, &storage_size, thal_res, '.', _jmp_buf);
         }
       }
       append_to_drawing(&drawing, &storage_size, thal_res, "\\n", _jmp_buf);
       sec_struct = (char *) safe_malloc(strlen(drawing) + 1, _jmp_buf, thal_res);
       strcpy(sec_struct, drawing);
       return sec_struct;
     }
     /* Build the two arms column by column, from the outermost base pair
        to the loop, so that paired bases stand one above the other. In a
        bulge or an asymmetric internal loop the side with fewer unpaired
        bases is filled with '-', as in the drawing of dimers.
        top_arm is the 5' arm, pair_line the line with the tics and
        bottom_arm the 3' arm, written backwards. */
     top_arm = (char*) thal_malloc(2 * strand1_len + 2, _jmp_buf, thal_res);
     pair_line = (char*) thal_malloc(2 * strand1_len + 2, _jmp_buf, thal_res);
     bottom_arm = (char*) thal_malloc(2 * strand1_len + 2, _jmp_buf, thal_res);
     top_len = 0;
     bottom_len = 0;
     pair_left = -1;
     pair_right = -1;
     for (i = 0 ; i < strand1_len ; i++) {
       if (partner[i] > 0) {
         pair_left = i;
         pair_right = partner[i] - 1;
         break;
       }
     }
     if (pair_left >= 0) {
       /* Unpaired bases outside of the stem */
       for (i = 0 ; i < pair_left ; i++) {
         top_arm[top_len] = (char) strand1[i];
         pair_line[top_len] = ' ';
         top_len++;
       }
       for (i = strand1_len - 1 ; i > pair_right ; i--) {
         bottom_arm[bottom_len++] = (char) strand1[i];
       }
       /* The stem: one column for each base pair (pair_left, pair_right) */
       in_stem = 1;
       while (in_stem) {
         top_arm[top_len] = (char) strand1[pair_left];
         pair_line[top_len] = '|';
         top_len++;
         bottom_arm[bottom_len++] = (char) strand1[pair_right];
         /* The next base pair towards the loop */
         pair_next_left = pair_left + 1;
         while (pair_next_left < pair_right && partner[pair_next_left] == 0) {
           pair_next_left++;
         }
         if (pair_next_left >= pair_right || partner[pair_next_left] - 1 < pair_next_left) {
           in_stem = 0;
         } else {
           pair_next_right = partner[pair_next_left] - 1;
           /* Unpaired bases between the two base pairs on each side */
           num_unpaired_left = pair_next_left - pair_left - 1;
           num_unpaired_right = pair_right - pair_next_right - 1;
           num_unpaired_max = num_unpaired_left;
           if (num_unpaired_right > num_unpaired_max) {
             num_unpaired_max = num_unpaired_right;
           }
           for (i = 0 ; i < num_unpaired_max ; i++) {
             if (i < num_unpaired_left) {
               top_arm[top_len] = (char) strand1[pair_left + 1 + i];
             } else {
               top_arm[top_len] = '-';
             }
             pair_line[top_len] = ' ';
             top_len++;
             if (i < num_unpaired_right) {
               bottom_arm[bottom_len++] = (char) strand1[pair_right - 1 - i];
             } else {
               bottom_arm[bottom_len++] = '-';
             }
           }
           pair_left = pair_next_left;
           pair_right = pair_next_right;
         }
       }
       /* The loop between the innermost base pair: one half on each arm.
          With an odd number of bases the middle one is drawn in the turn. */
       loop_span = pair_right - pair_left;
       if (loop_span % 2 == 0) {
         top_loop_end = pair_left + loop_span / 2 - 1;
         turn_char = (char) strand1[top_loop_end + 1];
         bottom_loop_start = top_loop_end + 2;
       } else {
         top_loop_end = pair_left + (loop_span - 1) / 2;
         bottom_loop_start = top_loop_end + 1;
       }
       for (i = pair_left + 1 ; i <= top_loop_end ; i++) {
         top_arm[top_len] = (char) strand1[i];
         pair_line[top_len] = ' ';
         top_len++;
       }
       for (i = pair_right - 1 ; i >= bottom_loop_start ; i--) {
         bottom_arm[bottom_len++] = (char) strand1[i];
       }
     }
     /* The shorter arm is shifted to the right, both arms end at the turn */
     top_indent = 0;
     bottom_indent = 0;
     if (top_len > bottom_len) {
       bottom_indent = top_len - bottom_len + 1;
     }
     if (bottom_len > top_len) {
       top_indent = bottom_len - top_len;
     }
     for (i = 0 ; i < top_indent ; i++) {
       append_char_to_drawing(&drawing, &storage_size, thal_res, ' ', _jmp_buf);
     }
     append_to_drawing(&drawing, &storage_size, thal_res, "5' ", _jmp_buf);
     for (i = 0 ; i < top_len ; i++) {
       append_char_to_drawing(&drawing, &storage_size, thal_res, top_arm[i], _jmp_buf);
     }
     append_to_drawing(&drawing, &storage_size, thal_res, "U+2510\\n   ", _jmp_buf);
     for (i = 0 ; i < top_indent ; i++) {
       append_char_to_drawing(&drawing, &storage_size, thal_res, ' ', _jmp_buf);
     }
     for (i = 0 ; i < top_len ; i++) {
       append_char_to_drawing(&drawing, &storage_size, thal_res, pair_line[i], _jmp_buf);
     }
     if (turn_char == '|' ) {
       append_to_drawing(&drawing, &storage_size, thal_res, "U+2502", _jmp_buf);
     } else {
       append_char_to_drawing(&drawing, &storage_size, thal_res, turn_char, _jmp_buf);
     }
     append_to_drawing(&drawing, &storage_size, thal_res, "\\n", _jmp_buf);
     for (i = 0 ; i < bottom_indent - 1 ; i++) {
       append_char_to_drawing(&drawing, &storage_size, thal_res, ' ', _jmp_buf);
     }
     append_to_drawing(&drawing, &storage_size, thal_res, "3' ", _jmp_buf);
     for (i = 0 ; i < bottom_len ; i++) {
       append_char_to_drawing(&drawing, &storage_size, thal_res, bottom_arm[i], _jmp_buf);
     }
     append_to_drawing(&drawing, &storage_size, thal_res, "U+2518\\n", _jmp_buf);

     /* The last call that can jump, see drawDimer() */
     sec_struct = (char *) safe_malloc(strlen(drawing) + 1, _jmp_buf, thal_res);
     strcpy(sec_struct, drawing);
   }
   return sec_struct;
}
