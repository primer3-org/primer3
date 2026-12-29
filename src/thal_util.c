/* thal_util.c — shared utilities used by multiple thal*.c TUs but not
   tied to either the algorithm (thal.c), the parameter loaders
   (thal_params.c), the dump instrumentation (thal_trace.c), or the
   structure-rendering code (thal_draw.c).

   For now, just the longjmp-on-OOM malloc wrappers, and the same for the
   memory of one thal() call, which is freed together. */

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "thal_internal.h"

void *
safe_calloc(size_t m, size_t n, jmp_buf _jmp_buf, thal_results *o)
{
   void *ptr;
   if (!(ptr = calloc(m, n))) {
#ifdef DEBUG
      fputs("Error in calloc()\n", stderr);
#endif
      strcpy(o->msg, "Out of memory");
      errno = ENOMEM;
      longjmp(_jmp_buf, 1);
   }
   return ptr;
}

void *
safe_malloc(size_t n, jmp_buf _jmp_buf, thal_results *o)
{
   void *ptr;
   if (!(ptr = malloc(n))) {
#ifdef DEBUG
      fputs("Error in malloc()\n", stderr);
#endif
      strcpy(o->msg, "Out of memory");
      errno = ENOMEM;
      longjmp(_jmp_buf, 1);
   }
   return ptr;
}

void *
safe_realloc(void *ptr, size_t n, jmp_buf _jmp_buf, thal_results *o)
{
   ptr = realloc(ptr, n);
   if (ptr == NULL) {
#ifdef DEBUG
      fputs("Error in realloc()\n", stderr);
#endif
      strcpy(o->msg, "Out of memory");
      errno = ENOMEM;
      longjmp(_jmp_buf, 1);
   }
   return ptr;
}

/* The next free place in the list of the blocks */
static void **
next_block(jmp_buf _jmp_buf, thal_results *o)
{
   if (o->num_blocks == THAL_MAX_BLOCKS) {
      strcpy(o->msg, "Program error: THAL_MAX_BLOCKS is too small");
      longjmp(_jmp_buf, 1);
   }
   return &o->blocks[o->num_blocks];
}

void *
thal_calloc(size_t m, size_t n, jmp_buf _jmp_buf, thal_results *o)
{
   void **block = next_block(_jmp_buf, o);
   *block = safe_calloc(m, n, _jmp_buf, o);
   o->num_blocks++;
   return *block;
}

void *
thal_malloc(size_t n, jmp_buf _jmp_buf, thal_results *o)
{
   void **block = next_block(_jmp_buf, o);
   *block = safe_malloc(n, _jmp_buf, o);
   o->num_blocks++;
   return *block;
}

void *
thal_realloc(void *ptr, size_t n, jmp_buf _jmp_buf, thal_results *o)
{
   int i;
   for (i = 0; i < o->num_blocks; i++) {
      if (o->blocks[i] == ptr) {
         o->blocks[i] = safe_realloc(ptr, n, _jmp_buf, o);
         return o->blocks[i];
      }
   }
   strcpy(o->msg, "Program error: thal_realloc() with an unknown block");
   longjmp(_jmp_buf, 1);
   return NULL;
}

void
thal_free_blocks(thal_results *o)
{
   while (o->num_blocks > 0) {
      o->num_blocks--;
      free(o->blocks[o->num_blocks]);
   }
}
