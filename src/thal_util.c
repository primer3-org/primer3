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
safe_calloc(size_t num_elem, size_t elem_size, jmp_buf _jmp_buf, thal_results *thal_res)
{
   void *memory_block;
   if (!(memory_block = calloc(num_elem, elem_size))) {
#ifdef DEBUG
      fputs("Error in calloc()\n", stderr);
#endif
      strcpy(thal_res->msg, "Out of memory");
      errno = ENOMEM;
      longjmp(_jmp_buf, 1);
   }
   return memory_block;
}

void *
safe_malloc(size_t num_bytes, jmp_buf _jmp_buf, thal_results *thal_res)
{
   void *memory_block;
   if (!(memory_block = malloc(num_bytes))) {
#ifdef DEBUG
      fputs("Error in malloc()\n", stderr);
#endif
      strcpy(thal_res->msg, "Out of memory");
      errno = ENOMEM;
      longjmp(_jmp_buf, 1);
   }
   return memory_block;
}

void *
safe_realloc(void *old_memory_block, size_t num_bytes, jmp_buf _jmp_buf, thal_results *thal_res)
{
   old_memory_block = realloc(old_memory_block, num_bytes);
   if (old_memory_block == NULL) {
#ifdef DEBUG
      fputs("Error in realloc()\n", stderr);
#endif
      strcpy(thal_res->msg, "Out of memory");
      errno = ENOMEM;
      longjmp(_jmp_buf, 1);
   }
   return old_memory_block;
}

/* The next free place in the list of the blocks */
static void **
next_block(jmp_buf _jmp_buf, thal_results *thal_res)
{
   if (thal_res->num_memory_blocks == THAL_MAX_BLOCKS) {
      strcpy(thal_res->msg, "Program error: THAL_MAX_BLOCKS is too small");
      longjmp(_jmp_buf, 1);
   }
   return &thal_res->memory_blocks[thal_res->num_memory_blocks];
}

void *
thal_calloc(size_t num_elem, size_t elem_size, jmp_buf _jmp_buf, thal_results *thal_res)
{
   void **next_free = next_block(_jmp_buf, thal_res);
   *next_free = safe_calloc(num_elem, elem_size, _jmp_buf, thal_res);
   thal_res->num_memory_blocks++;
   return *next_free;
}

void *
thal_malloc(size_t num_bytes, jmp_buf _jmp_buf, thal_results *thal_res)
{
   void **next_free = next_block(_jmp_buf, thal_res);
   *next_free = safe_malloc(num_bytes, _jmp_buf, thal_res);
   thal_res->num_memory_blocks++;
   return *next_free;
}

void *
thal_realloc(void *old_memory_block, size_t num_bytes, jmp_buf _jmp_buf, thal_results *thal_res)
{
   int i;
   for (i = 0; i < thal_res->num_memory_blocks; i++) {
      if (thal_res->memory_blocks[i] == old_memory_block) {
         thal_res->memory_blocks[i] = safe_realloc(old_memory_block, num_bytes, _jmp_buf, thal_res);
         return thal_res->memory_blocks[i];
      }
   }
   strcpy(thal_res->msg, "Program error: thal_realloc() with an unknown block");
   longjmp(_jmp_buf, 1);
   return NULL;
}

void
thal_free_blocks(thal_results *thal_res)
{
   while (thal_res->num_memory_blocks > 0) {
      thal_res->num_memory_blocks--;
      free(thal_res->memory_blocks[thal_res->num_memory_blocks]);
   }
}
