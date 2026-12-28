/* P3_THREAD_LOCAL marks the static variables that the library writes.
   Compiled with -DP3_THREADS, each thread has its own copy of them, so
   that programs can use the library in several threads at the same time,
   see choose_primers() in libprimer3.h. Without the option the macro is
   empty: the programs of Primer3 use one thread and need no copies. */
#ifndef P3_THREADS_H
#define P3_THREADS_H

#ifndef P3_THREADS
#define P3_THREAD_LOCAL
#elif defined(__cplusplus)
#define P3_THREAD_LOCAL thread_local
#elif defined(_MSC_VER)
#define P3_THREAD_LOCAL __declspec(thread)
#else
#define P3_THREAD_LOCAL _Thread_local
#endif

#endif
