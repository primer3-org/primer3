/* OS_WIN is defined when primer3 is compiled for Windows. The Windows
   build leaves out the masker, so code that calls the masker tests
   OS_WIN. Include this header before the first test of OS_WIN. */
#ifndef P3_OS_H
#define P3_OS_H

#if defined(_WIN32) || defined(WIN32) || defined (__WIN32__) || defined(__CYGWIN__) || defined(__MINGW32__)
#define OS_WIN
#endif

#endif
