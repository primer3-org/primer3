/* The release number of primer3, shared by all programs (primer3_core,
   ntthal, ntdpal, oligotm, amplicon3_core, primer3_masker). Each
   program prints it with --version, and libprimer3_release() returns
   it. Change it only here; the heading in release_notes.txt and the
   title of the manual are edited by hand. */
#ifndef P3_VERSION_H
#define P3_VERSION_H

#define P3_RELEASE "2.6.1"

/* The line that --version prints, for example
   "ntthal (primer3 release 2.6.1)" */
#define P3_VERSION_LINE(program) program " (primer3 release " P3_RELEASE ")\n"

#endif
