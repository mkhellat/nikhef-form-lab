#ifndef PI0_CORRECTED_H
#define PI0_CORRECTED_H

/* kinc2's pi0() with the part4 erratum of issue #82 applied; see
   pi0_corrected.c.  Same calling convention as pi0(): call it right
   after orient()/pickin() at the same point, with eemminput.mu set to
   the pi0 mass. */
double pi0_corrected(int par);

/* The term pi0_corrected() adds to pi0(): -4 la/(t1 t2). */
double pi0_part4_erratum(void);

#endif
