/*
	Corrected pi0 matrix element (issue #82).

	../kinc2/pi0.c is the course archive copied verbatim (see
	../kinc2/README.md), and stays that way.  Its line 12,

	    part4 = -4*tt*la/(tt*tt);

	transcribes the last term of Vermaseren, NPB229 (1983), formula
	(III.2), -4 q1^2 q2^2 eps^{q1 q2 mu nu} eps_{q1 q2 mu nu}, with the
	double contraction replaced by la.  But two contracted indices give
	a factor 2! in front of the 2x2 Gram determinant:

	    eps^{q1 q2 mu nu} eps_{q1 q2 mu nu} = 2 det Gram(q1,q2) = 2 la

	(sign in the same +det convention in which part1's
	eps^{p1q1p2q2}eps_{p1q1p2q2} is levi.gram), so the term should be
	-8*tt*la/(tt*tt).  The paper is right; the code dropped the 2.
	../form/pi0_trace.frm derives the full spin-summed trace and finds
	exactly -64 G4 - 16 t2 G3 - 16 t1 G3' - 8 t1 t2 la; check_pi0_trace.c
	compares this function with an explicit numerical trace.

	pi0_corrected() calls the vendored pi0() unchanged and adds the
	missing -4 tt la/(tt tt) = -4 la/(t1 t2), recomputing la exactly as
	pi0.c does.  la = t1 t2 - (q1.q2)^2 < 0, so the correction is
	positive: +0.02 % to +0.37 % on the integrated pi0 cross section.
*/

#include "axolib.h"
#include "pi0_corrected.h"

double pi0(int par);

double pi0_part4_erratum(void)
{
	double tt = extra.t1 * extra.t2;
	double la = (eemminput.mu * eemminput.mu - extra.t1 - extra.t2) * 0.5;

	la = -(la * la - tt);		/* = t1 t2 - (q1.q2)^2, pi0.c:9 */
	return -4 * la / tt;
}

double pi0_corrected(int par)
{
	return pi0(par) + pi0_part4_erratum();
}
