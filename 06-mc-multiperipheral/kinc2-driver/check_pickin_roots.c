/*
	Guard for the s2-root erratum of kinc2/pickin.c:159 (issue #125).

	pickin() stores the Gram minor

	    levi.dd2 = -t2 (s2 - s2p)(s2 - s2min)/4,

	with s2p, s2min the roots of t2 s2^2 + b s2 + c = 0 (pickin.c:150-166).
	Multiplied out, that is the root-free form

	    dd2_ref = -(t2 s2^2 + b s2 + c)/4,

	which needs no square root and no root choice.  This program calls
	pickin() as orient() does for the pi0 drivers (masses m_e, m_e,
	m_e, M, m_e, option 0) and compares levi.dd2 with dd2_ref, computed
	in double from extra.t1, extra.t2, extra.s2 and b, c built exactly
	as in pickin.c.  The rounding error of dd2_ref is at most a few eps
	times K = (|t2 s2^2| + |b s2| + |c|)/|t2 s2^2 + b s2 + c|.  pickin()
	has some more, from sl5 = sqrt(b^2 - 4 t2 c) (up to 6e-11 in the
	scan below), so the test is

	    |levi.dd2/dd2_ref - 1| <= 1e-9 + 100 K eps      at every point.

	With the kinc2 line, which always takes s2p = (sl5 - b)/(2 t2)
	(it cancels when b > 0), the example point of pickin_corrected.c
	at sqrt(s) = 1e5 GeV is off by 7e-2, and 1.5 % (10 GeV) to 6 %
	(1e5, 1e6 GeV) of the scan points fail; the worst is off by 4e-3
	at 10 GeV and by factors 55 and 200 at 1e3 and 1e5 GeV.  With
	pickin_corrected.c the worst point is 1.0e-10, a tenth of the
	tolerance.

	The scan uses uniform points in the unit cube (pickin's own dt/t
	mappings), sqrt(s) = 10, 1e3, 1e5 and 1e6 GeV.  Random numbers come
	from a fixed 64-bit LCG (uint64_t; not ranf, not `long`), so the
	run is the same on every platform.

	Build (from kinc2-driver/; or `make check-pickin-roots`):
		cc -O2 -Wall -I../kinc2 -o check_pickin_roots \
			check_pickin_roots.c pickin_corrected.c \
			../kinc2/mapt.c ../kinc2/mapw.c ../kinc2/mapla.c -lm
	Linking ../kinc2/pickin.c instead must FAIL.
*/

#include "axolib.h"
#include <float.h>
#include <stdint.h>

static const double me = 0.000511;	/* GeV, as xsec_pi0_vegas */
static const double mpi = 0.135;

static uint64_t lcg_state = 125;

static double uniform01(void)
{
	/* Knuth MMIX LCG; top 53 bits, in (0, 1). */
	lcg_state = lcg_state * 6364136223846793005ULL
		+ 1442695040888963407ULL;
	return ((double)(lcg_state >> 11) + 0.5) / 9007199254740992.0;
}

/* Ratio |dd2/dd2_ref - 1| / (1e-9 + 100 K eps) at the current pickin()
   state, so <= 1 passes; *rel gets |dd2/dd2_ref - 1|.  Returns -1 if
   dd2_ref is 0. */
static double dd2_ratio(double *rel)
{
	double w2 = me * me, w5 = me * me, w4 = mpi * mpi;
	double t1 = extra.t1, t2 = extra.t2, s2 = extra.s2;
	double d2 = w5 - w2, d4 = w4 - t1, d6 = w4 - w5, d8 = t1 - w2;
	double r3 = d4 - t2, r4 = d2 - t2;
	double b = r3 * r4 - 2 * (t1 + w2) * t2;	/* pickin.c:150 */
	double c = t2 * d6 * d8 + (d6 - d8) * (d6 * w2 - d8 * w5);
	double q = t2 * s2 * s2 + b * s2 + c;
	double k, ref = -0.25 * q;

	if (q == 0)
		return -1;
	k = (fabs(t2 * s2 * s2) + fabs(b * s2) + fabs(c)) / fabs(q);
	*rel = fabs(levi.dd2 / ref - 1);
	return *rel / (1e-9 + 100 * k * DBL_EPSILON);
}

int main(void)
{
	/* The point quoted in pickin_corrected.c. */
	static double r0[4] = {0.75507623644975597, 0.98978298214765781,
			       0.99744588365921638, 0.43530408464945319};
	static const double sq[4] = {10.0, 1e3, 1e5, 1e6};
	const long npts = 100000;
	const double bound = 1;
	double rel, ratio;
	int ok = 1, i;

	if (pickin(1e10, me, me, me, mpi, me, r0, 0) == 0) {
		printf("  BAD  example point at sqrt_s=1e5 rejected by pickin()\n");
		ok = 0;
	} else {
		ratio = dd2_ratio(&rel);
		printf("  %s example point sqrt_s=1e5: |dd2/ref-1| = %.2e"
		       " (%.3g of the tolerance)\n", ratio >= 0 && ratio <= bound ?
		       "ok  " : "BAD ", rel, ratio);
		if (!(ratio >= 0 && ratio <= bound))
			ok = 0;
	}

	for (i = 0; i < 4; i++) {
		double s = sq[i] * sq[i], worst = 0, wrel = 0;
		long n, used = 0, bad = 0;

		for (n = 0; n < npts; n++) {
			double r[4];
			int k;

			for (k = 0; k < 4; k++)
				r[k] = uniform01();
			if (pickin(s, me, me, me, mpi, me, r, 0) == 0)
				continue;
			ratio = dd2_ratio(&rel);
			if (ratio < 0)
				continue;
			used++;
			if (ratio > bound)
				bad++;
			if (ratio > worst) {
				worst = ratio;
				wrel = rel;
			}
		}
		printf("  %s sqrt_s=%g: %ld points, %ld beyond tolerance;"
		       " worst %.3g of it (|dd2/ref-1| = %.2e)\n",
		       bad == 0 && used > npts / 2 ? "ok  " : "BAD ",
		       sq[i], used, bad, worst, wrel);
		if (bad != 0 || used <= npts / 2)
			ok = 0;
	}
	printf("%s: check_pickin_roots\n", ok ? "PASS" : "FAIL");
	return ok ? 0 : 1;
}
