/*
	Crude Monte Carlo scan of the (unnormalized-by-flux) integrated
	cross-section proxy integral( dj * |M|^2 ) d(unit cube) for
	e-e+->e-e+pi0 as a function of sqrt(s), to check directly whether the
	physical, phase-space-integrated cross section grows with s the way
	pi0.c's bare part1 does (see ../notes/topic5-s-scaling-pi0.md), or is
	tamed by the phase-space Jacobian/boundary the way the uam19 lecture
	promises ("only a behaviour like 1/(t1 t2) could give a decent
	crosssection").

	This is NOT a re-derivation of the flux-factor normalization from
	scratch -- that is read directly from the real reference driver,
	kinc2/eee.c (not vendored into this repo's kinc2/, since eee.c pulls
	in the VEGAS/plotting machinery this directory's tooling deliberately
	avoids -- see ../kinc2/README.md): eee.c's eemminput.overallconstant
	includes an explicit `/(2*s)` flux factor on top of couplings/hbarc^2
	that are s-independent. This driver reproduces that structure exactly
	(the `/(2*s)` division applied to the MC sample average below) without
	linking eee.c itself.

	Method: for each sqrt(s), draw N uniform points in the 4D unit cube
	(the same rannums orient()/pickin() consume), evaluate dj*pi0(0) at
	each accepted (kinematically allowed) point, and average -- this IS
	exactly what eepi()'s VEGAS integrand computes per call (see
	kinc2/eepi.c in the original archive), just without VEGAS's adaptive
	grid. (Corrected 2026-11, see Result below: pickin() already
	importance-samples, so this is not a crude estimate.)

	Result (see ../notes/topic5-s-scaling-pi0.md): the raw sample average
	of dj*pi0(0) itself grows roughly like s^1.2-1.5 (decreasing power as
	s increases) over the range sqrt(s) = 1..100 GeV. After dividing by
	the flux factor 2s from eee.c the growth softens further but does not
	vanish over an unrestricted (uncut, full 4pi) t1,t2 acceptance.

	(Corrected 2026-11, see notes/topic5-s-scaling-pi0.md: the earlier
	text here called this "an order-of-magnitude estimate without VEGAS's
	adaptive importance sampling" and guessed "s*log(s)-type growth".
	Both were wrong. pickin() already maps t1,t2 as dt/t (pickin.c:93,
	142) and s2 as ds2/s2 (pickin.c:79), so this probe is importance
	sampled and agrees with VEGAS to about 0.1%. The raw integral grows
	like s*ln^3(s), so sigma ~ ln^3(s) after the 1/(2s) flux: slow
	logarithmic growth, which is all the lecture's "decent" means. A
	fixed 30 mrad electron-angle cut gives a flat raw/2s value of about
	1300 from 30 GeV to 100 TeV (gate G5 of `make check-xsec-pi0`); a
	fixed |t|min cut does not flatten it. The absolute pi0
	normalisation is settled (issue #80): eee.c's g^2 = 32 pi Gamma/M^3
	must be 64 pi Gamma/M^3, and with the (2 pi)^-5 eee.c omits,
	xsec_pi0_vegas prints pb; see its header.)

	Depends on the vendored kinc2 sources in ../kinc2/ (see
	../kinc2/README.md), exactly like scan_pi0_scaling.c and
	check_gram_minors.c.

	Build (from this directory, kinc2-driver/):
		cc -Wall -g -I../kinc2 -c ../kinc2/orient.c ../kinc2/pickin.c \
			../kinc2/mapt.c ../kinc2/mapw.c ../kinc2/mapla.c \
			../kinc2/ipow.c ../kinc2/iipow.c ../kinc2/ranf.c \
			../kinc2/pi0.c pi0_corrected.c
		cc -Wall -g -I../kinc2 -c mc_xsec_s_scan.c
		cc -o mc_xsec_s_scan *.o -lm
		./mc_xsec_s_scan
*/

#include "axolib.h"
#include "pi0_corrected.h"
#include <stdio.h>
#include <stdlib.h>

EEMMINPUT eemminput;

static double me = 0.000511;   /* electron mass, GeV */
static double mpi = 0.135;     /* pi0 mass, GeV */

static double urand(void)
{
	return (double)rand() / ((double)RAND_MAX + 1.0);
}

int main(void)
{
	double sqrts_vals[] = {1.0, 3.0, 10.0, 30.0, 100.0};
	long N = 2000000;
	int i;
	long n;

	eemminput.mu = mpi;
	srand(12345);  /* fixed seed: reproducible across runs */

	printf("%10s %16s %16s %16s\n",
		"sqrt(s)", "raw_avg", "raw_avg/(2s)", "good/N");

	for (i = 0; i < (int)(sizeof(sqrts_vals) / sizeof(sqrts_vals[0])); i++) {
		double sqrts = sqrts_vals[i];
		double s = sqrts * sqrts;
		double sum = 0.0;
		long good = 0;

		for (n = 0; n < N; n++) {
			double rannums[4] = {urand(), urand(), urand(), urand()};
			double dj = orient(s, me, me, me, mpi, me, rannums, 0);
			double m2;

			if (dj == 0) continue;
			m2 = pi0_corrected(0);	/* pi0.c + issue #82 erratum */
			if (m2 < 0) continue;  /* eepi.c treats this as a bad point too */
			sum += dj * m2;
			good++;
		}

		printf("%10g %16.6e %16.6e %10ld/%-10ld\n",
			sqrts, sum / N, sum / N / (2 * s), good, N);
	}
	return 0;
}
