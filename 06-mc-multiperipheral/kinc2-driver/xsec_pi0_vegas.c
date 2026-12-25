/*
	VEGAS scan of the integrated e-e+ -> e-e+ pi0 cross-section proxy
	versus sqrt(s), with optional |t| and scattering-angle cuts, compared
	with the leading-log (LL) phase-space volume law.

	WHY THIS DRIVER EXISTS.  mc_xsec_s_scan.c integrates the same
	integrand with plain random points on the unit cube.  That is
	already importance sampled: pickin() maps both t's with mapt(...,1),
	i.e. dt/t (../kinc2/pickin.c:93,142), which flattens most of the
	1/(t1 t2) peak, and its 2M-point numbers agree with this driver to
	about 0.1 %.  What VEGAS adds is an error estimate and a chi^2 per
	run, a further adaptive gain (~1e-4 relative error with 2e5 points
	per iteration), and efficiency under cuts that veto most of the
	dt/t-sampled points (--thmin).  That lets it
	resolve the *shape* of sigma(s): that is what the notes (see
	../notes/topic5-s-scaling-pi0.md) need in order to separate

	  - the uncut, inclusive growth   (a polynomial in ln s),
	  - the growth with a fixed |t| >= t0 cut  (a weaker polynomial), and
	  - the s-independent plateau once the electrons are kept away from
	    the beam by an angular cut (--thmin).

	INTEGRAND (identical conventions to mc_xsec_s_scan.c, no
	re-derivation of any kinematics or matrix element; orient() and
	pi0() are the vendored ../kinc2/ routines, pickin() is
	pickin_corrected.c, i.e. ../kinc2/pickin.c with its s2-root
	erratum fixed, issue #125):

	    f(r) = dj(r) * |M|^2_pi0 / (2 s)         r in the 4D unit cube

	where dj is the phase-space Jacobian returned by orient() and
	|M|^2 comes from pi0_corrected(0): the vendored pi0(0) plus the
	part4 erratum of issue #82 (see pi0_corrected.c).  The flux factor
	1/(2s) is the one in eee.c's overallconstant.  The coupling uses a FIXED alpha (nothing
	in this integrand runs alpha), unlike eee.c, so the s-dependence
	below is pure phase-space/matrix-element and not vacuum polarisation.
	The integral is called sigma_raw and is in "raw/2s" units.

	ABSOLUTE NORMALISATION (issue #80).  sigma_pb = sigma_raw * PB_PER_RAW,
	  PB_PER_RAW = g^2 e^4 * (1/4) * (2 pi)^-5 * 0.3893794e9 pb GeV^2,
	with three factors that eee.c's overallconstant (eee.c:21,27-28 in
	the un-vendored kinc2.tar.gz) gets wrong or leaves out:
	  - g^2 = 64 pi Gamma/M^3, Gamma = Gamma(pi0 -> gamma gamma) = 7.8 eV.
	    For the amplitude g eps(e1,k1,e2,k2) the photon-polarisation sum
	    is g^2 M^4/2, and with the identical-photon 1/2 and the massless
	    two-body phase space 1/(8 pi), Gamma = g^2 M^3/(64 pi) (cf.
	    Bernstein & Holstein, Rev. Mod. Phys. 85 (2013) 49, eq. (71),
	    g = alpha/(pi F_pi)).  eee.c:21 has 32 pi, i.e. it drops the
	    identical-photon 1/2.  That is the factor 2 by which kinc2 came
	    out at ~0.49 of the equivalent-photon prediction.
	  - (2 pi)^-5: orient()'s dj is the bare Int prod d^3p/(2E)
	    delta^4 (Int dj over the cube equals the exact R3 to 4e-5).
	  - 1/4: the e+e- spin average (pi0.c sums over all spins; its
	    trace normalisation was checked against an explicit trace).
	The 19732^2*0.25 of eee.c already has the 1/4 and the pb conversion.
	Gate G6 below checks sigma_pb against the exact equivalent-photon
	integral of ../scripts/pi0_ww_law.py (section 4).  pi0.c:12 has
	-4*tt*la where Vermaseren's formula (III.2) needs -8
	(eps^{q1 q2 mu nu} eps_{q1 q2 mu nu} = 2 la, issue #82); the
	vendored file is kept verbatim and pi0_corrected() adds the
	missing term (+0.16 % uncut at 1 GeV, +0.35 % with --thmin 0.030,
	< 0.01 % with |t| < M^2).  check_pi0_trace guards it.

	CUTS (applied as a veto right after orient(), so cut points simply
	contribute zero; vegas then adapts to the allowed region):
	  --tmin T    both |t1| and |t2| >= T  (GeV^2)
	  --tmax T    both |t1| and |t2| <= T  (GeV^2)
	  --thmin TH  both scattered leptons have polar angle >= TH (rad)
	              w.r.t. their own beam direction.  The electron angle is
	              atan2(st3, ct3); the positron one is atan2(st5, -ct5)
	              because the positron travels along -z.
	The default is no cut at all.  With --thmin the electron cut is
	also built into the variables (fcn_cut below, issue #150): the
	t1 axis VEGAS sees starts at th3 = TH, so that edge is a face of
	the unit cube instead of a curve through it.  Without that, runs
	at TH = 1 rad came out up to 0.2 % low at 2e6 x 10 calls, with
	chi^2/it up to 30 and errors 2x too small.

	LEADING-LOG LAW.  Write M for the pi0 mass, m_e for the electron
	mass, A = ln(M^2/m_e^2) and L = ln(s/M^2).  Each photon propagator
	1/t^2 integrated over its own virtuality gives a logarithm
	(this is the Weizsaecker-Williams/equivalent-photon picture, cf.
	Budnev, Ginzburg, Meledin, Serbo, Phys. Rep. 15 (1975) 181; and
	Vermaseren, Nucl. Phys. B229 (1983) 347 for the 2->3 form used by
	kinc2).  Counting the volume of the (ln|t1|, ln|t2|, ln s_gg)
	region that the integrand covers uniformly gives

	  uncut                V = A^2 L + 3 A L^2 + (5/3) L^3
	  |t| <= M^2           V = A^2 L + 2 A L^2 + (2/3) L^3
	  |t| >= t0 (fixed)    V = B^2 L +   B L^2 +   L^3/3 , B = ln(M^2/t0)

	The printed column  ratio = sigma_raw / V_LL  is NOT divided by any
	constant C: the prototype fits do not define one (it would absorb the
	unresolved normalisation above).  So the *level* of the ratio means
	nothing; only its s-dependence does.  The checks below use only that
	dependence (ratio must increase with s in the uncut scan).
	For --thmin (and any cut combination not listed above) there is no
	closed form we trust, so V_LL and ratio are printed as nan.  The
	angular cut is instead characterised by sigma_raw being flat in s
	(the printed sigma column itself): the cut removes the collinear
	logarithms so the leading ln(s) growth is gone.  The value of
	the plateau is derived in ../scripts/pi0_plateau.py (issue #115):
	pi^2 [T^3/3 - (3/2) T^2 + 5.665 T - 6.965], T = -ln sin^2(TH/2),
	or exactly a 4-D massless integral, 1305.72 at 30 mrad (gate G7).

	CHECK MODE (--check; used by `make check-xsec-pi0`, exit status 0/1):
	  G5  --thmin 0.030 at sqrt(s) = 30, 100, 1000 GeV: sigma flat, each
	      within max(3 combined sd, 0.5 %) of the 1000 GeV value
	      (1e6 x 10 runs give 1303.8, 1305.3, 1305.5 +- 0.24 at 30,
	      173, 1000 GeV; 1300.8 before the issue #82 erratum).
	  G7  the same 1000 GeV run against the derived plateau
	      P(0.030) = 1305.72 of ../scripts/pi0_plateau.py (the s ->
	      infinity, massless limit of this integrand; issue #115),
	      within max(3 sd, 0.2 %).  2e6 x 10 runs at 316-3162 GeV
	      give 1305.75, i.e. +0.002 %.  The 0.2 % covers the VEGAS
	      error at the check budget and the M^2/s term (-0.01 % at
	      100 GeV, less at 1000 GeV).
	  G8  --thmin 0.030 at sqrt(s) = 1e6 GeV against the same
	      P(0.030), within max(3 sd, 0.2 %).  This is the guard of
	      issue #125: ../kinc2/pickin.c:159 picks the cancelling root
	      formula for s2p, and the lost points made this run 1.0 %
	      low (1292.6), the drift growing like sqrt(s) (-0.17 % at
	      1e5 GeV).  With pickin_corrected.c, 2e6 x 10 runs with four
	      seeds give 1305.82 +- 0.08 at 1e6 GeV.
	  G9  (run last) --thmin 1.0 at sqrt(s) = 1000 GeV against
	      P(1 rad) = 8.63703 of ../scripts/pi0_plateau.py, within
	      max(3 sd, 0.1 %), and chi^2/it < 3.  This is the guard of
	      issue #150: with the electron cut as a veto only, 24 seeds
	      at the check budget (3e5 x 10) all came out low (-0.07 %
	      to -0.70 %, the default seed -0.46 %) and 15 of them fail
	      this gate; with fcn_cut all 24 are within 0.07 % and
	      chi^2/it < 2.
	  G2  uncut sigma at 1, 10, 100 GeV within 0.3 % of the
	      plain-random-point (dt/t-mapped) numbers from
	      mc_xsec_s_scan (2M points, srand 12345, run once and
	      pinned below).
	  G4  uncut sigma increasing with s, and sigma/V_LL increasing,
	      over the default grid 1..1000 GeV, 7 points.
	  G6  absolute sigma_pb with |t| < M^2 at sqrt(s) = 10, 100 GeV
	      within [0.97, 1.00] of the exact equivalent-photon integral
	      (issue #80; the ratio was ~0.49 with eee.c's coupling).

	Options: --lo --hi --n  (log-spaced sqrt(s) grid in GeV, default
	1, 1000, 7), --calls N (per iteration, default 200000), --iters N
	(default 10), --seed N (seeds the vendored ranf via rcargo; default
	is ranf's own fixed seed), --me M (electron mass in GeV, default
	0.000511; varying it varies A = ln(M^2/m_e^2), which is how
	../scripts/pi0_nll.py separates the next-to-leading-log
	coefficients, issue #116; it changes only the kinematics, the
	pb conversion does not involve m_e), --check.

	References for method: G. P. Lepage, J. Comput. Phys. 27 (1978) 192
	(VEGAS, vendored in ../vegas/vegas.c).

	Build (from this directory, kinc2-driver/; or just `make
	xsec_pi0_vegas`):
		cc -O2 -Wall -I../kinc2 -I../vegas -o xsec_pi0_vegas \
			xsec_pi0_vegas.c ../vegas/vegas.c \
			../kinc2/orient.c pickin_corrected.c ../kinc2/mapt.c \
			../kinc2/mapw.c ../kinc2/mapla.c ../kinc2/ipow.c \
			../kinc2/iipow.c ../kinc2/ranf.c ../kinc2/pi0.c \
			pi0_corrected.c -lm
		./xsec_pi0_vegas --thmin 0.030
*/

#include "axolib.h"
#include "pi0_corrected.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

EEMMINPUT eemminput;

static double me = 0.000511;	/* electron mass, GeV (--me) */
static const double mpi = 0.135;	/* pi0 mass, GeV */
static const double alpha_em = 1 / 137.0368;	/* fixed, as eee.c's alpha0 */
static const double gam_gg = 7.8e-9;	/* Gamma(pi0 -> gamma gamma), GeV */
static const double gev2_pb = 0.3893794e9;	/* 1 GeV^-2 in pb */

/* sigma_raw -> pb; see "ABSOLUTE NORMALISATION" above. */
static double pb_per_raw(void)
{
	double pi = acos(-1.0);
	double g2 = 64 * pi * gam_gg / (mpi * mpi * mpi);
	double e4 = 16 * pi * pi * alpha_em * alpha_em;

	return g2 * e4 * 0.25 / pow(2 * pi, 5) * gev2_pb;
}

/* Cuts live in file-scope statics because vegas() calls fcn(double *)
   with no user-data pointer.  Zero means "cut off". */
static double s_now;			/* s for the current point */
static double cut_tmin, cut_tmax, cut_thmin;

static double fcn(double *r)
{
	double dj = orient(s_now, me, me, me, mpi, me, r, 0);
	double m2;

	if (dj == 0)
		return 0;		/* kinematically forbidden */
	if (cut_tmin > 0 && (-extra.t1 < cut_tmin || -extra.t2 < cut_tmin))
		return 0;
	if (cut_tmax > 0 && (-extra.t1 > cut_tmax || -extra.t2 > cut_tmax))
		return 0;
	if (cut_thmin > 0) {
		/* orient() leaves the sines/cosines in `variab`.  The
		   positron (5) goes along -z, hence the minus sign. */
		double th3 = atan2(variab.st3, variab.ct3);
		double th5 = atan2(variab.st5, -variab.ct5);

		if (th3 < cut_thmin || th5 < cut_thmin)
			return 0;
	}
	m2 = pi0_corrected(0);
	if (m2 < 0)
		return 0;		/* eepi.c also drops these */
	return dj * m2 / (2 * s_now);
}

/*
	The electron angle cut as a variable change (issue #150).

	orient(..., 0) calls pickin with option 0: r[2] fixes s2 =
	(p4+p5)^2 first (dw/w, ../kinc2/pickin.c:78-79), then r[0] fixes
	t1 by dt/t between t1min (forward, |t1| ~ m_e^2) and t1max
	(backward), pickin.c:90-93.  At fixed s2 the electron energy is
	fixed, E3 = (s - s2 + m^2)/(2 sqrt s) (orient.c:39,42), so
	t1 = 2 m^2 - 2 (E1 E3 - p1 p3 cos th3) is linear in cos th3 and
	th3 >= TH is exactly t1 <= t1c(s2).  As a veto, that edge is the
	curve ln|t1| = ln|t1c(s2)| across the (r[0], r[2]) plane, and
	the integrand is largest right on it (dsigma/dth3 falls steeply
	above TH).  VEGAS's product grid cannot follow a curved edge:
	at TH = 1 rad only 1.2 % of the first iteration's points pass,
	the soft-electron strip (E3/E < 0.2, r[2] > 0.987) along the edge
	is under-sampled, and the rare points that land there carry
	weights up to ~700 times the mean.  Iteration estimates and their
	errors then rise and fall together, VEGAS's weighted mean
	(weights ti^2/sdi^2) favours the low ones, and runs come out low
	with chi^2/it up to ~30 and errors 2x too small.

	Here u[0] in [0, 1] is mapped onto the allowed part of the
	t1 axis, r[0] = xc + u[0] (1 - xc) with t1(xc) = t1c, so t1 is
	still dt/t but between t1c and t1max, and the edge th3 = TH is
	the face u[0] = 0.  The Jacobian is 1 - xc.  Same integral; the
	veto in fcn() stays for the positron (whose energy is fixed only
	later, by r[3]) and for rounding at the face.  s2, t1min, t1max
	below repeat pickin.c:78-79 and 88-92 for m1 = m2 = m3 = m_e.
*/
static double fcn_cut(double *u)
{
	double r[4], s = s_now, w = me * me, rs = sqrt(s);
	double sig1 = (mpi + me) * (mpi + me), smax = s + w - 2 * me * rs;
	double s2 = sig1 * pow(smax / sig1, u[2]);	/* mapw(..., 1) */
	double sl1 = sqrt(s * s - 4 * w * s), sp = s + w - s2, d3 = s2 - w;
	double rl2 = sp * sp - 4 * s * w;
	double sl2, t1max, t1min, e1, p1, e3, p3, b, sh, t1c, xc;

	r[0] = u[0]; r[1] = u[1]; r[2] = u[2]; r[3] = u[3];
	if (rl2 <= 0)
		return fcn(r);		/* pickin rejects it the same way */
	sl2 = sqrt(rl2);
	t1max = 2 * w - (s * sp + sl1 * sl2) / (2 * s);
	t1min = d3 * d3 * w / s / t1max;
	e1 = 0.5 * rs;
	p1 = 0.5 * sl1 / rs;
	e3 = (s - s2 + w) / (2 * rs);
	p3 = sqrt(e3 * e3 - w);
	/* E1 E3 - p1 p3 without cancellation, and 1 - cos TH */
	b = w * (e1 * e1 + e3 * e3 - w) / (e1 * e3 + p1 * p3);
	sh = sin(0.5 * cut_thmin);
	t1c = 2 * w - 2 * b - 4 * p1 * p3 * sh * sh;
	if (t1c <= t1max)
		return 0;		/* no electron angle >= TH at this s2 */
	if (t1c >= t1min)
		return fcn(r);		/* cut looser than the t1 limit */
	xc = log(t1c / t1min) / log(t1max / t1min);
	r[0] = xc + u[0] * (1 - xc);
	return fcn(r) * (1 - xc);
}

/* One VEGAS run at a given sqrt(s). */
static void run_point(double sq, long calls, int iters,
		      double *sig, double *err, double *chi2)
{
	s_now = sq * sq;
	/* accuracy 1e-5 is never reached, so all iters always run */
	vegas(cut_thmin > 0 ? fcn_cut : fcn, 1e-5, 4, calls, iters, 0);
	*sig = avgi;
	*err = sd;
	*chi2 = chi2a;
}

/* Leading-log volume; returns nan when no closed form applies. */
static double vll(double s)
{
	double A = log(mpi * mpi / (me * me));
	double L = log(s / (mpi * mpi));

	if (cut_thmin > 0)
		return NAN;
	if (cut_tmin == 0 && cut_tmax == 0)
		return A * A * L + 3 * A * L * L + 5.0 / 3.0 * L * L * L;
	if (cut_tmin == 0 && fabs(cut_tmax / (mpi * mpi) - 1) < 1e-9)
		return A * A * L + 2 * A * L * L + 2.0 / 3.0 * L * L * L;
	if (cut_tmax == 0) {
		double B = log(mpi * mpi / cut_tmin);

		return B * B * L + B * L * L + L * L * L / 3;
	}
	return NAN;
}

static double grid_point(double lo, double hi, int n, int i)
{
	if (n < 2)
		return lo;
	return lo * pow(hi / lo, (double)i / (n - 1));
}

/* --check helpers */
static int gate(const char *name, int ok)
{
	printf("  %s %s\n", ok ? "ok  " : "BAD ", name);
	return ok;
}

static int do_check(long calls, int iters)
{
	/* Reference: mc_xsec_s_scan (plain random points, dt/t-mapped
	   by pickin, 2M points, srand(12345)),
	   column raw_avg/(2s), run on this worktree with pi0_corrected
	   (issue #82; with the vendored pi0 they were 5.467718e+03,
	   3.172604e+04, 8.761212e+04). */
	static const double ref_sq[3] = {1.0, 10.0, 100.0};
	static const double ref[3] = {5.476220e+03, 3.173634e+04,
				      8.762517e+04};
	static const double g5_sq[3] = {30.0, 100.0, 1000.0};
	double sig[7], err[7], chi2, sg[3], eg[3];
	double lo = 1, hi = 1000, ratio[7];
	int i, ok = 1, good;

	/* G5: angular cut -> flat */
	cut_tmin = cut_tmax = 0;
	cut_thmin = 0.030;
	for (i = 0; i < 3; i++)
		run_point(g5_sq[i], calls, iters, &sg[i], &eg[i], &chi2);
	for (i = 0; i < 2; i++) {
		double d = fabs(sg[i] - sg[2]);
		double tol = 3 * sqrt(eg[i] * eg[i] + eg[2] * eg[2]);
		char buf[128];

		if (tol < 0.005 * sg[2])
			tol = 0.005 * sg[2];
		snprintf(buf, sizeof buf,
			 "G5 thmin=0.030 sqrt_s=%g: %.2f vs %.2f (|d|=%.2f tol=%.2f)",
			 g5_sq[i], sg[i], sg[2], d, tol);
		ok &= gate(buf, d <= tol);
	}

	/* G7: the 1000 GeV value against the derived plateau */
	{
		static const double p030 = 1305.72;	/* pi0_plateau.py */
		double d = fabs(sg[2] - p030);
		double tol = 3 * eg[2];
		char buf[128];

		if (tol < 0.002 * p030)
			tol = 0.002 * p030;
		snprintf(buf, sizeof buf,
			 "G7 thmin=0.030 sqrt_s=1000: %.2f vs derived %.2f (|d|=%.2f tol=%.2f)",
			 sg[2], p030, d, tol);
		ok &= gate(buf, d <= tol);
	}

	/* G8: the same cut at 1e6 GeV (issue #125: pickin s2 root) */
	{
		static const double p030 = 1305.72;	/* pi0_plateau.py */
		double s8, e8, d, tol;
		char buf[128];

		run_point(1e6, calls, iters, &s8, &e8, &chi2);
		d = fabs(s8 - p030);
		tol = 3 * e8;
		if (tol < 0.002 * p030)
			tol = 0.002 * p030;
		snprintf(buf, sizeof buf,
			 "G8 thmin=0.030 sqrt_s=1e6: %.2f vs derived %.2f (|d|=%.2f tol=%.2f)",
			 s8, p030, d, tol);
		ok &= gate(buf, d <= tol);
	}

	/* G2 and G4: uncut default grid */
	cut_thmin = 0;
	for (i = 0; i < 7; i++) {
		double sq = grid_point(lo, hi, 7, i);

		run_point(sq, calls, iters, &sig[i], &err[i], &chi2);
		ratio[i] = sig[i] / vll(sq * sq);
	}
	for (i = 0; i < 3; i++) {
		int k = (i == 0) ? 0 : (i == 1 ? 2 : 4);  /* 1,10,100 GeV */
		double d = fabs(sig[k] / ref[i] - 1);
		char buf[128];

		snprintf(buf, sizeof buf,
			 "G2 uncut sqrt_s=%g: %.1f vs ref %.1f (%.3f%%)",
			 ref_sq[i], sig[k], ref[i], 100 * d);
		ok &= gate(buf, d <= 0.003);
	}
	good = 1;
	for (i = 1; i < 7; i++)
		if (!(sig[i] > sig[i - 1]))
			good = 0;
	ok &= gate("G4 uncut sigma increases with s", good);
	good = 1;
	for (i = 1; i < 7; i++)
		if (!(ratio[i] > ratio[i - 1]))
			good = 0;
	ok &= gate("G4 uncut sigma/V_LL increases with s", good);

	/* G6: absolute pb with |t1|,|t2| < M^2 against the exact EPA
	   integral (pi0_ww_law.py section 4: 1219.03 pb at 10 GeV,
	   3028.87 pb at 100 GeV).  The EPA ignores the Q^2 dependence of
	   gamma* gamma* -> pi0, so kinc2/EPA = 0.982, 0.990 here, rising
	   to 1 like O(1/Lambda); with eee.c's g^2 it was 0.491, 0.495. */
	cut_tmax = mpi * mpi;
	for (i = 0; i < 2; i++) {
		static const double sq6[2] = {10.0, 100.0};
		static const double epa6[2] = {1219.03, 3028.87};
		double pb, r;
		char buf[128];

		run_point(sq6[i], calls, iters, &sg[i], &eg[i], &chi2);
		pb = sg[i] * pb_per_raw();
		r = pb / epa6[i];
		snprintf(buf, sizeof buf,
			 "G6 |t|<M^2 sqrt_s=%g: %.1f pb vs EPA %.1f pb (ratio %.4f)",
			 sq6[i], pb, epa6[i], r);
		ok &= gate(buf, r >= 0.97 && r <= 1.0);
	}
	cut_tmax = 0;

	/* G9: 1 rad, where a vetoed electron-angle edge biased VEGAS
	   low (issue #150); also asks for an honest chi^2. */
	{
		static const double p1 = 8.63703;	/* pi0_plateau.py */
		double s9, e9, c9, d, tol;
		char buf[128];

		cut_thmin = 1.0;
		run_point(1000, calls, iters, &s9, &e9, &c9);
		cut_thmin = 0;
		d = fabs(s9 - p1);
		tol = 3 * e9;
		if (tol < 0.001 * p1)
			tol = 0.001 * p1;
		snprintf(buf, sizeof buf,
			 "G9 thmin=1 sqrt_s=1000: %.4f vs derived %.4f "
			 "(|d|=%.4f tol=%.4f) chi2/it %.2f",
			 s9, p1, d, tol, c9);
		ok &= gate(buf, d <= tol && c9 < 3);
	}

	printf("%s: xsec_pi0_vegas\n", ok ? "PASS" : "FAIL");
	return ok ? 0 : 1;
}

static void usage(const char *p)
{
	fprintf(stderr,
		"usage: %s [--tmin T] [--tmax T] [--thmin TH] [--lo G] [--hi G]\n"
		"          [--n N] [--calls N] [--iters N] [--seed N] [--me M]\n"
		"          [--check]\n", p);
	exit(2);
}

int main(int argc, char **argv)
{
	double lo = 1, hi = 1000;
	long calls = 200000, seed = 0;
	int n = 7, iters = 10, check = 0, i;

	eemminput.mu = mpi;
	for (i = 1; i < argc; i++) {
		const char *a = argv[i];
		int has = i + 1 < argc;

		if (!strcmp(a, "--check")) check = 1;
		else if (!strcmp(a, "--tmin") && has) cut_tmin = atof(argv[++i]);
		else if (!strcmp(a, "--tmax") && has) cut_tmax = atof(argv[++i]);
		else if (!strcmp(a, "--thmin") && has) cut_thmin = atof(argv[++i]);
		else if (!strcmp(a, "--lo") && has) lo = atof(argv[++i]);
		else if (!strcmp(a, "--hi") && has) hi = atof(argv[++i]);
		else if (!strcmp(a, "--n") && has) n = atoi(argv[++i]);
		else if (!strcmp(a, "--calls") && has) calls = atol(argv[++i]);
		else if (!strcmp(a, "--iters") && has) iters = atoi(argv[++i]);
		else if (!strcmp(a, "--seed") && has) seed = atol(argv[++i]);
		else if (!strcmp(a, "--me") && has) me = atof(argv[++i]);
		else usage(argv[0]);
	}
	if (n < 1 || lo <= 0 || hi < lo || calls < 16 || iters < 1
	    || !(me > 0 && me < mpi))
		usage(argv[0]);

	/* ranf(nonzero) seeds the generator on its FIRST call only
	   (kinc2/ranf.c); vegas always calls ranf(0) afterwards. */
	if (seed)
		(void)ranf(seed);

	if (check)
		return do_check(calls, iters);

	printf("# cuts: tmin=%g tmax=%g thmin=%g  calls=%ld iters=%d\n",
	       cut_tmin, cut_tmax, cut_thmin, calls, iters);
	printf("# sigma_raw in raw/2s units; sigma_pb = sigma_raw * %.6e\n"
	       "# (pointlike pi0 gamma gamma vertex, Gamma = 7.8 eV, fixed alpha)\n",
	       pb_per_raw());
	printf("%10s %10s %14s %10s %6s %14s %12s %12s\n", "sqrt_s", "Lambda",
	       "sigma_raw", "err", "chi2", "V_LL", "ratio", "sigma_pb");
	for (i = 0; i < n; i++) {
		double sq = grid_point(lo, hi, n, i), sig, err, chi2, v;

		run_point(sq, calls, iters, &sig, &err, &chi2);
		v = vll(sq * sq);
		printf("%10.4g %10.4f %14.6e %10.2e %6.2f %14.6e %12.6e %12.6g\n",
		       sq, log(sq * sq / (mpi * mpi)), sig, err, chi2, v,
		       sig / v, sig * pb_per_raw());
		fflush(stdout);
		if (chi2 > 3)
			fprintf(stderr, "warning: sqrt_s=%g: chi2/it = "
				"%.2f > 3, the iterations disagree; do "
				"not trust sigma to its error (issue "
				"#150)\n", sq, chi2);
	}
	return 0;
}
