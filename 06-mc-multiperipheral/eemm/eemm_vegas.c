/*
 * PETRA-style VEGAS driver for e- e+ -> e- e+ mu- mu+.
 *
 * Rebuilds the thin eemm.c callback the kinc2 README describes:
 * vegas() on the 7-cube, gamgam() for the Jacobian, then a matrix
 * element. Default beam energy is 15 GeV (sqrt(s) = 30 GeV). By
 * default there is no minimum-|t| cut and no angle veto, so the soft
 * multiperipheral peak stays in the integral (the total cross
 * section). Optional acceptance cuts (--tmin, --theta-tag, --tag,
 * --muon-acc) are described just above vetoed() below.
 *
 * Backends (--backend or first positional, default stable):
 *   stable  1/4 * Σ M_ij / (t1 t2 B)^2   with B = civita.bb
 *   peripp  kinc2/peripp.c, the archive's own matrix element
 *   ieee    same prefactor on L⊗L(naive) in IEEE double
 *   cdc     same prefactor on L⊗L(naive) in CDC-60 soft-float
 * Ebeam in GeV is --ebeam (or --sqrts = 2 Ebeam), or the second
 * positional argument. --seed N seeds the RNG; see --help.
 *
 * Why the integrand is just (ħc)^2 * dj * |M|^2:
 *
 *   sigma  = 1/(2s) * (1/4 Σ_spins |M|^2) * dPhi_4
 *   dPhi_4 = (2π)^-8 * Π d^3p/(2E) * δ^4(p1 + p2 - p3 - p5 - p6 - p7)
 *
 * gamgam.c:59 divides its Jacobian by mconstant * s, and
 * mconstant = 2.1868465e10 (gamgam.c:29) equals 2 (2π)^8 / (π e^8)
 * with e^2 = 4π/137.036 (to 2e-8). Piece by piece:
 *   2 s     is the flux 1/(2s);
 *   (2π)^8  are the phase-space (2π) factors;
 *   e^8     are the four QED vertices, so the matrix element must
 *           be the e = 1 one (peripp and Σ M_ij both are);
 *   π       is put back because gamgam writes the muon two-body
 *           phase space as pcm6/m4, without the π of
 *           R_2 = π p* / m4 (gamgam.c:59).
 * Numerical check: with |M|^2 = 1 and all masses -> 0,
 * π * dj * mconstant * s integrates to R_4 = π^3 s^2 / 96, the
 * massless Π d^3p/(2E) δ^4 volume (the measure of twophoton.pdf
 * eq. A1, PDF p.12). The 1/4 spin average sits inside the matrix
 * element (peripp.c:105). So dj * |M|^2 is already sigma in GeV^-2.
 *
 * What is left is units: (ħc)^2 = 0.389379e6 nb GeV^2. The archive
 * driver does the same in pb with ipow(19732.0, 2) (eemm.c:45,
 * twopho.c:17): ħc = 19732 in units of 1e-5 GeV fm, so the square
 * is 3.8935e8 pb GeV^2 (7e-5 below PDG, harmless here).
 *
 * An earlier version also divided by 2s, copied from eee.c:27-28.
 * eee.c drives orient(), a bare 2->3 phase space with no flux, so
 * it must supply 1/(2s) itself. gamgam() already has it; dividing
 * again counted the flux twice.
 *
 * Reference: twophoton.pdf, PDF p.10 (section IV, Results):
 * sigma(e+e- -> e+e- mu+mu-) at sqrt(s) = 30 GeV is
 * 119.555 +- 0.019 nb. At Ebeam = 15 GeV the stable and peripp
 * backends must agree with it within max(3 sd, 1%). We land about
 * 0.1% high, several quoted sd; see README.md. Cross-check:
 * "./eemm_vegas peripp 150 --calls 33000 --iters 8" repeats the
 * archive run of ee.tex:63 (299822.63 +- 284 pb) and is gated by
 * archive_gate(). "make check-scan" runs it and an energy scan
 * against the leading-log sigma_LL (--ll, sigma_ll()).
 * "--hist FILE" also writes histograms (the course's boundaries.c
 * sets, see "Histograms" below); "make check-hist" gates them.
 * "--events N" also writes N unweighted events (see "Unweighted
 * events" below); "make check-events" gates them.
 *
 *   make -C 06-mc-multiperipheral/eemm check
 *   ./eemm_vegas [options] [stable|peripp|ieee|cdc] [Ebeam]
 *   ./eemm_vegas --backend peripp --ebeam 15 --seed 7 --calls 50000
 * Pass (default): PASS: eemm_vegas
 */
#include "axolib.h"
#include "eval_mij.h"
#include "eval_naive_cdc.h"
#include "vegas.h"

#include <errno.h>
#include <getopt.h>
#include <math.h>
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

EEMMINPUT eemminput;

/*
 * Acceptance cuts, all off by default.
 *
 * The paper calls total cross sections "irrelevant for most cases";
 * what an experiment measures is the cross section inside its
 * acceptance (twophoton.pdf PDF p.10, section IV; part5.pdf p.2,
 * homework 1). Each cut is a veto: the point is generated as usual,
 * then thrown away (integrand 0) when it falls outside. A veto never
 * draws random numbers, so the VEGAS stream is the same with or
 * without cuts; only the integrand values change.
 */
enum {
	TAG_SINGLE = 0,
	TAG_ANY = 1,
	TAG_BOTH = 2,
	TAG_EMINUS = 3,
	TAG_EPLUS = 4
};

static double cut_tmin = 0.0;	/* GeV^2; 0 = off */
static double cut_theta = 0.0;	/* rad; 0 = off */
static int cut_tag = TAG_SINGLE;
static int cut_muon = 0;	/* 1 = paper's "standard detector" */

enum { BE_STABLE = 0, BE_IEEE = 1, BE_CDC = 2, BE_PERIPP = 3 };

/* (ħc)^2 in nb GeV^2: turns gamgam's GeV^-2 into nb. */
#define HBARC2_NB 0.389379e6

/* twophoton.pdf PDF p.10: sqrt(s) = 30 GeV, multiperipheral only. */
#define REF_EBEAM 15.0
#define REF_SIGMA_NB 119.555
#define REF_SD_NB 0.019

/*
 * Archive run of the course's own driver (kinc2.tar.gz: twopho.c,
 * output kept in ee.tex:63): Ebeam = 150 GeV, peripp, vegas() with
 * acc 1e-4, 33000 calls x 8 iterations, default ranf stream,
 * sigma = 299822.63 +- 284.36025 pb. See archive_gate() below.
 */
#define ARC_EBEAM 150.0
#define ARC_SIGMA_NB 299.82263
#define ARC_SD_NB 0.28436025
#define ARC_NCALLS 33000
#define ARC_ITMAX 8
#define ARC_RELTOL 2e-4

/*
 * VEGAS budget for stable/peripp: about 2 s and sd ~ 0.02% at 15 GeV.
 * Override with -DNCALLS_REF=... -DITMAX_REF=...
 */
#ifndef NCALLS_REF
#define NCALLS_REF 400000
#endif
#ifndef ITMAX_REF
#define ITMAX_REF 10
#endif

/* Default output of --events (see "Unweighted events" below). */
#define EV_FILE "eemm_events.txt"

static const double me = 0.000511;
static const double mmu = 0.105658;
static double ebeam = REF_EBEAM;

static int g_be = BE_STABLE;
static long n_acc = 0;

static uint64_t rng_state = 0xE2112024ULL;

static uint64_t xorshift64(void)
{
	uint64_t x = rng_state;
	x ^= x << 13;
	x ^= x >> 7;
	x ^= x << 17;
	rng_state = x;
	return x;
}

static double urand(void)
{
	return (xorshift64() >> 11) * (1.0 / 9007199254740992.0);
}

static void set_vec(V4 *v, double e, double px, double py, double pz)
{
	v->e[0] = e;
	v->e[1] = px;
	v->e[2] = py;
	v->e[3] = pz;
}

static void vsub(V4 *o, const V4 *a, const V4 *b)
{
	o->e[0] = a->e[0] - b->e[0];
	o->e[1] = a->e[1] - b->e[1];
	o->e[2] = a->e[2] - b->e[2];
	o->e[3] = a->e[3] - b->e[3];
}

static void reconstruct(V4 *p1, V4 *p2, V4 *p3, V4 *p5, V4 *p6, V4 *p7)
{
	set_vec(p1, variab.e1, 0.0, 0.0, variab.p);
	set_vec(p2, variab.e2, 0.0, 0.0, -variab.p);
	set_vec(p3, variab.e3, variab.p3 * variab.st3 * variab.cp3,
		variab.p3 * variab.st3 * variab.sp3, variab.p3 * variab.ct3);
	set_vec(p5, variab.e5, variab.p5 * variab.st5 * variab.cp5,
		variab.p5 * variab.st5 * variab.sp5, variab.p5 * variab.ct5);
	set_vec(p6, variad.e6, variad.p6 * variad.st6 * variad.cp6,
		variad.p6 * variad.st6 * variad.sp6, variad.p6 * variad.ct6);
	set_vec(p7, variad.e7, variad.p7 * variad.st7 * variad.cp7,
		variad.p7 * variad.st7 * variad.sp7, variad.p7 * variad.ct7);
}

static double stable_me(const V4 *q1, const V4 *q2, const V4 *Q, const V4 *p1,
			const V4 *p2)
{
	double t1 = extra.t1, t2 = extra.t2, B = civita.bb;
	double sumM, den;

	if (!(t1 < 0.0) || !(t2 < 0.0) || !isfinite(B) || B == 0.0)
		return NAN;
	sumM = eval_M11(q1, q2, Q, mmu) + eval_M12(q1, q2, Q, p2, mmu) +
	       eval_M21(q1, q2, Q, p1, mmu) + eval_M22(q1, q2, Q, p1, p2);
	den = t1 * t2 * B;
	return 0.25 * sumM / (den * den);
}

static double naive_me(double dressed)
{
	double t1 = extra.t1, t2 = extra.t2, den;

	if (!isfinite(dressed) || !(t1 < 0.0) || !(t2 < 0.0))
		return NAN;
	den = t1 * t2;
	return 0.25 * dressed / (den * den);
}

static double me_of(int be, const V4 *q1, const V4 *q2, const V4 *Q,
		    const V4 *p1, const V4 *p2, const V4 *p6, const V4 *p7)
{
	if (be == BE_IEEE)
		return naive_me(dressed_naive_dbl(q1, q2, p1, p2, p6, p7, mmu));
	if (be == BE_CDC)
		return naive_me(dressed_naive_cdc(q1, q2, p1, p2, p6, p7, mmu));
	if (be == BE_PERIPP)
		return peripp(0, 0);
	return stable_me(q1, q2, Q, p1, p2);
}

/*
 * Angle of a particle to the beam axis, folded to [0, pi/2]. st and
 * ct are sin and cos of its polar angle. atan2(st, |ct|) keeps full
 * precision for tiny angles, where acos(ct) would lose it all (an
 * electron at 1e-6 rad has ct = 1 - 5e-13).
 */
static double beam_angle(double st, double ct)
{
	return atan2(st, fabs(ct));
}

/*
 * The paper's muon acceptance (twophoton.pdf PDF p.10, section IV):
 * "A muon was defined observable when its angle with respect to the
 * beam axis satisfies the condition |cos theta| < 0.95. Additionally
 * the muon has to have a perpendicular momentum of at least 1 GeV/c
 * when |cos theta| < 0.75 or a longitudinal momentum of at least
 * 1 GeV/c when 0.75 < |cos theta| < 0.95." The second condition
 * models a cylindrical muon shield (barrel) closed by two endcaps:
 * in the barrel the muon must cross the iron sideways (pT), in an
 * endcap along the beam (|pz|).
 */
static int muon_seen(double p, double st, double ct)
{
	double act = fabs(ct);

	if (!(act < 0.95))
		return 0;
	if (act < 0.75)
		return p * st >= 1.0;	/* pT = p sin(theta) */
	return p * act >= 1.0;		/* |pL| = p |cos(theta)| */
}

/*
 * Returns 1 when the current gamgam() point lies outside the
 * acceptance. It reads only the lab variables gamgam() and orient()
 * leave in variab / variad / extra; particle 3 is the outgoing e-
 * (beam p1 along +z), 5 the e+ (beam p2 along -z), 6 and 7 the
 * muons.
 *
 * --tmin T   |t1| >= T and |t2| >= T, with t1 = (p1 - p3)^2 and
 *            t2 = (p2 - p5)^2 the photon virtualities. Removes the
 *            quasi-real-photon peak; sigma falls as T grows.
 * --theta-tag TH, --tag MODE
 *            An electron is "tagged" (seen in a forward detector)
 *            when its angle to the beam is at least TH. The paper
 *            (PDF p.11 and the Table 2 caption, PDF p.22) uses
 *            TH = 20 mrad and calls an electron or positron
 *            "observable if it has at least a 20 mrad angle with
 *            respect to the beam direction" (so >= TH, not <= TH).
 *            MODE:
 *              single  exactly one of e-, e+ tagged (default)
 *              both    both tagged ("double tag")
 *              any     at least one tagged (single + both)
 *              eminus  e- tagged, e+ not looked at
 *              eplus   e+ tagged, e- not looked at
 *            Beware: the Table 2 caption says "at least one electron
 *            is seen", which reads like "any". But at Ebeam = 50 GeV
 *            with --muon-acc paper we get any = 93.4 pb and both =
 *            5.83 pb, so "single" = any - both = 87.6 pb matches the
 *            "single tag" row (87.7 +- 0.4 pb) and "any" does not.
 *            The table's single and double tag rows are therefore
 *            disjoint, and "single" is the default.
 * --muon-acc paper
 *            Both muons inside muon_seen() above, as the Table 1
 *            caption says ("both muons are seen inside the standard
 *            detector", PDF p.22).
 */
static int vetoed(void)
{
	if (cut_tmin > 0.0 &&
	    (fabs(extra.t1) < cut_tmin || fabs(extra.t2) < cut_tmin))
		return 1;
	if (cut_theta > 0.0) {
		int tm = beam_angle(variab.st3, variab.ct3) >= cut_theta;
		int tp = beam_angle(variab.st5, variab.ct5) >= cut_theta;
		int ok;

		if (cut_tag == TAG_BOTH)
			ok = tm && tp;
		else if (cut_tag == TAG_SINGLE)
			ok = tm != tp;
		else if (cut_tag == TAG_ANY)
			ok = tm || tp;
		else if (cut_tag == TAG_EMINUS)
			ok = tm;
		else
			ok = tp;
		if (!ok)
			return 1;
	}
	if (cut_muon &&
	    (!muon_seen(variad.p6, variad.st6, variad.ct6) ||
	     !muon_seen(variad.p7, variad.st7, variad.ct7)))
		return 1;
	return 0;
}

static int cuts_active(void)
{
	return cut_tmin > 0.0 || cut_theta > 0.0 || cut_muon;
}

/*
 * Histograms (--hist FILE), off by default.
 *
 * Without --hist no hook is installed and nothing below runs, so the
 * default output is bit for bit what it was before histograms
 * existed. With --hist the VEGAS hooks (vegas.h) see every point;
 * they draw no random numbers, so sigma, sd and chi2 do not change.
 *
 * Particle numbers are kinc2's (gamgam.c, orient.c), as in the
 * course's boundaries.c:
 *   1 beam e- (along +z)        2 beam e+ (along -z)
 *   3 outgoing e-               5 outgoing e+
 *   4 the mu- mu+ pair as one system (the gamma gamma c.m., mass W)
 *   6 mu- (u-bar(p6) in peripp) 7 mu+ (v(p7))
 *   t1 = (p1 - p3)^2 and t2 = (p2 - p5)^2, the photon virtualities.
 *
 * The histograms:
 *   x0 .. x6   the 7 VEGAS variables x[0..6], 40 bins on [0, 1]
 *              (boundaries.c instance 1, used by twopho.c). They
 *              show how sigma is spread over the unit cube that
 *              gamgam() maps to momenta: a flat one means gamgam's
 *              own mappings already absorbed the peaks.
 *   lt1, lt2   log10(-t1 / GeV^2), log10(-t2 / GeV^2), 30 bins on
 *              [-20, 10] (boundaries.c instance 2, used by eee.c).
 *   lpt3 .. lpt7
 *              log10(pT / GeV) of particles 3, 4, 5 (as instance 2)
 *              and also 6, 7 (the muons), 30 bins on [-10, 5].
 *              pT is the momentum transverse to the beam.
 *   lmmm       log10(W / GeV), W = mu mu invariant mass, 25 bins on
 *              [-0.7, 1.8]: threshold 2 m_mu is at -0.675.
 *   cmu        |cos theta| of the mu- to the beam, 20 bins on [0, 1];
 *              the paper's muon cuts at 0.75 and 0.95 are bin edges.
 *
 * Observables are taken from the momenta the integrand just used:
 * feemm() stores them in hobs[] (stash_obs()), and vegas() calls the
 * point hook right after fcn(x) for the same x.
 */
enum {
	O_T1, O_T2, O_PT3, O_PT4, O_PT5, O_PT6, O_PT7, O_MMM, O_CMU,
	NOBS
};

#define HMAXB 40		/* most bins in any histogram */
#define HSLOT (HMAXB + 3)	/* bins + underflow, overflow, NaN */

struct hdef {
	const char *name;	/* short tag, used in the output */
	const char *title;	/* what is binned */
	int nb;			/* number of bins on [lo, hi) */
	double lo, hi;
	int xdim;		/* >= 0: bin the VEGAS variable x[xdim] */
	int obs;		/* else: bin hobs[obs] */
};

static const struct hdef hdefs[] = {
	{ "x0", "VEGAS variable x[0]", 40, 0.0, 1.0, 0, -1 },
	{ "x1", "VEGAS variable x[1]", 40, 0.0, 1.0, 1, -1 },
	{ "x2", "VEGAS variable x[2]", 40, 0.0, 1.0, 2, -1 },
	{ "x3", "VEGAS variable x[3]", 40, 0.0, 1.0, 3, -1 },
	{ "x4", "VEGAS variable x[4]", 40, 0.0, 1.0, 4, -1 },
	{ "x5", "VEGAS variable x[5]", 40, 0.0, 1.0, 5, -1 },
	{ "x6", "VEGAS variable x[6]", 40, 0.0, 1.0, 6, -1 },
	{ "lt1", "log10(-t1/GeV^2), t1 = (p1 - p3)^2 (e- side)",
	  30, -20.0, 10.0, -1, O_T1 },
	{ "lt2", "log10(-t2/GeV^2), t2 = (p2 - p5)^2 (e+ side)",
	  30, -20.0, 10.0, -1, O_T2 },
	{ "lpt3", "log10(pT/GeV) of particle 3, the outgoing e-",
	  30, -10.0, 5.0, -1, O_PT3 },
	{ "lpt4", "log10(pT/GeV) of particle 4, the mu- mu+ pair",
	  30, -10.0, 5.0, -1, O_PT4 },
	{ "lpt5", "log10(pT/GeV) of particle 5, the outgoing e+",
	  30, -10.0, 5.0, -1, O_PT5 },
	{ "lpt6", "log10(pT/GeV) of particle 6, the mu-",
	  30, -10.0, 5.0, -1, O_PT6 },
	{ "lpt7", "log10(pT/GeV) of particle 7, the mu+",
	  30, -10.0, 5.0, -1, O_PT7 },
	{ "lmmm", "log10(W/GeV), W = mu- mu+ invariant mass",
	  25, -0.7, 1.8, -1, O_MMM },
	{ "cmu", "|cos theta| of the mu- (angle to the beam)",
	  20, 0.0, 1.0, -1, O_CMU },
};

#define NHIST ((int)(sizeof hdefs / sizeof hdefs[0]))

/*
 * Difference histograms, for the symmetry gates of make check-hist.
 * Each point adds +f*wgt to the bin of observable a and -f*wgt to
 * the bin of b (same binning as histogram hist). If the two
 * distributions are equal, every bin of the difference is 0 within
 * its error. Filling the difference directly gives its error with
 * the correlation between a and b included (both come from the same
 * events); subtracting two histograms afterwards would not.
 */
struct hdiff {
	const char *name;
	int hist;		/* index into hdefs for the binning */
	int a, b;		/* observables, hobs[a] - hobs[b] */
	int beam_sym;		/* 1: needs e- <-> e+ symmetric cuts */
};

static const struct hdiff hdiffs[] = {
	{ "t1-t2", 7, O_T1, O_T2, 1 },
	{ "pT(e-)-pT(e+)", 9, O_PT3, O_PT5, 1 },
	{ "pT(mu-)-pT(mu+)", 12, O_PT6, O_PT7, 0 },
};

#define NDIFF ((int)(sizeof hdiffs / sizeof hdiffs[0]))
#define NACC (NHIST + NDIFF)

/* One histogram's accumulators; see hist_end() for the errors. */
struct hacc {
	double h[HSLOT];	/* this iteration: sum f*wgt/calls */
	double s1[HSLOT];	/* this hypercube: sum of f*wgt */
	double s2[HSLOT];	/* this hypercube: sum of (f*wgt)^2 */
	double v[HSLOT];	/* this iteration: variance of h */
	double hw[HSLOT];	/* sum over iterations of w * h */
	double vw[HSLOT];	/* sum over iterations of w^2 * v */
	int *touched;		/* slots with s2 != 0 in this hypercube */
	int ntouched;
};

static struct hstate {
	int on;			/* --hist given */
	long npg;		/* points per VEGAS hypercube */
	double calls, dv2g;	/* this iteration */
	long npoint;		/* point() calls this iteration */
	struct hacc acc[NACC];
	/* The whole integrand, as one more "bin": checks the strata. */
	double tot_h, tot_s1, tot_s2, tot_v;
	double tot_vw;		/* sum over iterations of w^2 * tot_v */
	double wsum;		/* sum of w over iterations */
	int nit;
	/* Self-checks, worst over iterations. */
	double max_sum_err;	/* |sum of bins - ti| / ti */
	double max_var_err;	/* |our variance - sdi^2| / sdi^2 */
	long bad_count;		/* iterations with npoint != calls */
	long unmatched;		/* f != 0 but no stored observables */
	int bad_w;		/* an iteration had w = inf or NaN */
} hs;

static double hobs[NOBS];	/* observables of the current point */
static int hobs_ok;		/* 1 once feemm() stored them */

/* Called by feemm() for a point that passed gamgam() and the cuts. */
static void stash_obs(void)
{
	hobs[O_T1] = log10(-extra.t1);
	hobs[O_T2] = log10(-extra.t2);
	/* pT = p sin(theta), as eepi.c fills boundaries.c instance 2 */
	hobs[O_PT3] = log10(variab.p3 * variab.st3);
	hobs[O_PT4] = log10(variab.p4 * variab.st4);
	hobs[O_PT5] = log10(variab.p5 * variab.st5);
	hobs[O_PT6] = log10(variad.pp6);
	hobs[O_PT7] = log10(variad.pp7);
	hobs[O_MMM] = log10(variad.w);
	hobs[O_CMU] = fabs(variad.ct6);
	hobs_ok = 1;
}

/*
 * Slot of value v: 0 .. nb-1 a bin, nb underflow (v < lo, also
 * -inf, e.g. log10(0)), nb+1 overflow (v >= hi), nb+2 NaN.
 */
static int slot_of(const struct hdef *d, double v)
{
	int b;

	if (isnan(v))
		return d->nb + 2;
	if (v < d->lo)
		return d->nb;
	if (v >= d->hi)
		return d->nb + 1;
	b = (int)((v - d->lo) / (d->hi - d->lo) * d->nb);
	return b < d->nb ? b : d->nb - 1;	/* rounding at hi */
}

/*
 * Points per hypercube: vegas_hook_npg() (vegas.h), known from the
 * first iter_begin() on, where the touched[] arrays are sized.
 * hist_end() checks npg by rebuilding VEGAS's own iteration
 * variance sdi^2 from the strata.
 */

static void hist_add(struct hacc *a, int slot, double g)
{
	if (a->s2[slot] == 0.0)
		a->touched[a->ntouched++] = slot;
	a->h[slot] += g / hs.calls;
	a->s1[slot] += g;
	a->s2[slot] += g * g;
}

/*
 * End of one VEGAS hypercube (npg points): add its share to the
 * iteration variance, with VEGAS's own formula (vegas.c, tsi):
 *   var += (npg * sum g^2 - (sum g)^2) * dv2g.
 */
static void hist_flush(void)
{
	double n = (double)hs.npg;
	int k, i;

	for (k = 0; k < NACC; k++) {
		struct hacc *a = &hs.acc[k];

		for (i = 0; i < a->ntouched; i++) {
			int s = a->touched[i];

			a->v[s] += (n * a->s2[s] - a->s1[s] * a->s1[s]) *
				   hs.dv2g;
			a->s1[s] = a->s2[s] = 0.0;
		}
		a->ntouched = 0;
	}
	hs.tot_v += (n * hs.tot_s2 - hs.tot_s1 * hs.tot_s1) * hs.dv2g;
	hs.tot_s1 = hs.tot_s2 = 0.0;
}

static void hist_begin(int it, double calls, void *ctx)
{
	double ncube;		/* hypercubes per iteration */
	int k;

	(void)it;
	(void)ctx;
	if (hs.npg == 0) {	/* first iteration: npg is known now */
		hs.npg = vegas_hook_npg();
		for (k = 0; k < NACC; k++) {
			/* at most 2 slots per point (difference histograms) */
			hs.acc[k].touched = malloc(2 * hs.npg * sizeof(int));
			if (hs.acc[k].touched == NULL) {
				fprintf(stderr, "eemm_vegas: out of memory\n");
				exit(1);
			}
		}
	}
	ncube = calls / hs.npg;
	hs.calls = calls;
	/* vegas.c: dv2g = (1/ng)^(2 dim) / (npg^2 (npg - 1)) */
	hs.dv2g = 1.0 / (ncube * ncube * hs.npg * hs.npg * (hs.npg - 1.0));
	hs.npoint = 0;
	hs.tot_h = hs.tot_v = hs.tot_s1 = hs.tot_s2 = 0.0;
	for (k = 0; k < NACC; k++) {
		memset(hs.acc[k].h, 0, sizeof hs.acc[k].h);
		memset(hs.acc[k].v, 0, sizeof hs.acc[k].v);
	}
}

static void hist_point(const double *x, int ndim, double f, double wgt,
		       double calls, void *ctx)
{
	double g = f * wgt;	/* this point's f*wgt; f*wgt/calls in h */
	int k;

	(void)ndim;
	(void)calls;
	(void)ctx;
	hs.npoint++;
	/* f = 0 (vetoed, no kinematics): adds 0, but still a call. */
	if (g != 0.0) {
		if (!hobs_ok) {
			int o;

			hs.unmatched++;
			for (o = 0; o < NOBS; o++)
				hobs[o] = NAN;
		}
		hs.tot_h += g / hs.calls;
		hs.tot_s1 += g;
		hs.tot_s2 += g * g;
		for (k = 0; k < NHIST; k++) {
			const struct hdef *d = &hdefs[k];
			double v = d->xdim >= 0 ? x[d->xdim] : hobs[d->obs];

			hist_add(&hs.acc[k], slot_of(d, v), g);
		}
		for (k = 0; k < NDIFF; k++) {
			const struct hdiff *d = &hdiffs[k];
			int sa = slot_of(&hdefs[d->hist], hobs[d->a]);
			int sb = slot_of(&hdefs[d->hist], hobs[d->b]);

			if (sa != sb) {
				hist_add(&hs.acc[NHIST + k], sa, g);
				hist_add(&hs.acc[NHIST + k], sb, -g);
			}
		}
	}
	if (hs.npoint % hs.npg == 0)
		hist_flush();
}

/*
 * End of one iteration: combine it into the totals.
 *
 * Value. vegas() averages the iteration estimates ti with weight
 * w = ti^2 / sdi^2 (vegas.h). We combine each bin the same way,
 *   H = sum_i w_i H_i / sum_i w_i,
 * so the bins (with under/overflow) add up to the printed sigma.
 *
 * Error. Inside one iteration, VEGAS splits the unit cube into equal
 * hypercubes with npg points each, and its sdi^2 adds up the spread
 * of f*wgt inside each hypercube (stratified sampling). We do the
 * same for every bin, with f*wgt replaced by f*wgt times "the point
 * is in this bin". That is the variance of the bin estimate H_i in
 * the same sense as sdi^2 is the variance of ti. (The plain
 * sum (f*wgt)^2 / calls^2 ignores the strata and is too large;
 * vegas/test_vegas_toy.c shows that.) Applied to the whole
 * integrand it must give sdi^2 back: max_var_err checks this, and
 * with it that npg and the hypercube boundaries are right.
 * Iterations are independent, so, holding the w_i fixed,
 *   var(H) = sum_i w_i^2 var(H_i) / (sum_i w_i)^2.
 * Caveats, to keep it honest: (1) the w_i are themselves estimated
 * from the same points, which is ignored, as VEGAS ignores it for
 * sd; (2) the strata variance is an estimate from npg points per
 * hypercube; for a peaked integrand it can be low in bins that few
 * large weights dominate (the same reason VEGAS's sd can be
 * optimistic, see the reference gate in main()). Measured with the
 * symmetry checks (hist_finish): the full default run gives
 * chi2/ndf 0.7 to 1.0, so there the errors are about right; short
 * runs with hard cuts (100000 calls x 5, 20 mrad tags at 50 GeV)
 * gave up to 2.3, so there read them as up to ~1.5 times too
 * small; (3) this total
 * error is not VEGAS's sd, which uses sum ti^2 / (it sum w); the
 * two agree when all ti are equal. hist_finish() prints both.
 */
static void hist_end(const struct vegas_iter_info *info, void *ctx)
{
	double w = info->w, e;
	int k, s;

	(void)ctx;
	if (hs.npoint % hs.npg != 0)	/* partial cube: should not be */
		hist_flush();
	if (hs.npoint != (long)info->calls)
		hs.bad_count++;
	if (!isfinite(w)) {
		hs.bad_w = 1;
		return;
	}
	e = fabs(hs.tot_v - info->sdi * info->sdi) /
	    (info->sdi * info->sdi);
	if (!(e <= hs.max_var_err))
		hs.max_var_err = e;
	for (k = 0; k < NACC; k++) {
		struct hacc *a = &hs.acc[k];
		double sum = 0.0;

		for (s = 0; s < HSLOT; s++) {
			sum += a->h[s];
			a->hw[s] += w * a->h[s];
			a->vw[s] += w * w * a->v[s];
		}
		e = fabs(sum - info->ti) / fabs(info->ti);
		if (k < NHIST && !(e <= hs.max_sum_err))
			hs.max_sum_err = e;
	}
	e = fabs(hs.tot_h - info->ti) / fabs(info->ti);
	if (!(e <= hs.max_sum_err))
		hs.max_sum_err = e;
	hs.tot_vw += w * w * hs.tot_v;
	hs.wsum += w;
	hs.nit++;
}

static double feemm(double *x)
{
	double dj, me2;
	V4 p1, p2, p3, p5, p6, p7, q1, q2, Q;

	if (hs.on)
		hobs_ok = 0;
	dj = gamgam(ebeam, me, me, me, me, mmu, mmu, 0.0, 2.0 * ebeam, x, 0, 1);
	if (!(dj > 0.0) || !isfinite(dj))
		return 0.0;
	/* Cuts first: a vetoed point costs no matrix element. */
	if (vetoed())
		return 0.0;
	if (hs.on)
		stash_obs();
	reconstruct(&p1, &p2, &p3, &p5, &p6, &p7);
	vsub(&q1, &p1, &p3);
	vsub(&q2, &p2, &p5);
	vsub(&Q, &p6, &p7);
	me2 = me_of(g_be, &q1, &q2, &Q, &p1, &p2, &p6, &p7);
	if (!isfinite(me2))
		return 0.0;
	n_acc++;
	/* dj has flux, couplings and dPhi_4 (see top): only units left. */
	return HBARC2_NB * dj * me2;
}

static int moderate_point(double *st, double *ie, double *cd)
{
	int n;

	for (n = 0; n < 4000; n++) {
		double r[7], dj;
		V4 p1, p2, p3, p5, p6, p7, q1, q2, Q;
		int k;

		for (k = 0; k < 7; k++) {
			r[k] = urand();
			if (r[k] < 1e-12)
				r[k] = 1e-12;
			if (r[k] > 1.0 - 1e-12)
				r[k] = 1.0 - 1e-12;
		}
		dj = gamgam(ebeam, me, me, me, me, mmu, mmu, 0.0, 2.0 * ebeam, r,
			    0, 1);
		if (!(dj > 0.0))
			continue;
		if (fabs(extra.t1) < 0.05 || fabs(extra.t1) > 5.0)
			continue;
		if (fabs(extra.t2) < 0.05 || fabs(extra.t2) > 5.0)
			continue;
		reconstruct(&p1, &p2, &p3, &p5, &p6, &p7);
		vsub(&q1, &p1, &p3);
		vsub(&q2, &p2, &p5);
		vsub(&Q, &p6, &p7);
		*st = me_of(BE_STABLE, &q1, &q2, &Q, &p1, &p2, &p6, &p7);
		*ie = me_of(BE_IEEE, &q1, &q2, &Q, &p1, &p2, &p6, &p7);
		*cd = me_of(BE_CDC, &q1, &q2, &Q, &p1, &p2, &p6, &p7);
		printf("# point |t1|=%.4g |t2|=%.4g stable=%.6g ieee=%.6g "
		       "cdc=%.6g\n",
		       fabs(extra.t1), fabs(extra.t2), *st, *ie, *cd);
		return 0;
	}
	fprintf(stderr, "FAIL: no moderate-|t| point\n");
	return 1;
}

static const char *be_name(int be)
{
	if (be == BE_IEEE)
		return "ieee";
	if (be == BE_CDC)
		return "cdc";
	if (be == BE_PERIPP)
		return "peripp";
	return "stable";
}

/*
 * Observable cross sections of twophoton.pdf, PDF p.22 (captions)
 * and p.24 (Tables 1 and 2), for e+e- -> e+e- mu+mu- through the
 * multiperipheral graphs only, in pb. Table 1: both muons in the
 * standard detector (--muon-acc paper). Table 2: the same plus a
 * 20 mrad electron tag. The paper has no row at Ebeam = 15 GeV.
 */
struct cut_ref {
	double ebeam, theta;	/* GeV; tag angle in rad, 0 = no tag */
	int tag;		/* TAG_* when theta > 0 */
	double sigma_pb, sd_pb;
	const char *where;
};

static const struct cut_ref cut_refs[] = {
	{ 50.0, 0.0, TAG_SINGLE, 588.5, 1.6, "Table 1" },
	{ 70.0, 0.0, TAG_SINGLE, 644.1, 1.9, "Table 1" },
	{ 50.0, 0.020, TAG_SINGLE, 87.7, 0.4, "Table 2, single tag" },
	{ 50.0, 0.020, TAG_BOTH, 5.8, 0.1, "Table 2, double tag" },
};

/*
 * Gate for runs with cuts. Only the exact paper configurations
 * (no --tmin, --muon-acc paper, default VEGAS budget) have a
 * reference; everything else just reports sigma. Tolerance: the
 * larger of 3 combined sd and 1%, as for the uncut gate.
 */
static int cut_gate(long ncalls, int itmax, double acc)
{
	const struct cut_ref *r = NULL;
	double ref, rsd, tol;
	size_t k;

	for (k = 0; k < sizeof cut_refs / sizeof cut_refs[0]; k++) {
		const struct cut_ref *c = &cut_refs[k];

		if (c->ebeam == ebeam && c->theta == cut_theta &&
		    (cut_theta == 0.0 || c->tag == cut_tag))
			r = c;
	}
	if (r == NULL || !cut_muon || cut_tmin > 0.0 ||
	    ncalls != NCALLS_REF || itmax != ITMAX_REF || acc != 1e-4) {
		printf("# no reference gate (no paper value for these cuts "
		       "and VEGAS settings)\n");
		return 0;
	}
	ref = 1e-3 * r->sigma_pb;	/* pb -> nb */
	rsd = 1e-3 * r->sd_pb;
	tol = fmax(3.0 * sqrt(sd * sd + rsd * rsd), 0.01 * ref);
	printf("# ref=%.4g +- %.2g nb (twophoton.pdf p.24, %s)  "
	       "diff=%+.3g nb (%+.2f%%)  tol=%.3g nb\n",
	       ref, rsd, r->where, avgi - ref, 100.0 * (avgi - ref) / ref,
	       tol);
	if (fabs(avgi - ref) > tol) {
		fprintf(stderr, "FAIL: sigma disagrees with %.4g nb\n", ref);
		return 1;
	}
	printf("PASS: eemm_vegas_cuts_%s\n", be_name(g_be));
	return 0;
}

/*
 * Gate for the archive run of ee.tex:63 (see ARC_* above). With the
 * same budget and the default stream, our vegas() draws the same
 * random numbers as the archive: sd (0.284 nb) and chi2 (0.832)
 * come out equal to the printed digits. So sigma must match much
 * better than its own sd (0.095%). Two constants differ, both known:
 *   (ħc)^2  ours 0.389379e6 nb GeV^2, archive 19732^2 = 0.389352e6
 *           (twopho.c:17): +7.0e-5;
 *   m_mu    ours 0.105658, archive 0.105659 (twopho.c:15); sigma
 *           goes roughly like 1/m_mu^2: +2.0e-5 (from sigma_ll()).
 * Expected shift +9.0e-5; we allow ARC_RELTOL = 2e-4, twice that,
 * and still 5 times tighter than the run's own sd.
 */
static int archive_gate(void)
{
	double rel = avgi / ARC_SIGMA_NB - 1.0;

	printf("# ref=%.8g +- %.3g nb (kinc2 ee.tex:63)  diff=%+.3g nb "
	       "(%+.2e, expect +9.0e-5)  tol=%.0e\n",
	       ARC_SIGMA_NB, ARC_SD_NB, avgi - ARC_SIGMA_NB, rel,
	       ARC_RELTOL);
	if (fabs(rel) > ARC_RELTOL) {
		fprintf(stderr, "FAIL: sigma disagrees with archive %.8g nb\n",
			ARC_SIGMA_NB);
		return 1;
	}
	printf("PASS: eemm_vegas_archive_%s\n", be_name(g_be));
	return 0;
}

/*
 * Leading-log (LL) total cross section in nb, for --ll.
 *
 * Equivalent-photon picture: each beam electron radiates a photon
 * with energy fraction x and virtuality q^2 with density
 *   dn = (alpha/pi) (dx/x) (dq^2/q^2),
 * from q^2_min = m_e^2 x^2 up to about m_mu^2 (above that the
 * gamma gamma -> mu mu cross section is cut off). So each photon
 * brings a log ln(m_mu^2/(m_e^2 x^2)) = A + 2u, with
 *   A = ln(m_mu^2/m_e^2),  u = ln(1/x).
 * The two photons make a pair of mass W^2 = x1 x2 s near threshold,
 * so u1 + u2 = l = ln(s/m_mu^2), and the W^2 integral gives
 *   I = integral dW^2/W^2 sigma_gg(W^2) = 14 pi alpha^2 / (9 m_mu^2)
 * (Breit-Wheeler; checked numerically). Then
 *   sigma_LL = (alpha/pi)^2 I integral_0^l du (A + 2u)(A + 2l - 2u)
 *            = 14 alpha^4/(9 pi m_mu^2) (A^2 l + 2 A l^2 + 2/3 l^3).
 * Source: the same steps for nuclei are eqs. 12-18 of Hencken,
 * Kuraev, Serbo, arXiv:hep-ph/0606069 (I is their eq. 15); there the
 * photon log is 2u alone (A = 0), which gives Landau and Lifshitz's
 * 28/(27 pi) alpha^4/m^2 l^3. Here A != 0 because the beam (e) and
 * the pair (mu) masses differ.
 *
 * The A terms are confirmed (issue #76):
 * - Budnev, Ginzburg, Meledin, Serbo, Phys. Rep. 15 (1975) 181,
 *   as quoted in arXiv:2005.01197 eqs. 26-27:
 *     sigma = (alpha/pi)^2 int ds1/s1 sigma_gg(s1)
 *             [(ln(s m_mu^2/(s1 m_e^2)) - 1)^2 f(s/s1)
 *              - ln^3(s/s1)/3],  f(x) -> ln x.
 *   With s1 ~ m_mu^2 the bracket is (A + l)^2 l - l^3/3 at LL,
 *   which is the form above.
 * - The one-photon building block, (alpha/pi) I (A + 2l)
 *   = 28/9 alpha^3/m_mu^2 ln(s/(m_e m_mu)), is the leading term
 *   of the exact e gamma -> e mu mu cross section (Lee,
 *   Lyubyakina, Stotsky, arXiv:2010.15430 eq. 2.14).
 * - Our MC agrees: with m_e varied (A = 6..20) and sqrt(s) =
 *   10 GeV..100 TeV, a cubic fit in (A, l) gives l^3 1.024(6),
 *   A l^2 3.160(10), A^2 l 1.538(7), in units alpha^4/(pi m_mu^2).
 *   Ours predicts 28/27 = 1.037, 28/9 = 3.111, 14/9 = 1.556.
 * The often-quoted 28 alpha^4/(27 pi m_mu^2) ln^2(s/m_e^2)
 * ln(s/m_mu^2) predicts 2.074 and 1.037 for the A terms. It is
 * right only for A = 0 and misses LL terms.
 *
 * Only the leading logs are kept, so
 * sigma_LL is too big at finite s; sigma/sigma_LL creeps up to 1
 * like 1 - O(1/l). Topic 5 does the same for pi0 production
 * (notes/topic5-s-scaling-pi0.md, scripts/pi0_ww_law.py).
 */
static double sigma_ll(double s)
{
	const double pi = 3.14159265358979323846;
	const double alpha = 1.0 / 137.036;
	double a4 = alpha * alpha * alpha * alpha;
	double A = log(mmu * mmu / (me * me));
	double l = log(s / (mmu * mmu));
	double c = 14.0 * a4 / (9.0 * pi * mmu * mmu);

	return HBARC2_NB * c * (A * A * l + 2.0 * A * l * l +
				2.0 / 3.0 * l * l * l);
}

static void usage(FILE *out, const char *prog)
{
	fprintf(out,
		"usage: %s [options] [BACKEND [EBEAM]]\n"
		"  --backend B   stable (default), peripp, ieee or cdc\n"
		"  --ebeam GEV   beam energy, default %g (must exceed 2 m_mu)\n"
		"  --sqrts GEV   same as --ebeam GEV/2\n"
		"  --seed N      seed the RNG with N in 1..2147483562;\n"
		"                without it the fixed default stream is used\n"
		"  --calls N     VEGAS calls per iteration, default %d\n"
		"                (ieee and cdc: 400)\n"
		"  --iters N     VEGAS iterations, default %d (ieee, cdc: 2)\n"
		"  --acc X       VEGAS accuracy goal sd/sigma, default 1e-4\n"
		"acceptance cuts (all off by default; twophoton.pdf p.10-11):\n"
		"  --tmin T      veto unless |t1| >= T and |t2| >= T (GeV^2)\n"
		"  --theta-tag TH  electron tag: angle to beam >= TH rad\n"
		"                (paper: 0.020)\n"
		"  --tag MODE    single (exactly one e tagged, default),\n"
		"                both, any (at least one), eminus or eplus\n"
		"  --muon-acc A  none (default) or paper: both muons in the\n"
		"                paper's standard detector\n"
		"  --ll          also print the leading-log sigma_LL\n"
		"                (uncut runs only; used by make check-scan)\n"
		"  --hist FILE   also fill histograms (x[0..6], log10|t1|,\n"
		"                log10|t2|, log10 pT, mu mu mass, muon\n"
		"                |cos theta|) and write them to FILE as text\n"
		"                tables (FILE '-' = stdout); off by default.\n"
		"                Also prints self-checks (make check-hist)\n"
		"  --events N    after the run, also write N unweighted\n"
		"                events (hit-or-miss at the final VEGAS grid,\n"
		"                own generator, sigma unchanged); off by\n"
		"                default\n"
		"  --events-file FILE  where they go, default %s\n"
		"  --help        show this text\n"
		"BACKEND and EBEAM may also be given positionally, as in\n"
		"  %s peripp 150\n"
		"and then override --backend and --ebeam.\n",
		prog, REF_EBEAM, NCALLS_REF, ITMAX_REF, EV_FILE, prog);
}

/* Beginner note: strtod/strtol leave endptr at the first unread
 * character, so "12abc" or "" is caught by *end != '\0'. */
static int parse_backend(const char *s)
{
	if (strcmp(s, "stable") == 0)
		return BE_STABLE;
	if (strcmp(s, "peripp") == 0)
		return BE_PERIPP;
	if (strcmp(s, "ieee") == 0)
		return BE_IEEE;
	if (strcmp(s, "cdc") == 0)
		return BE_CDC;
	return -1;
}

static int parse_tag(const char *s)
{
	if (strcmp(s, "single") == 0)
		return TAG_SINGLE;
	if (strcmp(s, "any") == 0)
		return TAG_ANY;
	if (strcmp(s, "both") == 0)
		return TAG_BOTH;
	if (strcmp(s, "eminus") == 0)
		return TAG_EMINUS;
	if (strcmp(s, "eplus") == 0)
		return TAG_EPLUS;
	return -1;
}

static const char *tag_name(int t)
{
	static const char *const names[] = { "single", "any", "both",
					     "eminus", "eplus" };

	return names[t];
}

static int parse_double(const char *s, double *v)
{
	char *end;

	errno = 0;
	*v = strtod(s, &end);
	return *s != '\0' && *end == '\0' && errno == 0 && isfinite(*v);
}

static int parse_long(const char *s, long *v)
{
	char *end;

	errno = 0;
	*v = strtol(s, &end, 10);
	return *s != '\0' && *end == '\0' && errno == 0;
}

static int bad_value(const char *prog, const char *opt, const char *val)
{
	fprintf(stderr, "%s: invalid value '%s' for %s\n", prog, val, opt);
	return 2;
}

/* Combined value and error of slot s of accumulator a (hist_end). */
static double hval(const struct hacc *a, int s)
{
	return a->hw[s] / hs.wsum;
}

static double herr(const struct hacc *a, int s)
{
	return sqrt(a->vw[s]) / hs.wsum;
}

/* Write every histogram as a plain text table (see usage()). */
static int hist_write(FILE *out)
{
	int k, s;

	fprintf(out,
		"# eemm_vegas --hist: e- e+ -> e- e+ mu- mu+, Ebeam=%g GeV,"
		" backend=%s\n"
		"# cuts: tmin=%g GeV^2 theta-tag=%g rad (%s) muon-acc=%s\n"
		"# sigma = %.10g +- %.3g nb (VEGAS avgi and sd), %d "
		"iterations\n"
		"# Particles (kinc2 numbering): 1, 2 beam e-, e+; 3 e-; 5 e+;"
		"\n#   4 the mu- mu+ pair; 6 mu-; 7 mu+. t1 = (p1 - p3)^2,"
		" t2 = (p2 - p5)^2.\n"
		"# Each block is one histogram; blocks are separated by two"
		" blank\n#   lines (gnuplot: plot 'FILE' index N using "
		"1:5:6 with yerrorbars).\n"
		"# Columns: xlo xhi sigma_bin err dsigma/dx err, in nb and "
		"nb per\n#   unit of x. The bins plus underflow, overflow and"
		" NaN add up to\n#   sigma. Errors are one standard "
		"deviation (eemm_vegas.c, hist_end).\n\n",
		ebeam, be_name(g_be), cut_tmin, cut_theta,
		cut_theta > 0.0 ? tag_name(cut_tag) : "off",
		cut_muon ? "paper" : "none", avgi, sd, hs.nit);
	for (k = 0; k < NHIST; k++) {
		const struct hdef *d = &hdefs[k];
		const struct hacc *a = &hs.acc[k];
		double dx = (d->hi - d->lo) / d->nb, sum = 0.0;

		for (s = 0; s < d->nb + 3; s++)
			sum += hval(a, s);
		fprintf(out,
			"# [%d] %s: %s\n"
			"# %d bins on [%g, %g), width %g\n"
			"# underflow %.6e +- %.2e nb\n"
			"# overflow  %.6e +- %.2e nb\n"
			"# NaN       %.6e nb\n"
			"# sum of bins, underflow, overflow, NaN: %.10g nb\n",
			k, d->name, d->title, d->nb, d->lo, d->hi, dx,
			hval(a, d->nb), herr(a, d->nb), hval(a, d->nb + 1),
			herr(a, d->nb + 1), hval(a, d->nb + 2), sum);
		for (s = 0; s < d->nb; s++) {
			double lo = d->lo + s * dx, hi = lo + dx;

			/* print 0, not a rounding remnant like 1.4e-16 */
			if (fabs(lo) < 1e-9 * dx)
				lo = 0.0;
			if (fabs(hi) < 1e-9 * dx)
				hi = 0.0;
			fprintf(out, "%-11.6g %-11.6g %.6e %.3e %.6e %.3e\n",
				lo, hi, hval(a, s), herr(a, s),
				hval(a, s) / dx, herr(a, s) / dx);
		}
		fprintf(out, "\n\n");
	}
	return ferror(out);
}

/*
 * After the run: write FILE, print the self-checks. Two of them are
 * exact and gate every --hist run (exit status 1 on failure):
 *   hist-sum     every histogram, with under/overflow and NaN,
 *                adds up to sigma within 1e-12, and so did every
 *                iteration (to ti); point() ran calls times; every
 *                point with f != 0 had observables stored.
 *   hist-strata  the strata variance of the whole integrand equals
 *                VEGAS's own sdi^2 (see hist_end) within 1e-9.
 * The symmetry lines (hist-sym) are statistical: a short run with
 * hard cuts may fluctuate, so they are only printed here, and make
 * check-hist puts a bound on them for its fixed full-size run.
 */
static int hist_finish(FILE *out, const char *path)
{
	double worst = 0.0;
	int bad = 0, sym, k, s;

	if (hist_write(out) || (out != stdout && fclose(out) != 0)) {
		fprintf(stderr, "FAIL: cannot write %s\n", path);
		return 1;
	}
	printf("# hist: %d histograms -> %s  (%d iterations, %ld points "
	       "per hypercube)\n",
	       NHIST, path, hs.nit, hs.npg);
	for (k = 0; k < NHIST; k++) {
		const struct hdef *d = &hdefs[k];
		const struct hacc *a = &hs.acc[k];
		double sum = 0.0;

		for (s = 0; s < d->nb + 3; s++)
			sum += hval(a, s);
		if (!(fabs(sum - avgi) <= worst * fabs(avgi)))
			worst = fabs(sum - avgi) / fabs(avgi);
		printf("# hist %-5s sum=%.12g  under=%.3g over=%.3g "
		       "nan=%.3g nb\n",
		       d->name, sum, hval(a, d->nb), hval(a, d->nb + 1),
		       hval(a, d->nb + 2));
	}
	printf("# hist: error of sigma the same way as the bins' errors "
	       "%.3g nb (VEGAS sd %.3g nb)\n",
	       sqrt(hs.tot_vw) / hs.wsum, sd);
	printf("# hist-sum: worst |sum - sigma|/sigma %.2g (final), "
	       "%.2g (per iteration vs ti); count errors %ld, "
	       "unmatched points %ld\n",
	       worst, hs.max_sum_err, hs.bad_count, hs.unmatched);
	if (!(worst < 1e-12) || !(hs.max_sum_err < 1e-12) ||
	    hs.bad_count || hs.unmatched || hs.bad_w || hs.nit < 1) {
		printf("FAIL: hist-sum\n");
		bad = 1;
	} else {
		printf("PASS: hist-sum\n");
	}
	printf("# hist-strata: worst |strata variance - sdi^2|/sdi^2 = "
	       "%.2g (tol 1e-9)\n",
	       hs.max_var_err);
	if (!(hs.max_var_err < 1e-9) || hs.bad_w) {
		printf("FAIL: hist-strata\n");
		bad = 1;
	} else {
		printf("PASS: hist-strata\n");
	}

	/*
	 * Symmetry: each difference histogram should be 0 within its
	 * errors, so chi2 = sum (bin / err)^2 over filled slots should
	 * be about ndf. An eminus or eplus tag breaks e- <-> e+
	 * symmetry: there a large chi2 is expected.
	 */
	sym = !(cut_theta > 0.0 &&
		(cut_tag == TAG_EMINUS || cut_tag == TAG_EPLUS));
	for (k = 0; k < NDIFF; k++) {
		const struct hdiff *d = &hdiffs[k];
		const struct hacc *a = &hs.acc[NHIST + k];
		double chi2 = 0.0;
		int ndf = 0;

		for (s = 0; s < HSLOT; s++) {
			if (a->vw[s] > 0.0) {
				double z = hval(a, s) / herr(a, s);

				chi2 += z * z;
				ndf++;
			}
		}
		printf("# hist-sym %s chi2=%.2f ndf=%d chi2/ndf=%.3f%s\n",
		       d->name, chi2, ndf, ndf ? chi2 / ndf : 0.0,
		       d->beam_sym && !sym ? "  (asymmetric tag cut)" : "");
	}

	/* Grid check, printed only: how flat is dsigma/dx[i]? */
	for (k = 0; k < NHIST && hdefs[k].xdim >= 0; k++) {
		const struct hacc *a = &hs.acc[k];
		double lo = INFINITY, hi = 0.0;

		for (s = 0; s < hdefs[k].nb; s++) {
			lo = fmin(lo, hval(a, s));
			hi = fmax(hi, hval(a, s));
		}
		printf("# hist-flat %s: bins from %.3g to %.3g nb "
		       "(max/min %.3g)\n",
		       hdefs[k].name, lo, hi, hi / lo);
	}
	return bad;
}

/*
 * Unweighted events (--events N), off by default.
 *
 * VEGAS gives every point a weight w = f * wgt: points come with
 * density 1/wgt, and w is how much of sigma one point stands for. A
 * detector study wants events of equal weight instead, distributed
 * like dsigma. Hit-or-miss does that: keep a point with probability
 * w / w_max. The kept points then have density f / w_max, which is
 * dsigma up to a constant, whatever density they were drawn from.
 *
 * Where the points come from. vegas() itself changes its grid after
 * every iteration, so after the run we draw fresh points from the
 * final grid with vegas_grid_point() (vegas.h). That grid is fixed,
 * so every event comes from one density, and we can draw until
 * exactly N events are kept. The draws come from ev_uniform() below,
 * a separate generator; ranf is never touched, so sigma and every
 * existing gate are bit for bit what they are without --events (and
 * moderate_point()'s urand() stream is left alone too).
 *
 * w_max. Taken as the largest w among EV_PILOT pilot points from the
 * same grid (pilot points are not used as events). Measured with the
 * default VEGAS budget (issue #64): w_max is 19 times the mean w in
 * the default run, 160 times with the paper's muon acceptance at
 * Ebeam = 50, and 370 times with a 20 mrad double tag on top. So
 * the efficiency (events per point) is 5.1e-2, 6.3e-3 and 2.7e-3,
 * about 0.03, 0.1 and 0.3 ms of CPU per event.
 *
 * Overflow. A later point can have w > w_max (the pilot did not see
 * the true maximum). Such a point is always kept, with weight
 * w / w_max > 1 instead of 1. That keeps the sample exact: for every
 * point, the expected weight it adds is w / w_max. The number of
 * these events and the fraction of sigma they carry are printed and
 * written to the header; if they are few and carry little, treating
 * them as weight 1 would hardly matter, but we do not.
 *
 * Negative w. The stable matrix element can come out negative: about
 * 1e-13 of sigma in the default run, but 8e-5 with --tmin 1 at
 * Ebeam = 15 (peripp has none there). Hit-or-miss cannot keep a
 * negative weight; those points are counted and dropped, and their
 * share of sigma is printed.
 */
#define EV_PILOT 200000L
#define EV_SEED 0x5EED0E7E115ULL

static uint64_t ev_state = EV_SEED;

/* splitmix64 (Steele, Lea, Flood 2014): small, fast, well mixed. */
static double ev_uniform(void)
{
	uint64_t z = (ev_state += 0x9E3779B97F4A7C15ULL);

	z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
	z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
	z ^= z >> 31;
	return (z >> 11) * (1.0 / 9007199254740992.0);
}

struct ev_stats {
	long ntry;		/* points drawn after the pilot */
	long nev;		/* events kept */
	long nover;		/* kept with w > w_max (weight w/w_max) */
	long nneg;		/* w < 0, dropped */
	double wmax;
	double s1, s2;		/* sum of w, w^2 over the ntry points */
	double sover;		/* sum of w over the overflow points */
	double sneg;		/* sum of w over the negative points */
	double spos;		/* sum of w over w > 0 */
	double wev;		/* sum of event weights */
	double maxev;		/* largest event weight */
	double cpu;		/* seconds, pilot and generation */
};

static const char *const ev_label[4] = { "e-", "e+", "mu-", "mu+" };
static const int ev_kinc2[4] = { 3, 5, 6, 7 };

/* One event block; see the header written by ev_header(). */
static void ev_write(FILE *out, long n, double weight)
{
	V4 p1, p2, p[4];
	int k;

	reconstruct(&p1, &p2, &p[0], &p[1], &p[2], &p[3]);
	fprintf(out, "event %ld weight %.17g t1 %.17g t2 %.17g\n", n, weight,
		extra.t1, extra.t2);
	for (k = 0; k < 4; k++)
		fprintf(out, "  %d %-3s % .16e % .16e % .16e % .16e\n",
			ev_kinc2[k], ev_label[k], p[k].e[0], p[k].e[1],
			p[k].e[2], p[k].e[3]);
	fputc('\n', out);
}

static void ev_header(FILE *out, const struct ev_stats *e)
{
	double mean = e->s1 / e->ntry;
	double err = sqrt((e->s2 / e->ntry - mean * mean) / e->ntry);

	fprintf(out,
		"# eemm_vegas --events: unweighted events for\n"
		"#   e-(1) e+(2) -> e-(3) e+(5) mu-(6) mu+(7)\n"
		"# Ebeam = %g GeV: beam e- (1) along +z, beam e+ (2) along -z,"
		" backend=%s\n"
		"# cuts: tmin=%g GeV^2 theta-tag=%g rad (%s) muon-acc=%s\n"
		"# sigma = %.10g +- %.3g nb (VEGAS avgi and sd)\n"
		"# sigma from the event trials = %.10g +- %.3g nb\n"
		"# N = %ld events, sum of weights W = %.10g\n"
		"# w_max = %.6e nb (largest f*wgt of %ld pilot points)\n"
		"# trials = %ld, efficiency N/trials = %.4e\n"
		"# overflow: %ld events had w > w_max and carry weight "
		"w/w_max > 1\n"
		"#   (largest %.4g); their points hold %.3e of sigma\n"
		"# negative w: %ld points dropped, %.3e of sigma\n"
		"#\n"
		"# How to use: every event is a possible final state; an "
		"event with\n"
		"#   weight 1 counts once. The cross section inside any "
		"selection is\n"
		"#   sigma * (sum of weights of selected events) / W.\n"
		"# Block format (one block per event, blank line after it):\n"
		"#   event <n> weight <w> t1 <t1> t2 <t2>\n"
		"#     3 e-  E px py pz\n"
		"#     5 e+  E px py pz\n"
		"#     6 mu- E px py pz\n"
		"#     7 mu+ E px py pz\n"
		"# Numbers are kinc2's particle labels. Momenta in GeV, lab "
		"frame.\n"
		"# t1 = (p1 - p3)^2 and t2 = (p2 - p5)^2 in GeV^2, as the "
		"generator\n"
		"#   computed them: |t| can be 1e-15 GeV^2, and (p1 - p3)^2 "
		"from the\n"
		"#   printed momenta would lose all its digits.\n\n",
		ebeam, be_name(g_be), cut_tmin, cut_theta,
		cut_theta > 0.0 ? tag_name(cut_tag) : "off",
		cut_muon ? "paper" : "none", avgi, sd, mean, err, e->nev,
		e->wev, e->wmax, EV_PILOT, e->ntry,
		(double)e->nev / e->ntry, e->nover, e->maxev,
		e->sover / e->spos, e->nneg, (0.0 - e->sneg) / e->spos);
}

/*
 * Draw points at the final VEGAS grid until nev events are kept.
 * Events go to a scratch file first, because the header needs the
 * final counts; then header and events are copied to out.
 */
static int ev_generate(long nev, FILE *out, const char *path)
{
	struct ev_stats e = { 0 };
	FILE *tmp = tmpfile();
	clock_t c0 = clock();
	double x[7], mean, err;
	char buf[8192];
	size_t n;
	long k;

	if (tmp == NULL) {
		perror("tmpfile");
		return 1;
	}
	for (k = 0; k < EV_PILOT; k++) {
		double w = vegas_grid_point(x, 7, ev_uniform);

		w *= feemm(x);
		if (w > e.wmax)
			e.wmax = w;
	}
	if (!(e.wmax > 0.0) || !isfinite(e.wmax)) {
		fprintf(stderr, "FAIL: events: no positive weight in the "
			"pilot\n");
		return 1;
	}
	while (e.nev < nev) {
		double w = vegas_grid_point(x, 7, ev_uniform);

		w *= feemm(x);
		e.ntry++;
		e.s1 += w;
		e.s2 += w * w;
		if (w < 0.0) {
			e.nneg++;
			e.sneg += w;
			continue;
		}
		if (!(w > 0.0))
			continue;
		e.spos += w;
		if (w > e.wmax) {
			double r = w / e.wmax;

			e.nover++;
			e.sover += w;
			e.nev++;
			e.wev += r;
			e.maxev = fmax(e.maxev, r);
			ev_write(tmp, e.nev, r);
		} else if (ev_uniform() * e.wmax < w) {
			e.nev++;
			e.wev += 1.0;
			e.maxev = fmax(e.maxev, 1.0);
			ev_write(tmp, e.nev, 1.0);
		}
	}
	e.cpu = (double)(clock() - c0) / CLOCKS_PER_SEC;
	ev_header(out, &e);
	rewind(tmp);
	while ((n = fread(buf, 1, sizeof buf, tmp)) > 0)
		fwrite(buf, 1, n, out);
	if (ferror(tmp) || ferror(out) || fclose(out) != 0) {
		fprintf(stderr, "FAIL: cannot write %s\n", path);
		return 1;
	}
	fclose(tmp);

	mean = e.s1 / e.ntry;
	err = sqrt((e.s2 / e.ntry - mean * mean) / e.ntry);
	printf("# events: %ld unweighted events -> %s\n", e.nev, path);
	printf("# events: w_max=%.6e nb from %ld pilot points (max/mean "
	       "%.4g)\n",
	       e.wmax, EV_PILOT, e.wmax / mean);
	printf("# events: trials=%ld efficiency=%.4e  cpu=%.3g s "
	       "(%.3g ms per event)\n",
	       e.ntry, (double)e.nev / e.ntry, e.cpu,
	       1e3 * e.cpu / e.nev);
	printf("# events: overflow %ld events (w > w_max, weight up to "
	       "%.4g) hold %.3e of sigma\n",
	       e.nover, e.maxev, e.sover / e.spos);
	printf("# events: negative w %ld points dropped, %.3e of sigma\n",
	       e.nneg, (0.0 - e.sneg) / e.spos);
	printf("# events-sigma: trials %.8g +- %.3g nb  VEGAS %.8g +- %.3g "
	       "nb  pull=%.2f\n",
	       mean, err, avgi, sd, (mean - avgi) / sqrt(err * err + sd * sd));
	return 0;
}

int main(int argc, char **argv)
{
	static const struct option longopts[] = {
		{ "backend", required_argument, NULL, 'b' },
		{ "ebeam", required_argument, NULL, 'e' },
		{ "sqrts", required_argument, NULL, 'w' },
		{ "seed", required_argument, NULL, 's' },
		{ "calls", required_argument, NULL, 'n' },
		{ "iters", required_argument, NULL, 'i' },
		{ "acc", required_argument, NULL, 'a' },
		{ "tmin", required_argument, NULL, 't' },
		{ "theta-tag", required_argument, NULL, 'T' },
		{ "tag", required_argument, NULL, 'g' },
		{ "muon-acc", required_argument, NULL, 'm' },
		{ "ll", no_argument, NULL, 'L' },
		{ "hist", required_argument, NULL, 'H' },
		{ "events", required_argument, NULL, 'v' },
		{ "events-file", required_argument, NULL, 'f' },
		{ "help", no_argument, NULL, 'h' },
		{ NULL, 0, NULL, 0 }
	};
	long ncalls = NCALLS_REF, seed = 0, v;
	int itmax = ITMAX_REF;
	int calls_set = 0, iters_set = 0, want_ll = 0, c;
	double st, ie, cd, tol, acc = 1e-4, x;
	const char *hist_path = NULL, *ev_path = NULL;
	FILE *hist_out = NULL, *ev_out = NULL;
	long nev = 0;

	while ((c = getopt_long(argc, argv, "", longopts, NULL)) != -1) {
		switch (c) {
		case 'b':
			g_be = parse_backend(optarg);
			if (g_be < 0)
				return bad_value(argv[0], "--backend", optarg);
			break;
		case 'e':
		case 'w':
			if (!parse_double(optarg, &x))
				return bad_value(argv[0], c == 'e' ? "--ebeam"
								   : "--sqrts",
						 optarg);
			ebeam = (c == 'w') ? 0.5 * x : x;
			break;
		case 's':
			if (!parse_long(optarg, &seed) || seed < 1 ||
			    seed > 2147483562L)
				return bad_value(argv[0], "--seed", optarg);
			break;
		case 'n':
			if (!parse_long(optarg, &v) || v < 1)
				return bad_value(argv[0], "--calls", optarg);
			ncalls = v;
			calls_set = 1;
			break;
		case 'i':
			if (!parse_long(optarg, &v) || v < 1 || v > 1000000)
				return bad_value(argv[0], "--iters", optarg);
			itmax = (int)v;
			iters_set = 1;
			break;
		case 'a':
			if (!parse_double(optarg, &acc) || !(acc > 0.0))
				return bad_value(argv[0], "--acc", optarg);
			break;
		case 't':
			if (!parse_double(optarg, &cut_tmin) ||
			    cut_tmin < 0.0)
				return bad_value(argv[0], "--tmin", optarg);
			break;
		case 'T':
			if (!parse_double(optarg, &cut_theta) ||
			    cut_theta < 0.0 || cut_theta > 1.5707963267948966)
				return bad_value(argv[0], "--theta-tag",
						 optarg);
			break;
		case 'g':
			cut_tag = parse_tag(optarg);
			if (cut_tag < 0)
				return bad_value(argv[0], "--tag", optarg);
			break;
		case 'm':
			if (strcmp(optarg, "paper") == 0)
				cut_muon = 1;
			else if (strcmp(optarg, "none") == 0)
				cut_muon = 0;
			else
				return bad_value(argv[0], "--muon-acc",
						 optarg);
			break;
		case 'L':
			want_ll = 1;
			break;
		case 'H':
			if (*optarg == '\0')
				return bad_value(argv[0], "--hist", optarg);
			hist_path = optarg;
			break;
		case 'v':
			if (!parse_long(optarg, &nev) || nev < 1)
				return bad_value(argv[0], "--events", optarg);
			break;
		case 'f':
			if (*optarg == '\0')
				return bad_value(argv[0], "--events-file",
						 optarg);
			ev_path = optarg;
			break;
		case 'h':
			usage(stdout, argv[0]);
			return 0;
		default: /* getopt_long already printed the complaint */
			usage(stderr, argv[0]);
			return 2;
		}
	}
	/* Old positional form: [backend] [Ebeam]. */
	if (argc - optind > 2) {
		usage(stderr, argv[0]);
		return 2;
	}
	if (argc - optind >= 1) {
		g_be = parse_backend(argv[optind]);
		if (g_be < 0) {
			usage(stderr, argv[0]);
			return 2;
		}
	}
	if (argc - optind == 2 && !parse_double(argv[optind + 1], &ebeam)) {
		usage(stderr, argv[0]);
		return 2;
	}
	if (!(ebeam > 2.0 * mmu)) {
		fprintf(stderr, "%s: Ebeam must exceed 2 m_mu = %g GeV\n",
			argv[0], 2.0 * mmu);
		return 2;
	}
	if (want_ll && cuts_active()) {
		fprintf(stderr, "%s: --ll needs the uncut cross section\n",
			argv[0]);
		return 2;
	}
	if (ev_path && !nev) {
		fprintf(stderr, "%s: --events-file needs --events N\n",
			argv[0]);
		return 2;
	}
	/* Open the output files now, not after a long run. */
	if (nev) {
		if (ev_path == NULL)
			ev_path = EV_FILE;
		ev_out = fopen(ev_path, "w");
		if (ev_out == NULL) {
			perror(ev_path);
			return 2;
		}
	}
	if (hist_path) {
		hist_out = strcmp(hist_path, "-") == 0 ? stdout
						     : fopen(hist_path, "w");
		if (hist_out == NULL) {
			perror(hist_path);
			return 2;
		}
	}

	/* CDC and IEEE Hessians are much heavier than Σ M_ij. */
	if (g_be == BE_IEEE || g_be == BE_CDC) {
		if (!calls_set)
			ncalls = 400;
		if (!iters_set)
			itmax = 2;
	}

	eemminput.me = me;
	eemminput.mu = mmu;
	eemminput.ebeam = ebeam;
	eemminput.sq = 2.0 * ebeam;

	if (!cuts_active())
		printf("# eemm_vegas: Ebeam=%.3f GeV backend=%s no min-|t| "
		       "cut\n",
		       ebeam, be_name(g_be));
	else
		printf("# eemm_vegas: Ebeam=%.3f GeV backend=%s cuts: "
		       "tmin=%g GeV^2 theta-tag=%g rad (%s) muon-acc=%s\n",
		       ebeam, be_name(g_be), cut_tmin, cut_theta,
		       cut_theta > 0.0 ? tag_name(cut_tag) : "off",
		       cut_muon ? "paper" : "none");
	/*
	 * ranf(seed) seeds the kinc2 generator that vegas() draws from
	 * (ranf.c: it calls rcargo(seed) on first use when seed != 0).
	 * Without --seed we do not touch it, so ranf falls back to its
	 * own fixed seed 314159265 and results are reproducible anyway.
	 */
	if (seed) {
		(void)ranf((LONG)seed);
		printf("# seed=%ld\n", seed);
	}
	if (hist_path) {
		struct vegas_hooks h = { hist_begin, hist_point, hist_end,
					 NULL };

		hs.on = 1;
		vegas_set_hooks(&h);
	}
	vegas(feemm, acc, 7, ncalls, itmax, 0);
	vegas_set_hooks(NULL);
	printf("# sigma=%.8g nb  sd=%.3g nb  chi2=%.3g  n_acc=%ld\n", avgi, sd,
	       chi2a, n_acc);
	if (hist_path && hist_finish(hist_out, hist_path))
		return 1;
	/* After the run and the histograms: the VEGAS results are final. */
	if (nev) {
		if (seed)	/* a different --seed, different events */
			ev_state = EV_SEED + (uint64_t)seed;
		if (ev_generate(nev, ev_out, ev_path))
			return 1;
	}
	/* One line for make check-scan: sqrt(s), sigma, sd, sigma_LL. */
	if (want_ll)
		printf("# ll sqrts=%.8g sigma=%.8g sd=%.3g sigma_LL=%.8g nb\n",
		       2.0 * ebeam, avgi, sd, sigma_ll(4.0 * ebeam * ebeam));

	if (!isfinite(avgi) || !(avgi > 0.0) || !isfinite(sd) || n_acc < 50) {
		fprintf(stderr, "FAIL: sigma not finite and positive\n");
		return 1;
	}
	if (g_be == BE_IEEE || g_be == BE_CDC) {
		printf("PASS: eemm_vegas_%s\n", be_name(g_be));
		return 0;
	}
	if (cuts_active())
		return cut_gate(ncalls, itmax, acc);
	if (ebeam == ARC_EBEAM && ncalls == ARC_NCALLS && itmax == ARC_ITMAX &&
	    acc == 1e-4 && seed == 0)
		return archive_gate();
	if (ebeam != REF_EBEAM || ncalls != NCALLS_REF || itmax != ITMAX_REF ||
	    acc != 1e-4) {
		printf("# no reference gate (Ebeam, calls, iters or acc differ "
		       "from the reference run)\n");
		return 0;
	}

	/*
	 * Reference gate. The paper quotes 0.016% from about 5e6
	 * points. VEGAS sd on this peaked integrand may be optimistic, and
	 * we sit 0.1% high (see top), so allow the larger of 3 sd and 1%.
	 */
	tol = fmax(3.0 * sd, 0.01 * REF_SIGMA_NB);
	printf("# ref=%.3f +- %.3f nb (twophoton.pdf p.10)  diff=%+.4g nb "
	       "(%+.3f%%)  tol=%.3g nb\n",
	       REF_SIGMA_NB, REF_SD_NB, avgi - REF_SIGMA_NB,
	       100.0 * (avgi - REF_SIGMA_NB) / REF_SIGMA_NB, tol);
	if (fabs(avgi - REF_SIGMA_NB) > tol) {
		fprintf(stderr, "FAIL: sigma disagrees with %.3f nb\n",
			REF_SIGMA_NB);
		return 1;
	}
	if (g_be == BE_PERIPP) {
		printf("PASS: eemm_vegas_peripp\n");
		return 0;
	}
	if (moderate_point(&st, &ie, &cd))
		return 1;
	if (!isfinite(st) || !(st > 0.0) || !isfinite(ie) || !isfinite(cd)) {
		fprintf(stderr, "FAIL: backend point not finite\n");
		return 1;
	}
	printf("PASS: eemm_vegas\n");
	return 0;
}
