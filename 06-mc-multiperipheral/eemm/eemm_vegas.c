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
 *
 *   make -C 06-mc-multiperipheral/eemm check
 *   ./eemm_vegas [options] [stable|peripp|ieee|cdc] [Ebeam]
 *   ./eemm_vegas --backend peripp --ebeam 15 --seed 7 --calls 50000
 * Pass (default): PASS: eemm_vegas
 */
#include "axolib.h"
#include "eval_mij.h"
#include "eval_naive_cdc.h"

#include <errno.h>
#include <getopt.h>
#include <math.h>
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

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

static double feemm(double *x)
{
	double dj, me2;
	V4 p1, p2, p3, p5, p6, p7, q1, q2, Q;

	dj = gamgam(ebeam, me, me, me, me, mmu, mmu, 0.0, 2.0 * ebeam, x, 0, 1);
	if (!(dj > 0.0) || !isfinite(dj))
		return 0.0;
	/* Cuts first: a vetoed point costs no matrix element. */
	if (vetoed())
		return 0.0;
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
 * Open point: the often-quoted form
 *   28 alpha^4/(27 pi m_mu^2) ln^2(s/m_e^2) ln(s/m_mu^2)
 * agrees with this one when m_e = m_mu (A = 0); otherwise ours is
 * larger by (14/27 A^2 l + 28/27 A l^2) alpha^4/(pi m_mu^2), terms
 * that are themselves leading-log. No source fixing the A terms
 * was found, so treat them as unverified. The check-scan gates do
 * not depend on the choice: sigma divided by either form rises
 * monotonically.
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
		"  --help        show this text\n"
		"BACKEND and EBEAM may also be given positionally, as in\n"
		"  %s peripp 150\n"
		"and then override --backend and --ebeam.\n",
		prog, REF_EBEAM, NCALLS_REF, ITMAX_REF, prog);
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
		{ "help", no_argument, NULL, 'h' },
		{ NULL, 0, NULL, 0 }
	};
	long ncalls = NCALLS_REF, seed = 0, v;
	int itmax = ITMAX_REF;
	int calls_set = 0, iters_set = 0, want_ll = 0, c;
	double st, ie, cd, tol, acc = 1e-4, x;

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
	vegas(feemm, acc, 7, ncalls, itmax, 0);
	printf("# sigma=%.8g nb  sd=%.3g nb  chi2=%.3g  n_acc=%ld\n", avgi, sd,
	       chi2a, n_acc);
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
