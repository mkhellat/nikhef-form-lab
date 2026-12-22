/*
	Guard for the pi0 matrix element (issue #82): compares kinc2's pi0()
	and our pi0_corrected() with an explicit numerical spin-summed trace
	at real orient() phase-space points.

	The reference is built from the lab 4-vectors orient() leaves in
	`variab` (p1 along +z, p2 along -z), not from pickin's dot products
	or Gram minors, so it shares nothing with pi0.c but the kinematics:

	    |M|^2/(g^2 e^4) = L1^{mu al} L2^{rho be} E_{mu rho} E_{al be}
	                      / (t1 t2)^2,
	    L1 = Tr[(p3+m) g^mu (p1+m) g^al]
	       = 4 [p3^mu p1^al + p1^mu p3^al - g^{mu al} (p1.p3 - m^2)],
	    L2 = Tr[(p2-m) g^rho (p5-m) g^be]   (same form),
	    E_{mu rho} = eps_{mu nu rho sigma} q1^nu q2^sigma,

	q1 = p1-p3, q2 = p2-p5, in long double.  This is (III.1) of
	Vermaseren, NPB229 (1983); ../form/pi0_trace.frm does the same trace
	symbolically.

	A point is used only if the 4-vectors reproduce kinc2's own t1, t2
	and p4^2 = M^2 to 1e-9 (the small-|t| corner loses digits in
	q = p - p', which would test the reconstruction, not pi0.c).

	Gates (exit status 0/1):
	  T1  pi0_corrected() equals the trace to 1e-8 relative at every
	      used point (at least 8 used points per energy);
	  T2  the vendored pi0() misses exactly pi0_part4_erratum() =
	      -4 la/(t1 t2): (trace - pi0)/erratum = 1 to 1e-3 wherever the
	      erratum is at least 1e-6 of |M|^2.  T2 fails if kinc2/pi0.c is
	      ever edited in place, so the correction cannot be applied twice.

	Build: make check_pi0_trace (or make check-pi0-trace to run it).
*/

#include "axolib.h"
#include "pi0_corrected.h"
#include <stdio.h>
#include <math.h>
#include <stdint.h>

double pi0(int par);

EEMMINPUT eemminput;

static const double me = 0.000511;	/* electron mass, GeV */
static const double mpi = 0.135;	/* pi0 mass, GeV */

typedef long double LD;

static const int gdiag[4] = {1, -1, -1, -1};

static LD dot4(const LD *a, const LD *b)
{
	return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
}

/* Sign of the permutation (a,b,c,d) of (0,1,2,3); 0 if not one. */
static int perm_sign(int a, int b, int c, int d)
{
	int p[4] = {a, b, c, d}, i, j, s = 1;

	for (i = 0; i < 4; i++)
		for (j = i + 1; j < 4; j++) {
			if (p[i] == p[j])
				return 0;
			if (p[i] > p[j])
				s = -s;
		}
	return s;
}

/* L^{mu nu} = 4 [a^mu b^nu + b^mu a^nu - g^{mu nu} (a.b - m^2)] */
static void lepton(const LD *a, const LD *b, LD m2, LD L[4][4])
{
	LD d = dot4(a, b) - m2;
	int i, j;

	for (i = 0; i < 4; i++)
		for (j = 0; j < 4; j++)
			L[i][j] = 4 * (a[i] * b[j] + b[i] * a[j]
				       - (i == j ? gdiag[i] : 0) * d);
}

/* Explicit |M|^2/(g^2 e^4) at the current orient() point. */
static LD trace_msq(LD *t1v, LD *t2v, LD *m4sq)
{
	LD p1[4], p2[4], p3[4], p5[4], p4[4], q1[4], q2[4];
	LD L1[4][4], L2[4][4], E[4][4], T = 0, m2 = (LD)me * me;
	int mu, nu, rho, sg, al, be;

	p1[0] = variab.e1; p1[1] = 0; p1[2] = 0; p1[3] = variab.p;
	p2[0] = variab.e2; p2[1] = 0; p2[2] = 0; p2[3] = -variab.p;
	p3[0] = variab.e3;
	p3[1] = (LD)variab.p3 * variab.st3 * variab.cp3;
	p3[2] = (LD)variab.p3 * variab.st3 * variab.sp3;
	p3[3] = (LD)variab.p3 * variab.ct3;
	p5[0] = variab.e5;
	p5[1] = (LD)variab.p5 * variab.st5 * variab.cp5;
	p5[2] = (LD)variab.p5 * variab.st5 * variab.sp5;
	p5[3] = (LD)variab.p5 * variab.ct5;
	for (mu = 0; mu < 4; mu++) {
		q1[mu] = p1[mu] - p3[mu];
		q2[mu] = p2[mu] - p5[mu];
		p4[mu] = q1[mu] + q2[mu];
	}
	*t1v = dot4(q1, q1);
	*t2v = dot4(q2, q2);
	*m4sq = dot4(p4, p4);

	lepton(p3, p1, m2, L1);
	lepton(p2, p5, m2, L2);
	/* E_{mu rho} with eps_{0123} = -1; the sign drops out of E E. */
	for (mu = 0; mu < 4; mu++)
		for (rho = 0; rho < 4; rho++) {
			E[mu][rho] = 0;
			for (nu = 0; nu < 4; nu++)
				for (sg = 0; sg < 4; sg++)
					E[mu][rho] -= perm_sign(mu, nu, rho, sg)
						* q1[nu] * q2[sg];
		}
	for (mu = 0; mu < 4; mu++)
		for (al = 0; al < 4; al++)
			for (rho = 0; rho < 4; rho++)
				for (be = 0; be < 4; be++)
					T += L1[mu][al] * L2[rho][be]
						* E[mu][rho] * E[al][be];
	return T / ((*t1v) * (*t1v) * (*t2v) * (*t2v));
}

/*
 * Fixed 64-bit LCG so the points do not depend on ranf's state.
 * uint64_t, not unsigned long: that is 32 bits on Windows (LLP64),
 * which truncated the state and made every draw ~0 (issue #107).
 */
static double lcg(uint64_t *st)
{
	*st = (*st * 6364136223846793005ULL + 1442695040888963407ULL);
	return ((*st >> 11) + 0.5) / 9007199254740992.0;
}

int main(void)
{
	static const double sq_list[3] = {1.0, 10.0, 100.0};
	uint64_t st = 82;
	int k, ok = 1;

	eemminput.mu = mpi;
	printf("%7s %12s %12s %14s %12s %12s %12s\n", "sqrt_s", "t1", "t2",
	       "trace", "corr/tr-1", "erratum/tr", "miss/err-1");
	for (k = 0; k < 3; k++) {
		double s = sq_list[k] * sq_list[k];
		int tries, used = 0, used2 = 0;
		double worst1 = 0, worst2 = 0;

		for (tries = 0; tries < 400 && used < 12; tries++) {
			double r[4], dj, pv, pc, er, r1, r2 = 0;
			LD tr, t1v, t2v, m4sq;
			int i;

			for (i = 0; i < 4; i++)
				r[i] = lcg(&st);
			dj = orient(s, me, me, me, mpi, me, r, 0);
			if (dj == 0)
				continue;
			pv = pi0(0);
			pc = pi0_corrected(0);
			er = pi0_part4_erratum();
			tr = trace_msq(&t1v, &t2v, &m4sq);
			if (fabsl(t1v / extra.t1 - 1) > 1e-9
			    || fabsl(t2v / extra.t2 - 1) > 1e-9
			    || fabsl(m4sq / (mpi * mpi) - 1) > 1e-9)
				continue;
			used++;
			r1 = (double)(pc / tr - 1);
			if (fabs(r1) > worst1)
				worst1 = fabs(r1);
			if (fabs(er / tr) >= 1e-6) {
				r2 = (double)((tr - pv) / er - 1);
				used2++;
				if (fabs(r2) > worst2)
					worst2 = fabs(r2);
			}
			printf("%7g %12.4e %12.4e %14.6Le %12.2e %12.4e %12.2e\n",
			       sq_list[k], extra.t1, extra.t2, tr, r1,
			       (double)(er / tr), r2);
		}
		printf("  sqrt_s=%g: %d points, max|corr/trace-1| = %.2e, "
		       "max|miss/erratum-1| = %.2e (%d points)\n",
		       sq_list[k], used, worst1, worst2, used2);
		if (used < 8 || worst1 > 1e-8) {
			printf("  BAD  T1 sqrt_s=%g\n", sq_list[k]);
			ok = 0;
		}
		if (used2 < 1 || worst2 > 1e-3) {
			printf("  BAD  T2 sqrt_s=%g\n", sq_list[k]);
			ok = 0;
		}
	}
	printf("%s: check_pi0_trace\n", ok ? "PASS" : "FAIL");
	return ok ? 0 : 1;
}
