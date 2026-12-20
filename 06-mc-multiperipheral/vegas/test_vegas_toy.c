/*
 * Toy integrals for the thin VEGAS copy.
 *   ∫_0^1 4/(1+x^2) dx = π
 *   ∫_[0,1]^2 exp(x+y) dx dy = (e-1)^2
 * A perfectly flat integrand makes the iteration variance zero and
 * the ti^2/variance weight undefined, so the smoke stays curved.
 *
 * Hook tests (see vegas.h):
 *   hooks-off     the same run with no hooks, and after hooks were
 *                 installed and cleared again, is bit-identical;
 *   hooks-stream  the same run with all hooks on gives bit-identical
 *                 avgi, sd and chi2a (hooks draw no random numbers);
 *   hooks-norm    per iteration, point() is called calls times and
 *                 sum f*wgt/calls equals ti to rounding;
 *   hooks-hist    a 10-bin histogram of f(x) = 2x on [0,1] from the
 *                 last iteration matches the exact bin integrals
 *                 (2i+1)/100 within 5 MC standard deviations, and
 *                 the w-weighted sum over iterations adds up to avgi.
 *                 The bin error is the spread of the bin over
 *                 iterations 2..5; the plain sum (f*wgt)^2 error
 *                 ignores VEGAS's stratification and is printed only
 *                 as a loose upper bound;
*   grid-point,   sampling from the final grid with vegas_grid_point()
*   grid-stream   (see test_grid_point below).
 * Pass: PASS: vegas_toy
 */
#include "vegas.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* From kinc2/ranf.c: restart the random stream from a seed. */
void rcargo(long seed);
double ranf(long dummy);

/* Default seed that ranf() starts from (kinc2/ranf.c, rcarry). */
#define RANF_SEED 314159265L
/* ranf() hands out numbers from a buffer of this many. */
#define RANF_BUF 100

/* Random numbers drawn so far: vegas() draws ndim per fcn() call. */
static long ndraw;

static double f_pi(double *x)
{
	ndraw += 1;
	return 4.0 / (1.0 + x[0] * x[0]);
}

static double f_exp2(double *x)
{
	ndraw += 2;
	return exp(x[0] + x[1]);
}

static double f_2x(double *x)
{
	ndraw += 1;
	return 2.0 * x[0];
}

/*
 * Put ranf() back at the start of its stream, so the next vegas()
 * run sees the same random numbers as the first one did. rcargo()
 * resets the generator but not ranf()'s buffer, so first use up the
 * rest of the current buffer.
 */
static void restart_stream(void)
{
	while (ndraw % RANF_BUF != 0) {
		ranf(0);
		ndraw++;
	}
	rcargo(RANF_SEED);
}

static int check(const char *name, double exact, double rel)
{
	double err = fabs(avgi - exact) / fabs(exact);

	printf("# %s  avgi=%.8g  sd=%.3g  exact=%.8g  rel=%.3g\n", name, avgi,
	       sd, exact, err);
	if (!isfinite(avgi) || !isfinite(sd) || sd < 0.0 || err > rel) {
		fprintf(stderr, "FAIL: %s\n", name);
		return 1;
	}
	return 0;
}

/* ---- hooks ---- */

#define NBIN 10
#define MAXIT 20

struct toy {
	int nbegin, nend, last_it, bad_order;
	long npoint;		/* point() calls this iteration */
	double sum;		/* sum f*wgt/calls this iteration */
	double h[NBIN];		/* this iteration's histogram */
	double h2[NBIN];	/* sum (f*wgt)^2 per bin, for its error */
	double hlast[NBIN], h2last[NBIN], calls_last;
	double hit[MAXIT][NBIN];	/* h of every iteration */
	double hw[NBIN];	/* sum over iterations of w * h */
	double wsum;		/* sum of w */
	double norm_err;	/* worst |sum - ti| / |ti| */
	long count_err;		/* worst |npoint - calls| */
	int last_seen;		/* iterations with info->last set */
	struct vegas_iter_info end;	/* last iter_end() info */
	long npg_begin, npg_end;	/* vegas_hook_npg(): first iter_begin,
					   last iter_end */
	int npg_changed;	/* npg differs between two hooks */
};

static void toy_begin(int it, double calls, void *ctx)
{
	struct toy *t = ctx;

	(void)calls;
	if (t->nbegin == 0)
		t->npg_begin = vegas_hook_npg();
	else if (vegas_hook_npg() != t->npg_begin)
		t->npg_changed = 1;
	t->nbegin++;
	if (it != t->last_it + 1)
		t->bad_order = 1;
	t->last_it = it;
	t->npoint = 0;
	t->sum = 0.0;
	memset(t->h, 0, sizeof t->h);
	memset(t->h2, 0, sizeof t->h2);
}

static void toy_point(const double *x, int ndim, double f, double wgt,
		      double calls, void *ctx)
{
	struct toy *t = ctx;
	int b = (int)(x[0] * NBIN);

	(void)ndim;
	if (b < 0)
		b = 0;
	if (b >= NBIN)
		b = NBIN - 1;
	t->npoint++;
	t->sum += f * wgt / calls;
	t->h[b] += f * wgt / calls;
	t->h2[b] += (f * wgt) * (f * wgt);
}

static void toy_end(const struct vegas_iter_info *info, void *ctx)
{
	struct toy *t = ctx;
	double e = fabs(t->sum - info->ti) / fabs(info->ti);
	long c = labs(t->npoint - (long)info->calls);
	int i;

	t->nend++;
	t->npg_end = vegas_hook_npg();
	if (info->it != t->last_it)
		t->bad_order = 1;
	if (e > t->norm_err)
		t->norm_err = e;
	if (c > t->count_err)
		t->count_err = c;
	for (i = 0; i < NBIN; i++) {
		t->hw[i] += info->w * t->h[i];
		if (info->it <= MAXIT)
			t->hit[info->it - 1][i] = t->h[i];
	}
	t->wsum += info->w;
	if (info->last) {
		t->last_seen++;
		memcpy(t->hlast, t->h, sizeof t->h);
		memcpy(t->h2last, t->h2, sizeof t->h2);
		t->calls_last = info->calls;
	}
	t->end = *info;
}

static const struct vegas_hooks toy_hooks = {
	toy_begin, toy_point, toy_end, NULL
};

/* Run vegas() on f from the start of the stream, hooks on or off. */
static void run(double (*f)(double *), int ndim, struct toy *t)
{
	struct vegas_hooks h = toy_hooks;

	restart_stream();
	if (t) {
		memset(t, 0, sizeof *t);
		h.ctx = t;
		vegas_set_hooks(&h);
	}
	vegas(f, 0.0, ndim, 4000, 5, 0);
	vegas_set_hooks(NULL);
}

static int same(const char *name, const double a[3], const double b[3])
{
	int ok = memcmp(a, b, 3 * sizeof a[0]) == 0;

	printf("# %s  avgi %a / %a  %s\n", name, a[0], b[0],
	       ok ? "identical" : "DIFFER");
	if (!ok)
		fprintf(stderr, "FAIL: %s\n", name);
	return !ok;
}

static int test_hooks(void)
{
	static struct toy t;
	double off[3], again[3], on[3], sum = 0.0, chi2 = 0.0;
	int bad = 0, i, k, n;

	/* hooks-off and hooks-stream, in 2-D */
	run(f_exp2, 2, NULL);
	off[0] = avgi, off[1] = sd, off[2] = chi2a;
	run(f_exp2, 2, &t);
	on[0] = avgi, on[1] = sd, on[2] = chi2a;
	run(f_exp2, 2, NULL);
	again[0] = avgi, again[1] = sd, again[2] = chi2a;
	bad |= same("hooks-off", off, again);
	bad |= same("hooks-stream", off, on);

	/* hooks-norm, from the same 2-D run */
	n = t.end.it;
	printf("# hooks-norm  iterations=%d  calls=%.0f  "
	       "max|count-calls|=%ld  max rel|sum-ti|=%.2g\n",
	       n, t.end.calls, t.count_err, t.norm_err);
	if (t.bad_order || t.nbegin != n || t.nend != n || n != 5
	    || t.count_err != 0 || t.norm_err > 1e-12
	    || t.last_seen != 1 || !t.end.last
	    || t.end.avgi != on[0] || t.end.sd != on[1]
	    || t.end.chi2a != on[2]) {
		fprintf(stderr, "FAIL: hooks-norm\n");
		bad = 1;
	}

	/* hooks-npg, from the same 2-D run: calls = npg * hypercubes */
	printf("# hooks-npg  npg=%ld  calls=%.0f  hypercubes=%.0f\n",
	       t.npg_begin, t.end.calls, t.end.calls / t.npg_begin);
	if (t.npg_begin < 2 || t.npg_end != t.npg_begin || t.npg_changed
	    || t.end.calls != (double)t.npg_begin *
	       (long)(t.end.calls / t.npg_begin)) {
		fprintf(stderr, "FAIL: hooks-npg\n");
		bad = 1;
	}

	/* hooks-hist: f(x) = 2x, bin i holds (2i+1)/100 */
	run(f_2x, 1, &t);
	n = t.end.it;
	for (i = 0; i < NBIN; i++) {
		double exact = (2.0 * i + 1.0) / (NBIN * NBIN);
		double nc = t.calls_last, m = 0.0, var = 0.0, loose, pull;

		/* error of one iteration's bin: spread over its 2..n */
		for (k = 1; k < n; k++)
			m += t.hit[k][i] / (n - 1);
		for (k = 1; k < n; k++)
			var += (t.hit[k][i] - m) * (t.hit[k][i] - m) / (n - 2);
		loose = sqrt((t.h2last[i] / nc - t.hlast[i] * t.hlast[i])
			     / nc);
		pull = (t.hlast[i] - exact) / sqrt(var);
		printf("#   bin %d  %.6f  exact %.6f  err %.1e  pull %+.2f"
		       "  (loose err %.1e)\n", i, t.hlast[i], exact,
		       sqrt(var), pull, loose);
		if (n < 3 || n > MAXIT || !(fabs(pull) < 5.0))
			bad = 1;
		chi2 += pull * pull;
		sum += t.hw[i] / t.wsum;
	}
	printf("# hooks-hist  chi2/bin=%.2f  sum_w H=%.15g  avgi=%.15g\n",
	       chi2 / NBIN, sum, avgi);
	if (bad || fabs(sum - avgi) > 1e-12 * fabs(avgi)) {
		fprintf(stderr, "FAIL: hooks-hist\n");
		bad = 1;
	}
	return bad;
}

/* ---- vegas_grid_point ---- */

/* The test's own generator (xorshift64), never ranf. */
static unsigned long long gp_state = 0x9E3779B97F4A7C15ULL;

static double gp_uniform(void)
{
	gp_state ^= gp_state << 13;
	gp_state ^= gp_state >> 7;
	gp_state ^= gp_state << 17;
	return (gp_state >> 11) * (1.0 / 9007199254740992.0);
}

/*
 * grid-point   after a 2-D exp(x+y) run, the mean of f*wgt over
 *              points from vegas_grid_point() is (e-1)^2 within 5
 *              standard errors, every x lies in [0, 1], and the
 *              variance per point is below plain uniform sampling's
 *              (the grid has adapted);
 * grid-stream  drawing those points leaves the ranf stream alone: the
 *              next vegas() run is bit-identical to one without them.
 */
#define NGP 200000

static int test_grid_point(void)
{
	double off[3], after[3], s1 = 0.0, s2 = 0.0, mean, var, err, x[2];
	double e1 = exp(1.0) - 1.0, exact = e1 * e1;
	double var_flat = pow(0.5 * (exp(2.0) - 1.0), 2) - exact * exact;
	int bad = 0, outside = 0;
	long k;

	run(f_exp2, 2, NULL);
	off[0] = avgi, off[1] = sd, off[2] = chi2a;
	for (k = 0; k < NGP; k++) {
		double g = vegas_grid_point(x, 2, gp_uniform);

		if (!(x[0] >= 0.0 && x[0] <= 1.0 && x[1] >= 0.0 &&
		      x[1] <= 1.0))
			outside++;
		g *= exp(x[0] + x[1]);
		s1 += g;
		s2 += g * g;
	}
	mean = s1 / NGP;
	var = s2 / NGP - mean * mean;
	err = sqrt(var / NGP);
	printf("# grid-point  mean f*wgt=%.8g +- %.2g  exact=%.8g  "
	       "(%.2f sd)  var %.3g (uniform %.3g)  outside %d\n",
	       mean, err, exact, (mean - exact) / err, var, var_flat,
	       outside);
	if (!(fabs(mean - exact) < 5.0 * err) || !(var < var_flat) ||
	    outside) {
		fprintf(stderr, "FAIL: grid-point\n");
		bad = 1;
	}
	run(f_exp2, 2, NULL);
	after[0] = avgi, after[1] = sd, after[2] = chi2a;
	bad |= same("grid-stream", off, after);
	return bad;
}

int main(void)
{
	int bad = 0;

	vegas(f_pi, 1e-4, 1, 4000, 5, 0);
	bad |= check("pi", 3.141592653589793, 1e-3);

	vegas(f_exp2, 1e-4, 2, 4000, 5, 0);
	bad |= check("exp2", (exp(1.0) - 1.0) * (exp(1.0) - 1.0), 1e-3);

	bad |= test_hooks();
	bad |= test_grid_point();

	if (bad)
		return 1;
	printf("PASS: vegas_toy\n");
	return 0;
}
