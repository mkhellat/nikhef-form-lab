/*
 * Thin VEGAS integrator.
 *
 * Algorithm: G. P. Lepage, J. Comput. Phys. 27 (1978) 192.
 * This translation follows the course copy formcourse/kinc/vegas.c
 * (same text as 02S-sample-vegas-pipeline/vegas.c and the topic 03–05
 * copies). The course's axolib plot calls are replaced by the optional
 * hooks below. ranf / ipow / iipow are the vendored kinc2 routines.
 *
 * The prototype matches kinc2/axolib.h so a driver can call vegas()
 * through that header without including this one.
 */
#ifndef VEGAS_H
#define VEGAS_H

void vegas(double (*fcn)(double *), double accuracy, int dimension,
	   long ncalls, int itmax, int printflag);

extern double avgi, sd, chi2a;

/*
 * Optional hooks: let a driver see every sampled point.
 *
 * They replace the course's Replot / xplot / PlotIt calls. They are
 * off by default: until a driver calls vegas_set_hooks(), vegas()
 * calls no hook and its results are bit for bit what they were
 * without hooks. Hooks draw no random numbers and do not change
 * avgi, sd or chi2a, so the random stream is the same with or
 * without them.
 *
 * Usage:
 *
 *	struct vegas_hooks h = { 0 };
 *	h.point = my_point;	(any member may stay NULL)
 *	h.ctx = &my_histograms;
 *	vegas_set_hooks(&h);	(vegas keeps its own copy of h)
 *	vegas(fcn, acc, ndim, ncalls, itmax, 0);
 *	vegas_set_hooks(NULL);	(hooks off again)
 *
 * Order of calls inside one vegas() run, iteration it = 1, 2, ...:
 *
 *	iter_begin(it, calls, ctx)
 *	point(x, ndim, f, wgt, calls, ctx)	calls times: each one
 *						right after f = fcn(x)
 *	iter_end(&info, ctx)
 *
 * Points per hypercube:
 *
 *	vegas() splits the unit cube into hypercubes and puts npg
 *	points in each; the points of one hypercube come one after
 *	the other, so point number npg, 2 npg, ... ends a hypercube.
 *	vegas_hook_npg() returns npg. It is valid from iter_begin()
 *	on, in every hook, and stays the same during the whole
 *	vegas() call, so a driver can size per-hypercube storage in
 *	the first iter_begin(). Then
 *
 *		calls = npg * (number of hypercubes), npg >= 2.
 *
 * Normalisation (one iteration):
 *
 *	calls   number of points in this iteration. vegas() rounds
 *	        ncalls to fit its grid, so calls can be a little
 *	        smaller than ncalls. point() is called exactly calls
 *	        times per iteration, also where fcn returns 0.
 *	f       the integrand value fcn(x).
 *	wgt     the VEGAS weight of x (Jacobian of the adapted grid).
 *	x       the point in the unit cube, x[0] .. x[ndim-1].
 *
 *	The sum of f * wgt / calls over the points of one iteration
 *	equals that iteration's estimate ti (info.ti), up to rounding.
 *	So a histogram bin filled with f * wgt / calls for every point
 *	that lands in it is that iteration's estimate of the integral
 *	over the bin, and the bins add up to ti. Divide by the bin width
 *	to get a differential distribution.
 *
 *	point() comes straight after fcn(x) for the same x. An integrand
 *	that already computes an observable (an angle, a mass) can store
 *	it in a static variable or in ctx, and point() can bin it.
 *
 * Combining iterations:
 *
 *	This VEGAS (Lepage 1978, as in the course) combines iteration
 *	estimates with weight w_i = ti^2 / sdi^2, not 1 / sdi^2:
 *
 *		avgi = sum_i w_i ti / sum_i w_i.
 *
 *	iter_end() hands over w_i as info->w. A histogram H_i filled as
 *	above in iteration i adds up to ti, so
 *
 *		H = sum_i w_i H_i / sum_i w_i
 *
 *	adds up to the reported avgi (up to rounding). To do this, keep
 *	one histogram for the current iteration, clear it in
 *	iter_begin(), and in iter_end() add info->w times it to a total
 *	and info->w to a weight sum; divide at the end.
 *
 *	The simpler choice is to keep only the last iteration, which
 *	comes from the best adapted grid: clear in iter_begin() and copy
 *	the histogram away in iter_end() when info->last is 1. It then
 *	adds up to the last ti, which agrees with avgi within the errors
 *	but is not equal to it. Early iterations come from a poorly
 *	adapted grid; never just add all iterations with equal weight.
 *
 *	If an iteration has sdi = 0 (a perfectly flat integrand), w_i is
 *	infinite and avgi itself is undefined; see README.md.
 */
struct vegas_iter_info {
	int it;		/* iteration number, 1, 2, ...              */
	int last;	/* 1 if vegas() stops after this iteration   */
	double calls;	/* points in this iteration                  */
	double ti;	/* this iteration's estimate of the integral */
	double sdi;	/* its standard deviation                    */
	double w;	/* its weight in avgi: ti^2 / sdi^2          */
	double swgt;	/* sum of w over iterations 1 .. it          */
	double avgi;	/* running result, same as the global avgi   */
	double sd;	/* its standard deviation, as the global sd  */
	double chi2a;	/* chi^2 per iteration, as the global chi2a  */
};

struct vegas_hooks {
	void (*iter_begin)(int it, double calls, void *ctx);
	void (*point)(const double *x, int ndim, double f, double wgt,
		      double calls, void *ctx);
	void (*iter_end)(const struct vegas_iter_info *info, void *ctx);
	void *ctx;	/* passed unchanged to every hook */
};

/* Points per hypercube of the current vegas() call (see above). */
long vegas_hook_npg(void);

/* Install hooks (copied), or turn them all off with NULL. */
void vegas_set_hooks(const struct vegas_hooks *hooks);

/*
 * Sample from the grid that the last vegas() call left behind.
 *
 * vegas() refines its grid after every iteration, the last one too,
 * and keeps it when it returns. vegas_grid_point() draws one point x
 * from that grid and returns its weight wgt, so that for any f
 *
 *	the mean of f(x) * wgt over many points = integral of f
 *
 * (plain importance sampling: the density of x is 1 / wgt; there are
 * no hypercubes here). The grid does not change, so all points come
 * from one fixed density; that is what an event generator needs.
 *
 *	uniform    the caller's generator, values in [0, 1). It is never
 *	           ranf: vegas_grid_point() draws nothing from ranf, so a
 *	           later vegas() run sees the same stream as without it.
 *	dimension  must be the dimension of the last vegas() call.
 *
 * Call it only after vegas(); it reads the grid and changes nothing.
 */
double vegas_grid_point(double *x, int dimension, double (*uniform)(void));

#endif
