# vegas — thin VEGAS integrator

G. P. Lepage, *J. Comput. Phys.* 27 (1978) 192, in the form shipped with
the FORM course as `formcourse/kinc/vegas.c`. The same text is already
in this lab under `02S-sample-vegas-pipeline/vegas.c` and the topic
03–05 copies. The course's histogram calls (`currentplot`, `Replot`,
`xplot`, `PlotIt`) are replaced by optional per-point hooks (below).
Uniform random numbers and the integer/real
powers are `kinc2/ranf.c`, `ipow.c`, and `iipow.c` from the vendored
course library, not a new generator.

`avgi`, `sd`, and `chi2a` are the accumulated integral, its standard
deviation, and chi-squared per iteration, as in `kinc2/axolib.h`. The
prototype matches that header.

## Per-point hooks

A driver that wants histograms or events installs up to three
callbacks with `vegas_set_hooks()`; `vegas.h` documents them in full.

- `iter_begin` (course: `Replot`) runs when iteration `it` starts and
  gets `it` and `calls`.
- `point` (course: `xplot`) runs right after each `f = fcn(x)` and gets
  `x`, `f`, `wgt` and `calls`.
- `iter_end` (course: `PlotIt`) runs when the iteration is done and
  gets its `ti`, `sdi` and weight `w`, the running `avgi`, `sd`,
  `chi2a`, and `last` (1 on the final iteration).

Every hook also gets the driver's `void *ctx`. Without
`vegas_set_hooks()` no hook runs and the results are bit for bit as
before. Hooks draw no random numbers, so the stream and `avgi`, `sd`,
`chi2a` are the same with hooks on.

- **One iteration.** Filling each point with `f * wgt / calls` gives
  bins that add up to that iteration's estimate `ti`.
- **All iterations.** This VEGAS combines iterations with weight
  `w = ti^2 / sdi^2` (Lepage 1978), not `1 / sdi^2`. A histogram
  combined as `sum w H_i / sum w` adds up to `avgi`. The simpler
  choice, keeping only the last iteration (`info->last`), adds up to
  the last `ti`, which agrees with `avgi` within errors.

## Points per hypercube

`vegas_hook_npg()` returns `npg`, the points VEGAS puts in each
hypercube (`calls = npg * hypercubes`, `npg >= 2`). It is valid from
`iter_begin` on and fixed during the call, so a driver can size
per-hypercube storage in the first `iter_begin` instead of copying
`vegas()`'s grid arithmetic; the points of one hypercube are
consecutive, so point `k * npg` ends hypercube `k`. The hook
signatures are unchanged.

## Tests

```bash
make -C 06-mc-multiperipheral/vegas check
```

prints `PASS: vegas_toy` (CTest: `vegas_toy`). The smoke integrates
`4/(1+x^2)` on `[0,1]` (exact value π) and `exp(x+y)` on the unit
square (exact value `(e-1)^2`). A perfectly flat integrand makes an
iteration variance zero, so the course code's `ti^2/variance` weight
is undefined; the smoke does not use one.

The hook tests run the same VEGAS stream with hooks off, on, and off
again and require bit-identical `avgi`, `sd`, `chi2a`. They check that
`point` runs `calls` times per iteration and that `f * wgt / calls`
sums to `ti`. They also fill a 10-bin histogram of `f(x) = 2x` from
the last iteration and compare it with the exact bin integrals
`(2i+1)/100`.

## Sampling the final grid

`vegas_grid_point(x, dim, uniform)` draws one point from the grid the
last `vegas()` call ended with and returns its weight `wgt`, so that
`f(x) * wgt` averages to the integral (plain importance sampling,
density `1/wgt`). It uses the caller's `uniform()` generator, never
`ranf`, and only reads the grid, so a later `vegas()` run is
unchanged. A driver uses it to make unweighted events after `vegas()`
has adapted (see `eemm/README.md`, "Unweighted events").

Two more toy tests: `grid-point` checks that the mean of `f * wgt`
for `exp(x+y)` matches `(e-1)^2` within errors (variance 0.23 against
1.49 for uniform sampling); `grid-stream` checks that the next
`vegas()` run is bit-identical.
