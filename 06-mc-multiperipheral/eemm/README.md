# eemm — VEGAS driver for e⁻e⁺ → e⁻e⁺μ⁻μ⁺

`eemm_vegas` computes the total cross section σ of e⁻e⁺ → e⁻e⁺μ⁻μ⁺
(two-photon muon-pair production, the "multiperipheral" process) by
Monte Carlo integration. It is a thin replacement for the vendored
`eemm.c` that `kinc2/README.md` describes and does not ship: `vegas`
on the 7-dimensional unit cube, `gamgam` for the Jacobian, then a
matrix-element backend. Optional extras: acceptance cuts, an energy
scan, histograms and unweighted events.

Contents: [Build](#build), [Quick start](#quick-start),
[Options](#options), [Physics and normalisation](#physics-and-normalisation),
[Checks](#checks), [Acceptance cuts](#acceptance-cuts),
[Energy scan](#energy-scan), [Histograms](#histograms),
[Unweighted events](#unweighted-events),
[Known issues and open points](#known-issues-and-open-points).

## Build

```bash
make -C 06-mc-multiperipheral/eemm
```

This builds `eemm_vegas` from `eemm_vegas.c` plus the course `kinc2`
sources (`gamgam`, `peripp`, `ranf` and the mappings), `vegas`, `cdc_fp`
(the CDC-60 floating point) and `me` (`eval_naive_cdc.c`,
`dressed_naive_cdc.c`), with `-lm`. `make clean` removes it and the
output files.

CMake builds the same program as the target `eemm_vegas`, with the tests
`eemm_vegas` and `eemm_vegas_peripp`. It uses `getopt_long` from
`<getopt.h>`, so it is built only where that header exists (Linux,
macOS, MinGW); the MSVC Windows job skips it with a STATUS message
(`06-mc-multiperipheral/CMakeLists.txt`, `README-cmake.md`).

## Quick start

Run these from the `eemm/` directory after building:

```bash
make check                        # the reference gates, see "Checks"
./eemm_vegas                      # stable backend, Ebeam = 15 GeV
./eemm_vegas peripp 150           # positional form: BACKEND [EBEAM]
./eemm_vegas --backend peripp --ebeam 150
./eemm_vegas ieee                 # optional, no gate
./eemm_vegas cdc                  # optional, no gate
./eemm_vegas --seed 7 --calls 50000 --iters 5
./eemm_vegas --ebeam 50 --muon-acc paper --theta-tag 0.020 --tag both
./eemm_vegas --tmin 1 --calls 100000 --iters 5
./eemm_vegas --help
```

The last two lines are the cut examples discussed under
"Acceptance cuts".

## Options

`./eemm_vegas [options] [BACKEND [EBEAM]]`. All cuts are off by default.

| Option | Meaning | Default |
|---|---|---|
| `--backend B` | `stable`, `peripp`, `ieee`, `cdc` | `stable` |
| `--ebeam GEV` | beam energy, must exceed 2 m_μ | 15 |
| `--sqrts GEV` | same as `--ebeam GEV/2` | none |
| `--seed N` | seed `ranf`, N in 1 to 2147483562 | fixed stream |
| `--calls N` | VEGAS calls per iteration | 400000 |
| `--iters N` | VEGAS iterations | 10 |
| `--acc X` | VEGAS accuracy goal sd/σ | 1e-4 |
| `--tmin T` | keep `\|t1\|, \|t2\| >= T` (GeV²) | off |
| `--theta-tag TH` | electron tagged at angle `>= TH` rad | off |
| `--tag MODE` | `single` `both` `any` `eminus` `eplus` | `single` |
| `--muon-acc A` | `none` or `paper` (both muons seen) | `none` |
| `--ll` | also print the leading-log σ_LL | off |
| `--hist FILE` | write histograms (`-` = stdout) | off |
| `--events N` | also write N unweighted events | off |
| `--events-file FILE` | where the events go | `eemm_events.txt` |
| `--help` | show the usage text | none |

For `ieee` and `cdc` the defaults are `--calls 400` and `--iters 2`.

Notes:

- The positional form (`BACKEND [EBEAM]`) still works and overrides
  `--backend` and `--ebeam`.
- `--seed N` (1 to 2147483562; 0 is rejected) seeds the `kinc2` `ranf`
  once before `vegas`, so the stream is reproducible. Without `--seed`
  the fixed default stream is used and the `make check` numbers are
  unchanged.
- `--tag` only acts together with `--theta-tag` (see
  [Known issues](#known-issues-and-open-points)). `--ll` is for uncut
  runs only, `--events-file` needs `--events N`; see "Energy scan",
  "Histograms" and "Unweighted events" for these.
- An invalid option or value, too many positional arguments, a beam
  energy not above 2 m_μ, `--ll` with cuts, or `--events-file` without
  `--events` exits with status 2.
- The 119.555 nb gate applies only to the reference configuration, and
  the archive gate (see "Energy scan") only to `Ebeam = 150` with
  `--calls 33000 --iters 8`; any other run prints `# no reference gate`.

## Physics and normalisation

Beam energy is 15 GeV by default (the same PETRA-scale value as
`kinc2-driver/check_eemm_gamgam`); an optional second argument sets
another `Ebeam`; `--ebeam GEV` or `--sqrts GEV` (= 2 `Ebeam`) do the
same. Masses are the physical electron and muon. `m4` runs
from 0 to `2 Ebeam`. By default there is **no** minimum-\|t\| cut and no
scattering-angle veto, so the soft multiperipheral peak stays inside
the integral (the total cross section). Optional acceptance cuts are
described below.

The integrand is `(ħc)² * dj * |M|²` in nb, `(ħc)² = 0.389379e6 nb GeV²`.
`dj` already holds the flux `1/(2s)`, the couplings `e⁸` and the
`(2π)⁻⁸` of four-body phase space, all through `gamgam`'s `mconstant`
(the derivation is at the top of `eemm_vegas.c`). An earlier version
also divided by `2s`, copying `eee.c`; that counted the flux twice.

The matrix-element backends (`--backend`):

| Backend | \|M\|² |
|---|---|
| `stable` (default) | `¼ Σ M_ij / (t1 t2 B)²`, `B = civita.bb` |
| `peripp` | `kinc2/peripp.c`, the archive's own matrix element |
| `ieee` | same `¼/(t1 t2)²` prefactor on L⊗L(naive) in IEEE double |
| `cdc` | same prefactor on L⊗L(naive) in `cdc_fp` |

At `Ebeam = 15` the stable and peripp backends are gated against the
paper value 119.555 ± 0.019 nb (twophoton.pdf, PDF p.10) within
max(3 sd, 1%). Both give the same σ, about 119.67 nb: about 0.1%
high, several quoted sd. The archive run at
`Ebeam = 150` (ee.tex:63, 299822.63 ± 284 pb) is gated too, see
"Energy scan" below: it agrees to 9.0e-5, the size of our newer ħc and
muon mass.

**Why 0.1% above the paper (issue #78).** The offset is not in our
integration:

- One run of 10⁷ calls × 10 iterations gives 119.676 ± 0.004 nb.
- Ten seeds each at 100k, 400k and 500k calls × 10, at 50k × 100 and
  25k × 200 all average 119.66 to 119.68 nb.
- The spread over seeds matches the quoted sd from 400k calls up.
  There is no drift with the budget.

The paper's own statistics look like ours: about 5 million points and
± 0.019 nb, where our 500k × 10 gives ± 0.020 nb. The paper also says
earlier programs gave between 119 and 120 nb.

Constants of the paper's era do not close the gap. σ goes as α⁴ and
(ħc)², with d ln σ / d ln m_μ = −2.28 and d ln σ / d ln m_e = −0.22.
The 1980s values of α, ħc, m_e and m_μ each move σ by 3e-5 or less.

A muon mass rounded to 0.1057 GeV would close it: we then get
119.566 nb, 0.5 sd from 119.555. The paper does not state its masses,
so this is the most likely explanation, not a proven one. The paper
is NIKHEF-H/82-15 (1982), not the archive's `twopho.c`.

## Checks

Each target builds `eemm_vegas` first. Run one with
`make -C 06-mc-multiperipheral/eemm TARGET`.

| Target | What it gates | Time | CTest | CI |
|---|---|---|---|---|
| `check` | σ at 15 GeV vs 119.555 nb (2 `PASS`) | 3.4 s each | yes | yes |
| `check-cuts` | paper Tables 1, 2; 3 self-checks (7) | 12 s | no | yes |
| `check-scan` | archive run and energy scan (5) | 20 s | no | yes |
| `check-hist` | histogram sums, errors, symmetry (10) | 10 s | no | yes |
| `check-events` | event momenta, cuts, σ, stream (24) | 20 s | no | yes |

"CI" is the weekly workflow. The number in brackets is the number of
`PASS` lines.

`make check` prints `PASS: eemm_vegas` and `PASS: eemm_vegas_peripp`
(about 3.4 s each). The stable run also checks, on one accepted point
with both `|t|` in `(0.05, 5)`, that the IEEE-naive and CDC-naive
values are finite. The optional `ieee` and `cdc` runs use fewer calls
because the Hessian is much heavier than `Σ M_ij`, and have no gate.

CTest runs only the uncut `eemm_vegas` gates (`eemm_vegas` and
`eemm_vegas_peripp`). The Makefile targets
`check-cuts`, `check-scan`, `check-hist` and `check-events` are not in
CTest; the weekly CI (`.github/workflows/cmake-multiplatform.yml`, job
`makefile-checks`) runs `make check` and all four.

## Acceptance cuts

All cuts are off by default. Each is a veto applied right after
`gamgam()`: a rejected point returns 0 and costs no matrix element. A
veto draws no random numbers, so the `vegas` stream is unchanged and
`make check` stays bit-identical (119.67417 nb from both stable and
peripp).

- `--tmin T`: keep only `|t1| >= T` and `|t2| >= T` (GeV²), the two
  photon virtualities; removes the soft peak.
- `--theta-tag TH`: an electron is *tagged* when its angle to the beam
  is `>= TH` (radians; the paper uses 0.020).
- `--tag MODE`: which tags to demand (needs `--theta-tag`).
- `--muon-acc none|paper`: `paper` requires both muons to be seen.

`--tag` modes: `single` (default) exactly one of e⁻, e⁺ tagged; `both`
both tagged; `any` at least one tagged; `eminus` e⁻ tagged, e⁺ not
looked at; `eplus` the reverse. **`--tag` without `--theta-tag` is
silently a no-op.**

`--muon-acc paper` is the detector of twophoton.pdf p.10. A muon is
seen when `|cos θ| < 0.95` and either `pT >= 1 GeV` for
`|cos θ| < 0.75`, or `|pL| >= 1 GeV` for `0.75 <= |cos θ| < 0.95`.
Both muons must be seen.

The last two commands of "Quick start" are examples: the first is the
double-tag gate (`sigma = 0.0058241 nb`, i.e. 5.824 pb, `PASS`); the
second prints `sigma = 0.0085962 nb` and `# no reference gate`.

`make check-cuts` (about 12 s, see "Checks") prints seven `PASS`
lines. Four gate
`eemm_vegas` against twophoton.pdf p.24, each within
max(3 combined sd, 1%) of the paper value:

| configuration | ours | paper |
|---|---|---|
| Table 1, `Ebeam` 50, muon acceptance | 589.66 pb | 588.5 ± 1.6 pb |
| Table 1, `Ebeam` 70, muon acceptance | 646.73 pb | 644.1 ± 1.9 pb |
| Table 2, `Ebeam` 50, single tag | 87.52 pb | 87.7 ± 0.4 pb |
| Table 2, `Ebeam` 50, double tag | 5.824 pb | 5.8 ± 0.1 pb |

Three more are self-consistency gates: `--tmin 1e-30` reproduces the
uncut σ exactly; σ falls as `--tmin` grows; e⁻ and e⁺ tags agree
within 3 sd. Both tag rows use `--muon-acc paper --theta-tag 0.020`.

**Single tag means exactly one tagged electron.** The Table 2 caption
says "at least one", but at `Ebeam` 50 we get `any` = 93.4 pb and
`both` = 5.83 pb. Then `any - both` = 87.6 pb matches the table's
87.7 pb, while `any` is 13 sd off. The paper's rows are disjoint.

## Energy scan

`make -C 06-mc-multiperipheral/eemm check-scan` (about 20 s) runs the
archive configuration with both backends, then `eemm_vegas --sqrts R
--ll` for R = 10, 30, 100, 300, 1000, 3000, 10000 GeV, half a decade
apart, and prints 5 `PASS` lines.

**Archive gate.** The course's own driver (`kinc2.tar.gz`, output in
ee.tex:63) used `Ebeam = 150`, `peripp`, `acc` 1e-4, 33000 calls × 8
iterations and the default `ranf` stream: σ = 299822.63 ± 284 pb. We
run the same budget (`--calls 33000 --iters 8`) with the same stream,
so `vegas` draws the same numbers: sd (0.284 nb) and χ² (0.832) agree
with the printed digits. σ must then agree far better than its sd.
Two constants differ, both known: (ħc)² is 0.389379e6 nb GeV² here and
19732² = 0.389352e6 in the archive (+7.0e-5); the muon mass is 0.105658
here and 0.105659 there (+2.0e-5). The expected shift is +9.0e-5 and
we measure +9.02e-5. The tolerance is 2e-4, twice the expected shift
and 5 times tighter than the run's own sd (0.095%). Both `stable` and
`peripp` pass (`PASS: eemm_vegas_archive_peripp`, `..._stable`).

**Scan table** (default budget and stream, so it is reproducible).
`p` is `d ln σ / d ln s` between neighbouring rows; `p_LL` the same
for σ_LL.

```
# sqrt(s)/GeV  sigma +- sd [nb]  sigma_LL [nb]  sigma/LL      p   p_LL
#       10      64.3315 +- 0.0114     161.775   0.3977       -      -
#       30      119.674 +- 0.0223     243.293   0.4919  0.2825 0.1857
#      100      202.397 +- 0.0397     356.557   0.5676  0.2182 0.1587
#      300      299.964 +- 0.0613     483.992   0.6198  0.1791 0.1391
#     1000      433.537 +- 0.0919     652.578   0.6643  0.1530 0.1241
#     3000      582.018 +- 0.127      835.057   0.6970  0.1340 0.1122
#    10000      776.641 +- 0.173      1068.97   0.7265  0.1198 0.1026
```

**The three gates**, each step needing more than 3 combined sd:

- `scan-sigma-rises`: σ grows with `s` at every step. The total cross
  section does not saturate in this range.
- `scan-log-growth`: `0 < p < 0.4` at every step, and `p` falls from
  one step to the next. σ grows like a power of `s` that keeps
  shrinking, as a growth by logarithms does, not like a fixed power.
- `scan-ratio-to-LL`: `0 < σ/σ_LL < 1` and it rises at every step,
  i.e. σ creeps up toward its leading-log form from below.

**σ_LL** (`sigma_ll()`, in nb) is the equivalent-photon estimate. Each
beam electron radiates a photon with density `(α/π) dx/x dq²/q²`, and
γγ → μ⁺μ⁻ is integrated with Breit-Wheeler (`∫ dW²/W² σ_γγ = 14πα² /
(9 m_μ²)`). With `A = ln(m_μ²/m_e²)` and `l = ln(s/m_μ²)`:

```
σ_LL = 14 α⁴ / (9 π m_μ²) · (A² l + 2 A l² + 2/3 l³) · (ħc)²
```

Source: the same steps for nuclei are eqs. 12-18 of Hencken, Kuraev,
Serbo, arXiv:hep-ph/0606069 (their eq. 15 is the integral above). With
`A = 0` they give Landau and Lifshitz's `28 α⁴ l³ / (27 π m²)`. Here
`A ≠ 0` because beam (e) and pair (μ) masses differ. Only leading logs
are kept, so σ_LL is too big at finite `s` and σ/σ_LL rises like
`1 - O(1/l)`. Topic 5 does the same for π⁰ (`notes/
topic5-s-scaling-pi0.md`).

**The A-dependent terms are confirmed**
([issue #76](https://github.com/mkhellat/nikhef-form-lab/issues/76)).
Three checks agree:

- **Budnev et al.** The two-photon formula of Budnev, Ginzburg,
  Meledin, Serbo, Phys. Rep. 15 (1975) 181, as quoted in
  arXiv:2005.01197 eqs. 26-27, is

  ```
  σ = (α/π)² ∫ ds₁/s₁ σ_γγ(s₁)
        × [(ln(s m_μ²/(s₁ m_e²)) − 1)² f(s/s₁) − ln³(s/s₁)/3]
  ```

  with `f(x) → ln x`. At leading log (`s₁ ~ m_μ²`) the bracket is
  `(A + l)² l − l³/3`, which gives σ_LL above.
- **Exact eγ result.** One photon alone gives `(α/π)·14πα²/(9 m_μ²)·(A + 2l)
  = 28 α³ ln(s/(m_e m_μ)) / (9 m_μ²)`. This is the leading term of the
  exact e γ → e μ⁺μ⁻ cross section (Lee, Lyubyakina, Stotsky,
  arXiv:2010.15430, eq. 2.14).
- **Our own MC.** We ran 23 points with `m_e` varied (A = 6 to 20) and
  √s from 10 GeV to 100 TeV. A cubic fit in (A, l) gives these
  coefficients, in units of α⁴/(π m_μ²):

  | term | fit       | σ_LL above   | often-quoted form |
  |------|-----------|--------------|-------------------|
  | l³   | 1.024(6)  | 28/27 = 1.037 | 28/27 = 1.037    |
  | A l² | 3.160(10) | 28/9 = 3.111  | 56/27 = 2.074    |
  | A² l | 1.538(7)  | 14/9 = 1.556  | 28/27 = 1.037    |

  The `--hist` log10(−t) peak also ends near `m_μ²`, at the same place
  for √s = 100 GeV and 10 TeV. So each photon's virtuality is cut off
  at `m_μ²`, not at `s`.

The often-quoted `28 α⁴ ln²(s/m_e²) ln(s/m_μ²) / (27 π m_μ²)` is right
only for `m_e = m_μ`. It misses `(14/27 A² l + 28/27 A l²) α⁴/(π m_μ²)`,
which are leading-log terms. σ/σ_LL still approaches 1 only slowly,
like `1 − O(1/l)`, because the next-to-leading terms are large
(about −6 l² − 22 A l in the fit).

## Histograms

`./eemm_vegas --hist FILE` (or `--hist -` for stdout) also fills
histograms through the `vegas` per-point hooks (`vegas/vegas.h`).
Without `--hist` no hook is installed and every number above is
unchanged. A run with histograms takes about 4 s instead of 2.5 s.

The set follows the course archive (`kinc2/boundaries.c`). Particle
numbers are kinc2's: 1, 2 the beam e⁻ (+z) and e⁺ (−z); 3 the outgoing
e⁻; 5 the outgoing e⁺; 4 the μ⁻μ⁺ pair (mass W); 6 the μ⁻; 7 the μ⁺.
t1 = (p1 − p3)², t2 = (p2 − p5)².

| name | quantity | bins |
|---|---|---|
| x0 … x6 | the VEGAS variables (archive instance 1) | 40 on [0, 1] |
| lt1, lt2 | log10(−t1), log10(−t2), GeV² | 30 on [−20, 10] |
| lpt3, lpt4, lpt5 | log10 pT of particles 3, 4, 5 (inst. 2) | 30 on [−10, 5] |
| lpt6, lpt7 | log10 pT of the muons, GeV | 30 on [−10, 5] |
| lmmm | log10 W, GeV | 25 on [−0.7, 1.8] |
| cmu | \|cos θ\| of the μ⁻ | 20 on [0, 1] |

Each block in the file has the columns `xlo xhi sigma_bin err
dsigma/dx err` (nb). Blocks are separated by two blank lines, so
gnuplot's `index N` selects one. Under- and overflow are reported in
the block header.

**Normalisation.** Each point adds f·wgt/calls to the bin of its
observable, so one iteration's bins sum to that iteration's estimate.
Iterations are combined with the same weight VEGAS uses for σ,
w = ti²/σᵢ², so every histogram sums to the printed σ (to about
1e-14). Taking iterations with equal weight would be wrong: early
iterations come from a poorly adapted grid.

**Errors.** Per bin, the variance is computed per VEGAS hypercube with
VEGAS's own formula restricted to that bin, and combined over
iterations with w². For the whole integrand this reproduces VEGAS's sd
exactly. It treats w as fixed, so it is somewhat optimistic in bins
dominated by a few large weights and in short runs with hard cuts
(symmetry tests there gave χ²/ndf up to about 2).

**What the shapes show.** log10(−t1) has the multiperipheral plateau:
about 14.8 nb per decade from 10⁻⁷ to 10⁻³ GeV², falling off below
(the kinematic minimum ~ m_e² x²) and dropping once −t passes about
m_μ² ≈ 10⁻² GeV². That cut-off near m_μ² is the photon-virtuality
range assumed in σ_LL (see "Energy scan"). About 71 of the 120 nb have
the μ⁻ at |cos θ| > 0.95, outside the paper's detector.

`make -C 06-mc-multiperipheral/eemm check-hist` (about 10 s) gates:

- `hist-sum`: every histogram, with under- and overflow, sums to σ
  (worst 3e-15), every point is counted, none is left unbinned;
- `hist-strata`: the per-hypercube variance of the whole integrand
  reproduces VEGAS's σᵢ² (to 1e-14), which checks the error method;
- `hist-stream`: σ is the same with and without `--hist`;
- `hist-sym-*`: t1 against t2, pT(e⁻) against pT(e⁺) and pT(μ⁻)
  against pT(μ⁺) agree bin by bin (χ²/ndf below 2; observed 0.87,
  0.69, 0.99), as the beams are symmetric;
- `hist-sym-power`: with only the e⁻ tagged the t1/t2 test must fail
  (χ²/ndf about 1000), showing the symmetry gate can fail at all;
- the same sum and strata gates on a short run with the paper's
  muon acceptance and double tag, so vetoed points are exercised.

The x0 … x6 histograms are printed but not gated: gamgam's mappings
flatten x3, x5 and x6 (max/min about 1.2 to 1.4) but not x0, x1, x4.

## Unweighted events

`./eemm_vegas --events N [--events-file FILE]` writes N unweighted
events (default file `eemm_events.txt`) after the normal VEGAS run.
Without `--events` nothing changes.

**How.** VEGAS first adapts its grid as usual. Then points are drawn
from the final grid with `vegas_grid_point()` (`vegas/README.md`) and
an independent generator (splitmix64, seeded by a constant plus
`--seed`), so the VEGAS stream and every gate above are untouched.
A pilot of 200 000 points sets w_max, the largest f·wgt seen; pilot
points are never used as events. Each later point is accepted with
probability w/w_max (hit-or-miss). A point with w > w_max is kept with
weight w/w_max > 1, so the sample stays exactly unbiased; how many
there are and their share of σ are printed. Points where the stable
matrix element is negative are dropped and their share reported.

**Is it fast enough?** Yes, because the mappings already flatten the
weights. Measured on the final iteration (efficiency = ⟨w⟩/w_max):

| configuration | efficiency | time per event |
|---|---|---|
| default, Ebeam 15, no cuts | about 5e-2 | about 0.03 ms |
| Ebeam 50, paper muon acceptance | about 6e-3 | about 0.1 ms |
| + double tag at 20 mrad | about 6e-3 to 5e-4 | about 0.2 to 1.4 ms |

**File format.** A `#` header gives σ (from VEGAS and from the trials),
N, the sum of weights, w_max, trials, efficiency, overflow and the
negative-weight share. Then one block per event:

```
event n weight w t1 T1 t2 T2
3 e-  E px py pz
5 e+  E px py pz
6 mu- E px py pz
7 mu+ E px py pz
```

in GeV, with kinc2's particle numbers. t1 and t2 are printed from the
generator, because recomputing them from the momenta loses all digits
when |t| is near 1e-15 GeV².

`make -C 06-mc-multiperipheral/eemm check-events` (about 20 s) checks
10 000 default events and 2000 with the paper's double tag:

- momentum conservation (worst 5e-13 of √s) and on-shell masses
  (3e-14), and that every event passes the active cuts;
- the events' log10(−t1), log10(−t2) and muon |cos θ| agree with the
  weighted `--hist` histograms of the same run (χ²/ndf 0.75, 0.65,
  0.66; bound 2);
- negative controls: a 20% tilt of the cos θ comparison, and uncut
  events tested against the paper's cuts, must both fail;
- σ from the trials agrees with VEGAS (pull +0.5); σ is unchanged by
  `--events`; and the same seed gives an identical file.

## Known issues and open points

Read these before trusting a stable-backend σ with cuts.

- **+0.10% against 119.555 nb.** Both stable and peripp give about
  119.67 nb, about 0.1% high and several quoted sd. Our integral is
  stable at 119.676 ± 0.004 nb, so the offset is on the paper's side.
  The likely cause is a muon mass rounded to 0.1057 GeV, which gives
  119.566 nb; this is not proven. See
  [Physics and normalisation](#physics-and-normalisation).
- **`--tag` without `--theta-tag` is silently a no-op.** See
  [Acceptance cuts](#acceptance-cuts).
- **Optimistic histogram errors** in bins dominated by a few large
  weights and in short runs with hard cuts. See
  [Histograms](#histograms) ("Errors").
- **No cap on event trials.** `--events N` draws points until N events
  are kept, so a very small efficiency makes a long run. See
  [Unweighted events](#unweighted-events).
- **Negative |M|² from the stable backend: fixed**
  ([issue #66](https://github.com/mkhellat/nikhef-form-lab/issues/66)).
  It was a sign error in the `(Q·q1)²` εε term of M12 and M21
  (`numeric/eval_mij.h`), invisible at small |t|. Stable now has no
  negative points, and its σ agrees with peripp's to 2e-7 or better
  in every gate above (identical in `make check`).
