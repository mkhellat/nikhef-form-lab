# Topic 5: what "would grow with powers of $s$" actually refers to in formula (3.2)

### The source passage

> "The most important part is that the first term combines with
> $1/(t_1t_2)^2$ which by itself would cause problems with physics because
> it would give a crosssection that grows with powers of $s$. Only a
> behaviour like $1/(t_1t_2)$ could give a decent crosssection. This means
> that when $t_1$ and $t_2$ become small, the numerator must become very
> small as well. But the numerator, if we would contract the Levi-Civita
> tensors and write them in terms of dotproducts, has terms that are very
> big ($O(s^2M_\pi^4)$). This indicates that there must be very bad
> cancellations between the various terms."
> — uam19 `part5.pdf`, discussing Vermaseren 1983 formula (3.2)

### The question

Two things needed pinning down precisely, because an imprecise reading of
this passage leads to a wrong physical picture:

1. **Why is "a cross-section that grows with powers of $s$" a catastrophe
   as a matter of principle** — not just an inconvenient number?
2. **Where, mechanically, does the cancellation happen** that turns a
   naively $s^2$-sized numerator into the "decent," $s$-independent
   $1/(t_1t_2)$ behavior the passage says is required? An earlier draft of
   this discussion assumed the four terms of formula (3.2)
   (`pi0.c`'s `part1..part4`) cancel against each other. **That assumption
   was checked here and found wrong** — see below.

   **(Corrected 2026-11: "$s$-independent" above is too strong. The
   integrated cross-section is *not* $s$-independent: without cuts it grows
   like $\ln^3 s$. What the $1/(t_1t_2)$ behaviour buys is growth that is
   *only logarithmic*, never a power of $s$. See
   [The integrated law, resolved](#the-integrated-law-resolved-2026-11)
   below.)**

### Part 1: why $s$-growth is a catastrophe in principle

This is a statement about unitarity, not aesthetics. The full QED S-matrix
is unitary ($S^\dagger S = 1$); this bounds every partial-wave amplitude
for any fixed physical process, and hence bounds how the corresponding
cross-section can grow with $s$ (the Froissart-type bound this reflects is
the standard statement that a fixed-order, fixed-external-state
cross-section cannot rise without limit as $\sqrt s\to\infty$). A term
that grows like a positive power of $s$ at fixed, small $t_1,t_2$ — i.e.
fixed, small photon virtuality — is describing the near-real-photon corner
of phase space, where $e^-e^+\to e^-e^+\pi^0$ is dominated by
$\gamma\gamma$-fusion off nearly-on-shell photons radiated from the beams.
In that regime the process factorizes (equivalent-photon approximation)
into a photon flux (calculable, energy-dependent, but from ordinary QED
radiation — well understood and not the issue here) times the *real*
sub-process cross-section $\sigma(\gamma\gamma\to\pi^0)$, which is a fixed
resonance-formation cross-section that does **not** grow with the parent
beam energy. If an individual piece of the calculated amplitude survived,
uncancelled, growing as a power of $s$ in exactly this kinematic corner,
it would contradict that decomposition and imply an unbounded rate for a
process whose real physical sub-reaction has no such energy dependence —
a matter-of-principle violation, not a numerical nuisance. This is why the
passage calls it "problems with physics," not "problems with computing."

**(Corrected 2026-11: the argument above is right about *powers* of $s$,
but this repo read it as "the integrated cross-section must not grow at
all" (see the "rather than flattening to a constant" expectation further
down). That is too strong. Two things were glossed over:**

- **The photon flux grows.** The paragraph itself says the flux is
  "energy-dependent". Each beam radiates an equivalent-photon spectrum
  whose size grows like $\ln s$ (the photon can be emitted over a wider and
  wider range of virtualities and energy fractions). So
  $\sigma(e^+e^-\to e^+e^-\pi^0)$ = flux $\otimes$ flux $\otimes$ (fixed
  $\sigma(\gamma\gamma\to\pi^0)$) grows like a polynomial in $\ln s$, and
  with no cuts at all it grows like $\ln^3 s$. That is derived and checked
  against the real code below. A non-growing $\sigma(\gamma\gamma\to\pi^0)$
  does *not* mean a non-growing $e^+e^-$ cross-section.
- **"Cannot rise without limit" is not true for this fixed-order rate.**
  The uncut tree-level rate computed here *does* rise without limit, but
  only logarithmically. The Froissart-type remark should be read loosely:
  what unitarity-style reasoning rules out is growth like a *power* of $s$
  that the factorised picture cannot explain. Log growth that comes from
  the fluxes is expected. It is what the lecture means by a "decent"
  cross-section (part5.pdf p.1: "Only a behaviour like $1/(t_1t_2)$ could
  give a decent crosssection").

**The original paragraph is left intact above so the reasoning trail stays
visible.)**

### Part 2: does the naive $s^2$ growth actually survive in $|\mathcal{M}|^2$?

**First check — derive the claimed $O(s^2M_\pi^4)$ numerator scaling
analytically**, using [`scripts/gram_s_scaling.py`](../scripts/gram_s_scaling.py).
At fixed small $t_1=-q_1^2,\,t_2=-q_2^2$ and $\sqrt s\to\infty$, the beam
momenta $p_1,p_2$ grow like $\sqrt s$ while the (near-real) photon momenta
$q_1,q_2$ stay $O(1)$ (their transverse component is fixed by $t_1,t_2$;
their longitudinal/energy components are suppressed by an extra power of
$1/\sqrt s$). Building the Gram (dot-product) determinant of
$(p_1,q_1,p_2,q_2)$ symbolically in this limit gives

$$\det\begin{pmatrix}p_1\!\cdot\!p_1 & p_1\!\cdot\!q_1 & p_1\!\cdot\!p_2 & p_1\!\cdot\!q_2\\ \cdots\end{pmatrix}
= -\tfrac14\,q_{T1}^2\,q_{T2}^2\,(\sqrt s)^4 = -\tfrac14\,t_1t_2\,s^2$$

i.e. $\varepsilon^{p_1q_1p_2q_2}\varepsilon_{p_1q_1p_2q_2}\sim s^2\,t_1t_2$
at fixed $t_1,t_2$ — confirmed by the script's `assert` on the leading
power of $\sqrt s$. Combined with `pi0.c`'s `part1 =
-64*levi.gram/(t_1t_2)^2`, this gives $\text{part1}\sim s^2/(t_1t_2)$: it
genuinely grows like $s^2$ at fixed $t_1,t_2$, exactly matching the
passage's $O(s^2M_\pi^4)$ claim for "the numerator... written in terms of
dotproducts."

**Second check — does this growth cancel in the full sum
`part1+part2+part3+part4`?** This is the part that needed direct numerical
verification against the real code, not assumption. Using
[`kinc2-driver/scan_pi0_scaling.c`](../kinc2-driver/scan_pi0_scaling.c) — an
instrumented driver built directly against the vendored `pickin.c`,
`orient.c`, `pi0.c` (see [`../kinc2/`](../kinc2/)), *not* a
reimplementation — $t_1,t_2$ are held fixed at $-0.001\,\text{GeV}^2$
(bisecting on the random numbers `pickin.c`'s `mapt()` uses to select
them, since their allowed range depends on $s$) while $\sqrt s$ is scanned
from $0.5$ to $10^4\,\text{GeV}$:

```
     sqrt(s)              s             t1             t2          part1          part2          part3          part4            sum
         0.5           0.25         -0.001         -0.001         511821        13317.9        15677.8        405.051         541222
           1              1         -0.001         -0.001    1.17694e+07        63430.6        75791.9        405.051     1.1909e+07
           3              9         -0.001         -0.001    1.17591e+09         631146         761754        405.051    1.17731e+09
          10            100         -0.001         -0.001    1.55476e+11    7.24568e+06    8.77605e+06        405.051    1.55492e+11
          30            900         -0.001         -0.001    1.28373e+13    6.58089e+07    7.97892e+07        405.051    1.28374e+13
        3000          9e+06         -0.001         -0.001    1.29588e+21    6.61046e+11    8.01879e+11        405.051    1.29588e+21
       1e+04          1e+08         -0.001         -0.001    1.59995e+23    7.34519e+12    8.91008e+12        405.051    1.59995e+23
```

`part1` dominates at every scanned energy and the **sum tracks `part1`
almost exactly** — from $\sqrt s=0.5$ to $\sqrt s=10^4$, $s$ grows by a
factor $4\times10^8$, and the sum grows by a factor
$\sim3\times10^{17}\approx(4\times10^8)^2$: genuine $s^2$ growth, with
essentially **no cancellation** between `part1..part4`. `part4` (the
$\lambda$ term, $s$-independent at fixed $t_1,t_2,M_\pi$) stays pinned at
$405.05$ throughout, confirming it plays no role in taming the growth
either.

**This directly matches the paper's own statement, previously
mis-paraphrased in this repo's notes**: Vermaseren 1983, p.353, states
explicitly *"in its Levi-Civita form all 4 terms are positive so no
cancellations occur"* — i.e. the paper itself says there is **no
cancellation between `part1..part4`**. The numerical run above confirms
this is exactly what the real code does: no cancellation, and the sum
genuinely grows like $s^2$ at fixed small $t_1,t_2$.

### So where does the "decent," non-growing behavior come from?

**It doesn't come from evaluating `pi0.c` as written and summing its four
terms — that sum is $O(s^2/(t_1t_2))$, not $O(1/(t_1t_2))$, confirmed
above.** The passage's "only $1/(t_1t_2)$ is decent" / "the numerator must
become very small" statement is not a description of `pi0.c`'s output. It
is a **statement about integrated cross-sections**, not the pointwise
squared matrix element: the actual differential cross-section carries
additional phase-space-measure suppression (from the Jacobian
$dj=1/\sqrt{-\Delta_4}$ that `pickin.c` computes and multiplies in — see
[Topic 1](topic1-peaks-and-O2n.md)'s discussion of $\Delta_4$) and, at
fixed physical beam energy, $t_1,t_2$ cannot be taken to zero at fixed $s$
independently of the rest of phase space — the accessible range
$[t_{1\min}(s),t_{1\max}(s)]$ itself depends on $s$, coupling the "$t_1,t_2$
small" and "$s$ large" limits through the phase-space boundary rather than
letting them vary independently the way the scan above (deliberately, to
isolate the matrix-element behavior) did. Disentangling exactly how the
Jacobian and the phase-space boundary combine with `pi0.c`'s $s^2$-growing
numerator to produce a finite, unitarity-respecting total cross section is
**not yet done here** — flagged as an open thread below rather than
asserted.

**(Resolved 2026-11: the Jacobian does the job, and the boundary does not.
`pickin.c`'s Jacobian carries $1/s$ and $1/s_2$ factors. Together with the
$1/(2s)$ flux they cancel the $s^2$ of `part1` exactly, which leaves a
density that is flat in $(\ln|t_1|,\ln|t_2|,\ln s_2)$. The integral is
then a phase-space *volume* in log variables, and it grows like $\ln^3 s$,
not like a power. See
[The integrated law, resolved](#the-integrated-law-resolved-2026-11).)**

### Correction to Topic 4

[Topic 4](topic4-pseudoscalar-coupling.md) states *"every term in the
squared matrix element... is a genuine piece of the Gram-determinant
family, with nothing to cancel"* and *"consistent with the paper's claim
that all four terms carry the same sign and there is nothing to cancel."*
That statement about `part1..part4` not cancelling **is correct** and is
now backed by the numerical scan above (previously it was inferred from
the paper's prose alone). What was **not** in Topic 4, and needed this
topic to add: the fact that "no cancellation among `part1..part4`" is
entirely consistent with, and indeed requires, that the *raw* sum grows
like $s^2$ — the "decent $1/(t_1t_2)$" behavior the lecture note promises
is a property of the full cross-section (matrix element times phase-space
Jacobian times whatever additional $s,t_1,t_2$ structure survives
integration), not of `pi0.c`'s bare output taken alone.

**(Note 2026-11: the "whatever additional structure" is now pinned down.
The Jacobian $\times$ flux removes the $s^2$, leaving $(dt_1/t_1)(dt_2/t_2)
(ds_2/s_2)$. "Decent" means *logarithmic* growth, not a constant. See
[The integrated law, resolved](#the-integrated-law-resolved-2026-11).)**

### The Jacobian/boundary mechanism, partially resolved

The obvious first guess — that the accessible $t_1,t_2$ range shrinks as
$s\to\infty$, squeezing out the growing region — is **wrong** in this
process. Checked directly (massless $e^-/e^+$ beams, $m_1=m_2=m_3=0$):
`pickin.c`'s own $t_{1\max}$ formula (`pickin.c:90`) simplifies exactly to
$t_{1\max}=\sigma_1-s\to -s$, and $t_{1\min}=0$ identically in this mass
limit (both confirmed against the running code, not just algebra). So the
kinematically allowed range is $t_1\in[-s,0]$ — it **grows** with $s$, it
does not shrink; the near-real-photon corner ($t_1\to0^-$) remains
accessible at every $s$, at all energies, exactly where `part1`'s $s^2$
growth lives.

So the resolution has to come from the *integral*, not the boundary
alone: the true cross section is $\sigma\propto\int dj\,|\mathcal M|^2$
over the full $s$-dependent phase space (`kinc2/eee.c`'s driver,
`eepi.c`, computes exactly `overallconstant * dj * pi0(0)` per phase-space
point — read directly from the un-vendored reference archive, not
guessed), where `eee.c` shows `overallconstant` carries an explicit
$1/(2s)$ flux factor (the standard 2-body-flux normalization) on top of
$s$-independent couplings.
[`kinc2-driver/mc_xsec_s_scan.c`](../kinc2-driver/mc_xsec_s_scan.c) Monte
Carlo-integrates $dj\times\text{pi0}(0)$ over the full unit hypercube (no
importance sampling — a crude, unbiased estimate, not a precision VEGAS
run) at several $\sqrt s$, then applies that same $1/(2s)$ factor:

```
   sqrt(s)          raw_avg     raw_avg/(2s)
         1     1.093544e+04     5.467718e+03
         3     2.671909e+05     1.484394e+04
        10     6.345207e+06     3.172604e+04
        30     9.747381e+07     5.415212e+04
       100     1.752242e+09     8.761212e+04
```

**(Corrected 2026-11: "no importance sampling, a crude estimate" was
wrong. Uniform points on the unit cube are *not* uniform in $t_1,t_2,s_2$.
`pickin()` turns each random number into a kinematic variable with a
logarithmic map:**

- **$t_1$ and $t_2$ use `mapt(tmin,tmax,&dt,x,1)` (`kinc2/pickin.c:93`,
  `:142`). Type 1 is commented "Assumes dt/t" (`kinc2/mapt.c:13-20`): it
  sets $t=t_{\min}(t_{\max}/t_{\min})^x$ with weight
  $dt=-t\ln(t_{\max}/t_{\min})$. So $x$ is uniform in $\ln|t|$.**
- **$s_2$ uses `mapw(sig1,smax,&ds2,x,1)` (`kinc2/pickin.c:79`, the
  `option == 0` branch that `orient()` takes, `kinc2/orient.c:31`). Type 1
  is "Assumes dw2/w2" (`kinc2/mapw.c:13-20`), so $x$ is uniform in $\ln s_2$.**

**That is importance sampling, and for this integrand it is close to ideal.
The real density is flat in exactly these log variables (derived below),
so $f(r)$ is nearly constant on the cube. That is why plain random points
already work well. The merged VEGAS driver
[`kinc2-driver/xsec_pi0_vegas.c`](../kinc2-driver/xsec_pi0_vegas.c)
(header, lines 6-13) reproduces the numbers above to within 0.01-0.1%.
Re-run 2026-11, `raw_avg/(2s)` above vs VEGAS (200k calls x 10 iterations):
$\sqrt s=1$: 5467.7 vs 5464.8; 10: 31726.0 vs 31695.8; 100: 87612.1 vs
87654.1. Its `--check` gate G2 pins this agreement at 0.3%. The table is
kept as the original record.)**

The raw integral (before the flux factor) grows with a *decreasing*
effective power of $s$ as $s$ increases (fit between consecutive points:
$s^{1.45}\to s^{1.31}\to s^{1.24}\to s^{1.20}$), consistent with
integrated growth closer to $s\log s$ than to `part1`'s bare $s^2$ — the
phase-space integration measure and the boundary do suppress the growth
substantially, as the lecture claims. But after dividing by the $1/(2s)$
flux factor, the result **still grows** — roughly $\times16$ from
$\sqrt s=1$ to $\sqrt s=100$ — rather than flattening to a constant. This
is a genuine, only partially resolved result, not a derivation error to
paper over: the *unrestricted*, full-$4\pi$ acceptance integral computed
here plausibly diverges logarithmically as $\sqrt s\to\infty$ (a known
feature of equivalent-photon-type cross sections when integrated over
photon virtuality all the way down to the exactly-real-photon point,
regularized physically by the electron mass rather than by any dynamics
in $\pi^0\gamma\gamma$ coupling) — but that asymptotic log-law has not
been derived analytically here, only observed numerically over a modest
range of $s$ with a statistically noisy MC estimate. A real experiment's
cross section is finite because detector acceptance always imposes a
nonzero minimum scattering angle (equivalently, a nonzero minimum
$|t_1|,|t_2|$), which directly excludes the region `part1`'s $s^2$ growth
comes from; that acceptance-cut version of the cross section was not
computed here.

**(Resolved 2026-11, one sentence at a time. The paragraph above is kept
as written.)**

- **"plausibly diverges logarithmically ... has not been derived
  analytically": now derived.** After the flux factor, the uncut integral
  grows like $\ln^3 s$. Before it, the raw integral grows like
  $s\ln^3 s$, not the "$s\log s$" guessed above. The closed-form
  leading-log law is given in the next section. The
  "decreasing effective power" $s^{1.45}\to s^{1.20}$ and the "roughly
  $\times16$" are both explained by that law plus $O(1/\Lambda)$
  corrections.
- **"statistically noisy MC estimate": wrong** (see the correction above).
  The numbers are good to about 0.1%. The scan now runs up to
  $\sqrt s=10^6\,$GeV with VEGAS.
- **"a nonzero minimum scattering angle ... excludes the region": half
  right.** A minimum *angle* does give a flat cross-section, about 1300 in
  driver units from 30 GeV to 100 TeV. A fixed minimum $|t|$ does *not*:
  the cross-section still grows. The reason is that with a pointlike
  $\pi^0$ vertex, the growth does not come only from the $t\to0$ corner. It
  also comes from the tail out to $|t|\sim s$. See
  [Acceptance cuts](#acceptance-cuts-what-makes-the-cross-section-decent).

### The integrated law, resolved (2026-11)

**Executable evidence:** `make -C 06-mc-multiperipheral/kinc2-driver
check-xsec-pi0`. It runs
[`kinc2-driver/xsec_pi0_vegas.c`](../kinc2-driver/xsec_pi0_vegas.c), a
VEGAS integration of the same integrand
$f(r)=dj(r)\,|\mathcal M|^2_{\pi^0}/(2s)$ built from the vendored
`orient()`/`pickin()`/`pi0()`. Its header (lines 55-77) states the LL laws
and its check gates (lines 79-88). Output is in "raw/2s" units. Only the
*shape* in $s$ is meaningful, because the absolute normalisation is still
open (see the last subsection). Re-run 2026-11: PASS in about 11 s.

#### Step 1: why the density is flat in log variables

Three ingredients, each read off the code:

1. **The matrix element.** Vermaseren treats the $\pi^0$ "like a point
   particle, i.e. without form-factors" (Vermaseren 1983, p.352). So
   nothing in $|\mathcal M|^2$ switches off at large $|t|$. Part 2 above
   showed $|\mathcal M|^2\approx\text{part1}=-64\,\text{gram}/(t_1t_2)^2$
   with $\text{gram}\simeq-\tfrac14 t_1t_2s^2$. So
   $|\mathcal M|^2\sim s^2/(t_1t_2)$: this is the lecture's
   "$1/(t_1t_2)$" behaviour, with the $s^2$ that Part 2 found.
2. **The Jacobian.** `pickin.c:187` returns
   `dj = ds2*dt1*dt2*pi*pi/(8*pickzz.sl1*sqrt(-ap))`. Here
   `sl1` $=\lambda^{1/2}(s,m_e^2,m_e^2)\approx s$ (`pickin.c:71,75`), and
   `ap` $=-\tfrac14\lambda(s_2,t_1,m_e^2)$ (`pickin.c:170`), so
   $\sqrt{-ap}\approx s_2/2$ once $s_2\gg|t_1|$. Here $s_2$ is the
   invariant mass² of the $\pi^0$+positron system. So
   $dj\propto dt_1\,dt_2\,ds_2/(s\,s_2)$.
3. **The flux** $1/(2s)$, from `eee.c`'s `overallconstant`
   (`kinc2/eee.c:27-28` in the un-vendored archive, see
   [`../kinc2/README.md`](../kinc2/README.md)).

Multiply them:

$$d\sigma\;\propto\;\frac{1}{2s}\cdot\frac{dt_1\,dt_2\,ds_2}{s\,s_2}\cdot
\frac{s^2}{t_1t_2}\;=\;\frac{dt_1}{t_1}\,\frac{dt_2}{t_2}\,\frac{ds_2}{s_2}.$$

**The $s^2$ is gone.** The density per unit $\ln|t_1|$, $\ln|t_2|$, $\ln
s_2$ is a constant that does not depend on $s$. (At fixed $t$'s, $\ln
s_2$ is essentially the $\pi^0$ rapidity.) So the cross-section is
(constant) $\times$ (volume $V$ of the allowed region in these log
variables). It grows only because the log ranges widen as $s$ grows.
Those are exactly the variables `pickin` already samples uniformly (see
the correction above).

**Why $1/(t_1t_2)^2$ would have meant powers of $s$** (this makes the
lecture sentence concrete; it is a derivation, not a run). The smallest
allowed $|t_i|$ is about $m_e^2x_i^2$, where $x_i$ is photon $i$'s energy
fraction (`pickin.c:91-92` gives $t_{1\min}$ exactly). Making the $\pi^0$
needs $x_1x_2s\approx M^2$, so typically $x_i\sim M/\sqrt s$ and
$|t_{i,\min}|\sim m_e^2M^2/s$. Compare the two integrals:

- $\int dt/t$ gives $\ln(1/|t_{\min}|)$, which grows like $\ln s$.
  Harmless.
- $\int dt/t^2$ gives $1/|t_{\min}|\sim s/(m_e^2M^2)$. That is a power of
  $s$ per photon, and $s^2$ for both photons.

The numerator (the Gram determinant) vanishing like $t_1t_2$ is what turns
the second case into the first.

#### Step 2: the volume, in closed form

Notation: $M=m_{\pi^0}$, $A=\ln(M^2/m_e^2)\approx11.15$,
$\Lambda=\ln(s/M^2)$. Use $u_i=-\ln x_i$. Then $u_1+u_2=\Lambda$ (the
$\pi^0$ mass condition), and photon $i$'s $\ln|t_i|$ runs from
$\ln(m_e^2x_i^2)$ up to the region's upper edge.

- **$|t_1|,|t_2|<M^2$.** Each photon's log range is $A+2u_i$. So
  $V=\int_0^\Lambda du\,(A+2u)(A+2\Lambda-2u)=A^2\Lambda+2A\Lambda^2+
  \tfrac23\Lambda^3$. This is checked symbolically by sympy in
  [`scripts/pi0_ww_law.py`](../scripts/pi0_ww_law.py) (section 1), which
  asserts all three closed forms.
- **Uncut.** Above $|t|=M^2$ the pointlike vertex keeps contributing, out
  to $|t|\sim s$. The volume of the extra polytope gives
  $V=A^2\Lambda+3A\Lambda^2+\tfrac53\Lambda^3$, which grows like
  $\ln^3s$. This closed form matches a direct numerical polytope
  integration to $10^{-5}$ for $\sqrt s=1$ to $10^4\,$GeV. Section 3 of
  `scripts/pi0_ww_law.py` repeats it on an independent midpoint grid
  and finds agreement to $5\times10^{-7}$ at $\sqrt s=1,10,100,10^4\,$GeV.

These are the formulas in the driver header (`xsec_pi0_vegas.c:64-65`).
The method is the equivalent-photon/Weizsäcker-Williams picture. The
header cites Budnev et al., Phys. Rep. 15 (1975) 181 for it. That paper is
not in `__src__/_ref_/` and was not checked here.

**Effective power.** The 08-2026 power fits used `raw_avg`, which is
measured *before* the $1/(2s)$ flux, so `raw_avg` $\propto s\cdot\sigma$.
Its local power is
$p=1+d\ln\sigma/d\ln s=1+d\ln V/d\Lambda$. With $V\sim\Lambda^3$ this
gives $p\to1+3/\Lambda$ (section 2 of the script asserts
$\Lambda(p-1)\to3$ for all three volumes). The power drifts down toward
1 forever and never settles on a constant. That is the recorded
"$s^{1.45}\to s^{1.2}$".

#### Step 3: MC vs LL

The rows are reproduced by section 5 of `scripts/pi0_ww_law.py`, which
embeds ten pinned uncut VEGAS values (cited to their driver runs). They
were regenerated in 2026-12 after the pi0.c part4 erratum (issue #82)
and the pickin.c:159 root fix (issue #125), which raised the high-s
values by up to 0.45% (issue #151). $p$ for the 1000 GeV and 1e6 rows
is taken from the script's full ten-point scan (previous point 300 GeV
and 1e5 GeV); elsewhere it is between consecutive rows. MC/LL uses
the LL constant $\pi^2$ (raw/2s per unit $V$). That is the EPA leading
log $8\alpha^2\Gamma/M^3$ in kinc2 units with the corrected
$g^2=64\pi\Gamma/M^3$ (issue #80, see below), so the level is no longer
provisional.

```
  sqrt(s)/GeV  Lambda   sigma_raw(MC)   MC/LL   p_MC    p_LL
        1       4.00    5.4734e+03     0.486     -       -
        3       6.20    1.4853e+04     0.613   1.454   1.349
       10       8.61    3.1708e+04     0.696   1.315   1.262
       30      10.81    5.4123e+04     0.745   1.243   1.212
      100      13.22    8.7652e+04     0.784   1.200   1.180
     1000      17.82    1.8275e+05     0.831   1.149   1.138
     1e6       31.64    7.9934e+05     0.898   1.090   1.086
```

How to read it:

- $p_{\rm MC}$ follows $p_{\rm LL}$ downward at every point.
- MC/LL rises steadily toward 1. That is the signature of $O(1/\Lambda)$
  corrections, which the leading-log counting drops. They are derived in
  Step 4: two faces of the region, not the virtual-photon vertex.
- The "$\times16$ from 1 to 100 GeV" is MC 16.01, while LL alone gives
  9.9. At low $\Lambda$ the subleading terms are large and increase the
  growth. Asymptotically the two agree better: $\sigma(10^6)/\sigma(10^3)$
  is 4.37 (MC) vs 4.05 (LL).

#### Step 4: next-to-leading logs (issue #116)

**Result.**
$$\sigma_{\rm raw}/\pi^2=V-\tfrac32A^2-8A\Lambda-6\Lambda^2
+d_AA+d_\Lambda\Lambda+d_0+O(M^2/s),$$
with the NLL terms derived, and the NNLL terms
$d_A=2.80(3)$, $d_\Lambda=-7.55(8)$, $d_0=30.0(15)$ measured only.
[`scripts/pi0_nll.py`](../scripts/pi0_nll.py) checks all of it (about
7 s, ends with PASS).

**Derivation: face counting.** In $l_i=\ln(Q_i^2/m_e^2)$ and
$u_i=\ln(1/x_i)$ the density is 1 per unit $V$ ($\pi^2$ raw) everywhere
except within $O(1)$ of two kinds of face, where the exact one-photon
flux differs:
- **$x_i\to1$ ($u_i=0$).** The splitting function gives the density
  $(1+(1-x)^2)/2$, and
  $\int_0^1\frac{dx}{x}\bigl[\frac{1+(1-x)^2}{2}-1\bigr]=-\tfrac34$.
  This is the same $-\tfrac34$ per photon as in the plateau's
  $-\tfrac32T^2$ (issue #115).
- **$Q_i^2\to Q^2_{\min}$ ($l_i=-2u_i$).** The improved-WW term
  $-2m_e^2x^2/Q^4$ makes the density $1-Q^2_{\min}/Q^2$, a deficit of
  $\int_0^\infty e^{-y}dy=1$. Under an angle cut this face is absent,
  because $Q^2\gg m_e^2$ there, which is why the plateau has no
  such term.

Integrated across the face, each deficit is a constant, so it multiplies
the face's area: a quadratic in the logs, i.e. an NLL term. The face
$u_1=0$, projected on $(l_1,l_2)$, has area $F_x=A^2+4A\Lambda+2\Lambda^2$.
The face $l_1=-2u_1$, projected on $(l_2,u_1)$, has area
$F_Q=A\Lambda+\tfrac32\Lambda^2$. With two photons,
$$N=2\cdot(-\tfrac34)F_x+2\cdot(-1)F_Q=-\tfrac32A^2-8A\Lambda-6\Lambda^2 .$$
The $A^2$ term is pure splitting function.

**What enters only at NNLL.** The virtual-photon $\gamma^*\gamma^*\to\pi^0$
dependence and the off-shell kinematics smooth edges of the region rather
than move a face. The exact boundary $x_1x_2s=M^2+|\vec k_{1T}+\vec k_{2T}|^2$
differs from the LL boundary $\max(M^2,Q_1^2,Q_2^2)$ only within $O(1)$
of the lines $l_i=A$ and $l_1=l_2$. The azimuthal average of
$\ln|\vec k_{1T}+\vec k_{2T}|^2$ is exactly $\ln\max(Q_1^2,Q_2^2)$. A
correction that is $O(1)$ only near a line costs one more log, so it is
linear in $A$ and $\Lambda$. The same holds for the $(1-x)$ in
$Q^2_{\min}=m_e^2x^2/(1-x)$ and for the $x\to1$ form of the non-log term,
which live on edges where two faces meet. That is why the EPA, which
has no virtual-photon dependence, still has NLL terms: they are flux
effects. Its ratio to kinc2 for $|t|<M^2$ (0.95 at 1 GeV, 0.994 at
1 TeV) falls faster than $1/\Lambda$.

**Checks.**
1. *The method on an exact integral.* The improved-WW EPA integral of
   `pi0_ww_law.py` section 4 ($|t|<M^2$) has its own polytope, with
   areas $F_x=A^2+2A\Lambda$ and $F_Q=A\Lambda+\Lambda^2$. Face counting
   predicts $-\tfrac32A^2-5A\Lambda-2\Lambda^2$. A free quadratic fit over
   4 values of $A$ and 5 of $\Lambda$ returns $-1.4993$, $-5.0010$, $-1.9986$.
2. *The MC with $m_e$ varied* (the technique of issue #76).
   `xsec_pi0_vegas --me` was run with $m_e$ from $10\times$ to
   $10^{-5}\times$ nominal, i.e. $A=6.55$ to $34.2$ (8 values), and
   $\sqrt s=1$ GeV to $10^6$ GeV in half-decade steps. Each point uses
   $10^6\times10$ calls with two seeds; the seed-to-seed differences
   have rms 0.82 of the quoted error. Only points with
   $\sqrt s/m_e\le2.1\times10^9$ are fitted, which is the range already
   validated at nominal $m_e$; the 10 points beyond it, up to $2\times10^{10}$,
   agree with the fit to within $1.8$ sd. A free fit of
   $\sigma_{\rm raw}/\pi^2-V$ to $A^2,A\Lambda,\Lambda^2,A,\Lambda,1$
   ($\Lambda\ge10.9$, 50 points, $\chi^2/{\rm ndf}=41/44$) gives

   | term | derived | fit, $\Lambda\ge8.6$ | $\Lambda\ge10.9$ | $\Lambda\ge13.2$ | $\Lambda\ge15.5$ |
   |---|---|---|---|---|---|
   | $A^2$ | $-1.5$ | $-1.4985(9)$ | $-1.5000(18)$ | $-1.5002(30)$ | $-1.4999(58)$ |
   | $A\Lambda$ | $-8$ | $-8.011(3)$ | $-8.003(5)$ | $-7.993(8)$ | $-8.001(12)$ |
   | $\Lambda^2$ | $-6$ | $-5.990(2)$ | $-5.992(4)$ | $-6.006(6)$ | $-6.010(9)$ |

   An added $A^3$ term fits to $-0.0001(3)$. With the LL terms freed as
   well, the fit returns $0.9998$, $3.0010$, $1.6644$ for $1$, $3$, $5/3$.
   With $N$ fixed, the NNLL fit has $\chi^2/{\rm ndf}=47.5/47$. The
   quoted $d$'s cover the spread over fit ranges and seeds.

**MC vs LL vs LL+NLL** (nominal $m_e$; the pinned values of Step 3):

| $\sqrt s$/GeV | $\Lambda$ | MC/LL | MC/(LL+NLL) | MC/(LL+NLL+NNLL) |
|---|---|---|---|---|
| 1 | 4.00 | 0.486 | 1.105 | 1.041 |
| 3 | 6.20 | 0.613 | 1.013 | 1.003 |
| 10 | 8.61 | 0.696 | 0.9990 | 1.0002 |
| 30 | 10.81 | 0.745 | 0.9962 | 0.9999 |
| 100 | 13.22 | 0.784 | 0.9956 | 0.9999 |
| 1000 | 17.82 | 0.831 | 0.9959 | 0.9999 |
| $10^4$ | 22.43 | 0.862 | 0.9966 | 0.9998 |
| $10^6$ | 31.64 | 0.898 | 0.9977 | 0.9999 |

From 10 GeV up, LL+NLL is within 0.44 % of the MC (LL alone: 30 %),
and with the NNLL terms within 0.02 %. At 1 and 3 GeV what is left is
$M^2/s$ power corrections, which no log series contains. At large
$\Lambda$,
$\mathrm{MC/LL}=1-\tfrac{18}{5\Lambda}+\bigl(\tfrac{42}{25}A+\tfrac35d_\Lambda\bigr)/\Lambda^2+\dots$.
This series converges slowly (0.886 from the first two terms at
$10^6$ GeV), so use the polynomials themselves.

**Not derived:** the NNLL $d_A,d_\Lambda,d_0$. Their sources are listed
above (the line and edge corrections), but they were not computed.

#### Acceptance cuts: what makes the cross-section "decent"

- **Fixed $|t_1|,|t_2|\ge t_0$: still grows.** The LL volume is
  $V=B^2\Lambda+B\Lambda^2+\Lambda^3/3$ with $B=\ln(M^2/t_0)$
  (`xsec_pi0_vegas.c:66`). Removing the $t\to0$ corner removes the $A$
  terms, but the pointlike tail up to $|t|\sim s$ still widens like
  $\Lambda$. VEGAS with $t_0=0.01\,$GeV² gives MC/LL $=0.36\to0.85$ for
  $\sqrt s=1\to10^5\,$GeV, again rising toward 1. The script checks the
  closed form of this volume (section 1) but not this MC data: the
  `build/t001.txt` scan is not in the repo.
- **Fixed electron angle $\theta\ge\theta_{\min}$: flat.** Dimensional
  argument: at fixed angle, the smallest allowed $|t|$ is about
  $s\theta^2/4\cdot(1-x)$, and the largest is about $s$. So the
  $\ln|t|$ window has an $s$-independent width $\ln(4/\theta^2)$. Once
  $M^2\ll s\theta^2/4$, i.e. $\sqrt s\gg2M/\theta$ (9 GeV for 30 mrad),
  no remaining log range depends on $s$ and $V$ goes to a constant. This
  is an argument; the constant is derived in the next bullet. The naive LL
  asymptote $\pi^2\ln^3(4/\theta^2)/3\approx1950$ does not match the MC's
  1305. **Measured** (gate G5 in `xsec_pi0_vegas.c`, 30 mrad, corrected
  matrix element of issue #82, $10^6\times10$ calls):
  $\sigma_{\rm raw}=1303.8,\ 1305.3,\ 1305.5$ at
  $\sqrt s=30,173,1000\,$GeV and $1305.60,\ 1305.35,\ 1303.67$
  ($\pm0.25$) at $10^3,10^4,10^5\,$GeV. **Flat at about 1305 from
  30 GeV to 100 TeV.** (Before the #82 erratum the same runs gave about
  1300, e.g. 1298.3, 1300.8, 1301.2 and 1299.9, 1300.7, 1297.9; the
  fix raises the plateau by $+0.35\%$.) This is the concrete "decent
  cross section" check the old open thread asked for.
- **The plateau value, derived (issue #115).** At fixed angle every
  photon has $Q_i^2\ge E E_i'\theta^2\gg M^2,m_e^2$, so as
  $s\to\infty$ we may set $M=m_e=0$. In units $E=\sqrt s/2=1$ the
  driver's own integral, $\sigma_{\rm raw}=\frac1{2s}\int d\Phi_3\,m_2$,
  then contains no scale and depends only on $\theta$:
  $$P(\theta)=\frac{\pi}{16}\int_0^1\!dy_1\!\int\!\!\int_{\theta_i\ge\theta}\!dc_1\,dc_2
  \int_0^{2\pi}\!d\phi\;\frac{y_1y_2\,m_2}{J},\qquad
  J=4-2y_1(1-\hat n_1\!\cdot\!\hat n_2),\quad y_2=\frac{4(1-y_1)}{J}.$$
  Here $m_2$ is the massless form of the trace
  $-64G_4-16t_2G_3-16t_1G_3'-8t_1t_2G_2$, given explicitly in
  [`scripts/pi0_plateau.py`](../scripts/pi0_plateau.py). It agrees with
  an explicit 40-digit trace to $3\times10^{-16}$. Tensor Gauss-Legendre
  quadrature gives $P(0.030)=1305.72$ (converged to $10^{-6}$). Against
  VEGAS ($2\times10^6\times10$ calls, mean of $\sqrt s=316$–$3162\,$GeV,
  with `pickin_corrected.c` of issue #125 and `fcn_cut` of issue #150):

  | $\theta$ | $T$ | $\pi^2T^3/3$ | $P(\theta)$ | VEGAS | $P$/VEGAS$-1$ |
  |---|---|---|---|---|---|
  | 3 mrad | 13.005 | 7235 | 5390.12 | 5389.72 | +0.007 % |
  | 10 mrad | 10.597 | 3915 | 2775.87 | 2776.14 | −0.010 % |
  | 30 mrad | 8.400 | 1950 | 1305.72 | 1305.75 | −0.002 % |
  | 100 mrad | 5.992 | 708 | 441.573 | 441.537 | +0.008 % |
  | 300 mrad | 3.802 | 181 | 109.4879 | 109.491 | −0.003 % |
  | 1 rad | 1.470 | 10.5 | 8.63703 | 8.6365 | +0.006 % |

  The same integral with $\mu^2=4M^2/s$ in $y_2$ also follows the
  approach to the plateau. At 30 mrad it is within $0.06\%$ of VEGAS at
  10 GeV and $0.02\%$ at 31.6 and 100 GeV. At 3.16 GeV it is $+0.21\%$
  high, which is where $m_e=0$ stops being exact.

  **Why 1950 is wrong, factor by factor.** With
  $T=\ln\frac{2}{1-\cos\theta}$, the expansion is
  $$P/\pi^2=\tfrac13T^3-\tfrac32T^2+bT+c+O(\theta^2),\qquad b=5.6649,\ c=-6.965.$$
  A free cubic fit over $\theta=10^{-6}$–$3\times10^{-3}$ returns
  $0.333334$ and $-1.50008$. $b$ and $c$ are fitted with the first two
  coefficients fixed, not derived.
  - $T^3/3$ is the LL volume. In $u_i=\ln(1/x_i)$ and
    $b_i=\ln\frac{2}{1-\cos\theta_i}\in[0,T]$ the density is flat on
    $u_1+u_2=\min(b_1,b_2)$, i.e. $x_1x_2s=\max Q_i^2$. That is the
    off-shell kinematics $W^2=x_1x_2s-|\vec k_{1T}+\vec k_{2T}|^2$, so the
    pointlike vertex at $Q^2\gg M^2$ is already in the LL counting.
  - $-\tfrac32T^2$ is the photon splitting function. On the faces
    $u_i=0$ ($x_i=O(1)$) the density is $\pi^2(1+(1-x)^2)/2$, not $\pi^2$,
    and $\int_0^1\frac{dx}{x}\bigl[\frac{1+(1-x)^2}{2}-1\bigr]=-\tfrac34$.
    Each face has area $T^2$, one per photon. At 30 mrad this term is
    $-1044$.
  - The $(1-x)$ in $Q^2_{\min}=(1-x)E^2\theta^2$ does not enter at this
    order. $Q^2_{\max}=(1-x)s$ carries the same factor, so the window is
    $T$ for every $x$.
  - The upper $Q^2$ limit (backscattering) is the edge $b_i=0$, where
    $\min(b)=0$. It has zero LL area, so it first enters at $O(T)$.
    Numerically, $\theta_i>1\,$rad still carries 9 % of $P(0.030)$, and
    $\theta_i>2\,$rad 1.6 %.
  - The improved-WW non-log term
    $2m_e^2x(1/Q^2_{\max}-1/Q^2_{\min})$ is an electron-mass term. Under
    the cut it is suppressed by $m_e^2/(E\theta)^2$, so it is absent from
    the plateau.
  - The ridge $b_1=b_2$, where the exact $\sin^2\phi$ weight smooths
    $\min(b_1,b_2)$: by Jensen's formula the $u$ range shifts by
    $-\tfrac12\min(a_1/a_2,a_2/a_1)$, which gives about $-T$. That is
    part of $b$ (an $x\to0$ small-angle estimate, not checked on its own).

  At 30 mrad ($T=8.40$) the series runs $1949.6\to905.1$ (NLL)
  $\to1374.7$ ($bT$) $\to1306.0$ ($c$), against the exact 1305.72. The
  expansion converges slowly, and for $\theta\gtrsim0.3$ only the integral
  is usable (the three terms are $+1\%$ off at 300 mrad).
- **The EPA has no plateau.** The on-shell EPA with the same angle-cut
  flux, $\sigma_{\rm raw}=\frac{\pi^2}4T^2\int du\,(1+(1-x_1)^2)(1+(1-x_2)^2)$
  with $x_1x_2s=M^2$, grows like $\pi^2T^2\ln(s/M^2)$. At 30 mrad it gives
  4952, 8158 and 11364 at 10, 100 and 1000 GeV. The $Q^2$ dependence the
  EPA drops costs a few percent for $|t|<M^2$ (gate G6). At fixed angle
  it costs everything: it is what makes $\sigma$ flat.
- **Gate.** G7 in `xsec_pi0_vegas --check` compares the 1000 GeV,
  30 mrad run with 1305.72, within $\max(3\,{\rm sd},0.2\%)$.
- **VEGAS drift above $10^4\,$GeV: a kinc2 erratum (issue #125).**
  The driver used to drift low beyond its quoted errors: 30 mrad gave
  1305.01, 1304.76 and 1303.42 at $10^4$, $3\times10^4$ and $10^5\,$GeV,
  and 1 rad fell from 8.637 at 100 GeV to 8.609 at $10^5\,$GeV. The cause
  is `kinc2/pickin.c:159`. It solves $t_2s_2^2+bs_2+c=0$ for the $s_2$
  limits $s_{2p},s_{2\min}$ of $G_3=$`levi.dd2`, and should take the
  root without cancellation first, by the sign of $b$, as lines 114, 214
  and 230 do. Its test `fabs((sl5-b)/sl5) > 0` is always true, so it
  always forms $\sqrt{b^2-4t_2c}-b$. Since $b\simeq(-t_2)(M^2+t_1-t_2)$,
  that cancels wherever $|t_2|>|t_1|-M^2$, with a relative error of
  about $\epsilon\,t_2^2/(2M^2|t_1|)$. At $|t_2|\sim s$ that is $O(1)$:
  $G_3$, `levi.gram`, `levi.delta` and $s_1$ come out wrong, and
  `orient()` drops the point at `orient.c:71` ($|\sin\phi_3|>1$) or
  `pickin.c:183` ($G_3G_3'\le0$). Evaluating the integrand at the same
  VEGAS points in long double, with the root chosen by sign, gives the
  bias of the kinc2 line:

  | $\sqrt s$/GeV | uncut | 3 mrad | 30 mrad | 1 rad |
  |---|---|---|---|---|
  | $10^2$ | −0.007 % | −0.000 % | −0.000 % | −0.000 % |
  | $10^3$ | −0.098 % | −0.004 % | −0.002 % | −0.002 % |
  | $10^4$ | −0.25 % | −0.04 % | −0.017 % | −0.019 % |
  | $10^5$ | −0.37 % | −0.28 % | −0.17 % | −0.24 % |
  | $10^6$ | −0.45 % | −0.98 % | −1.0 % | −2.0 % |

  Under an angle cut it grows like $\sqrt s$. Lost points ($\sim98\%$
  of it), not digits in $|\mathcal M|^2$ or in the angle cut, carry the
  bias. `kinc2/` stays verbatim. The drivers link
  `kinc2-driver/pickin_corrected.c`, the same file with line 159 testing
  `b < 0`. With it, double and long double agree to $3\times10^{-9}$ at
  every point up to $10^6\,$GeV, and four seeds give $1305.71\pm0.08$
  at $10^5$ and $1305.82\pm0.08$ at $10^6\,$GeV. The uncut pins of
  `pi0_ww_law.py` rose by 0.10 % at 1 TeV to 0.45 % at $10^6\,$GeV;
  eemm moves by less than $10^{-5}$ up to 10 TeV. `check_pickin_roots`
  and gate G8 (30 mrad at $10^6\,$GeV) guard it. At 1 rad a separate,
  $s$-independent VEGAS effect remained at $2\times10^6\times10$ calls:
  runs with $\chi^2/{\rm it}\gtrsim3$ came out up to 0.22 % low
  against $P(1)=8.63703$. That was issue #150 (below).
- **Wide-angle VEGAS bias (issue #150).** With the electron cut only a
  veto, its edge is a curve in the VEGAS variables. `orient(...,0)`
  draws $s_2$ from $r_2$ (log), then $t_1$ from $r_0$ (log in $|t_1|$).
  At fixed $s_2$ the electron energy is fixed, so $\theta_3\ge\theta$
  is exactly $t_1\le t_{1c}(s_2)$: the curve
  $\ln|t_1|=\ln|t_{1c}(s_2)|$ across the $(r_0,r_2)$ plane. It bends
  sharply where the electron is soft ($E_3/E<0.2$ lies in $r_2>0.987$),
  and $d\sigma/d\theta_3$ is largest right on it. A product grid cannot
  follow such an edge. At 1 rad only 1.2 % of the first iteration's
  points pass, and points on the edge carry weights up to $\sim700$
  times the mean. Iteration estimates $t_i$ and their errors $s_i$ then
  rise and fall together (correlation 0.35–0.86). VEGAS weights
  iterations by $t_i^2/s_i^2$, so it favours the low ones: over 72 runs
  the mean was $-0.03\%$, the seed-to-seed spread $2\times$ the quoted
  error, $\chi^2/{\rm it}$ up to 30. The bias grows with $\theta$ and
  shrinks with the budget (a $1.5$ rad spread of $2.9\times$ the error;
  $5\times10^5$ calls $-0.28\%$; $8\times10^6$ calls fine). The fix,
  `fcn_cut` in the driver, maps $r_0$ onto the allowed part of the
  $t_1$ axis, from $t_{1c}$ to $t_{1,\max}$, still $dt/t$. The edge
  $\theta_3=\theta$ is then the grid face $r_0'=0$. It is the same
  integral; the veto stays for the positron. Errors fall by
  $1.6$–$1.8\times$, i.e. the cost by $2.4$–$3.4\times$ (30 mrad to
  1 rad), and at 1 rad the spread matches the quoted error. Gate G9
  (1 rad at 1 TeV, check budget) asks for $P(1)$ within
  $\max(3\,{\rm sd},0.1\%)$ and $\chi^2/{\rm it}<3$; with the veto
  only, 15 of 24 seeds fail it. On the way, $P(1)$ itself was
  $0.008\%$ low: the quadrature cut the soft-photon tail at
  $x_1\ge e^{-12}$. With $x_1\ge e^{-22}$, $P(1)=8.63703$ and
  $P(0.3)=109.4879$, converged to $10^{-6}$.
- **With a physical form factor** (not modelled in `pi0.c`, which is
  pointlike), large $|t|$ would be suppressed. Under a fixed angle cut,
  the minimum $|t|$, about $s\theta^2/4$, then runs into the form-factor
  scale, and $\sigma$ would *fall* with $s$. This is an argument only, not
  computed.

#### Where the real "very bad cancellations" are

They are not between `part1..part4` (Part 2 above; Vermaseren p.353). They
are *inside* the Gram determinant once it is expanded into dot products.
The lecture's "terms that are very big ($O(s^2M_\pi^4)$)" are individual
products such as $(p_1{\cdot}p_2)^2(q_1{\cdot}q_2)^2\approx(s/2)^2(M^2/2)^2$.
The sum of all such products is $\simeq-\tfrac14t_1t_2s^2$. So the
expansion cancels by a factor of about $M^4/(t_1t_2)$, which does not
depend on $s$ but becomes huge as $t\to0$, exactly where the cross-section
lives. (Throwaway mpmath check, 2026-11, not committed: at
$t_1=t_2=-10^{-4}\,$GeV², the largest Leibniz term is $\approx s^2M^4/16$
and exceeds the determinant by $1.2\times10^4$ at $\sqrt s=10,100,1000$.
For a general azimuth $\phi$ between the two photons, the determinant is
$-\tfrac14t_1t_2s^2\sin^2\phi$. Part 2's script uses $\phi=90°$.)

`pickin.c:188` never forms that expansion. It builds the Gram determinant
in factorised form, `levi.gram = (1-yy4)*(1+yy4)*dd/ap`. Here
`yy4 = cos(pi*rannums[3])` is the cosine of the azimuthal variable that
`pickin` samples (`pickin.c:177`), so $1-y^2$ is a $\sin^2$. `dd` is a
product of boundary-root factors $(s_2-s_{2\max})(s_2-s_{2\pm})\cdots$
(`pickin.c:171-178`). Each factor is computed directly, so no large terms
are ever subtracted. [Topic 4](topic4-pseudoscalar-coupling.md) (section
on the Gram minors, "29 times too large")
already demonstrates the same mechanism numerically, for the `part3` minor
with [`check_gram_minors.c`](../kinc2-driver/check_gram_minors.c): the
naive minor comes out 29$\times$ too large and with the wrong sign at
$t_1\sim10^{-11}$. That is not repeated here.

#### Status of this evidence

- **In the repo:** the driver and its `check-xsec-pi0` gates G2, G4, G5.
- **Also in the repo:** [`scripts/pi0_ww_law.py`](../scripts/pi0_ww_law.py)
  (about 4 s, ends with PASS). It has the sympy LL volumes (section 1),
  the $p\to1+3/\Lambda$ check (2), the independent grid check (3), the
  exact EPA comparison (4) and the MC/LL table (5). It replaces
  the earlier out-of-repo scratch scripts behind these results.
- **Also in the repo:** [`scripts/pi0_plateau.py`](../scripts/pi0_plateau.py)
  (about 25 s, ends with PASS). It has the angle-cut plateau integral, its
  trace check, the comparison with VEGAS at six angles, the expansion
  fit and the EPA comparison (issue #115).
- **Also in the repo:** [`scripts/pi0_nll.py`](../scripts/pi0_nll.py)
  (about 7 s, ends with PASS). It has the face-counting NLL derivation,
  its test on the exact EPA integral, the fit to the $m_e$-varied VEGAS
  runs (embedded), and the MC/LL/LL+NLL table (issue #116).
- **Not in the repo:** the VEGAS scan data files (`build/*.txt`). The
  script embeds only pinned values from the uncut scan and the seven EPA
  comparison energies, not the fixed-$t_0$ scan (`build/t001.txt`).

#### Still open: absolute normalisation

Two things were unresolved. The first is now settled (issue #80).

1. **The absolute $\pi^0$ normalisation (resolved 2026-12, issue #80).**
   kinc2 came out at 0.475, 0.491, 0.495, 0.497 of the exact
   equivalent-photon (EPA) integral at $\sqrt s=1,10,100,1000\,$GeV
   (with $|t_1|,|t_2|<M^2$ and the $(2\pi)^{-5}$ that `eee.c`'s
   `overallconstant` lacks put back). The factor 2 is in `eee.c:21`,
   $g^2=7.8\times10^{-9}\cdot32\pi/M^3$. Each factor was checked separately:
   - **Coupling and width.** For the amplitude
     $g\,\varepsilon^{\mu\nu\rho\sigma}e_{1\mu}k_{1\nu}e_{2\rho}k_{2\sigma}$
     the photon-polarisation sum is
     $-2g^2[k_1^2k_2^2-(k_1\!\cdot\!k_2)^2]=g^2M^4/2$. With the
     identical-photon factor ½ and the massless two-body phase space
     $1/(8\pi)$,
     $\Gamma=\tfrac12\cdot\tfrac1{2M}\cdot\tfrac{g^2M^4}{2}\cdot\tfrac1{8\pi}
     =g^2M^3/(64\pi)$, so $g^2=64\pi\Gamma/M^3$. This is the standard
     result: Bernstein & Holstein, Rev. Mod. Phys. 85 (2013) 49,
     [arXiv:1112.4809](https://arxiv.org/abs/1112.4809), eq. (71),
     $\Gamma=\alpha^2M^3/(64\pi^3F_\pi^2)$ for the amplitude
     $g=\alpha/(\pi F_\pi)$. `eee.c`'s $32\pi$ drops the
     identical-photon ½.
   - **$\sigma(\gamma\gamma\to\pi^0)$.** The same $g$, averaged over the
     4 photon helicities, gives
     $\sigma=\frac{1}{2M^2}\cdot\frac14\cdot\frac{g^2M^4}{2}\cdot2\pi\,
     \delta(W^2-M^2)=8\pi^2\frac{\Gamma}{M}\delta(W^2-M^2)$ with
     $g^2=64\pi\Gamma/M^3$. This is the standard narrow-resonance form
     with $2J+1=1$, and it is what section 4 of `scripts/pi0_ww_law.py` uses.
   - **The EPA flux.** Section 4 uses
     $n(x)=\frac{\alpha}{2\pi x}\bigl[(1+(1-x)^2)\ln\frac{Q^2_{\max}}{Q^2_{\min}}
     -2(1-x)(1-\frac{Q^2_{\min}}{Q^2_{\max}})\bigr]$ with
     $Q^2_{\min}=m_e^2x^2/(1-x)$. That is the improved Weizsäcker-Williams
     spectrum (Frixione, Mangano, Nason, Ridolfi, Phys. Lett. B319 (1993)
     339), whose $2m_e^2x(1/Q^2_{\max}-1/Q^2_{\min})$ term is the second
     bracket. The prefactor $\alpha/2\pi$ is right; there is no factor 2 here.
   - **`pi0.c`'s $|\mathcal M|^2$.** An explicit trace
     $L_1^{\mu\alpha}L_2^{\rho\beta}E_{\mu\rho}E_{\alpha\beta}/(t_1t_2)^2$,
     with $L=\mathrm{Tr}[(\not p'\pm m)\gamma(\not p\pm m)\gamma]$ and
     $E^{\mu\rho}=\varepsilon^{\mu\nu\rho\sigma}q_{1\nu}q_{2\sigma}$ in
     50-digit arithmetic, was evaluated at 48 `orient()` points
     ($\sqrt s=1,10\,$GeV, and $m_e\times10^{\pm1}$ at 1 GeV). It agrees
     with `pi0(0)` up to one term. `pi0.c` therefore returns the spin
     *sum* over all four lepton spins, and the ¼ average in `eee.c`'s
     `ipow(19732,2)*0.25` is right. The one term that differs is a small
     bug of its own: `pi0.c:12` has `part4 = -4*tt*la/(tt*tt)`, but
     formula (3.2) contracts
     $\varepsilon^{q_1q_2\mu\nu}\varepsilon_{q_1q_2\mu\nu}=2\lambda$, so it
     needs $-8$. The difference is exactly $4\lambda/(t_1t_2)$ at every
     point. It changes $\sigma$ by $+0.16\%$ at 1 GeV, $+0.03\%$ at
     10 GeV, $+0.02\%$ at 100 GeV uncut, under $0.01\%$ with $|t|<M^2$,
     and $+0.35\%$ on the 30 mrad plateau.
   - **Resolved (issue #82).** The paper is right and the code is wrong.
     The last term of (III.2) (p. 8 of the scan) is
     $-4q_1^2q_2^2\,\varepsilon^{q_1q_2\mu\nu}\varepsilon_{q_1q_2\mu\nu}$.
     Two contracted indices give a $2!$, so the contraction is
     $2\det\mathrm{Gram}(q_1,q_2)=2\,$`la`, in the same convention in
     which part1's $\varepsilon^{p_1q_1p_2q_2}\varepsilon_{p_1q_1p_2q_2}$
     is `levi.gram`. `pi0.c` wrote `la` for it and lost the 2. Here
     $\lambda=(q_1\!\cdot\!q_2)^2-t_1t_2=-$`la`, which is a quarter of
     the Källén function $\lambda(M^2,t_1,t_2)$.
     `form/pi0_trace.frm` derives the trace symbolically as
     $-64G_4-16t_2G_3-16t_1G_3'-8t_1t_2G_2$ (`make -C form pi0`).
     `kinc2/pi0.c` stays verbatim. The σ drivers use
     `kinc2-driver/pi0_corrected.c`, and `check_pi0_trace` guards it.
     The table below is from the corrected matrix element.
   - **Phase space.** Integrating `orient()`'s `dj` alone over the unit
     cube gives $\int\prod d^3p/(2E)\,\delta^4=R_3$ to $4\times10^{-5}$
     (1.05313 vs exact 1.05318 at 1 GeV, 122.980 vs 122.983 at 10 GeV), so
     the $(2\pi)^{-5}$ is indeed missing from `overallconstant`.

   With $g^2=64\pi\Gamma/M^3$, kinc2/EPA becomes 0.950, 0.982, 0.990,
   0.994 at 1, 10, 100, 1000 GeV. It rises to 1 like $O(1/\Lambda)$,
   because the EPA ignores the $Q^2$ dependence of
   $\gamma^*\gamma^*\to\pi^0$. `xsec_pi0_vegas` now prints
   $\sigma$ in pb, and gate G6 checks the ratio. With a pointlike vertex,
   $\Gamma=7.8\,$eV and fixed $\alpha$:

   | $\sqrt s$ | $\sigma(\lvert t\rvert<M^2)$ | uncut | $\theta\ge30\,$mrad |
   |---|---|---|---|
   | 1 GeV | 242.6 pb | 291.6 pb | |
   | 10 GeV | 1197.2 pb | 1689.5 pb | |
   | 100 GeV | 2998 pb | 4670 pb | 69.6 pb |
   | 1000 GeV | 5841 pb | 9728 pb | |

   The VEGAS errors are below 0.03%. The $\Gamma$ input carries about
   1.5% (PDG $\Gamma_{\gamma\gamma}\approx7.8\pm0.1\,$eV). The uncut
   column has no $\pi^0$ form factor, so it overestimates the physical
   rate in the $|t|\gg M^2$ tail; the $|t|<M^2$ column is the trustworthy
   one. As a leading-log sanity check, the classic
   $\sigma\approx(16\alpha^2\Gamma/M^3)\ln^2(E/m_e)f(M/2E)$ with
   $f(z)=(2+z^2)^2\ln(1/z)-(1-z^2)(3+z^2)$ gives 1263 pb at 10 GeV. That
   lies between the cut and uncut values, where the old normalisation
   (599 and 844 pb) did not.
2. **The $O(1/\Lambda)$ coefficients (resolved 2026-12, issue #116).**
   The NLL terms behind the MC/LL ratio rising toward 1 are derived by
   face counting: $-\tfrac32A^2-8A\Lambda-6\Lambda^2$, from the
   splitting function ($-\tfrac34$ per photon) on the $x\to1$ faces
   and the $1-Q^2_{\min}/Q^2$ deficit ($-1$ per photon) on the
   $Q^2_{\min}$ faces. A fit to VEGAS with $m_e$ varied confirms them
   to $0.2\%$. The NNLL terms are measured only. See
   [Step 4](#step-4-next-to-leading-logs-issue-116). The
   constant of the angle-cut plateau has been derived (issue #115, see
   [Acceptance cuts](#acceptance-cuts-what-makes-the-cross-section-decent)):
   it is a 4-D massless integral, which reproduces VEGAS to 0.05 % from
   3 mrad to 1 rad, with expansion
   $\pi^2(T^3/3-\tfrac32T^2+bT+c)$.

### Open threads / not yet resolved

- The exact asymptotic power-or-log law of the fully-inclusive (uncut)
  integrated cross section as $\sqrt s\to\infty$ has not been derived
  analytically — only estimated numerically over $\sqrt s=1$–$100\,$GeV
  via a crude, unimportance-sampled Monte Carlo integral, which is too
  noisy and too narrow a range to distinguish a slow power law from a
  logarithm with confidence.
  **(Resolved 2026-11: the law is a cubic polynomial in $\Lambda=\ln(s/M^2)$,
  $V=A^2\Lambda+3A\Lambda^2+\tfrac53\Lambda^3$ at leading log, so it grows
  like $\ln^3s$ and is not a power. It is confirmed by VEGAS up to
  $\sqrt s=10^6\,$GeV, with MC/LL rising $0.49\to0.90$ toward 1. The
  premise was also wrong: the MC was importance-sampled in $dt/t$
  (`pickin.c:93,142`) and $ds_2/s_2$ (`pickin.c:79`), and it agrees with
  VEGAS to about 0.1%. See
  [The integrated law, resolved](#the-integrated-law-resolved-2026-11).)**
- The finite, $t_1,t_2$-acceptance-cut cross section (the physically
  realistic quantity any real detector measures) was not computed —
  doing so and checking that IT is flat/decreasing in $s$ (unlike the
  uncut integral above) would be the more direct confirmation of the
  lecture's "decent cross section" claim.
  **(Resolved 2026-11: a fixed electron angle $\theta\ge30\,$mrad gives
  $\sigma_{\rm raw}\approx1300$, flat from 30 GeV to 100 TeV, checked by
  gate G5 of `make -C 06-mc-multiperipheral/kinc2-driver check-xsec-pi0`.
  A fixed $|t|\ge t_0$ cut does *not* give a flat result. It still grows,
  because the pointlike tail extends to $|t|\sim s$. See
  [Acceptance cuts](#acceptance-cuts-what-makes-the-cross-section-decent).)**
- **Resolved (2026-12, issue #80):** the absolute $\pi^0$ normalisation.
  The factor 2 is `eee.c:21`'s $g^2=32\pi\Gamma/M^3$, which drops the
  identical-photon ½. The correct value is $g^2=64\pi\Gamma/M^3$. With
  it, and with the $(2\pi)^{-5}$ that `eee.c:27-28` lacks, kinc2/EPA goes
  from 0.950 to 0.994 over 1 GeV to 1 TeV ($|t|<M^2$), and
  $\sigma(|t|<M^2)=1197\,$pb at 10 GeV. See
  [Still open: absolute normalisation](#still-open-absolute-normalisation),
  item 1.
- **Resolved (2026-12, issue #116):** the $O(1/\Lambda)$ corrections to
  the LL law (the MC/LL ratio is 0.61 at 3 GeV and 0.83 at 1 TeV). The
  NLL terms $-\tfrac32A^2-8A\Lambda-6\Lambda^2$ are derived by face
  counting and confirmed by a VEGAS fit with $m_e$ varied, with
  $A=6.6$–$34$. With them, MC/(LL+NLL) is within 0.44 % from 10 GeV
  to $10^6$ GeV. [`scripts/pi0_nll.py`](../scripts/pi0_nll.py) checks
  it. Still not derived: the NNLL terms $d_AA+d_\Lambda\Lambda+d_0$,
  which are fitted (2.80, $-7.55$, 30.0).
- **Resolved (2026-12, issue #115):** the value of the angle-cut
  plateau. It is the $s\to\infty$, massless limit of the same
  integrand, $P(0.030)=1305.72$ against VEGAS 1305.75. The naive 1950 is
  only the $T^3/3$ term. The photon splitting function adds $-\tfrac32T^2$
  ($-1044$), and the fitted $bT+c$ terms restore $+401$.
  [`scripts/pi0_plateau.py`](../scripts/pi0_plateau.py) checks it at six
  angles, and gate G7 checks it in the driver. Still not derived: $b$
  and $c$ in closed form.
- **Closed (2026-12):** the LL volumes, the MC/LL table and the EPA ratio
  are now reproducible from the repo with `scripts/pi0_ww_law.py`. Still
  not reproducible from the repo: the fixed-$t_0$ VEGAS scan data.
