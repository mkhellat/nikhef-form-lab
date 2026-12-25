## multiperipheral (in planning)

Numerically-stable 2->3 body phase space for multiperipheral (double
t-channel) diagrams, following uam19 part 5 and

    J.A.M. Vermaseren, Nucl. Phys. B229 (1983) 347-371

Motivating reactions: $e^- e^+ \to e^- e^+ \pi^0$, generalizing to
$e^- e^+ \to e^- e^+ \mu^- \mu^+$ (two-photon physics).

This directory is still in the documentation/discussion phase for the
double-t-channel phase space itself — no standalone event generator has
been written yet. What it does contain: [`NOTES.md`](NOTES.md), an index
into the full discussion split by topic under [`notes/`](notes/), with
every claim anchored to quoted, line-numbered code from `kinc2.tar.gz`
(`pickin.c`, `orient.c`, `eepi.c`, `pi0.c`, `mgoto2.c`) and, where
relevant, to the primary sources the lecture cites (Vermaseren 1983;
Byckling & Kajantie, *Particle Kinematics*, 1973; Byers & Yang,
*Rev. Mod. Phys.* 36 (1964) 595); [`scripts/`](scripts/), standalone
Python checks of specific combinatorial/graph-theoretic claims;
[`kinc2/`](kinc2/), the vendored reference subset (`pickin`/`orient`/`pi0`
for $2\to3$, plus `gamgam`/`peripp` for $2\to4$); and
[`kinc2-driver/`](kinc2-driver/), drivers that instrument that code
directly — including `make -C kinc2-driver check-eemm` for the muon-pair
reaction (see Topic 6). This file summarizes the conclusions settled so
far.

### Tree diagrams and loops, defined rigorously

"Tree diagram" is not "no cycle when you draw it" — that's a consequence,
not the definition. The rigorous definition is by **constraint counting**:
at each of $V$ vertices, 4-momentum conservation gives one equation
relating the lines meeting there; exactly one of those $V$ equations is
always redundant (implied by the other $V-1$, via overall momentum
conservation), so there are $V-1$ independent constraints. With $E$
internal-line momenta as unknowns,

$$L = E - (V-1)$$

is the number of internal momenta left undetermined — the number of loop
integration variables. $L=0$ is a tree; $L\geq1$ is a loop diagram. This
was checked against three worked examples (our own double-t-channel
diagram, $L=0$; a one-loop QED box, $L=1$; a 4-vertex chain diagram with
the *same* vertex count as the box but $L=0$ — the direct counterexample
to "just count vertices"), verified both symbolically (`sympy` vertex
system solve) and graph-theoretically (`networkx`). See
[`notes/topic0-tree-vs-loop.md`](notes/topic0-tree-vs-loop.md) for the two
corrections made while getting here (a false "V>2 implies non-tree"
claim, and a `sympy` false-negative from not imposing overall momentum
conservation before checking equation redundancy).

### Internal-line momentum = signed subset-sum of external momenta

For any internal line of a tree diagram, cutting it splits the tree into
two components; conservation at every vertex on one side telescopes into
a single statement: **the momentum on that line equals (up to sign) the
sum of the external momenta on one side of the cut.** Proved rigorously
in [`notes/topic3-subset-sum-proof.md`](notes/topic3-subset-sum-proof.md)
from the unique-path property of trees, and verified against our own
diagram both algebraically and graph-theoretically. This fact is the
basis for the $O(2^n)$ count below — every potential internal-line
momentum in any diagram for a given process corresponds to one subset of
the external legs. The same telescoping argument generalizes to loop
diagrams (internal-line momentum = external subset-sum + integer
combination of loop momenta), verified on a one-loop QED box example — see
[`notes/topic1-peaks-and-O2n.md`](notes/topic1-peaks-and-O2n.md)'s
"Non-tree generalization" section.

### Why potential peaks grow like $O(2^n)$ while integration variables grow like $3n-4$

For an $n$-particle final state ($n_{ext}=n+2$ external legs), the number
of *distinct possible* propagator momenta across every **tree** diagram
that could contribute to the process (this restriction to trees is
explicit and load-bearing — Vermaseren's own sentence is unrestricted, but
the proof behind this count only holds for trees; see
[`notes/topic1-peaks-and-O2n.md`](notes/topic1-peaks-and-O2n.md) for the
scope note and the loop-diagram generalization, which shows a single loop
diagram's genuine singularity count stays the same order, $O(2^E)$, but
leaves the harder question — summing over all diagram topologies at all
loop orders — open) is

$$2^{n_{ext}-1} - n_{ext} - 1 = 2^{n+1} - n - 3 \sim O(2^n)$$

(subsets of external legs, modulo the $S\leftrightarrow S^c$ symmetry,
excluding the trivial empty/full/single-leg subsets; checked to be exactly
the *achievable* bipartitions, not an overcount, by enumerating every
cubic tree topology for $n=3$). Meanwhile the number of non-trivial
phase-space integration variables for that same final state is $3n-4$ —
checked directly against Byckling & Kajantie's Table III.1 (1973, p.49),
which distinguishes four different variable counts for a $2\to n$
process; the one relevant here ("Final State Variables," $3n-4$, which
*includes* one trivial overall azimuth $\phi$) reduces to "Essential Final
State Variables" ($3n-5$) once $\phi$ is dropped — for our $n=3$ case,
$3n-5=4$, matching exactly that `pickin`/`orient`/`eepi` consume exactly 4
random numbers (`orient.c` computes the azimuth algebraically rather than
sampling it).

**This mismatch is a direct statement about computational cost, not just
a combinatorial curiosity.** Each of the $O(2^n)$ potential propagator
momenta is a place the integrand can develop an uncontrolled peak; taming
one requires a dedicated importance-sampling map (`mapt.c`'s `dt/t`,
`mapw.c`'s `dw^2/w^2`, etc.), and each such map consumes one of the
$3n-4$ available coordinate "slots." An exponentially-growing hazard
count against a linearly-growing map budget means no single
$3n-4$-dimensional coordinate system can, in general, be built tangent to
every potential peak at once — this is exactly why Vermaseren opens the
lecture with "this does not mean... we can calculate all reactions
trivially."

**The fix — splitting phase space into pieces — does not shrink
$O(2^n)$; it changes what has to be handled per piece.** Checked directly
against Vermaseren's own 1983 paper (p.349), which distinguishes two
methods: "event generation of the second kind" (rewrite variables for
experimental cuts, then split phase space into pieces such that **each
piece contains a single peak** — the paper's own words) versus "event
generation of the third kind" — **the method `pickin`/`orient` actually
implements**: use the propagator denominators $t_1,t_2$ directly as
integration variables, mapped via $\ln(-t_1),\ln(-t_2)$, handling both
peaks *in one unsplit calculation*. So `pickin`/`orient` is not an example
of splitting — it's a worked example of the paper's alternative,
universality-preferring method, used here because this one diagram only
has two peaks to tame. The `mgoto2`/`gamgam` rotate-align-rotate-back
trick described in the lecture is a third, distinct technique (a
coordinate transformation applied before sampling, not phase-space
splitting or the $\ln(-t)$ method). Full derivation, the code evidence,
and the correction of an earlier mislabeling of `pickin`/`orient` are in
[`notes/topic1-peaks-and-O2n.md`](notes/topic1-peaks-and-O2n.md). Note:
`pickin.c`'s `option` parameter is a *different* mechanism still (tunes
integration order/mapping for one fixed diagram within the $\ln(-t)$
method) and must not be conflated with any of the above.

### Why the pseudoscalar ($\pi^0$) coupling is the cleanest worked example

Choosing $e^-e^+\to e^-e^+\pi^0$ as the first worked matrix element isn't
about kinematics (identical to the QED case above) — it's the simplest
possible test case for the paper's numerical-stability *method*. The
$\pi^0\gamma\gamma$ coupling is forced by parity into a single Levi-Civita
term, which is automatically, individually gauge invariant — so every term
in the squared matrix element (`pi0.c`'s four `part1..part4`, matching the
paper's formula 3.2) is a genuine piece of the Gram-determinant family,
with nothing to cancel. The genuinely hard case — QED
$\gamma^*\gamma^*\to\mu^+\mu^-$ — needs two diagrams that are gauge
invariant only jointly, which is the actual source of the severe numerical
cancellations the whole paper exists to solve. See
[`notes/topic4-pseudoscalar-coupling.md`](notes/topic4-pseudoscalar-coupling.md).

### Why "grows with powers of $s$" is a catastrophe, and where it doesn't cancel

The lecture note warns that formula (3.2)'s first term, combined with
$1/(t_1t_2)^2$, "would give a crosssection that grows with powers of
$s$" — this is a unitarity statement: the near-real-photon corner
($t_1,t_2\to0$) is the equivalent-photon-approximation regime, where the
process factorizes into a photon flux times the fixed,
$s$-independent $\sigma(\gamma\gamma\to\pi^0)$; a term surviving with
power-law $s$-growth there would contradict that factorization. **This
does not happen via cancellation between `pi0.c`'s four terms.** An
earlier draft of Topic 4 assumed it did; checked directly (both
analytically,
[`scripts/gram_s_scaling.py`](scripts/gram_s_scaling.py), which derives
$\varepsilon^{p_1q_1p_2q_2}\varepsilon_{p_1q_1p_2q_2}\sim s^2t_1t_2$ at
fixed $t_1,t_2$, and numerically, against the real `pickin`/`orient`/`pi0`
code,
[`kinc2-driver/scan_pi0_scaling.c`](kinc2-driver/scan_pi0_scaling.c)) it
is now confirmed the sum `part1+part2+part3+part4` genuinely grows like
$s^2$ at fixed small $t_1,t_2$, tracking `part1` with no cancellation —
exactly matching the paper's own statement (p.353) that "all 4 terms are
positive so no cancellations occur." Separately confirmed (Topic 4): the
paper's claim that `part2..part4` are principal minors of `part1`'s
$4\times4$ Gram determinant holds exactly, both symbolically
([`scripts/gram_minors_pi0.py`](scripts/gram_minors_pi0.py)) and against
the real code
([`kinc2-driver/check_gram_minors.c`](kinc2-driver/check_gram_minors.c))
— and reconstructing those minors the *naive* way, via raw dot products
instead of `pickin.c`'s stable factored form, reproduces the lecture's
warned-about catastrophic cancellation directly (a factor of 29 off, wrong
sign, at a near-real-photon point).

The "decent, $1/(t_1t_2)$" behavior the lecture note promises turned out
**not** to come from the accessible $t_1,t_2$ range shrinking with $s$ —
checked directly, `pickin.c`'s own $t_{1\max}$ formula gives
$t_{1\max}\to-s$ as $s\to\infty$ (the range *grows*, it doesn't shrink).
The real cross-section is the phase-space *integral* $\int
dj\,|\mathcal M|^2$ (matrix element $\times$ Jacobian, per `eee.c`'s own
`overallconstant*dj*pi0(0)` integrand). A Monte Carlo scan of that
integral
([`kinc2-driver/mc_xsec_s_scan.c`](kinc2-driver/mc_xsec_s_scan.c)) shows
the raw integral grows with a *decreasing* effective power of $s$
(from $\sim s^{1.45}$ down toward $\sim s^{1.2}$ as $s$ increases) —
substantially tamer than `part1`'s bare $s^2$ — but after applying
`eee.c`'s $1/(2s)$ flux factor, the result still grows over the range
tested rather than flattening; this is left as a genuinely open,
only-partially-resolved numerical result (plausibly a slow, log-type
divergence of the *fully inclusive, uncut* cross section, tamed in any
real experiment by a nonzero minimum scattering-angle acceptance that
excludes the near-real-photon corner — not yet derived analytically or
computed with an acceptance cut here).

**(Updated 2026-11: this thread is resolved. The uncut cross section
grows only logarithmically, $\sigma\propto\ln^3 s$ (raw integral
$\sim s\ln^3 s$, leading-log volume $V=A^2\Lambda+3A\Lambda^2+
\tfrac53\Lambda^3$), and the lecture's "decent" means exactly this
slow growth, not flatness. A fixed electron-angle cut of 30 mrad gives
a flat $\sigma_{\rm raw}\approx1300$ from 30 GeV to 100 TeV (gate G5
of `make -C 06-mc-multiperipheral/kinc2-driver check-xsec-pi0`). A
fixed $|t|_{\min}$ cut does *not* flatten it, because the pointlike
tail reaches $|t|\sim s$. `mc_xsec_s_scan.c` was importance-sampled all
along (`pickin.c` maps $t_1,t_2$ as $dt/t$ and $s_2$ as $ds_2/s_2$) and
agrees with VEGAS to about 0.1%. The absolute $\pi^0$
normalisation is settled too (2026-12, issue #80): `eee.c`'s coupling
$g^2=32\pi\Gamma/M^3$ drops the identical-photon ½ and must be
$64\pi\Gamma/M^3$, which gives $\sigma(\lvert t\rvert<M^2)\approx1197\,$pb
at $\sqrt s=10\,$GeV, within 2% of the equivalent-photon value
(gate G6).)**

**(Updated 2026-12: the plateau and the next-to-leading logs are
derived, and two errata in the vendored course code are fixed.**
- The 30 mrad plateau is the massless $s\to\infty$ limit of the
  driver's own integrand: $P(0.030)=1305.72$, matching VEGAS to
  0.01% at every angle from 3 mrad to 1 rad; the drop from the naive
  leading-log 1950 is mostly the photon splitting function (issue #115,
  `scripts/pi0_plateau.py`, gate G7).
- The next-to-leading logs of the uncut cross section are
  $-\tfrac32A^2-8A\Lambda-6\Lambda^2$ (raw units over $\pi^2$),
  derived by face counting and confirmed by an $m_e$-varied fit; with
  them the leading-log law matches the MC to 0.44% from 10 GeV up
  (issue #116, `scripts/pi0_nll.py`).
- `kinc2/pi0.c:12` has $-4$ where Vermaseren's (III.2) needs $-8$
  (issue #82), and `kinc2/pickin.c:159` has a dead branch in its
  root choice that dropped valid points at high $s$ (issue #125). The
  vendored files stay verbatim; the drivers use
  `kinc2-driver/pi0_corrected.c` and `pickin_corrected.c`, and guards
  fail if either error returns (see "Known erratum" in
  [`kinc2/README.md`](kinc2/README.md)).
- Wide-angle VEGAS runs were biased low because the angle cut was a
  veto edge the grid could not follow; the driver now maps the cut
  onto a grid face (issue #150, gate G9).

The earlier wording above is kept for the record. See
[`notes/topic5-s-scaling-pi0.md`](notes/topic5-s-scaling-pi0.md) and
[`notes/topic4-pseudoscalar-coupling.md`](notes/topic4-pseudoscalar-coupling.md).

### Figures

All diagrams in the `notes/` files are drawn with `tikz-feynman`
(LaTeX/TikZ), following the standard particle-physics convention —
straight fermion lines, wavy photon propagators — rather than generic
graph-layout tools. Sources (`figures/*.tex`) and rendered SVGs are both
version-controlled.
