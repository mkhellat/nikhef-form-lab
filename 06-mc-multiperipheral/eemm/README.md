# eemm — VEGAS driver for e⁻e⁺ → e⁻e⁺μ⁻μ⁺

Thin replacement for the vendored `eemm.c` that `kinc2/README.md`
describes and does not ship: `vegas` on the 7-dimensional unit cube,
`gamgam` for the Jacobian, then a matrix-element backend.

Beam energy is 15 GeV by default (the same PETRA-scale value as
`kinc2-driver/check_eemm_gamgam`); an optional second argument sets
another `Ebeam`; `--ebeam GEV` or `--sqrts GEV` (= 2 `Ebeam`) do the
same. Masses are the physical electron and muon. `m4` runs
from 0 to `2 Ebeam`. By default there is **no** minimum-|t| cut and no
scattering-angle veto, so the soft multiperipheral peak stays inside
the integral (the total cross section). Optional acceptance cuts are
described below.

| --backend | |M|² |
|---|---|
| `stable` (default) | `¼ Σ M_ij / (t1 t2 B)²`, `B = civita.bb` |
| `peripp` | `kinc2/peripp.c`, the archive's own matrix element |
| `ieee` | same `¼/(t1 t2)²` prefactor on L⊗L(naive) in IEEE double |
| `cdc` | same prefactor on L⊗L(naive) in `cdc_fp` |

The integrand is `(ħc)² * dj * |M|²` in nb, `(ħc)² = 0.389379e6 nb GeV²`.
`dj` already holds the flux `1/(2s)`, the couplings `e⁸` and the
`(2π)⁻⁸` of four-body phase space, all through `gamgam`'s `mconstant`
(the derivation is at the top of `eemm_vegas.c`). An earlier version
also divided by `2s`, copying `eee.c`; that counted the flux twice.

At `Ebeam = 15` the stable and peripp backends are gated against the
paper value 119.555 ± 0.019 nb (twophoton.pdf, PDF p.10) within
max(3 sd, 1%). Both give the same σ, about 119.67 nb: about 0.1%
high, several quoted sd, cause not pinned down. The archive run at
`Ebeam = 150` (ee.tex:63, 299822.63 ± 284 pb) is gated too, see
"Energy scan" below: it agrees to 9.0e-5, the size of our newer ħc and
muon mass.

```bash
make -C 06-mc-multiperipheral/eemm check
./eemm_vegas peripp 150
./eemm_vegas ieee
./eemm_vegas cdc
./eemm_vegas --backend peripp --ebeam 150
./eemm_vegas --seed 7 --calls 50000 --iters 5
./eemm_vegas --ebeam 50 --muon-acc paper --theta-tag 0.020 --tag both
./eemm_vegas --tmin 1 --calls 100000 --iters 5
./eemm_vegas --help
```

The positional form (`BACKEND [EBEAM]`) still works and overrides
`--backend` and `--ebeam`. Other options: `--calls N`, `--iters N`,
`--acc X`, and `--ll` (also print the leading-log σ, see "Energy scan").
`--seed N` (1 to 2147483562; 0 is rejected) seeds the
`kinc2` `ranf` once before `vegas`, so the stream is reproducible.
Without `--seed` the fixed default stream is used and the `make check`
numbers are unchanged. The 119.555 nb gate applies only to the
reference configuration, and the archive gate (see "Energy scan") only
to `Ebeam = 150` with `--calls 33000 --iters 8`; any other run prints
`# no reference gate`.
An invalid option exits with status 2.

`make check` prints `PASS: eemm_vegas` and `PASS: eemm_vegas_peripp`
(about 3.4 s each). The stable run also checks, on one accepted point
with both `|t|` in `(0.05, 5)`, that the IEEE-naive and CDC-naive
values are finite. The optional `ieee` and `cdc` runs use fewer calls
because the Hessian is much heavier than `Σ M_ij`, and have no gate.

## Acceptance cuts

All cuts are off by default. Each is a veto applied right after
`gamgam()`: a rejected point returns 0 and costs no matrix element. A
veto draws no random numbers, so the `vegas` stream is unchanged and
`make check` stays bit-identical (119.67413 / 119.67417 nb).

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

Examples (the first is the double-tag gate, `sigma = 0.0058268 nb`, i.e.
5.827 pb, `PASS`; the second prints `sigma = 0.0085855 nb` and
`# no reference gate`):

```bash
./eemm_vegas --ebeam 50 --muon-acc paper --theta-tag 0.020 --tag both
./eemm_vegas --tmin 1 --calls 100000 --iters 5
```

`make check-cuts` (about 12 s) prints seven `PASS` lines. Four gate
`eemm_vegas` against twophoton.pdf p.24, each within
max(3 combined sd, 1%) of the paper value:

| configuration | ours | paper |
|---|---|---|
| Table 1, `Ebeam` 50, muon acceptance | 589.63 pb | 588.5 ± 1.6 pb |
| Table 1, `Ebeam` 70, muon acceptance | 646.73 pb | 644.1 ± 1.9 pb |
| Table 2, `Ebeam` 50, single tag | 87.53 pb | 87.7 ± 0.4 pb |
| Table 2, `Ebeam` 50, double tag | 5.827 pb | 5.8 ± 0.1 pb |

Three more are self-consistency gates: `--tmin 1e-30` reproduces the
uncut σ exactly; σ falls as `--tmin` grows; e⁻ and e⁺ tags agree
within 3 sd. Both tag rows use `--muon-acc paper --theta-tag 0.020`.

**Single tag means exactly one tagged electron.** The Table 2 caption
says "at least one", but at `Ebeam` 50 we get `any` = 93.4 pb and
`both` = 5.83 pb. Then `any - both` = 87.6 pb matches the table's
87.7 pb, while `any` is 13 sd off. The paper's rows are disjoint.

CTest runs only the uncut `eemm_vegas` gates. The Makefile targets
`check-cuts` and `check-scan` are not in CTest; since PR #51 the weekly
CI (`.github/workflows/cmake-multiplatform.yml`, job `makefile-checks`)
runs `make check`, `make check-cuts` and `make check-scan`.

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
#       10      64.3314 +- 0.0114     161.775   0.3977       -      -
#       30      119.674 +- 0.0223     243.293   0.4919  0.2825 0.1857
#      100      202.397 +- 0.0397     356.557   0.5676  0.2182 0.1587
#      300      299.964 +- 0.0613     483.992   0.6198  0.1791 0.1391
#     1000      433.537 +- 0.0919     652.578   0.6643  0.1530 0.1241
#     3000      582.019 +- 0.127      835.057   0.6970  0.1340 0.1122
#    10000      776.638 +- 0.173      1068.97   0.7265  0.1198 0.1026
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

**Open point.** The often-quoted `28 α⁴ ln²(s/m_e²) ln(s/m_μ²) /
(27 π m_μ²)` equals the form above for `m_e = m_μ` only. Otherwise ours
is larger by `(14/27 A² l + 28/27 A l²) α⁴/(π m_μ²)`, terms that are
leading-log themselves. No source fixing the A-dependent terms was
found, so treat them as unverified. The three gates do not depend on
the choice: σ divided by either form rises monotonically. Read σ/σ_LL
as a trend, not as a number.
