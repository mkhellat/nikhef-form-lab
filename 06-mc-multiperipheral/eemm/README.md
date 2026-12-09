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
`Ebeam = 150` (ee.tex:63, 299822.63 ± 284 pb) is reproduced to 1e-4,
the size of our newer ħc and muon mass.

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
`--acc X`. `--seed N` (1 to 2147483562; 0 is rejected) seeds the
`kinc2` `ranf` once before `vegas`, so the stream is reproducible.
Without `--seed` the fixed default stream is used and the `make check`
numbers are unchanged. The 119.555 nb gate applies only to the
reference configuration; any other run prints `# no reference gate`.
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

`check-cuts` is a Makefile target only. CI and CTest do not run it;
they run just the uncut `eemm_vegas` gates.
