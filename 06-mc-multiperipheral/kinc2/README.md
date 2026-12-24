# kinc2 (vendored, third-party)

These files are copied verbatim from `kinc2.tar.gz`, the reference
implementation handed out with uam19 `part5.pdf` and described in

    J.A.M. Vermaseren, Nucl. Phys. B229 (1983) 347-371

They are **not our code** — nothing here was written for this repo. They
are vendored so that the `kinc2-driver/` programs are self-contained,
buildable checks with no dependency on paths outside the repo. Every
other file in `notes/` and `README.md` that cites `pickin.c`, `orient.c`,
`pi0.c`, `gamgam.c`, `peripp.c` etc. quotes line-numbered excerpts from
this exact copy.

## Included subset

| Files | Used by |
|---|---|
| `axolib.h`, `orient.c`, `mapt.c`, `mapw.c`, `mapla.c`, `ipow.c`, `iipow.c`, `ranf.c` | all drivers |
| `pickin.c` | reference only: the drivers link `../kinc2-driver/pickin_corrected.c` (erratum 2 below) |
| `pi0.c` | π⁰ (2→3) drivers (`scan_pi0_scaling`, `check_gram_minors`, `mc_xsec_s_scan`) |
| `gamgam.c`, `peripp.c` | eemm (2→4) driver (`check_eemm_gamgam`) |

## Known erratum 1: `pi0.c:12` (kept verbatim)

`pi0.c:12` has `part4 = -4*tt*la/(tt*tt)`; the correct coefficient is
`-8` (issue #82). Vermaseren's formula (III.2) itself is right: its last
term is $-4\,q_1^2q_2^2\,\varepsilon^{q_1q_2\mu\nu}\varepsilon_{q_1q_2\mu\nu}$,
and the double contraction equals `2*la`, not `la`. The same line is in
`kinc2.tar.gz`. It is not patched here, so this directory stays a
verbatim copy that the line-numbered quotes in `notes/` can rely on.
Our σ drivers link `../kinc2-driver/pi0_corrected.c` instead, and
`make -C ../kinc2-driver check-pi0-trace` and `make -C ../form pi0`
check it.

## Known erratum 2: `pickin.c:159` (kept verbatim)

`pickin.c:158-166` finds the two roots `s2p`, `s2min` of
$t_2s_2^2+bs_2+c=0$ (the $s_2$ limits behind `levi.dd2`). The stable
way picks the formula without cancellation by the sign of $b$, as
lines 114, 214 and 230 do. Line 159 tests `fabs((sl5-b)/sl5) > 0`,
which is always true, so it always computes `sl5-b`. That cancels
wherever $b>0$, i.e. $|t_2|>|t_1|-M^2$, and at large $s$ the wrong
`dd2` makes `orient()` drop points: the π⁰ cross section comes out
0.17 % low at $\sqrt s=10^5\,$GeV with a 30 mrad cut, 1 % at
$10^6\,$GeV (issue #125). The same line is in `kinc2.tar.gz`. The
drivers link `../kinc2-driver/pickin_corrected.c`, this file with
line 159 testing `b < 0` (same line numbers).
`make -C ../kinc2-driver check-pickin-roots` and gate G8 of
`xsec_pi0_vegas --check` guard it.

The full archive (including `eepi.c`, `eemm.c`, `eee.c`, `mgoto2.c`,
`vegas.c`, and the plotting driver code) is not reproduced here —
`eemm.c` itself is only a thin VEGAS callback around `gamgam`+`peripp`;
our driver calls those two directly.
