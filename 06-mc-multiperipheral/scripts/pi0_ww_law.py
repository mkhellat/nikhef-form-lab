#!/usr/bin/env python3
"""
Closed-form leading-log (LL) law for sigma(e+e- -> e+e- pi0) and its
equivalent-photon (Weizsaecker-Williams, "WW") cross-check.

WHAT IS COMPUTED
----------------
The merged Monte Carlo driver kinc2-driver/xsec_pi0_vegas.c integrates
dj * |M|^2 / (2 s) over the 2->3 phase space of e-e+ -> e-e+ pi0 for a
pointlike pi0-gamma-gamma vertex. This script reproduces, from pencil-
and-paper formulas, the s-dependence that driver measures.

Why a closed form exists: the integrand is FLAT in the logarithmic
variables ln|t1|, ln|t2|, ln s2 (pi0.c has no form factor, Vermaseren
Nucl. Phys. B229 (1983) p.352 "pointlike vertex"; the Jacobian
pickin.c:187 and the flux 1/(2s) remove the s^2 of |M|^2, leaving
dt1/t1 dt2/t2 ds2/s2).  So sigma = (constant) x V, where V is just the
VOLUME of the allowed region in those log variables.  With
    M = m_pi0,  A = ln(M^2/me^2),  Lam = ln(s/M^2):

    |t1|,|t2| < M^2   V = A^2 Lam + 2 A Lam^2 + (2/3) Lam^3
    uncut             V = A^2 Lam + 3 A Lam^2 + (5/3) Lam^3
    |t1|,|t2| >= t0   V = B^2 Lam +   B Lam^2 +   Lam^3/3,  B=ln(M^2/t0)

See notes/topic5-s-scaling-pi0.md, section "The integrated law, resolved
(2026-11)" (Steps 1-3) for the derivation and the status of this evidence.
This script turns the previously scratch-only checks into a repo script.

WHAT THE SCRIPT DOES (each part prints PASS/FAIL; exit status 1 on any FAIL)
  1. sympy: integrate the three polytopes and assert the closed forms.
  2. effective power p = 1 + dlnV/dLam and its asymptote p -> 1 + 3/Lam.
  3. numerical cross-check: brute-force integration of the uncut region
     (a 2D grid, numpy) against the closed form at a few sqrt(s).
  4. exact equivalent-photon integral (narrow resonance, exact photon
     flux with Q2min = me^2 x^2/(1-x)) for |t| < M^2, compared with the
     pinned VEGAS numbers: the ratio kinc2/EPA must lie in [0.94, 1] and
     rise toward 1 (issue #80: with g^2 = 64 pi Gam/M^3, not eee.c's
     32 pi Gam/M^3, and the (2 pi)^-5 eee.c omits, kinc2 IS absolute).
  5. the MC/LL table of the notes (Step 3), with local powers p_MC, p_LL.

HOW TO RUN (pure Python, no build step; needs sympy, mpmath, numpy):
    python3 scripts/pi0_ww_law.py

VEGAS DATA: the numbers embedded below come from runs of
    xsec_pi0_vegas   (default: uncut;  --tmax 0.018225 for |t| < M^2),
200k calls x 10 iterations, in the driver's "raw/2s" units
(sigma_raw).  They can be regenerated with
    make -C kinc2-driver xsec_pi0_vegas && ./xsec_pi0_vegas --lo 1 --hi 1000
"""
import math
import sys

import numpy as np
import sympy as sp
from mpmath import mp, mpf, quad, log as mlog, pi as mpi

failures = []


def check(name, ok, detail=""):
    """Print one PASS/FAIL line and remember failures."""
    print("  [%s] %s%s" % ("PASS" if ok else "FAIL", name,
                           ("  (" + detail + ")") if detail else ""))
    if not ok:
        failures.append(name)


# ---------------------------------------------------------------- constants
me, M = 0.000511, 0.135            # electron and pi0 mass, GeV (as in the driver)
Gam = 7.8e-9                       # Gamma(pi0 -> gamma gamma), GeV
alpha = 1 / 137.0368
A_num = math.log(M**2 / me**2)     # ln(M^2/me^2) ~ 11.15

# ------------------------------------------------- 1. sympy closed forms
print("1. Leading-log volumes (sympy)")
A, Lam, B = sp.symbols('A Lambda B', positive=True)
u, w, l2 = sp.symbols('u w l2', real=True)
# Log variables: l_i = ln(Q_i^2/me^2), u_i = -ln x_i (photon energy
# fraction x_i), u1 + u2 = ln s - max(A, l1, l2)  [pi0 mass condition],
# and l_i >= -2 u_i  [Q2min = me^2 x_i^2].  V = volume of (l1, l2, u1).

# (a) |t1|,|t2| < M^2 : l_i <= A, each photon's log range is A + 2 u_i.
V_cut = sp.expand(sp.integrate((A + 2*u) * (A + 2*(Lam - u)), (u, 0, Lam)))

# (b) uncut: add the regions where one l_i exceeds A.  Say l1 = A + w is
# the largest (w in [0, Lam]); then u1+u2 = R = Lam - w with u1 >= 0 and
# u2 >= max(0, -l2/2).  Integrate l2 < l1: for l2 in [-2R, 0] the length
# is R + l2/2, for l2 in [0, l1] it is R.  l2 > l1 is the mirror image.
R = Lam - w
l1v = A + w
W_l1 = sp.integrate(R + l2/2, (l2, -2*R, 0)) + sp.integrate(R, (l2, 0, l1v))
V_uncut = sp.expand(V_cut + 2*sp.integrate(W_l1, (w, 0, Lam)))

# (c) fixed t0: |t_i| >= t0 means l_i >= c = A - B.  Both l_i in [c, A]
# gives area B^2 and u1+u2 = Lam; if l1 = A + w is largest, l2 in [c, l1]
# has length R = Lam - w.
V_t0 = sp.expand(B**2 * Lam + 2*sp.integrate(R * ((A + w) - (A - B)), (w, 0, Lam)))

target_cut = A**2*Lam + 2*A*Lam**2 + sp.Rational(2, 3)*Lam**3
target_unc = A**2*Lam + 3*A*Lam**2 + sp.Rational(5, 3)*Lam**3
target_t0 = B**2*Lam + B*Lam**2 + Lam**3/3
check("V(|t|<M^2) = A^2 L + 2 A L^2 + 2/3 L^3", sp.expand(V_cut - target_cut) == 0)
check("V(uncut)   = A^2 L + 3 A L^2 + 5/3 L^3", sp.expand(V_uncut - target_unc) == 0)
check("V(t0)      = B^2 L +   B L^2 +   L^3/3 ", sp.expand(V_t0 - target_t0) == 0)

# ------------------------------------------------- 2. effective power
print("2. Effective power p = 1 + dlnV/dLam  (raw_avg ~ s*sigma, V ~ sigma)")
for name, V in (("uncut", target_unc), ("|t|<M^2", target_cut), ("t0", target_t0)):
    p = 1 + sp.diff(V, Lam) / V
    lim = sp.limit((p - 1) * Lam, Lam, sp.oo)
    check("%-8s Lam*(p-1) -> 3  [p -> 1 + 3/Lam]" % name, lim == 3, "limit = %s" % lim)

# ------------------------------------------------- 3. numerical polytope check
print("3. Brute-force polytope integration of the uncut region vs closed form")


def V_uncut_grid(Lsv, Av, n=3001):
    """Integrate length(u1) over a (l1,l2) midpoint grid; no closed form used.
    Length = max(0, hi - lo), lo = max(0,-l1/2), hi = Rr - max(0,-l2/2),
    Rr = Ls - max(A,l1,l2), with Ls = ln(s/me^2)."""
    lmin = -2.0 * Lsv                    # u_i <= Ls, so l_i >= -2 Ls
    h = (Lsv - lmin) / n
    g = lmin + h * (np.arange(n) + 0.5)
    L1, L2 = np.meshgrid(g, g, indexing='ij')
    Rr = Lsv - np.maximum(Av, np.maximum(L1, L2))
    length = Rr - np.maximum(0.0, -L1/2) - np.maximum(0.0, -L2/2)
    return float(np.sum(np.maximum(0.0, length)) * h * h)


closed = sp.lambdify((A, Lam), target_unc, 'math')
worst = 0.0
for sq in (1.0, 10.0, 100.0, 1.0e4):
    Lam_v = math.log(sq**2 / M**2)
    Ls_v = math.log(sq**2 / me**2)
    vn = V_uncut_grid(Ls_v, A_num)
    vc = closed(A_num, Lam_v)
    worst = max(worst, abs(vn / vc - 1))
    print("     sqrt(s)=%7g GeV  grid=%.6e  closed=%.6e  rel.diff=%.1e"
          % (sq, vn, vc, vn / vc - 1))
check("grid vs closed form within 1e-3 (4 energies)", worst < 1e-3,
      "worst %.1e" % worst)

# ------------------------------------------------- 4. exact EPA ratio
print("4. Exact equivalent-photon integral, |t|<M^2, vs pinned VEGAS values")
mp.dps = 20
mme, mM, mG, ma = mpf(me), mpf(M), mpf(Gam), 1 / mpf('137.0368')


def flux(x):
    """Photon spectrum n(x) with Q2max = M^2, Q2min = me^2 x^2/(1-x)."""
    q2min = mme**2 * x**2 / (1 - x)
    q2max = mM**2
    if q2min >= q2max:
        return mpf(0)
    return ma / (2*mpi*x) * ((1 + (1 - x)**2) * mlog(q2max / q2min)
                             - 2*(1 - x) * (1 - q2min / q2max))


def sigma_epa(s):
    """sigma = 8 pi^2 Gam/(M s) Int dx1/x1 n(x1) n(tau/x1), tau = M^2/s."""
    tau = mM**2 / s
    Lmax = mlog(1 / tau)
    f = lambda uu: flux(mp.e**(-uu)) * flux(tau * mp.e**uu)   # dx1/x1 = du
    return mp.re(8*mpi**2*mG/(mM*s) * quad(f, [0, Lmax/4, Lmax/2, 3*Lmax/4, Lmax]))


# sigma_raw (raw/2s units) from `xsec_pi0_vegas --tmax 0.018225` (|t| < M^2),
# one sqrt(s) per run, re-pinned 2026-12 with the issue #82 part4 erratum
# (pi0_corrected; shifts below 0.01 %, i.e. within the VEGAS error).
VEGAS_CUT_M2 = {1: 4.552535e3, 3: 1.131871e4, 10: 2.246939e4, 30: 3.641200e4,
                100: 5.627118e4, 300: 7.906650e4, 1000: 1.096272e5}
# raw/2s -> physical units (issue #80): K = g2 e^4/4/(2 pi)^5, with
#   g2 = 64 pi Gam/M^3  from Gam = g2 M^3/(64 pi) for the amplitude
#        g eps(e1,k1,e2,k2), photon-pol sum g2 M^4/2, identical-photon 1/2,
#        2-body phase space 1/(8 pi) (Bernstein & Holstein, Rev. Mod. Phys.
#        85 (2013) 49, eq. (71) with g = alpha/(pi F_pi));  kinc2's eee.c:21
#        uses 32 pi Gam/M^3, i.e. drops the identical-photon 1/2: that is
#        the whole factor 2 of the old ratio ~0.49;
#   1/4  the unpolarised e+e- spin average (pi0.c sums over all spins);
#   (2 pi)^-5  which eee.c's overallconstant omits: orient()'s dj is the
#        bare Int prod d^3p/(2E) delta^4 (checked: Int dj = R3 to 4e-5).
GEV2_TO_PB = mpf('0.3893794e9')
g2 = mG * 64 * mpi / mM**3
K = g2 * (4*mpi*ma)**2 / 4 / (2*mpi)**5
ratios = []
print("     %7s %12s %12s %8s" % ("sqrt(s)", "kinc2 (pb)", "EPA (pb)", "ratio"))
for sq in sorted(VEGAS_CUT_M2):
    mc = VEGAS_CUT_M2[sq] * K
    ep = sigma_epa(mpf(sq)**2)
    ratios.append(float(mc / ep))
    print("     %7g %12.2f %12.2f %8.4f" % (sq, mc * GEV2_TO_PB, ep * GEV2_TO_PB,
                                         ratios[-1]))
check("ratio in [0.94, 1.00] at every energy", all(0.94 <= r <= 1.00 for r in ratios))
check("ratio rises monotonically with sqrt(s) (toward 1)",
      all(b > a_ for a_, b in zip(ratios, ratios[1:])))
print("     (The EPA neglects the Q^2 dependence of gamma* gamma* -> pi0, an")
print("      O(1/Lambda) effect: kinc2/EPA -> 1 as s grows.)")

# ------------------------------------------------- 5. MC/LL table
print("5. MC vs LL, uncut: V = A^2 L + 3 A L^2 + 5/3 L^3, L = ln(s/M^2)")
# sigma_raw (raw/2s) from `xsec_pi0_vegas` uncut, 200k calls x 10 iters,
# one sqrt(s) per run, re-pinned 2026-12 with the issue #82 part4 erratum
# (+0.16 % at 1 GeV, +0.03 % at 10 GeV, within the VEGAS error above),
# and again with pickin_corrected (issue #125: the kinc2 pickin.c:159
# s2 root lost points, so the old pins were low by 0.007 % at 100 GeV,
# 0.10 % at 1 TeV, 0.25 % at 10 TeV, 0.37 % at 1e5 and 0.45 % at 1e6 GeV,
# i.e. 2.5 VEGAS sd at 300 GeV, 7 at 1 TeV, 30 at 1e6 GeV).
VEGAS_UNCUT = [(1, 5.473354e3), (3, 1.485277e4), (10, 3.170762e4),
               (30, 5.412344e4), (100, 8.765146e4), (300, 1.275503e5),
               (1000, 1.827511e5), (1e4, 3.266389e5), (1e5, 5.289560e5),
               (1e6, 7.993383e5)]
# MC/LL uses raw/2s per unit V = sigma_LL/K with sigma_LL = 8 a^2 Gam/M^3 V
# (the EPA leading log, with the corrected K of section 4).  The slow
# rise of MC/LL is the NLL term -3/2 A^2 - 8 A L - 6 L^2, derived and
# checked in pi0_nll.py (issue #116).
norm = 8 * alpha**2 * Gam / M**3 / float(K)
Vu = lambda L: closed(A_num, L)
lam = lambda sq: math.log(sq**2 / M**2)
print("     %9s %8s %12s %12s %7s %7s %7s" % ("sqrt(s)", "Lambda", "MC", "LL",
                                              "MC/LL", "p_MC", "p_LL"))
pm_all, pl_all, ratio_all = [], [], []
for i, (sq, v) in enumerate(VEGAS_UNCUT):
    ll = norm * Vu(lam(sq))
    pm = pl = float('nan')
    if i:
        sq0, v0 = VEGAS_UNCUT[i - 1]
        dl = 2 * math.log(sq / sq0)       # d ln s between rows
        pm = 1 + math.log(v / v0) / dl
        pl = 1 + math.log(Vu(lam(sq)) / Vu(lam(sq0))) / dl
        pm_all.append(pm)
        pl_all.append(pl)
    ratio_all.append(v / ll)
    print("     %9g %8.2f %12.5e %12.5e %7.3f %7.3f %7.3f"
          % (sq, lam(sq), v, ll, v / ll, pm, pl))
check("MC/LL rises monotonically toward 1 (O(1/Lambda) corrections)",
      all(b > a_ for a_, b in zip(ratio_all, ratio_all[1:])) and ratio_all[-1] < 1)
check("p_MC and p_LL both fall monotonically toward 1",
      all(b < a_ for a_, b in zip(pm_all, pm_all[1:]))
      and all(b < a_ for a_, b in zip(pl_all, pl_all[1:])))

print()
if failures:
    print("FAIL: %d check(s) failed: %s" % (len(failures), "; ".join(failures)))
    sys.exit(1)
print("PASS: leading-log volumes, power law and EPA cross-check all hold.")
