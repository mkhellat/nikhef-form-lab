#!/usr/bin/env python3
"""
Next-to-leading-log (NLL) law of the uncut pi0 two-photon cross section
(issue #116).

WHAT IS COMPUTED
----------------
pi0_ww_law.py section 5 shows the uncut sigma(e+e- -> e+e- pi0) of
kinc2-driver/xsec_pi0_vegas.c approaching its leading-log (LL) law only
slowly: MC/LL = 0.486 at 1 GeV, 0.898 at 1e6 GeV.  In raw/2s units the
LL law is pi^2 V with
    V = A^2 Lam + 3 A Lam^2 + (5/3) Lam^3,
    A = ln(M^2/me^2),  Lam = ln(s/M^2),  M = m_pi0.
This script derives the next terms, one power of log down:

    sigma_raw/pi^2 = V + N + (A, Lam, 1 terms) + O(M^2/s),
    N = -(3/2) A^2 - 8 A Lam - 6 Lam^2,

and checks N against VEGAS runs in which m_e (hence A) is varied.

THE DERIVATION (face counting)
------------------------------
In the log variables l_i = ln(Q_i^2/me^2) and u_i = ln(1/x_i) (x_i the
energy fraction of photon i) the integrand is flat: density 1 per unit
V, i.e. pi^2 in raw units.  The allowed region is the polytope
    u_i >= 0,  l_i >= -2 u_i  (Q^2_min = me^2 x^2),
    u1 + u2 = ln(s/me^2) - max(A, l1, l2)   (W^2 = M^2),
whose volume is V (pi0_ww_law.py section 1).  The exact one-photon
flux differs from density 1 only within O(1) of two faces:
  - the face x_i -> 1 (u_i = 0): the splitting function gives density
    (1 + (1-x)^2)/2, and  Int_0^1 dx/x [(1+(1-x)^2)/2 - 1] = -3/4;
  - the face Q_i^2 -> Q^2_min (l_i = -2 u_i): the improved-WW term
    -2 me^2 x^2/Q^4 makes the density 1 - Q^2_min/Q^2, and
    Int_0^inf dy (-e^-y) = -1.
Integrated across the face, each deficit is a constant; what is left
is the face's area, a quadratic polynomial in the logs: an NLL term.
With area F_x of the face u1 = 0 (projected on l1, l2) and F_Q of the
face l1 = -2 u1 (projected on l2, u1), two photons give
    N = 2 (-3/4) F_x + 2 (-1) F_Q,
    F_x = A^2 + 4 A Lam + 2 Lam^2,   F_Q = A Lam + (3/2) Lam^2.
The A^2 term is pure splitting function.  The same counting gave the
-(3/2) T^2 of the angle-cut plateau (issue #115, pi0_plateau.py),
where the Q^2_min face is absent because the angle cut keeps
Q^2 >> me^2.
What does NOT enter at NLL: the virtual-photon (gamma* gamma* -> pi0)
dependence and the off-shell kinematics.  They smooth the edges of the
region rather than move a face: the boundary x1 x2 s = M^2 + |k1T +
k2T|^2 differs from max(M^2, Q1^2, Q2^2) only within O(1) of the lines
l_i = A and l1 = l2 (the azimuthal average of ln|k1T + k2T|^2 is
exactly ln max(Q1^2, Q2^2)).  A shift that is O(1) only near a line
costs one more power of log: those are next-to-next-to-leading (NNLL)
terms, linear in A and Lam.  The same holds for the (1-x) in
Q^2_min = me^2 x^2/(1-x) and the x -> 1 form of the non-log term
(edges where two faces meet).  The NNLL terms are measured here, not
derived.

WHAT IS CHECKED (PASS/FAIL per line, exit status 1 on any FAIL)
  1. sympy: the two per-photon constants (-3/4, -1); the face areas of
     the uncut and |t|<M^2 polytopes by direct integration; the NLL
     polynomials.  The uncut areas are checked again on an independent
     midpoint grid, as the derivative of the volume with respect to a
     shift of the face (relative difference < 1e-3).
  2. The method on an exact integral: the improved-WW equivalent-photon
     integral of pi0_ww_law.py section 4 (|t| < M^2, on-shell vertex),
     evaluated for 4 values of A and 5 of Lam and fitted with a free
     quadratic, must give the face-counting NLL of its own polytope,
     -(3/2) A^2 - 5 A Lam - 2 Lam^2, within 0.01.
  3. VEGAS with m_e varied (A = 6.55 ... 34.2, 8 values; sqrt(s) on a
     half-decade grid from 1 GeV; data embedded below): a free fit of
     sigma_raw/pi^2 - V to the six terms A^2, A Lam, Lam^2, A, Lam, 1
     must return -3/2, -8, -6 within max(5 sd, 0.3 %) for every fit
     range Lam >= 8.6, 10.9, 13.2, 15.5 (sqrt(s) >= 10 ... 316 GeV),
     with chi^2/ndf < 1.5; adding A^3 must give zero; freeing the LL
     terms too must return 1, 3, 5/3 within 0.5 %.  With N fixed, the
     NNLL fit (A, Lam, 1) must have chi^2/ndf < 1.5.
  4. The MC/LL table of pi0_ww_law.py section 5 (nominal m_e): MC over
     LL + N within 0.6 % at every sqrt(s) >= 10 GeV (LL alone is
     30 % off), and within 0.1 % with the fitted NNLL terms added.

HOW TO RUN (numpy, sympy, mpmath; about 15 s):
    python3 scripts/pi0_nll.py

VEGAS DATA: xsec_pi0_vegas (uncut, pickin_corrected, pi0_corrected),
1e6 calls x 10 iterations, one run per m_e over the grid
    ./xsec_pi0_vegas --me ME --lo 1 --hi HI --n N --calls 1000000
where sqrt(s)_k = 10^(k/2) GeV, k = 0 .. N-1, with the default seed
and with --seed 4242; the embedded values are the inverse-variance
means of the two (their differences have rms 0.82 of the combined
sd over the 84 points).  Double precision: runs are used only for
sqrt(s)/m_e <= 2.1e9, the range already validated at the nominal m_e
(pickin_corrected, issue #125); the rows beyond it (up to 2e10) are
printed for information and agree with the fit as well.
"""
import math
import sys

import numpy as np
import sympy as sp
from mpmath import mp, mpf, quad, exp as mexp, expm1 as mexpm1, log as mlog

failures = []


def check(name, ok, detail=""):
    """Print one PASS/FAIL line and remember failures."""
    print("  [%s] %s%s" % ("PASS" if ok else "FAIL", name,
                           ("  (" + detail + ")") if detail else ""))
    if not ok:
        failures.append(name)


M = 0.135                      # pi0 mass, GeV (as in the driver)
ME0 = 0.000511                 # nominal electron mass, GeV
PI2 = math.pi ** 2             # LL constant in raw/2s units (pi0_plateau.py)

# ------------------------------------------------ 1. face counting (sympy)
print("1. Face counting: per-photon constants and face areas (sympy)")
x, y = sp.symbols('x y', positive=True)
c_x = sp.integrate(((1 + (1 - x) ** 2) / 2 - 1) / x, (x, 0, 1))
c_q = sp.integrate(-sp.exp(-y), (y, 0, sp.oo))
check("x -> 1 face: Int dx/x [(1+(1-x)^2)/2 - 1] = -3/4", c_x == sp.Rational(-3, 4))
check("Q^2_min face: Int dy [(1 - e^-y) - 1] = -1", c_q == -1)

A, Lam = sp.symbols('A Lambda', positive=True)
l1, l2, u = sp.symbols('l1 l2 u', real=True)
S = A + Lam                                    # ln(s/me^2)
# Uncut.  Face u1 = 0 in (l1, l2): l1 >= 0, u2 = S - max(A,l1,l2) >= 0,
# l2 >= -2 u2.  Pieces: max = A; max = l1 (l2 <= l1); max = l2 (l1 <= l2).
Fx_unc = sp.expand(A * (A + 2 * Lam)
                   + sp.integrate(l1 + 2 * (S - l1), (l1, A, S))
                   + sp.integrate(l2, (l2, A, S)))
# Face l1 = -2 u1 in (l2, u1): u2 = S - max(A, l2) - u1 >= 0, l2 >= -2 u2.
Fq_unc = sp.expand(sp.integrate(A + 2 * (Lam - u), (u, 0, Lam))
                   + sp.integrate(S - l2, (l2, A, S)))
# |t| < M^2 (l_i <= A): only the max = A pieces.
Fx_cut = sp.expand(A * (A + 2 * Lam))
Fq_cut = sp.expand(sp.integrate(A + 2 * (Lam - u), (u, 0, Lam)))
N_unc = sp.expand(2 * c_x * Fx_unc + 2 * c_q * Fq_unc)
N_cut = sp.expand(2 * c_x * Fx_cut + 2 * c_q * Fq_cut)
check("uncut F_x = A^2 + 4 A L + 2 L^2",
      sp.expand(Fx_unc - (A**2 + 4*A*Lam + 2*Lam**2)) == 0, str(Fx_unc))
check("uncut F_Q = A L + 3/2 L^2",
      sp.expand(Fq_unc - (A*Lam + sp.Rational(3, 2)*Lam**2)) == 0, str(Fq_unc))
check("uncut NLL = -3/2 A^2 - 8 A L - 6 L^2",
      sp.expand(N_unc - (-sp.Rational(3, 2)*A**2 - 8*A*Lam - 6*Lam**2)) == 0)
check("|t|<M^2 NLL = -3/2 A^2 - 5 A L - 2 L^2",
      sp.expand(N_cut - (-sp.Rational(3, 2)*A**2 - 5*A*Lam - 2*Lam**2)) == 0)


def vol_grid(Ls, Av, du=0.0, dl=0.0, n=2001):
    """Uncut volume on a midpoint (l1, l2) grid, exact in u1, with the
    face u1 = 0 moved to u1 = du and the face l1 = -2 u1 to l1 = -2 u1 + dl
    (cf. pi0_ww_law.py section 3).  -dV/d(du) = F_x, -dV/d(dl) = F_Q."""
    lmin = -2.0 * Ls - 1.0
    h = (Ls - lmin) / n
    g = lmin + h * (np.arange(n) + 0.5)
    L1, L2 = np.meshgrid(g, g, indexing='ij')
    R = Ls - np.maximum(Av, np.maximum(L1, L2))
    lo1 = np.maximum(du, (dl - L1) / 2)
    length = R - lo1 - np.maximum(0.0, -L2 / 2)
    return float(np.sum(np.maximum(0.0, length)) * h * h)


Fx_f = sp.lambdify((A, Lam), Fx_unc, 'math')
Fq_f = sp.lambdify((A, Lam), Fq_unc, 'math')
worst = 0.0
for Av, Lv in ((11.15, 8.0), (20.0, 15.0)):
    d = 0.02
    fx = -(vol_grid(Av + Lv, Av, du=d) - vol_grid(Av + Lv, Av, du=-d)) / (2 * d)
    fq = -(vol_grid(Av + Lv, Av, dl=d) - vol_grid(Av + Lv, Av, dl=-d)) / (2 * d)
    for num, ex in ((fx, Fx_f(Av, Lv)), (fq, Fq_f(Av, Lv))):
        worst = max(worst, abs(num / ex - 1))
    print("     A=%5.2f L=%5.2f  F_x grid %9.3f closed %9.3f"
          "   F_Q grid %8.3f closed %8.3f"
          % (Av, Lv, fx, Fx_f(Av, Lv), fq, Fq_f(Av, Lv)))
check("face areas = -dV/d(shift) on a grid, within 1e-3", worst < 1e-3,
      "worst %.1e" % worst)

# ------------------------------------------------ 2. the method on the EPA
print("2. Face counting on the exact EPA integral (|t| < M^2), A and L varied")
mp.dps = 20


def flux_log(uu, Av):
    """(pi x/alpha) n(x), x = e^-u: the improved-WW flux of pi0_ww_law.py
    section 4 with Q2max = M^2, Q2min = me^2 x^2/(1-x), me^2/M^2 = e^-A;
    normalised to A + 2u + ... at small x."""
    omx = -mexpm1(-uu)
    lr = Av + 2 * uu + mlog(omx)                  # ln(Q2max/Q2min)
    if lr <= 0:
        return mpf(0)
    return ((1 + omx ** 2) * lr - 2 * omx * (1 - mexp(-lr))) / 2


def epa_volume(Av, Lv):
    """sigma_EPA/(8 alpha^2 Gam/M^3) = Int_0^L du f(u) f(L-u)."""
    Av, Lv = mpf(Av), mpf(Lv)
    pts = sorted({mpf(0), mpf('0.01'), mpf(1), Lv / 2, Lv - 1, Lv - mpf('0.01'), Lv})
    return quad(lambda uu: flux_log(uu, Av) * flux_log(Lv - uu, Av), pts)


rows = []
for Av in (6.55, 11.15, 20.36, 29.57):
    for Lv in (10.0, 15.0, 20.0, 27.0, 35.0):
        vc = Av * Av * Lv + 2 * Av * Lv * Lv + 2.0 / 3.0 * Lv ** 3
        rows.append((Av, Lv, float(epa_volume(Av, Lv)) - vc))
ea, el, ey = np.array(rows).T
X = np.array([ea * ea, ea * el, el * el, ea, el, ea * 0 + 1]).T
ec = np.linalg.lstsq(X, ey, rcond=None)[0]
print("     EPA - V_cut = %.4f A^2 %+.4f A L %+.4f L^2 %+.3f A %+.3f L %+.2f"
      % tuple(ec))
check("EPA NLL = -3/2 A^2 - 5 A L - 2 L^2 within 0.01",
      max(abs(ec[0] + 1.5), abs(ec[1] + 5), abs(ec[2] + 2)) < 0.01,
      "%.4f %.4f %.4f" % tuple(ec[:3]))

# ------------------------------------------------ 3. VEGAS with m_e varied
print("3. VEGAS, uncut, with m_e varied: fit of sigma_raw/pi^2 - V")
# m_e (GeV) -> [(sigma_raw, sd)] at sqrt(s) = 10^(k/2) GeV, k = 0, 1, ...
# (see VEGAS DATA in the docstring; mean of two seeds, 1e6 x 10 each).
VEGAS_ME = {
    0.00511: [(2483.013, 0.0627), (8292.574, 0.243), (18881.91, 0.606),
        (35422.6, 1.2), (59099.97, 2.07), (91125.77, 3.25), (132693.6, 4.83),
        (185030.5, 6.82), (249311, 9.26), (326775.8, 12.2), (418552.8, 15.8),
        (525944.9, 19.9), (650119.8, 24.7)],
    0.0016159238842599999: [(3842.501, 0.0969), (11613.88, 0.339),
        (24923.52, 0.799), (44915.38, 1.52), (72766.44, 2.54),
        (109690.9, 3.9), (156878.9, 5.69), (215560.8, 7.92),
        (286907.2, 10.6), (372163.8, 13.8), (472448.3, 17.8), (589078, 22.2),
        (723210.1, 27.3)],
    0.000511: [(5473.98, 0.137), (15440, 0.449), (31709.69, 1.01),
        (55393.58, 1.86), (87659.15, 3.06), (129723.5, 4.61),
        (182772.5, 6.62), (248040.3, 9.12), (326693.8, 12.1),
        (419983.7, 15.6), (529016.4, 19.8), (655124.1, 24.6),
        (799454.5, 30.1)],
    5.11e-05: [(9552.254, 0.237), (24605.96, 0.714), (47514.89, 1.51),
        (79305.8, 2.66), (121122.9, 4.21), (174190.5, 6.18),
        (239684.3, 8.66), (318846.2, 11.7), (412838, 15.2), (522917.6, 19.3),
        (650165.5, 24.3), (795955.3, 29.8), (961405.1, 36.1)],
    5.11e-06: [(14717.53, 0.366), (35790.04, 1.04), (66297.16, 2.11),
        (107158.4, 3.6), (159490.9, 5.55), (224526.2, 7.99), (303428.5, 11),
        (397447.5, 14.6), (507743.3, 18.7), (635576.8, 23.5),
        (781999.8, 29.2)],
    5.11e-07: [(20969.83, 0.523), (48992.22, 1.43), (88056.7, 2.81),
        (138951.5, 4.67), (202762.8, 7.05), (280730, 9.97), (374005.2, 13.5),
        (483844.7, 17.7), (611409.3, 22.6)],
    5.11e-08: [(28309.12, 0.707), (64212.5, 1.88), (112793.5, 3.6),
        (174684.9, 5.88), (250938.6, 8.73), (342801.7, 12.2),
        (451413.4, 16.3)],
    5.11e-09: [(36735.43, 0.926), (81450.9, 2.39), (140507.5, 4.49),
        (214358.5, 7.21), (304018.8, 10.6)],
}
ENVELOPE = 2.1e9               # max sqrt(s)/m_e used in the fits

data = []                      # (A, Lam, sigma/pi^2, sd/pi^2, sqrt(s)/m_e)
for mev, pts in VEGAS_ME.items():
    for k, (sig, sd) in enumerate(pts):
        sq = 10.0 ** (k / 2)
        data.append((math.log(M * M / mev ** 2), math.log(sq * sq / M ** 2),
                     sig / PI2, sd / PI2, sq / mev))
data = np.array(data)


def V_ll(a, l):
    return a * a * l + 3 * a * l * l + 5.0 / 3.0 * l ** 3


def N_nll(a, l):
    return -1.5 * a * a - 8 * a * l - 6 * l * l


BASIS = {'A^3': lambda a, l: a ** 3, 'A^2L': lambda a, l: a * a * l,
         'AL^2': lambda a, l: a * l * l, 'L^3': lambda a, l: l ** 3,
         'A^2': lambda a, l: a * a, 'AL': lambda a, l: a * l,
         'L^2': lambda a, l: l * l, 'A': lambda a, l: a,
         'L': lambda a, l: l, '1': lambda a, l: 0 * a + 1}


def wfit(names, lmin, subtract):
    """Weighted least squares of y - subtract(A, L) on the named terms,
    rows with Lam >= lmin inside the double-precision envelope.
    Returns (coefficients, sd, chi2, ndf)."""
    m = (data[:, 1] >= lmin - 1e-9) & (data[:, 4] <= ENVELOPE)
    a, l, yv, e = data[m, 0], data[m, 1], data[m, 2], data[m, 3]
    yy = yv - subtract(a, l)
    Xm = np.array([BASIS[nm](a, l) for nm in names]).T / e[:, None]
    c = np.linalg.lstsq(Xm, yy / e, rcond=None)[0]
    r = yy / e - Xm @ c
    sdv = np.sqrt(np.diag(np.linalg.inv(Xm.T @ Xm)))
    return c, sdv, float(r @ r), len(yy) - len(names)


SIX = ['A^2', 'AL', 'L^2', 'A', 'L', '1']
PRED = (-1.5, -8.0, -6.0)
print("     %6s %4s %10s %18s %18s %18s %8s"
      % ("L>=", "n", "chi2/ndf", "A^2 (-3/2)", "A L (-8)", "L^2 (-6)", "A,L,1"))
for lmin in (8.6, 10.9, 13.2, 15.5):
    c, sdv, chi2, ndf = wfit(SIX, lmin, V_ll)
    print("     %6.1f %4d %10s %9.4f(%.4f) %9.4f(%.4f) %9.4f(%.4f)  %.2f %.2f %.1f"
          % (lmin, ndf + 6, "%.1f/%d" % (chi2, ndf), c[0], sdv[0], c[1], sdv[1],
             c[2], sdv[2], c[3], c[4], c[5]))
    ok = all(abs(c[i] - PRED[i]) < max(5 * sdv[i], 3e-3 * abs(PRED[i]))
             for i in range(3))
    check("L >= %.1f: NLL = -3/2, -8, -6 within max(5 sd, 0.3 %%), chi2/ndf < 1.5"
          % lmin, ok and chi2 / ndf < 1.5)

c, sdv, chi2, ndf = wfit(['A^3'] + SIX, 10.9, V_ll)
check("no A^3 term (L >= 10.9)", abs(c[0]) < 5 * sdv[0] + 1e-3,
      "%.5f +- %.5f" % (c[0], sdv[0]))
c, sdv, chi2, ndf = wfit(['A^2L', 'AL^2', 'L^3'] + SIX, 10.9, lambda a, l: 0 * a)
check("LL free: 1, 3, 5/3 within 0.5 % (L >= 10.9)",
      all(abs(c[i] / t - 1) < 5e-3 for i, t in enumerate((1, 3, 5 / 3))),
      "%.4f %.4f %.4f" % tuple(c[:3]))
print("     NNLL with N fixed:  sigma/pi^2 - V - N = dA A + dL L + d0")
for lmin in (10.9, 13.2, 15.5):
    c, sdv, chi2, ndf = wfit(['A', 'L', '1'], lmin,
                             lambda a, l: V_ll(a, l) + N_nll(a, l))
    print("       L >= %4.1f  chi2/ndf %5.1f/%d  dA = %.3f(%.3f)  dL = %.3f(%.3f)"
          "  d0 = %.2f(%.2f)" % (lmin, chi2, ndf, c[0], sdv[0], c[1], sdv[1],
                                 c[2], sdv[2]))
    if lmin == 10.9:
        check("N fixed: NNLL fit chi2/ndf < 1.5 (L >= 10.9)", chi2 / ndf < 1.5)
# Quoted NNLL (spread over fit ranges and the two seeds): dA = 2.80(3),
# dL = -7.55(8), d0 = 30.0(15).
DA, DL, D0 = 2.80, -7.55, 30.0
m_out = data[:, 4] > ENVELOPE
if m_out.any():
    res = (data[m_out, 2] - V_ll(data[m_out, 0], data[m_out, 1])
           - N_nll(data[m_out, 0], data[m_out, 1])
           - (DA * data[m_out, 0] + DL * data[m_out, 1] + D0))
    print("     rows beyond sqrt(s)/m_e = 2.1e9 (not fitted): residual / sd ="
          + " ".join(" %+.1f" % v for v in res / data[m_out, 3]))

# ------------------------------------------------ 4. the MC/LL table
print("4. MC vs LL vs LL+NLL (nominal m_e), pinned values of pi0_ww_law.py s.5")
# Same numbers as VEGAS_UNCUT in pi0_ww_law.py (200k x 10, default seed).
VEGAS_UNCUT = [(1, 5.473354e3), (3, 1.485277e4), (10, 3.170762e4),
               (30, 5.412344e4), (100, 8.765146e4), (300, 1.275503e5),
               (1000, 1.827511e5), (1e4, 3.266389e5), (1e5, 5.289560e5),
               (1e6, 7.993383e5)]
A0 = math.log(M * M / ME0 ** 2)
print("     %8s %6s %10s %10s %10s %10s %7s %8s %8s"
      % ("sqrt(s)", "Lambda", "MC/pi^2", "LL", "LL+NLL", "+NNLL", "MC/LL",
         "/LL+NLL", "/+NNLL"))
w_ll = w_n = w_nn = 0.0
for sq, v in VEGAS_UNCUT:
    lv = math.log(sq * sq / M ** 2)
    yv = v / PI2
    ll = V_ll(A0, lv)
    n1 = ll + N_nll(A0, lv)
    n2 = n1 + DA * A0 + DL * lv + D0
    print("     %8g %6.2f %10.1f %10.1f %10.1f %10.1f %7.3f %8.4f %8.4f"
          % (sq, lv, yv, ll, n1, n2, yv / ll, yv / n1, yv / n2))
    if sq >= 10:
        w_ll = max(w_ll, abs(yv / ll - 1))
        w_n = max(w_n, abs(yv / n1 - 1))
        w_nn = max(w_nn, abs(yv / n2 - 1))
check("sqrt(s) >= 10 GeV: |MC/(LL+NLL) - 1| < 0.6 %%  (LL alone: %.0f %%)"
      % (100 * w_ll), w_n < 6e-3, "worst %.2f %%" % (100 * w_n))
check("sqrt(s) >= 10 GeV: |MC/(LL+NLL+NNLL) - 1| < 0.1 %", w_nn < 1e-3,
      "worst %.3f %%" % (100 * w_nn))
print("     (At 1 and 3 GeV the M^2/s power corrections, absent from the log")
print("      series, still show: +4 % and +0.3 % after NNLL.)")
print("     Large-Lam form: MC/LL = 1 - (18/5)/Lam + ((42/25) A + (3/5) dL)/Lam^2"
      " + O(Lam^-3)")

print()
if failures:
    print("FAIL: %d check(s) failed: %s" % (len(failures), "; ".join(failures)))
    sys.exit(1)
print("PASS: NLL coefficients -3/2 A^2 - 8 A L - 6 L^2 derived and measured.")
