#!/usr/bin/env python3
"""
The angle-cut plateau of sigma(e+e- -> e+e- pi0) (issue #115).

WHAT IS COMPUTED
----------------
kinc2-driver/xsec_pi0_vegas.c --thmin TH gives a cross section that is
flat in s (sigma_raw ~ 1305 at TH = 30 mrad, 30 GeV to 100 TeV).  The
naive leading-log (LL) estimate pi^2 T^3/3 ~ 1950 is 33 % high.  This
script derives the plateau and accounts for the difference.

Units.  sigma_raw is the driver's integral
    sigma_raw = (1/2s) Int dPhi3 m2,     sigma_pb = sigma_raw * K,
with dPhi3 = prod d^3p/(2E) delta^4 (no (2 pi)^-5), m2 = sum_spins |M|^2
/(g^2 e^4) and K = g^2 e^4/4/(2 pi)^5 = 8 alpha^2 Gam/(pi^2 M^3) for
g^2 = 64 pi Gam/M^3.  The EPA leading log 8 alpha^2 Gam/M^3 * V is
therefore pi^2 V in raw units (the "pi^2" of pi0_ww_law.py section 5).

1. The plateau is a massless limit.  With both leptons at angle >= TH,
   every photon has Q_i^2 = 2 E E_i' (1 - cos th_i) >= E E_i' TH^2,
   which is >> M^2, m_e^2 once sqrt(s) >> 2M/TH.  Setting M = m_e = 0
   leaves a dimensionless integral of a scale-free integrand, so it
   cannot depend on s.  In units E = sqrt(s)/2 = 1 (s = 4), with
   y_i = E_i'/E, c_i = cos th_i (lepton 2 measured from -z), phi the
   azimuth between the leptons, and the pi0 mass shell solved for y2:
       P(TH) = (1/2s)(2 pi/4) Int dy1 dc1 dc2 dphi  y1 y2 m2 / J,
       J  = 4 - 2 y1 (1 - n1.n2) ,   y2 = (4 (1 - y1) - mu^2)/J,
   mu^2 = 4 M^2/s (0 for the plateau).  m2 is the spin-summed trace
   (form/pi0_trace.frm: -64 G4 - 16 t2 G3 - 16 t1 G3' - 8 t1 t2 G2),
   which for massless leptons and W^2 = mu^2 reads
       m2 = 16 [4 eps^2 + t1 t2 (t1 t2/2 + p1.q2 p3.q2 + p2.q1 p5.q1)
               + t1 t2 lam/2] / (t1 t2)^2,
       eps^2 = 4 y1^2 y2^2 sin^2 th1 sin^2 th2 sin^2 phi,
       lam = (q1.q2)^2 - t1 t2,   q1.q2 = (mu^2 - t1 - t2)/2.
   Section 1 checks this m2 against an explicit 40-digit trace.  The
   4-D integral is done by tensor Gauss-Legendre quadrature in
   ln(1 - c_i), ln x1 (x1 = 1 - y1) and phi.  All small differences
   (1 - c, x2, p3.q2, ...) are written so that no digits cancel.

2. Its expansion in T = ln(2/(1 - cos TH)) = -ln sin^2(TH/2):
       P/pi^2 = T^3/3 - (3/2) T^2 + b T + c + O(TH^2),
   with b = 5.6649, c = -6.965 (fitted, not derived).
   - T^3/3 is the LL volume: in u_i = ln(1/x_i) and b_i =
     ln(2/(1 - c_i)) in [0, T] the density is flat (pi^2) on
     0 <= u1, u2 with u1 + u2 = min(b1, b2), i.e. x1 x2 s = max Q_i^2.
     That is the off-shell kinematics of W^2 = x1 x2 s - |k1T + k2T|^2.
     Int db1 db2 min(b1,b2) = T^3/3.
   - -(3/2) T^2 is the photon splitting function: on the face u_i = 0
     (x_i = O(1)) the density is pi^2 (1 + (1-x)^2)/2, not pi^2, and
     Int_0^1 dx/x [(1 + (1-x)^2)/2 - 1] = -3/4.  Each face has area T^2.
   - The other candidates do not enter at T^3 or T^2.  The (1 - x) in
     Q^2_min cancels against the same factor in Q^2_max = (1 - x) s, so
     the angular window is T for every x.  The upper Q^2 limit is the
     edge b_i = 0, where min(b) = 0, so it has zero LL area.  The
     improved-WW non-log term 2 m_e^2 x (1/Q^2max - 1/Q^2min) is an
     electron-mass term, suppressed by m_e^2/(E TH)^2 under the cut.
     The ridge b1 = b2, where the exact sin^2(phi) weight smooths
     min(b1, b2), shifts the u range by -min(r, 1/r)/2 with
     r = a2/a1 (Jensen's formula).  That gives about -T, one part of b
     (an x -> 0, small-angle estimate, not checked on its own).
   Section 3 fits a free cubic and finds 1/3 and -3/2 to 1e-4.

3. The EPA (on-shell gamma gamma -> pi0, x1 x2 s = M^2) with the same
   angle-cut flux has no plateau.  Its raw value is
   (pi^2/4) T^2 Int du (1+(1-x1)^2)(1+(1-x2)^2), which grows like
   pi^2 T^2 ln(s/M^2).  At fixed angle every photon has Q^2 >> M^2, so
   the Q^2 dependence the EPA drops is not a percent correction there.
   It is what makes sigma flat.  Section 4 prints it.

WHAT IS CHECKED (PASS/FAIL per line, exit status 1 on any FAIL)
  1. m2 of the integrand vs an explicit mpmath trace, 6 random points:
     relative difference < 1e-12.
  2. P(TH) vs pinned VEGAS plateaus at TH = 3, 10, 30, 100, 300,
     1000 mrad: within 0.03 % (0.1 % before issue #150, whose
     VEGAS bias made the 1 rad pin 0.057 % low).  The quadrature
     converges to ~1e-6 (at 1 rad only since #150: its soft-photon
     cutoff x1 >= e^-12 had cost 0.008 %).
     The VEGAS values, 2e6 calls x 10 iterations, are averages over
     sqrt(s) = 316, 1000, 3162 GeV.  The driver used to drift low above
     1e4 GeV (-0.17 % at 30 mrad, -0.24 % at 1 rad, 1e5 GeV): that was
     the s2-root erratum of kinc2/pickin.c:159 (issue #125), fixed in
     kinc2-driver/pickin_corrected.c.  The rows are now flat to 1e5 GeV.
  3. The finite-s integral (mu^2 = 4 M^2/s, m_e = 0) vs VEGAS at
     30 mrad, sqrt(s) = 10, 31.6 GeV, within 0.1 %.  Below that, the
     m_e = 0 approximation shows (+0.2 % at 3.16 GeV).
  4. The expansion: a free cubic fit of P/pi^2 for TH = 1e-6..3e-3 has
     leading coefficients 1/3 and -3/2 to 1e-3.

HOW TO RUN (numpy and mpmath, about a minute):
    python3 scripts/pi0_plateau.py
"""
import itertools
import math
import random
import sys

import numpy as np
from mpmath import mp, mpf, quad as mquad, exp as mexp, log as mlog

failures = []


def check(name, ok, detail=""):
    """Print one PASS/FAIL line and remember failures."""
    print("  [%s] %s%s" % ("PASS" if ok else "FAIL", name,
                           ("  (" + detail + ")") if detail else ""))
    if not ok:
        failures.append(name)


M = 0.135   # pi0 mass, GeV (as in the driver)


# ------------------------------------------------------------- integrand
def f_exact(a1, a2, x1, phi, mu2=0.0):
    """y1 y2 m2 / J at a_i = 1 - cos th_i, x1 = 1 - y1, azimuth phi.
    Units E = sqrt(s)/2 = 1; massless leptons; W^2 = mu2."""
    y1 = 1 - x1
    s1 = np.sqrt(a1 * (2 - a1))
    s2 = np.sqrt(a2 * (2 - a2))
    cph = np.cos(phi)
    ek = a1 + a2 - a1 * a2 + s1 * s2 * cph        # 2 - (1 - n1.n2)
    J = 4 * x1 + 2 * y1 * ek
    y2 = (4 * x1 - mu2) / J
    x2 = (2 * y1 * ek + mu2) / J
    ok = y2 > 0
    t1 = -2 * y1 * a1
    t2 = -2 * y2 * a2
    tt = t1 * t2
    q1q2 = (mu2 - t1 - t2) / 2                    # mass shell
    lam = q1q2 * q1q2 - tt
    p1q2 = 2 * x2 + y2 * a2
    p2q1 = 2 * x1 + y1 * a1
    p3q2 = y1 * (x2 * (2 - a1) + y2 * (a2 * (1 - a1) + s1 * s2 * cph))
    p5q1 = y2 * (x1 * (2 - a2) + y1 * (a1 * (1 - a2) + s1 * s2 * cph))
    eps2 = 4 * (y1 * y2 * s1 * s2 * np.sin(phi)) ** 2
    num = 4 * eps2 + tt * (tt / 2 + p1q2 * p3q2 + p2q1 * p5q1) + tt * lam / 2
    with np.errstate(all='ignore'):
        r = y1 * y2 * 16 * num / (tt * tt) / J
    return np.where(ok, r, 0.0)


def gl_panels(lo, hi, panels, n):
    """Composite Gauss-Legendre nodes and weights on [lo, hi]."""
    x0, w0 = np.polynomial.legendre.leggauss(n)
    edges = np.linspace(lo, hi, panels + 1)
    xs, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        xs.append(0.5 * (b - a) * x0 + 0.5 * (b + a))
        ws.append(0.5 * (b - a) * w0)
    return np.concatenate(xs), np.concatenate(ws)


def plateau(theta, mu2=0.0, nv=12, nw=8, nph=12):
    """sigma_raw with both lepton angles >= theta.  mu2 = 0: the s ->
    infinity plateau; mu2 = 4 M^2/s: finite s (m_e = 0)."""
    vlo = math.log(2 * math.sin(theta / 2) ** 2)
    vhi = math.log(2.0)
    vpan = max(4, int(math.ceil((vhi - vlo) / 2.5)))
    # x1 >= e^wmin.  The tail below x1 ~ e^-12 is not negligible at wide
    # angles: wmin = -12 made P(1 rad) 8.63633, 0.008 % low (issue #150;
    # -16, -20, -26 give 8.637001, 8.637031, 8.637032).
    wmin = (math.log(mu2 / 4) if mu2 > 0
            else min(-22.0, 2 * math.log(theta) - 12))
    wpan = max(5, int(math.ceil(-wmin / 2.5)))
    v, wv = gl_panels(vlo, vhi, vpan, nv)
    w, ww = gl_panels(wmin, 0.0, wpan, nw)
    ph, wph = gl_panels(0.0, math.pi, 4, nph)
    a = np.exp(v)
    ja = a * wv                                  # dc = a dv
    x1 = np.exp(w)
    jx = x1 * ww                                 # dy1 = x1 dw
    A2, X1, PH = np.meshgrid(a, x1, ph, indexing='ij')
    W = ja[:, None, None] * jx[None, :, None] * wph[None, None, :] * 2
    tot = 0.0
    for i in range(len(a)):
        tot += ja[i] * np.sum(f_exact(a[i], A2, X1, PH, mu2) * W)
    return tot * (2 * math.pi / 4) / (2 * 4)


def Tlog(theta):
    """T = ln(2/(1 - cos theta)), the angular log window."""
    return -math.log(math.sin(theta / 2) ** 2)


# ------------------------------------------------ 1. m2 vs explicit trace
print("1. Integrand m2 vs an explicit 40-digit spin-summed trace")
mp.dps = 40
G = (1, -1, -1, -1)


def dot(p, q):
    return p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3]


def perm_sign(p):
    s = 1
    for i in range(4):
        for j in range(i + 1, 4):
            if p[i] > p[j]:
                s = -s
    return s


EPS = [(p, perm_sign(p)) for p in itertools.permutations(range(4))]


def m2_trace(y1, c1, y2, c2, phi):
    """L1^{mu al} L2^{rho be} E_{mu rho} E_{al be}/(t1 t2)^2, massless."""
    s1, s2 = mp.sqrt(1 - c1 * c1), mp.sqrt(1 - c2 * c2)
    p1 = [mpf(1), mpf(0), mpf(0), mpf(1)]
    p2 = [mpf(1), mpf(0), mpf(0), mpf(-1)]
    p3 = [y1, y1 * s1, mpf(0), y1 * c1]
    p5 = [y2, y2 * s2 * mp.cos(phi), y2 * s2 * mp.sin(phi), -y2 * c2]
    q1 = [p1[i] - p3[i] for i in range(4)]
    q2 = [p2[i] - p5[i] for i in range(4)]

    def lep(a, b):
        d = dot(a, b)
        return [[4 * (a[m] * b[n] + b[m] * a[n] - (d * G[m] if m == n else 0))
                 for n in range(4)] for m in range(4)]
    L1, L2 = lep(p3, p1), lep(p2, p5)
    lq1 = [q1[i] * G[i] for i in range(4)]
    lq2 = [q2[i] * G[i] for i in range(4)]
    E = [[mpf(0)] * 4 for _ in range(4)]          # E^{mu rho}
    for (m, n, r, s), sg in EPS:
        E[m][r] += sg * lq1[n] * lq2[s]
    El = [[E[m][r] * G[m] * G[r] for r in range(4)] for m in range(4)]
    tot = mpf(0)
    for m in range(4):
        for al in range(4):
            for r in range(4):
                for be in range(4):
                    tot += L1[m][al] * L2[r][be] * El[m][r] * El[al][be]
    return tot / (dot(q1, q1) * dot(q2, q2)) ** 2


random.seed(115)
worst = 0.0
for _ in range(6):
    th1, th2 = 10 ** random.uniform(-4, 0.4), 10 ** random.uniform(-4, 0.4)
    x1, phi = 10 ** random.uniform(-6, -0.01), random.uniform(0, math.pi)
    a1, a2 = 2 * math.sin(th1 / 2) ** 2, 2 * math.sin(th2 / 2) ** 2
    s1, s2 = math.sqrt(a1 * (2 - a1)), math.sqrt(a2 * (2 - a2))
    J = 4 * x1 + 2 * (1 - x1) * (a1 + a2 - a1 * a2 + s1 * s2 * math.cos(phi))
    y1, y2 = 1 - x1, 4 * x1 / J
    m2f = float(f_exact(np.array(a1), np.array(a2), np.array(x1),
                        np.array(phi))) * J / (y1 * y2)
    m2t = m2_trace(mpf(y1), 1 - mpf(a1), mpf(y2), 1 - mpf(a2), mpf(phi))
    worst = max(worst, abs(m2f / float(m2t) - 1))
check("m2 equals the explicit trace (6 points, th 1e-4..2.5 rad)",
      worst < 1e-12, "worst rel. diff %.1e" % worst)

# ------------------------------------------------ 2. plateau vs VEGAS
print("2. Plateau P(theta) (s -> infinity, massless) vs pinned VEGAS")
# xsec_pi0_vegas --thmin TH --lo 1 --hi 1e5 --n 11 --calls 2000000
# --iters 10 (2026-12, pi0_corrected, pickin_corrected of issue #125,
# electron cut as a variable change of issue #150); mean of the 316.2,
# 1000 and 3162 GeV rows (each +-0.008 % at 30 mrad, +-0.011 % at 1 rad).
# Before #150 the electron cut was only a veto and these rows came out
# low by a bias growing with the angle: 5389.55, 2776.15, 1305.67,
# 441.489, 109.460, 8.6321 (-0.051 % at 1 rad).
VEGAS_PLATEAU = {0.003: 5389.72, 0.01: 2776.14, 0.03: 1305.75,
                 0.1: 441.537, 0.3: 109.491, 1.0: 8.6365}
print("     %7s %7s %10s %10s %10s %8s %8s" % ("theta", "T", "pi2T3/3",
                                              "P(theta)", "VEGAS",
                                              "P/LL", "P/MC-1"))
worst = 0.0
for th in sorted(VEGAS_PLATEAU):
    p = plateau(th)
    t = Tlog(th)
    ll = math.pi ** 2 * t ** 3 / 3
    d = p / VEGAS_PLATEAU[th] - 1
    worst = max(worst, abs(d))
    print("     %7g %7.4f %10.2f %10.4f %10.4f %8.4f %+8.4f%%"
          % (th, t, ll, p, VEGAS_PLATEAU[th], p / ll, 100 * d))
check("P(theta) within 0.03 % of VEGAS at all six angles", worst < 3e-4,
      "worst %.3f %%" % (100 * worst))

# ------------------------------------------------ 3. approach to plateau
print("3. Finite s at 30 mrad (mu^2 = 4M^2/s, m_e = 0) vs VEGAS")
VEGAS_30 = {3.162: 1214.262, 10.0: 1291.577, 31.62: 1303.999,
            100.0: 1305.664}   # same runs as VEGAS_PLATEAU (issue #150)
for sq in sorted(VEGAS_30):
    p = plateau(0.03, mu2=4 * M * M / sq ** 2)
    d = p / VEGAS_30[sq] - 1
    print("     sqrt(s) = %6g GeV  formula %9.3f  VEGAS %9.3f  %+.3f %%"
          % (sq, p, VEGAS_30[sq], 100 * d))
    if sq >= 10:
        check("sqrt(s) = %g GeV within 0.1 %%" % sq, abs(d) < 1e-3)

# ------------------------------------------------ 4. expansion in T
print("4. P/pi^2 = T^3/3 + a T^2 + b T + c: free cubic fit, small theta")
ths = (1e-6, 1e-5, 1e-4, 1e-3, 3e-3)
Ts = np.array([Tlog(th) for th in ths])
Vs = np.array([plateau(th, nv=8, nw=6, nph=8) / math.pi ** 2 for th in ths])
cub = np.polyfit(Ts, Vs, 3)
print("     fit: %.6f T^3 %+.5f T^2 %+.4f T %+.3f" % tuple(cub))
check("T^3 coefficient = 1/3 (LL volume)", abs(cub[0] - 1 / 3) < 1e-3,
      "%.6f" % cub[0])
check("T^2 coefficient = -3/2 (splitting function, -3/4 per photon)",
      abs(cub[1] + 1.5) < 1e-3, "%.5f" % cub[1])
B_FIT, C_FIT = 5.6649, -6.965     # a = -3/2 fixed, theta = 1e-6..3e-3
t = Tlog(0.03)
terms = [math.pi ** 2 * t ** 3 / 3, -1.5 * math.pi ** 2 * t ** 2,
         B_FIT * math.pi ** 2 * t, C_FIT * math.pi ** 2]
print("     30 mrad, T = %.4f, raw units:" % t)
run = 0.0
for name, v in zip(("LL  pi^2 T^3/3", "NLL -3/2 pi^2 T^2 (splitting fn)",
                    "+b pi^2 T  (b = 5.6649, fitted)",
                    "+c pi^2    (c = -6.965, fitted)"), terms):
    run += v
    print("       %-34s %+9.1f  -> %8.1f" % (name, v, run))
print("       exact P(0.03) = %.2f; VEGAS %.2f" % (plateau(0.03),
                                                VEGAS_PLATEAU[0.03]))

# ------------------------------------------------ 5. the EPA has no plateau
print("5. EPA with the angle-cut flux (on-shell gamma gamma -> pi0)")
mp.dps = 15
for sq in (10, 100, 1000, 1e5):
    tau = mpf(M) ** 2 / mpf(sq) ** 2
    integ = mquad(lambda u: (1 + (1 - mexp(-u)) ** 2)
                  * (1 + (1 - tau * mexp(u)) ** 2), [0, mlog(1 / tau)])
    print("     sqrt(s) = %6g GeV  EPA raw = %8.1f  (VEGAS plateau 1305.6)"
          % (sq, float(math.pi ** 2 / 4 * t ** 2 * integ)))

print()
if failures:
    print("FAIL: %d check(s) failed: %s" % (len(failures), "; ".join(failures)))
    sys.exit(1)
print("PASS: pi0 angle-cut plateau derived and matched to VEGAS.")
