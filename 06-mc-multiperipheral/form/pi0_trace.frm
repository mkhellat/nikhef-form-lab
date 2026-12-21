* Spin-summed |M|^2 for e-(p1) e+(p2) -> e-(p3) e+(p5) pi0 with the
* pointlike vertex g eps^{mu nu rho sigma} q1_nu q2_sigma (Vermaseren,
* NPB229 (1983), (III.1)-(III.2)), against kinc2/pi0.c (issue #82).
*
*   T = Tr[(p3+m) g^mu (p1+m) g^al] Tr[(p2-m) g^rho (p5-m) g^be]
*       * E_{mu rho} E_{al be},   E_{mu rho} = eps_{mu q1 rho q2},
*
* with p3 = p1-q1, p5 = p2-q2 (masses m3 = m1 = m5 = m2 = m), so that
* p1.q1 = t1/2 and p2.q2 = t2/2 on shell.  |M|^2 = g^2 e^4 T/(t1 t2)^2.
*
* Gram determinants, written out by hand from dot products (no e_):
*   G2  = det Gram(q1,q2)     = t1 t2 - (q1.q2)^2      = pi0.c `la`
*   G3a = det Gram(p1,q1,q2)  (pickin.c levi.dd4, drop p2)
*   G3b = det Gram(q1,p2,q2)  (pickin.c levi.dd2, drop p1)
*   G4  = det Gram(p1,q1,p2,q2)                         = levi.gram
*
* FORM contracts e_*e_ to +det (e_*e_ = +24); the Minkowski (+---) value
* of every e-pair is minus that, so T(Minkowski) = -T(FORM).  T has one
* e-pair, hence
*   T(Mink) = -64 G4 - 16 t2 G3a - 16 t1 G3b - 8 t1 t2 G2,
* whereas pi0.c has -4 t1 t2 la in the last term.
*
* Pass criterion: Eps2 = 0; Diff8 = 0; Rest4 = 0, i.e. pi0.c's -4 misses
* exactly Diff4 = -4*t1*t2*G2 (nonzero).
*
* Run:  form pi0_trace.frm
* Or:   make -C form pi0

Off statistics;
Vectors p1,p2,q1,q2;
Indices mu,rho,al,be,i1,i2;
Symbols m,t1,t2;

#define ONSHELL "id p1.p1 = m^2;\
  id p2.p2 = m^2;\
  id q1.q1 = t1;\
  id q2.q2 = t2;\
  id p1.q1 = t1/2;\
  id p2.q2 = t2/2;"

Local T =
  (g_(1,p1) - g_(1,q1) + m*gi_(1)) * g_(1,mu)
  * (g_(1,p1) + m*gi_(1)) * g_(1,al)
  * (g_(2,p2) - m*gi_(2)) * g_(2,rho)
  * (g_(2,p2) - g_(2,q2) - m*gi_(2)) * g_(2,be)
  * e_(mu,q1,rho,q2) * e_(al,q1,be,q2);

* The double contraction behind pi0.c's part4, and lambda = G2.
Local EE = e_(q1,q2,i1,i2) * e_(q1,q2,i1,i2);

Local G2 = q1.q1*q2.q2 - q1.q2^2;

Local G3a =
    p1.p1*(q1.q1*q2.q2 - q1.q2*q1.q2)
  - p1.q1*(p1.q1*q2.q2 - q1.q2*p1.q2)
  + p1.q2*(p1.q1*q1.q2 - q1.q1*p1.q2);

Local G3b =
    q1.q1*(p2.p2*q2.q2 - p2.q2*p2.q2)
  - q1.p2*(q1.p2*q2.q2 - p2.q2*q1.q2)
  + q1.q2*(q1.p2*p2.q2 - p2.p2*q1.q2);

* 4x4 by cofactors along the p1 row; rows/cols ordered (p1,q1,p2,q2).
Local G4 =
    p1.p1*( q1.q1*(p2.p2*q2.q2 - p2.q2*p2.q2)
          - q1.p2*(q1.p2*q2.q2 - p2.q2*q1.q2)
          + q1.q2*(q1.p2*p2.q2 - p2.p2*q1.q2) )
  - p1.q1*( p1.q1*(p2.p2*q2.q2 - p2.q2*p2.q2)
          - q1.p2*(p1.p2*q2.q2 - p2.q2*p1.q2)
          + q1.q2*(p1.p2*p2.q2 - p2.p2*p1.q2) )
  + p1.p2*( p1.q1*(q1.p2*q2.q2 - p2.q2*q1.q2)
          - q1.q1*(p1.p2*q2.q2 - p2.q2*p1.q2)
          + q1.q2*(p1.p2*q1.q2 - q1.p2*p1.q2) )
  - p1.q2*( p1.q1*(q1.p2*p2.q2 - p2.p2*q1.q2)
          - q1.q1*(p1.p2*p2.q2 - p2.p2*p1.q2)
          + q1.p2*(p1.p2*q1.q2 - q1.p2*p1.q2) );

Trace4,1;
Trace4,2;
Contract;
`ONSHELL'
.sort

* Minkowski T is -T(FORM); compare with both coefficients of G2.
Local Eps2 = EE - 2*G2;
Local Diff8 = -T - (-64*G4 - 16*t2*G3a - 16*t1*G3b - 8*t1*t2*G2);
Local Diff4 = -T - (-64*G4 - 16*t2*G3a - 16*t1*G3b - 4*t1*t2*G2);
Local Rest4 = Diff4 + 4*t1*t2*G2;
.sort
`ONSHELL'
.sort

Print Eps2, Diff8, Rest4;
Print Diff4;
.end
