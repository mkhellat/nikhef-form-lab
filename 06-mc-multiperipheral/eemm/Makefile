# PETRA-style VEGAS eemm driver.
#   make check          → PASS: eemm_vegas         (stable Σ M_ij)
#                         PASS: eemm_vegas_peripp  (kinc2 peripp)
#   both gated on sigma(Ebeam=15) = 119.555 nb (twophoton.pdf p.10)
#   make check-cuts     → acceptance cuts (about 12 s):
#                         PASS: eemm_vegas_cuts_stable  x4, gated on
#                         twophoton.pdf p.24 Tables 1 and 2
#                         PASS: tmin-identity, tmin-monotone, tag-symmetry
#   make check-scan     → archive run ee.tex:63 (2 PASS) and a
#                         sqrt(s) = 10 GeV .. 10 TeV scan against the
#                         leading-log sigma_LL (3 PASS), about 25 s
#   make check-hist     → --hist histograms: sums, strata, stream,
#                         symmetry gates (10 PASS), about 10 s
#   make check-events   → --events unweighted events: momenta, masses,
#                         cuts, distributions vs --hist, sigma, stream,
#                         determinism (24 PASS), about 20 s
#   ./eemm_vegas peripp 150
#   ./eemm_vegas ieee
#   ./eemm_vegas cdc

CC ?= cc
CFLAGS ?= -std=c11 -Wall -Wextra -O2 -Wno-unused-parameter
KINC2 = ../kinc2
NUM = ../numeric
CDC = ../cdc_fp
ME = ../me
VEGAS = ../vegas

# kinc2/pickin.c with the issue #125 s2-root erratum fixed (line 159).
KINC2_SRC = \
	$(KINC2)/orient.c \
	../kinc2-driver/pickin_corrected.c \
	$(KINC2)/mapt.c \
	$(KINC2)/mapw.c \
	$(KINC2)/mapla.c \
	$(KINC2)/ipow.c \
	$(KINC2)/iipow.c \
	$(KINC2)/ranf.c \
	$(KINC2)/gamgam.c \
	$(KINC2)/peripp.c

.PHONY: check check-cuts check-scan check-hist check-events clean

check: eemm_vegas
	./eemm_vegas
	./eemm_vegas peripp

# Short VEGAS runs for the self-consistency gates; SIG prints "sigma sd".
QUICK = --calls 100000 --iters 5
SIG = sed -n 's/^\# sigma=\([^ ]*\) nb  sd=\([^ ]*\) nb.*/\1 \2/p'
TAG50 = --ebeam 50 --muon-acc paper --theta-tag 0.020

check-cuts: eemm_vegas
	./eemm_vegas --ebeam 50 --muon-acc paper
	./eemm_vegas --ebeam 70 --muon-acc paper
	./eemm_vegas $(TAG50) --tag single
	./eemm_vegas $(TAG50) --tag both
	@# A veto draws no random numbers: a cut below every |t| is a no-op.
	@a=$$(./eemm_vegas $(QUICK) | $(SIG)); \
	b=$$(./eemm_vegas $(QUICK) --tmin 1e-30 | $(SIG)); \
	echo "# no cut: $$a   tmin=1e-30: $$b"; \
	test -n "$$a" && test "$$a" = "$$b" && echo "PASS: tmin-identity"
	@# A harder |t| cut keeps a subset of the events: sigma must fall.
	@for t in 1e-6 1e-3 1e-1 1; do \
		./eemm_vegas $(QUICK) --tmin $$t | $(SIG); \
	done | awk '{ print "# tmin sigma sd: " $$0 } \
		NR > 1 && !($$1 < p) { bad = 1 } { p = $$1 } \
		END { if (bad || NR != 4) exit 1; print "PASS: tmin-monotone" }'
	@# e- and e+ tags must give the same sigma within 3 sd.
	@{ ./eemm_vegas $(QUICK) $(TAG50) --tag eminus | $(SIG); \
	   ./eemm_vegas $(QUICK) $(TAG50) --tag eplus | $(SIG); } | \
	awk '{ s[NR] = $$1; e[NR] = $$2 } \
		END { d = s[1] - s[2]; c = sqrt(e[1]^2 + e[2]^2); \
		printf "# e- tag %s +- %s  e+ tag %s +- %s nb  (%.2f sd)\n", \
			s[1], e[1], s[2], e[2], d / c; \
		if (NR != 2 || d > 3 * c || -d > 3 * c) exit 1; \
		print "PASS: tag-symmetry" }'

# Energy scan (about 25 s). sqrt(s) in GeV, half a decade apart.
# Default VEGAS budget and stream, so every number is reproducible.
SCAN = 10 30 100 300 1000 3000 10000
PMAX = 0.4

check-scan: eemm_vegas
	@# ee.tex:63 archive run, same budget and stream: within 2e-4.
	./eemm_vegas --backend peripp --ebeam 150 --calls 33000 --iters 8
	./eemm_vegas --ebeam 150 --calls 33000 --iters 8
	@# Each scan run prints "# ll sqrts= sigma= sd= sigma_LL=".
	@# p = dln(sigma)/dln(s) between neighbours; its sd is dp.
	@# Every step must be significant: more than 3 combined sd.
	@for r in $(SCAN); do \
		./eemm_vegas --sqrts $$r --ll || echo "bad $$r"; \
	done | awk -v npt=$(words $(SCAN)) -v pmax=$(PMAX) ' \
	function val(f) { sub(/.*=/, "", f); return f + 0 } \
	/^bad/ { print "FAIL: eemm_vegas at sqrt(s) = " $$2; bad = 1 } \
	/^# ll / { n++; r[n] = val($$3); s[n] = val($$4); \
		e[n] = val($$5); l[n] = val($$6) } \
	END { print "# sqrt(s)/GeV  sigma +- sd [nb]  sigma_LL [nb]" \
		"  sigma/LL      p   p_LL"; \
	for (i = 1; i <= n; i++) { \
		q[i] = s[i] / l[i]; w[i] = e[i] / s[i]; \
		if (i > 1) { d = log(r[i] ^ 2 / r[i - 1] ^ 2); \
			c = sqrt(w[i] ^ 2 + w[i - 1] ^ 2); \
			p[i] = log(s[i] / s[i - 1]) / d; dp[i] = c / d; \
			pl = sprintf("%6.4f %6.4f", p[i], \
				log(l[i] / l[i - 1]) / d); \
			if (!(log(s[i] / s[i - 1]) > 3 * c)) up = 1; \
			if (!(p[i] > 0 && p[i] < pmax)) lg = 1; \
			if (!(q[i] - q[i - 1] > 3 * c * q[i])) rt = 1; \
		} else pl = "     -      -"; \
		if (i > 2 && !(p[i - 1] - p[i] > \
			       3 * sqrt(dp[i] ^ 2 + dp[i - 1] ^ 2))) lg = 1; \
		if (!(q[i] > 0 && q[i] < 1)) rt = 1; \
		printf "# %8g  %11.6g +- %-7.3g  %9.6g  %7.4f  %s\n", \
			r[i], s[i], e[i], l[i], q[i], pl } \
	if (bad || n != npt) exit 1; \
	if (up) print "FAIL: scan-sigma-rises"; \
	else print "PASS: scan-sigma-rises"; \
	if (lg) print "FAIL: scan-log-growth"; \
	else print "PASS: scan-log-growth"; \
	if (rt) print "FAIL: scan-ratio-to-LL"; \
	else print "PASS: scan-ratio-to-LL"; \
	exit (up || lg || rt) }'

# Histograms (--hist), about 10 s. The full default run fills them;
# its stream is fixed, so every number below is reproducible.
#   hist-sum, hist-strata  exact self-checks inside eemm_vegas
#   hist-stream            sigma line identical with and without --hist
#   hist-sym-*             difference histograms t1-t2, pT(e-)-pT(e+),
#                          pT(mu-)-pT(mu+) zero within errors:
#                          chi2/ndf < HCHI2 (symmetric beams; C for mu)
#   hist-sym-power         an e- only tag must break t1-t2 (chi2/ndf
#                          above HPOWER), so the symmetry test can fail
# The cut run checks that vetoed points (f = 0) keep the sums exact.
HFILE = eemm_hist.txt
HLOG = eemm_hist.log
HCHI2 = 2.0
HPOWER = 20
SYMVAL = awk '/^\# hist-sym / { v = $$6; sub(/.*=/, "", v); print $$3, v }'

check-hist: eemm_vegas
	@./eemm_vegas --hist $(HFILE) > $(HLOG); s=$$?; cat $(HLOG); \
	exit $$s
	@a=$$(./eemm_vegas | grep '^# sigma='); \
	b=$$(grep '^# sigma=' $(HLOG)); \
	echo "# without --hist: $$a"; echo "# with    --hist: $$b"; \
	test -n "$$a" && test "$$a" = "$$b" && echo "PASS: hist-stream"
	@$(SYMVAL) $(HLOG) | awk -v max=$(HCHI2) \
		'{ n++; if ($$2 + 0 < max) print "PASS: hist-sym-" $$1; \
		   else { print "FAIL: hist-sym-" $$1; bad = 1 } } \
		END { exit (bad || n != 3) }'
	./eemm_vegas $(QUICK) $(TAG50) --tag both --hist /dev/null
	@./eemm_vegas $(QUICK) $(TAG50) --tag eminus --hist /dev/null | \
	$(SYMVAL) | awk -v min=$(HPOWER) '$$1 == "t1-t2" { n++; \
		printf "# e- tag only: t1-t2 chi2/ndf = %s\n", $$2; \
		ok = $$2 + 0 > min } \
		END { if (n != 1 || !ok) exit 1; print "PASS: hist-sym-power" }'

# Unweighted events (--events), about 20 s. Seeds and streams are
# fixed, so every number below is reproducible.
#   events-count     the file holds N event blocks, as its header says
#   events-momentum  per event, the four outgoing momenta add up to
#                    the beams' (2 Ebeam, 0, 0, 0) within EMOM sqrt(s)
#   events-onshell   E^2 - p^2 = m^2 for e and mu within EMASS E^2
#   events-cuts      every event passes the run's cuts, recomputed
#                    here from the momenta; every weight is >= 1
#   events-cuts-power  the uncut sample, checked against the paper's
#                    cuts, must fail, so events-cuts can fail
#   events-dist-*    log10|t1|, log10|t2| and the mu- |cos theta| of
#                    the events agree with the --hist histograms of
#                    the same run: chi2/ndf < ECHI2
#   events-dist-power  the |cos theta| histogram tilted by +-ETILT
#                    (linear, renormalised) must give chi2/ndf > ECHI2,
#                    so the comparison can fail
#   events-sigma     sigma from the event trials agrees with VEGAS's
#                    within 4 combined sd (checks vegas_grid_point)
#   events-stream    the sigma line is identical without --events
#   events-deterministic  the same run twice gives the same file
# The event generator prints its efficiency and overflow (the log).
EFILE = eemm_events.txt
EFILE2 = eemm_events_cut.txt
EHIST = eemm_events_hist.txt
ELOG = eemm_events.log
EN = 10000
EMOM = 1e-9
EMASS = 1e-12
ECHI2 = 2.0
ETILT = 0.2
ECHK = awk -v emom=$(EMOM) -v emass=$(EMASS)

# awk program: checks one events file. -v req=N: the expected count.
# -v force=1: ignore the header's cuts, apply the paper's (power).
EVCHECK = ' \
function val(f) { sub(/.*=/, "", f); return f + 0 } \
function ab(a) { return a < 0 ? -a : a } \
function pt(i) { return sqrt(X[i] ^ 2 + Y[i] ^ 2) } \
function ang(i) { return atan2(pt(i), ab(Z[i])) } \
function seen(i,  p, a) { p = sqrt(pt(i) ^ 2 + Z[i] ^ 2); \
	a = ab(Z[i]) / p; if (!(a < 0.95)) return 0; \
	if (a < 0.75) return pt(i) >= 1; return ab(Z[i]) >= 1 } \
function check(  i, d, r, m, tm, tp, ok) { \
	d = ab(E[3] + E[5] + E[6] + E[7] - 2 * eb); \
	r = ab(X[3] + X[5] + X[6] + X[7]); if (r > d) d = r; \
	r = ab(Y[3] + Y[5] + Y[6] + Y[7]); if (r > d) d = r; \
	r = ab(Z[3] + Z[5] + Z[6] + Z[7]); if (r > d) d = r; \
	if (d / (2 * eb) > cons) cons = d / (2 * eb); \
	for (i = 3; i <= 7; i++) { if (i == 4) continue; \
		m = i < 6 ? 0.000511 : 0.105658; \
		r = ab(E[i] ^ 2 - pt(i) ^ 2 - Z[i] ^ 2 - m * m) / E[i] ^ 2; \
		if (r > shell) shell = r } \
	ok = !(tmin > 0 && (-t1 < tmin || -t2 < tmin)); \
	if (theta > 0) { tm = ang(3) >= theta; tp = ang(5) >= theta; \
		if (tag == "(both)") ok = ok && tm && tp; \
		if (tag == "(single)") ok = ok && tm != tp; \
		if (tag == "(any)") ok = ok && (tm || tp); \
		if (tag == "(eminus)") ok = ok && tm; \
		if (tag == "(eplus)") ok = ok && tp } \
	if (muon == "paper") ok = ok && seen(6) && seen(7); \
	if (!ok) ncut++; \
	if (!(w >= 1) || !(t1 < 0) || !(t2 < 0)) nbad++ } \
/^\# Ebeam = / { eb = $$4 + 0 } \
/^\# cuts: / { tmin = val($$3); theta = val($$5); tag = $$7; \
	muon = $$8; sub(/.*=/, "", muon); \
	if (force) { theta = 0.020; tag = "(both)"; muon = "paper" } } \
/^\# N = / { nhead = $$4 + 0 } \
/^event / { n++; w = $$4 + 0; t1 = $$6 + 0; t2 = $$8 + 0; k = 0 } \
/^  [3567] / { E[$$1] = $$3; X[$$1] = $$4; Y[$$1] = $$5; Z[$$1] = $$6; \
	if (++k == 4) check() } \
END { if (force) { printf "\# paper cuts on the uncut events: %d of " \
		"%d fail\n", ncut, n; if (!(ncut > 0)) exit 1; \
		print "PASS: events-cuts-power"; exit 0 } \
	printf "\# %s: %d events (header %d, asked %d), Ebeam %g, " \
		"cuts tmin=%g theta=%g %s muon=%s\n", FILENAME, n, nhead, \
		req, eb, tmin, theta, tag, muon; \
	printf "\# worst |sum p_out - p_in|/sqrt(s) = %.2g (tol %g), " \
		"worst |E^2 - p^2 - m^2|/E^2 = %.2g (tol %g)\n", \
		cons, emom, shell, emass; \
	printf "\# events outside the cuts %d, bad weight or t %d\n", \
		ncut, nbad; \
	bad = 0; \
	if (n == req && nhead == req) print "PASS: events-count"; \
	else { print "FAIL: events-count"; bad = 1 } \
	if (n && cons < emom) print "PASS: events-momentum"; \
	else { print "FAIL: events-momentum"; bad = 1 } \
	if (n && shell < emass) print "PASS: events-onshell"; \
	else { print "FAIL: events-onshell"; bad = 1 } \
	if (n && !ncut && !nbad) print "PASS: events-cuts"; \
	else { print "FAIL: events-cuts"; bad = 1 } \
	exit bad }'

# awk program: chi2 of the events' histogram against the --hist one (first file)
# for histogram -v name=lt1|lt2|cmu. Expected counts W sigma_bin /
# sigma; variance: events (Poisson, times sum w^2 / W) plus the
# --hist bin error. Bins expecting fewer than 5 are pooled with
# under- and overflow into one bin. -v tilt=a multiplies the --hist
# bins by 1 + a (2 (i + 1/2)/nb - 1), renormalised.
EVDIST = ' \
BEGIN { nb = 0 } \
FNR == NR { if ($$1 == "\#" && $$3 == name ":") { inb = 1; next } \
	if (inb && /^\# sum of bins/) tot = $$(NF - 1); \
	if (inb && NF == 6 && $$1 !~ /^\#/) { h[nb] = $$3; he[nb] = $$4; \
		lo = nb ? lo : $$1; hi = $$2; nb++ } \
	if (inb && NF == 0 && nb) inb = 0; next } \
function fill(v,  b) { W += w; Q += w * w; \
	if (!(v >= lo && v < hi)) return; \
	b = int((v - lo) / (hi - lo) * nb); o[b < nb ? b : nb - 1] += w } \
/^event / { w = $$4 + 0; \
	if (name == "lt1") fill(log(-$$6) / log(10)); \
	if (name == "lt2") fill(log(-$$8) / log(10)) } \
/^  6 / && name == "cmu" { fill(($$6 < 0 ? -$$6 : $$6) / \
	sqrt($$4 * $$4 + $$5 * $$5 + $$6 * $$6)) } \
END { r = Q / W; s0 = s1 = 0; \
	for (i = 0; i < nb; i++) { f[i] = 1 + tilt * (2 * (i + 0.5) / nb - 1); \
		s0 += h[i]; s1 += h[i] * f[i] } \
	for (i = 0; i < nb; i++) { e = W * h[i] * f[i] * s0 / s1 / tot; \
		v = e * r + (W * he[i] / tot) ^ 2; \
		if (e >= 5) { n++; ou += o[i]; eu += e; \
			chi2 += (o[i] - e) ^ 2 / v } } \
	if (W - eu >= 5) { n++; chi2 += (eu - ou) ^ 2 / ((W - eu) * r) } \
	q = n > 1 ? chi2 / (n - 1) : 0; \
	printf "\# events vs --hist %s%s: chi2=%.2f ndf=%d chi2/ndf=%.3f\n", \
		name, tilt ? sprintf(" tilted by +-%g", tilt) : "", chi2, \
		n - 1, q; \
	if (n < 3 || nb < 2) { print "FAIL: events-dist-" name; exit 1 } \
	if (tilt) { if (q > max) print "PASS: events-dist-power"; \
		else { print "FAIL: events-dist-power"; exit 1 } } \
	else if (q < max) print "PASS: events-dist-" name; \
	else { print "FAIL: events-dist-" name; exit 1 } }'

check-events: eemm_vegas
	@./eemm_vegas --hist $(EHIST) --events $(EN) --events-file $(EFILE) \
		> $(ELOG); s=$$?; cat $(ELOG); exit $$s
	@$(ECHK) -v req=$(EN) $(EVCHECK) $(EFILE)
	@for h in lt1 lt2 cmu; do \
		awk -v max=$(ECHI2) -v name=$$h $(EVDIST) $(EHIST) $(EFILE) \
		|| exit 1; \
	done
	@awk -v max=$(ECHI2) -v name=cmu -v tilt=$(ETILT) $(EVDIST) \
		$(EHIST) $(EFILE)
	@$(ECHK) -v force=1 $(EVCHECK) $(EFILE)
	@awk '/^# events-sigma/ { n++; p = $$NF; sub(/.*=/, "", p); \
		p += 0; ok = p < 4 && p > -4 } \
		END { if (n != 1 || !ok) { print "FAIL: events-sigma"; \
		exit 1 } print "PASS: events-sigma" }' $(ELOG)
	@a=$$(./eemm_vegas | grep '^# sigma='); \
	b=$$(grep '^# sigma=' $(ELOG)); \
	echo "# without --events: $$a"; echo "# with    --events: $$b"; \
	test -n "$$a" && test "$$a" = "$$b" && echo "PASS: events-stream"
	./eemm_vegas $(TAG50) --tag both --events 2000 --events-file $(EFILE2)
	@$(ECHK) -v req=2000 $(EVCHECK) $(EFILE2)
	@./eemm_vegas $(QUICK) --tmin 1 --seed 7 --events 1000 \
		--events-file $(EFILE2) | grep '^# events:'
	@$(ECHK) -v req=1000 $(EVCHECK) $(EFILE2)
	@./eemm_vegas $(QUICK) --tmin 1 --seed 7 --events 1000 \
		--events-file $(EFILE2).2 > /dev/null; \
	if cmp -s $(EFILE2) $(EFILE2).2; then \
		echo "PASS: events-deterministic"; \
	else echo "FAIL: events-deterministic"; exit 1; fi

# Headers eemm_vegas.c and the me/ sources include, so that editing one
# (e.g. the M_ij of eval_mij.h) rebuilds eemm_vegas.
EEMM_HDR = $(NUM)/eval_mij.h $(NUM)/eval_stable_35.h \
	$(NUM)/eval_naive_poly.h $(ME)/eval_naive_cdc.h $(CDC)/cdc_fp.h

eemm_vegas: eemm_vegas.c $(VEGAS)/vegas.c $(VEGAS)/vegas.h $(CDC)/cdc_fp.c \
		$(ME)/eval_naive_cdc.c $(ME)/dressed_naive_cdc.c $(KINC2_SRC) \
		$(EEMM_HDR)
	$(CC) $(CFLAGS) -I$(KINC2) -I$(NUM) -I$(CDC) -I$(ME) -I$(VEGAS) -o $@ \
		eemm_vegas.c $(VEGAS)/vegas.c $(CDC)/cdc_fp.c \
		$(ME)/eval_naive_cdc.c $(ME)/dressed_naive_cdc.c \
		$(KINC2_SRC) -lm

clean:
	rm -f eemm_vegas $(HFILE) $(HLOG) $(EFILE) $(EFILE2) $(EFILE2).2 \
		$(EHIST) $(ELOG)
