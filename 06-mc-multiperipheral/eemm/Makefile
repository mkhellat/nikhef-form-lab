# PETRA-style VEGAS eemm driver.
#   make check          → PASS: eemm_vegas         (stable Σ M_ij)
#                         PASS: eemm_vegas_peripp  (kinc2 peripp)
#   both gated on sigma(Ebeam=15) = 119.555 nb (twophoton.pdf p.10)
#   make check-cuts     → acceptance cuts (about 15 s):
#                         PASS: eemm_vegas_cuts_stable  x4, gated on
#                         twophoton.pdf p.24 Tables 1 and 2
#                         PASS: tmin-identity, tmin-monotone, tag-symmetry
#   make check-scan     → archive run ee.tex:63 (2 PASS) and a
#                         sqrt(s) = 10 GeV .. 10 TeV scan against the
#                         leading-log sigma_LL (3 PASS), about 25 s
#   make check-hist     → --hist histograms: sums, strata, stream,
#                         symmetry gates (10 PASS), about 10 s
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

KINC2_SRC = \
	$(KINC2)/orient.c \
	$(KINC2)/pickin.c \
	$(KINC2)/mapt.c \
	$(KINC2)/mapw.c \
	$(KINC2)/mapla.c \
	$(KINC2)/ipow.c \
	$(KINC2)/iipow.c \
	$(KINC2)/ranf.c \
	$(KINC2)/gamgam.c \
	$(KINC2)/peripp.c

.PHONY: check check-cuts check-scan check-hist clean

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

eemm_vegas: eemm_vegas.c $(VEGAS)/vegas.c $(VEGAS)/vegas.h $(CDC)/cdc_fp.c \
		$(ME)/eval_naive_cdc.c $(ME)/dressed_naive_cdc.c $(KINC2_SRC)
	$(CC) $(CFLAGS) -I$(KINC2) -I$(NUM) -I$(CDC) -I$(ME) -I$(VEGAS) -o $@ \
		eemm_vegas.c $(VEGAS)/vegas.c $(CDC)/cdc_fp.c \
		$(ME)/eval_naive_cdc.c $(ME)/dressed_naive_cdc.c \
		$(KINC2_SRC) -lm

clean:
	rm -f eemm_vegas $(HFILE) $(HLOG)
