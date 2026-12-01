# PETRA-style VEGAS eemm driver.
#   make check          → PASS: eemm_vegas         (stable Σ M_ij)
#                         PASS: eemm_vegas_peripp  (kinc2 peripp)
#   both gated on sigma(Ebeam=15) = 119.555 nb (twophoton.pdf p.10)
#   make check-cuts     → acceptance cuts (about 15 s):
#                         PASS: eemm_vegas_cuts_stable  x4, gated on
#                         twophoton.pdf p.24 Tables 1 and 2
#                         PASS: tmin-identity, tmin-monotone, tag-symmetry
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

.PHONY: check check-cuts clean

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

eemm_vegas: eemm_vegas.c $(VEGAS)/vegas.c $(CDC)/cdc_fp.c \
		$(ME)/eval_naive_cdc.c $(ME)/dressed_naive_cdc.c $(KINC2_SRC)
	$(CC) $(CFLAGS) -I$(KINC2) -I$(NUM) -I$(CDC) -I$(ME) -o $@ \
		eemm_vegas.c $(VEGAS)/vegas.c $(CDC)/cdc_fp.c \
		$(ME)/eval_naive_cdc.c $(ME)/dressed_naive_cdc.c \
		$(KINC2_SRC) -lm

clean:
	rm -f eemm_vegas
