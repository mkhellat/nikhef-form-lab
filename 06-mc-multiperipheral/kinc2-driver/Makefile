# Drivers against vendored kinc2/ (π⁰ 2→3 and eemm 2→4).

CC ?= cc
CFLAGS ?= -Wall -g
KINC2 = ../kinc2
NUMERIC = ../numeric
CDC = ../cdc_fp
ME = ../me

# pickin_corrected.c is kinc2/pickin.c with the s2-root erratum of
# issue #125 fixed (line 159); kinc2/ itself stays verbatim.
KINC2_COMMON = \
	$(KINC2)/orient.c \
	pickin_corrected.c \
	$(KINC2)/mapt.c \
	$(KINC2)/mapw.c \
	$(KINC2)/mapla.c \
	$(KINC2)/ipow.c \
	$(KINC2)/iipow.c \
	$(KINC2)/ranf.c

# numeric/ and me/ headers the eemm drivers include, so that editing one
# (e.g. the M_ij of eval_mij.h) rebuilds them.
MIJ_HDR = $(NUMERIC)/eval_mij.h $(NUMERIC)/eval_stable_35.h
POLY_HDR = $(NUMERIC)/eval_naive_poly.h
CDC_HDR = $(ME)/eval_naive_cdc.h $(CDC)/cdc_fp.h

.PHONY: all check check-eemm digit-loss-eemm mc-digit-loss-eemm \
	digit-loss-eemm-cdc clean \
	scan_pi0_scaling check_gram_minors mc_xsec_s_scan \
	xsec_pi0_vegas check-xsec-pi0 check_pi0_trace check-pi0-trace \
	check_pickin_roots check-pickin-roots

all: check

check: check-eemm digit-loss-eemm mc-digit-loss-eemm digit-loss-eemm-cdc

check-eemm: check_eemm_gamgam
	./check_eemm_gamgam

digit-loss-eemm: digit_loss_eemm_gamgam
	./digit_loss_eemm_gamgam

mc-digit-loss-eemm: mc_digit_loss_eemm_gamgam
	./mc_digit_loss_eemm_gamgam

digit-loss-eemm-cdc: digit_loss_eemm_cdc
	./digit_loss_eemm_cdc

check_eemm_gamgam: check_eemm_gamgam.c $(KINC2_COMMON) $(KINC2)/gamgam.c $(KINC2)/peripp.c \
		$(MIJ_HDR)
	$(CC) $(CFLAGS) -I$(KINC2) -I$(NUMERIC) -o $@ \
		check_eemm_gamgam.c $(KINC2_COMMON) \
		$(KINC2)/gamgam.c $(KINC2)/peripp.c -lm

digit_loss_eemm_gamgam: digit_loss_eemm_gamgam.c $(KINC2_COMMON) $(KINC2)/gamgam.c \
		$(MIJ_HDR) $(POLY_HDR)
	$(CC) $(CFLAGS) -O2 -I$(KINC2) -I$(NUMERIC) -o $@ \
		digit_loss_eemm_gamgam.c $(KINC2_COMMON) \
		$(KINC2)/gamgam.c -lm

mc_digit_loss_eemm_gamgam: mc_digit_loss_eemm_gamgam.c $(KINC2_COMMON) $(KINC2)/gamgam.c \
		$(MIJ_HDR) $(POLY_HDR)
	$(CC) $(CFLAGS) -O2 -I$(KINC2) -I$(NUMERIC) -o $@ \
		mc_digit_loss_eemm_gamgam.c $(KINC2_COMMON) \
		$(KINC2)/gamgam.c -lm

digit_loss_eemm_cdc: digit_loss_eemm_cdc.c $(KINC2_COMMON) $(KINC2)/gamgam.c \
		$(CDC)/cdc_fp.c $(ME)/eval_naive_cdc.c $(ME)/dressed_naive_cdc.c \
		$(MIJ_HDR) $(POLY_HDR) $(CDC_HDR)
	$(CC) $(CFLAGS) -O2 -I$(KINC2) -I$(NUMERIC) -I$(CDC) -I$(ME) -o $@ \
		digit_loss_eemm_cdc.c $(KINC2_COMMON) $(KINC2)/gamgam.c \
		$(CDC)/cdc_fp.c $(ME)/eval_naive_cdc.c $(ME)/dressed_naive_cdc.c -lm

scan_pi0_scaling: scan_pi0_scaling.c $(KINC2_COMMON) $(KINC2)/pi0.c
	$(CC) $(CFLAGS) -I$(KINC2) -o $@ \
		scan_pi0_scaling.c $(KINC2_COMMON) $(KINC2)/pi0.c -lm

check_gram_minors: check_gram_minors.c $(KINC2_COMMON) $(KINC2)/pi0.c
	$(CC) $(CFLAGS) -I$(KINC2) -o $@ \
		check_gram_minors.c $(KINC2_COMMON) $(KINC2)/pi0.c -lm

# pi0.c is vendored verbatim; PI0_ME adds the part4 erratum (issue #82).
PI0_ME = pi0_corrected.c $(KINC2)/pi0.c

mc_xsec_s_scan: mc_xsec_s_scan.c $(KINC2_COMMON) $(PI0_ME) pi0_corrected.h
	$(CC) $(CFLAGS) -I$(KINC2) -o $@ \
		mc_xsec_s_scan.c $(KINC2_COMMON) $(PI0_ME) -lm

# VEGAS scan of the pi0 integrand; links the thin vegas/ copy.
xsec_pi0_vegas: xsec_pi0_vegas.c $(KINC2_COMMON) $(PI0_ME) pi0_corrected.h \
		../vegas/vegas.c
	$(CC) $(CFLAGS) -O2 -I$(KINC2) -I../vegas -o $@ \
		xsec_pi0_vegas.c ../vegas/vegas.c $(KINC2_COMMON) \
		$(PI0_ME) -lm

# Short gate run (< 60 s); the exit status of --check is the verdict.
# The |M|^2 guard (issue #82) and the pickin s2-root guard (issue #125)
# run first; each takes well under 1 s.
check-xsec-pi0: check_pi0_trace check_pickin_roots xsec_pi0_vegas
	./check_pi0_trace
	./check_pickin_roots
	./xsec_pi0_vegas --check --calls 300000 --iters 10

# pi0 |M|^2 against an explicit trace (issue #82); well under 1 s.
check_pi0_trace: check_pi0_trace.c $(KINC2_COMMON) $(PI0_ME) pi0_corrected.h
	$(CC) $(CFLAGS) -O2 -I$(KINC2) -o $@ \
		check_pi0_trace.c $(KINC2_COMMON) $(PI0_ME) -lm

check-pi0-trace: check_pi0_trace
	./check_pi0_trace

# levi.dd2 of pickin vs its root-free form (issue #125); well under 1 s.
check_pickin_roots: check_pickin_roots.c pickin_corrected.c \
		$(KINC2)/mapt.c $(KINC2)/mapw.c $(KINC2)/mapla.c
	$(CC) $(CFLAGS) -O2 -I$(KINC2) -o $@ \
		check_pickin_roots.c pickin_corrected.c \
		$(KINC2)/mapt.c $(KINC2)/mapw.c $(KINC2)/mapla.c -lm

check-pickin-roots: check_pickin_roots
	./check_pickin_roots

clean:
	rm -f check_eemm_gamgam digit_loss_eemm_gamgam \
		mc_digit_loss_eemm_gamgam digit_loss_eemm_cdc \
		scan_pi0_scaling check_gram_minors mc_xsec_s_scan \
		xsec_pi0_vegas check_pi0_trace check_pickin_roots *.o
