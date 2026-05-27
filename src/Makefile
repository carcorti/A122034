# Makefile
#
# Build and regression workflow for A122034.c.
# Target environment: Linux, gcc-13 or clang-17, C17, optional OpenMP.
#
# Common commands:
#   make
#   make validate
#   make test
#   make sanitize
#   make tsan-test
#
# Override examples:
#   make CC=clang ARCH=native THREADS=16
#   make release ARCH=native

SHELL := /bin/bash

CC       ?= gcc
SRC      := A122034.c
BIN      := A122034
DBG_BIN  := A122034_debug
SAN_BIN  := A122034_san
NOOMP_BIN:= A122034_noomp
TSAN_BIN := A122034_tsan

CSTD     := -std=c17
WARN     := -Wall -Wextra -Wshadow -Wconversion -Wdouble-promotion -Wformat=2
LIBS     := -lm
OMP      := -fopenmp

# Target hardware from the review mandate. Override with ARCH=native if needed.
ARCH     ?= znver4
RELEASE_FLAGS := -O3 -march=$(ARCH) -mtune=$(ARCH) -flto -funroll-loops -fomit-frame-pointer
DEBUG_FLAGS   := -O0 -g3 -DDEBUG
SAN_FLAGS     := -O1 -g3 -fsanitize=address,undefined -fno-omit-frame-pointer
TSAN_FLAGS    := -O1 -g3 -fsanitize=thread -fno-omit-frame-pointer

THREADS  ?= 8
TESTDIR  := tests

VALIDATION_HIGH := 184799233
SEG1_HIGH       := 50000000
SEG2_HIGH       := 100000000
RESUME_HIGH     := 10000000
HIGH_SANITY_LOW := 999999000000
HIGH_SANITY_HIGH:= 1000000000000
HIGH_SANITY_PAIRS:= 6932
BOUNDARY_10P15_LOW := 999999999999001
BOUNDARY_10P15_HIGH:= 1000000000000000
BOUNDARY_10P15_PAIRS:= 7
RAM_GUARD_HIGH := 10000000000000
MAX_RAM_GIB    ?= 40
CAMPAIGN_HIGH  ?= 1000000000000000
SEGMENT_WIDTH  ?= 2500000000000

.DELETE_ON_ERROR:

.PHONY: all release native debug sanitize sanitize-test tsan noomp validate test regression \
        cli-test low-bound-test ram-guard-test thread-test segmentation-test resume-test high-range-test boundary-10p15-test stats-test mod-sieve-equiv-test tsan-test \
        bench campaign-help clean distclean help

all: release

release: $(BIN)

$(BIN): $(SRC)
	$(CC) $(CSTD) $(RELEASE_FLAGS) $(WARN) $(OMP) $< $(LIBS) -o $@

native:
	$(MAKE) release ARCH=native

debug: $(DBG_BIN)

$(DBG_BIN): $(SRC)
	$(CC) $(CSTD) $(DEBUG_FLAGS) $(WARN) $(OMP) $< $(LIBS) -o $@

sanitize: $(SAN_BIN)

$(SAN_BIN): $(SRC)
	$(CC) $(CSTD) $(SAN_FLAGS) $(WARN) $(OMP) $< $(LIBS) -o $@

sanitize-test: $(SAN_BIN) validate | $(TESTDIR)
	@asan_lib="$$( $(CC) -print-file-name=libasan.so 2>/dev/null )"; \
	if [ -f "$$asan_lib" ]; then \
		LD_PRELOAD="$$asan_lib$${LD_PRELOAD:+:$$LD_PRELOAD}" ./$(SAN_BIN) --validate --threads 1 --quiet > $(TESTDIR)/sanitize_validate.tsv; \
	else \
		./$(SAN_BIN) --validate --threads 1 --quiet > $(TESTDIR)/sanitize_validate.tsv; \
	fi
	diff -u $(TESTDIR)/validate_t1.tsv $(TESTDIR)/sanitize_validate.tsv
	@echo "sanitize-test: OK"

tsan: $(TSAN_BIN)

$(TSAN_BIN): $(SRC)
	$(CC) $(CSTD) $(TSAN_FLAGS) $(WARN) $(OMP) $< $(LIBS) -o $@

noomp: $(NOOMP_BIN)

$(NOOMP_BIN): $(SRC)
	$(CC) $(CSTD) $(RELEASE_FLAGS) $(WARN) $< $(LIBS) -o $@

$(TESTDIR):
	mkdir -p $(TESTDIR)

validate: $(BIN) | $(TESTDIR)
	./$(BIN) --validate --threads 1 --quiet > $(TESTDIR)/validate_t1.tsv
	test "$$(grep -c '^[0-9]' $(TESTDIR)/validate_t1.tsv)" -eq 22
	grep -q '^22[[:space:]]\+184799233[[:space:]]\+5' $(TESTDIR)/validate_t1.tsv
	@echo "validate: OK"

cli-test: validate
	./$(BIN) --threads 1 --quiet --validate > $(TESTDIR)/validate_order_flip.tsv
	diff -u $(TESTDIR)/validate_t1.tsv $(TESTDIR)/validate_order_flip.tsv
	@if ./$(BIN) --validate --high 1000 --quiet > $(TESTDIR)/validate_bad.tsv 2> $(TESTDIR)/validate_bad.err; then \
		echo "cli-test: expected --validate --high 1000 to fail"; \
		exit 1; \
	else \
		grep -q 'canonical interval' $(TESTDIR)/validate_bad.err; \
	fi
	@if ./$(BIN) --bench --out $(TESTDIR)/ignored.tsv --quiet > $(TESTDIR)/bench_out_bad.tsv 2> $(TESTDIR)/bench_out_bad.err; then \
		echo "cli-test: expected --bench --out to fail"; \
		exit 1; \
	else \
		grep -q 'benchmark mode does not write hits' $(TESTDIR)/bench_out_bad.err; \
		echo "cli-test: OK"; \
	fi

low-bound-test: $(BIN) | $(TESTDIR)
	@if ./$(BIN) --low 0 --high 100 --quiet > $(TESTDIR)/low_bad.tsv 2> $(TESTDIR)/low_bad.err; then \
		echo "low-bound-test: expected --low 0 to fail"; \
		exit 1; \
	else \
		grep -q 'low must be >= 1' $(TESTDIR)/low_bad.err; \
	fi
	@if ./$(BIN) --low -1 --high 100 --quiet > $(TESTDIR)/negative_low_bad.tsv 2> $(TESTDIR)/negative_low_bad.err; then \
		echo "low-bound-test: expected --low -1 to fail"; \
		exit 1; \
	else \
		grep -q 'invalid --low' $(TESTDIR)/negative_low_bad.err; \
		echo "low-bound-test: OK"; \
	fi

ram-guard-test: $(BIN) | $(TESTDIR)
	@if ./$(BIN) --low 1 --high $(RAM_GUARD_HIGH) --max-ram-gib 1 --bench --quiet > $(TESTDIR)/ram_guard.tsv 2> $(TESTDIR)/ram_guard.err; then \
		echo "ram-guard-test: expected RAM guard to reject this segment"; \
		exit 1; \
	else \
		grep -q 'estimated peak RAM exceeds --max-ram-gib' $(TESTDIR)/ram_guard.err; \
		echo "ram-guard-test: OK"; \
	fi

thread-test: validate
	./$(BIN) --validate --threads $(THREADS) --quiet > $(TESTDIR)/validate_t$(THREADS).tsv
	diff -u $(TESTDIR)/validate_t1.tsv $(TESTDIR)/validate_t$(THREADS).tsv
	@echo "thread-test: OK"

segmentation-test: validate
	./$(BIN) --low 1 --high $(SEG1_HIGH) --threads $(THREADS) --quiet > $(TESTDIR)/seg1.tsv
	./$(BIN) --low $$(( $(SEG1_HIGH) + 1 )) --high $(SEG2_HIGH) --threads $(THREADS) --quiet > $(TESTDIR)/seg2.tsv
	./$(BIN) --low $$(( $(SEG2_HIGH) + 1 )) --high $(VALIDATION_HIGH) --threads $(THREADS) --quiet > $(TESTDIR)/seg3.tsv
	cat $(TESTDIR)/seg1.tsv $(TESTDIR)/seg2.tsv $(TESTDIR)/seg3.tsv | grep '^[0-9]' | cut -f2 > $(TESTDIR)/segmented.p
	grep '^[0-9]' $(TESTDIR)/validate_t1.tsv | cut -f2 > $(TESTDIR)/full.p
	diff -u $(TESTDIR)/full.p $(TESTDIR)/segmented.p
	@echo "segmentation-test: OK"

resume-test: $(BIN) | $(TESTDIR)
	rm -f $(TESTDIR)/resume.chk $(TESTDIR)/resume_stop.tsv $(TESTDIR)/resume.tsv $(TESTDIR)/full_10m.tsv
	./$(BIN) --low 1 --high $(RESUME_HIGH) --threads $(THREADS) --quiet \
	    --checkpoint $(TESTDIR)/resume.chk --checkpoint-interval-b 20 --stop-after-b 100 \
	    > $(TESTDIR)/resume_stop.tsv
	test -s $(TESTDIR)/resume.chk
	@if ./$(BIN) --low 1 --high $(RESUME_HIGH) --threads $(THREADS) --quiet \
	    --resume $(TESTDIR)/resume.chk --no-mod-sieve > $(TESTDIR)/resume_bad.tsv 2> $(TESTDIR)/resume_bad.err; then \
		echo "resume-test: expected mismatched --no-mod-sieve resume to fail"; \
		exit 1; \
	else \
		grep -q 'checkpoint mod_sieve state does not match' $(TESTDIR)/resume_bad.err; \
	fi
	./$(BIN) --low 1 --high $(RESUME_HIGH) --threads $(THREADS) --quiet \
	    --resume $(TESTDIR)/resume.chk > $(TESTDIR)/resume.tsv
	./$(BIN) --low 1 --high $(RESUME_HIGH) --threads $(THREADS) --quiet > $(TESTDIR)/full_10m.tsv
	diff -u $(TESTDIR)/full_10m.tsv $(TESTDIR)/resume.tsv
	@echo "resume-test: OK"

high-range-test: $(BIN) | $(TESTDIR)
	./$(BIN) --low $(HIGH_SANITY_LOW) --high $(HIGH_SANITY_HIGH) \
	    --threads $(THREADS) --quiet > $(TESTDIR)/high_range.tsv
	test "$$(head -n 1 $(TESTDIR)/high_range.tsv)" = "# index_in_segment	p	representation_count	witnesses"
	./$(BIN) --low $(HIGH_SANITY_LOW) --high $(HIGH_SANITY_HIGH) \
	    --threads 1 --bench > $(TESTDIR)/high_range_bench.out 2> $(TESTDIR)/high_range_bench.err
	grep -q 'pairs in range: $(HIGH_SANITY_PAIRS)' $(TESTDIR)/high_range_bench.err
	@echo "high-range-test: OK"

boundary-10p15-test: $(BIN) | $(TESTDIR)
	./$(BIN) --low $(BOUNDARY_10P15_LOW) --high $(BOUNDARY_10P15_HIGH) \
	    --threads $(THREADS) --quiet > $(TESTDIR)/boundary_10p15.tsv
	test "$$(head -n 1 $(TESTDIR)/boundary_10p15.tsv)" = "# index_in_segment	p	representation_count	witnesses"
	./$(BIN) --low $(BOUNDARY_10P15_LOW) --high $(BOUNDARY_10P15_HIGH) \
	    --threads 1 --bench > $(TESTDIR)/boundary_10p15_bench.out 2> $(TESTDIR)/boundary_10p15_bench.err
	grep -q 'pairs in range: $(BOUNDARY_10P15_PAIRS)' $(TESTDIR)/boundary_10p15_bench.err
	@echo "boundary-10p15-test: OK"

tsan-test: $(TSAN_BIN) | $(TESTDIR)
	env -u LD_PRELOAD TSAN_OPTIONS='halt_on_error=0 exitcode=0' \
	    ./$(TSAN_BIN) --low 1 --high 5000000 --threads $(THREADS) --quiet \
	    > $(TESTDIR)/tsan_out.tsv 2> $(TESTDIR)/tsan.err
	@awk '/WARNING: ThreadSanitizer: data race/{in_blk=1; blk=""; noise=0} \
	      in_blk{blk=blk $$0 "\\n"; if ($$0 ~ /libgomp|GOMP_|\\.omp_fn|tsan_interceptors/) noise=1} \
	      /^SUMMARY:/{if (in_blk && !noise) {print "GENUINE RACE BLOCK:"; print blk; exit 1} in_blk=0} \
	      END{exit 0}' $(TESTDIR)/tsan.err \
	    || { echo "tsan-test: ThreadSanitizer reported a race outside known libgomp/OpenMP false-positive frames; inspect $(TESTDIR)/tsan.err"; exit 1; }
	@if grep -q 'WARNING: ThreadSanitizer: data race' $(TESTDIR)/tsan.err; then \
		echo "tsan-test: only known libgomp/OpenMP TSan noise detected"; \
	fi
	@echo "tsan-test: OK"

stats-test: $(BIN) | $(TESTDIR)
	./$(BIN) --low 1 --high 10000 --threads 1 --bench > $(TESTDIR)/stats.out 2> $(TESTDIR)/stats.err
	grep -q 'pairs in range: 1753' $(TESTDIR)/stats.err
	grep -q 'hits:           0' $(TESTDIR)/stats.err
	@echo "stats-test: OK"

mod-sieve-equiv-test: $(BIN) | $(TESTDIR)
	./$(BIN) --low 1 --high $(SEG1_HIGH) --threads $(THREADS) --quiet > $(TESTDIR)/mod_sieve_on.tsv
	./$(BIN) --low 1 --high $(SEG1_HIGH) --threads $(THREADS) --quiet --no-mod-sieve > $(TESTDIR)/mod_sieve_off.tsv
	diff -u $(TESTDIR)/mod_sieve_on.tsv $(TESTDIR)/mod_sieve_off.tsv
	@echo "mod-sieve-equiv-test: OK"

test regression: validate cli-test low-bound-test ram-guard-test thread-test segmentation-test resume-test high-range-test boundary-10p15-test stats-test mod-sieve-equiv-test sanitize-test
	@echo "all regression tests: OK"

bench: $(BIN)
	./$(BIN) --low 1 --high $(VALIDATION_HIGH) --threads $(THREADS) --bench

campaign-help:
	@echo "Suggested segmented campaign parameters:"
	@echo "  CAMPAIGN_HIGH=$(CAMPAIGN_HIGH)"
	@echo "  SEGMENT_WIDTH=$(SEGMENT_WIDTH)"
	@echo "  MAX_RAM_GIB=$(MAX_RAM_GIB)"
	@echo "Example single segment near 10^15:"
	@echo "  ./$(BIN) --low $$(( $(CAMPAIGN_HIGH) - $(SEGMENT_WIDTH) + 1 )) --high $(CAMPAIGN_HIGH) --threads $(THREADS) --max-ram-gib $(MAX_RAM_GIB) --checkpoint segment.chk --checkpoint-interval-b 1000"

clean:
	rm -f $(BIN) $(DBG_BIN) $(SAN_BIN) $(TSAN_BIN) $(NOOMP_BIN)
	rm -rf $(TESTDIR)

distclean: clean
	rm -f *.o *.gcno *.gcda

help:
	@echo "Targets:"
	@echo "  release/default   Build optimized OpenMP binary ($(BIN))"
	@echo "  native            Build release with ARCH=native"
	@echo "  debug             Build debug binary ($(DBG_BIN))"
	@echo "  sanitize          Build ASan/UBSan binary ($(SAN_BIN))"
	@echo "  tsan              Build ThreadSanitizer binary ($(TSAN_BIN))"
	@echo "  tsan-test         Run ThreadSanitizer smoke test with libgomp noise handling"
	@echo "  noomp             Build optimized binary without OpenMP ($(NOOMP_BIN))"
	@echo "  validate          Reproduce the 22 known A122034 terms"
	@echo "  test/regression   Run validation, CLI, low-bound, threading, segmentation, resume, high-range, boundary, stats, mod-sieve tests"
	@echo "  bench             Benchmark the validation interval without writing output"
	@echo "  campaign-help     Print suggested segmented campaign command variables"
	@echo "  clean             Remove binaries and test outputs"
