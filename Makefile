# 2D plane strain Q4 site response. C++17, clang++, no external libraries, no Python.
# Template: 1D code/Makefile (sha256 fb9b0863..., recorded in input/reference_1d/MANIFEST.sha256); rewritten for the 2D layout.
# Build products and test_log.txt go to output/build/ only.
CXX      := clang++
CXXFLAGS := -std=c++17 -Wall -Wextra -Werror -O2
AR       := ar
BUILD    := output/build
GATE     := src/tests/stage_gate.txt
LOG      := $(BUILD)/test_log.txt

# Library modules: every src/*.cpp except drivers (drv_*) and perf_* helpers.
LIBSRC := $(filter-out src/drv_%.cpp src/perf_%.cpp,$(wildcard src/*.cpp))
LIBOBJ := $(LIBSRC:src/%.cpp=$(BUILD)/%.o)
LIB    := $(BUILD)/libsiteresp2d.a
# DEFERRED lists copied 1D tests that do not build yet (include paths, 1D-only modules); they are left out of every
# build. It is empty since stage 12, where the last two (c_input_motion, c_response_spectrum) were activated; they are
# entered in stage_gate.txt as `<stage> file:<name>`.
DEFERRED :=
TESTSRC := $(filter-out $(DEFERRED:%=src/tests/%.cpp),$(wildcard src/tests/c_*.cpp src/tests/s_*.cpp src/tests/b_*.cpp))
TESTBIN := $(TESTSRC:src/tests/%.cpp=$(BUILD)/%)

# Stage 13 run tests (system and benchmark runs on the client record and the stored 1D runs). They are built by `all` but
# NOT run by `make test`, and `make stage N=13` refuses to run them, until the read-only cpp-optimizer driver review is
# done and the coordinator passes S13_REVIEWED=yes (docs/math/13_system_verification.md A2 step 5: limits locked, c_13
# green, driver review, runs). c_13 (component tests) is not affected.
S13RUN := s_01 s_02 b_01 b_04
S13_REVIEWED ?= no
ifeq ($(S13_REVIEWED),yes)
TESTBIN_NOW := $(TESTBIN)
else
TESTBIN_NOW := $(filter-out $(S13RUN:%=$(BUILD)/%),$(TESTBIN))
endif
DRV := $(BUILD)/drv_s13

.PHONY: all lib test stage gate-check drv clean
.SECONDARY: $(LIBOBJ)

all: $(TESTBIN)
lib: $(LIB)

$(BUILD):
	mkdir -p $(BUILD)

$(BUILD)/%.o: src/%.cpp $(wildcard src/*.hpp) | $(BUILD)
	$(CXX) $(CXXFLAGS) -c $< -o $@

$(LIB): $(LIBOBJ)
	rm -f $@
	$(AR) rcs $@ $(LIBOBJ)

$(BUILD)/%: src/tests/%.cpp $(wildcard src/tests/*.hpp) $(wildcard src/*.hpp) $(LIB) | $(BUILD)
	$(CXX) $(CXXFLAGS) $< -L$(BUILD) -lsiteresp2d -o $@

# make drv: the stage 13 driver (built only; run it as `$(DRV) <run>` after the driver review).
drv: $(DRV)
$(DRV): src/drv_s13.cpp $(wildcard src/*.hpp) $(LIB) | $(BUILD)
	$(CXX) $(CXXFLAGS) $< -L$(BUILD) -lsiteresp2d -o $@

# make test: build every test executable and run those of TESTBIN_NOW (the stage 13 run tests only with S13_REVIEWED=yes);
# all run even after a failure; non-zero exit if any failed.
test: $(TESTBIN)
	@failed=""; log=$(LOG); \
	echo "make test log, $$(date '+%Y-%m-%d %H:%M:%S %Z')" | tee $$log; \
	test "$(S13_REVIEWED)" = yes || echo "NOTE: s_01 s_02 b_01 b_04 not run (driver review pending, S13_REVIEWED not set)" | tee -a $$log; \
	for t in $(TESTBIN_NOW); do \
	  echo "== $$t" | tee -a $$log; \
	  ./$$t > $$log.part 2>&1 || failed="$$failed $$t"; \
	  cat $$log.part; cat $$log.part >> $$log; \
	done; rm -f $$log.part; \
	awk '/^-- [0-9]+ passed, [0-9]+ skipped, [0-9]+ failed$$/ {p+=$$2; s+=$$4; f+=$$6} \
	  END {printf "TOTAL: %d passed, %d skipped, %d failed\n", p, s, f}' $$log | tee -a $$log; \
	if [ -n "$$failed" ]; then echo "FAILED:$$failed" | tee -a $$log; exit 1; \
	else echo "ALL TESTS PASSED" | tee -a $$log; fi

# make stage N=k: runs every test whose stage in $(GATE) is <= k, then `gate-check` on the log. The stage is NOT passed
# if any required ID is missing (no test file) or not PASS. A failing test stops the work; nothing is adjusted to make it
# pass. N >= 13 runs s_01, s_02, b_01, b_04 and is refused until S13_REVIEWED=yes (driver review done, see S13RUN above).
# The gate-check lines are shown and appended to the log with the prefix "gate: " (so that no log line starts with a test ID).
stage:
	@test -n "$(N)" || { echo "usage: make stage N=<1..13>"; exit 2; }
	@case "$(N)" in [1-9]|1[0-3]) ;; *) echo "make stage refused: N='$(N)' is not an integer in 1..13"; exit 2;; esac
	@if [ "$(N)" -ge 13 ] && [ "$(S13_REVIEWED)" != yes ]; then \
	  echo "make stage N=$(N) refused: the stage 13 run tests (s_01 s_02 b_01 b_04) run only after the read-only driver review; pass S13_REVIEWED=yes"; exit 2; fi
	@mkdir -p $(BUILD)
	@ids=$$(awk -v k=$(N) '!/^#/ && (NF==2 || NF==3) && $$1 ~ /^[0-9]+$$/ && $$1+0<=k && $$2 !~ /^file:/ {print $$2 ":" (NF==3 ? $$3 : 0)}' $(GATE)); \
	files=$$( { for e in $$ids; do echo "$${e%%:*}" | sed 's/[a-z]$$//'; done; \
	  awk -v k=$(N) '!/^#/ && NF==2 && $$1 ~ /^[0-9]+$$/ && $$1+0<=k && $$2 ~ /^file:/ {sub(/^file:/,"",$$2); print $$2}' $(GATE); } | sort -u); \
	log=$(LOG); echo "make stage N=$(N) log, $$(date '+%Y-%m-%d %H:%M:%S %Z')" | tee $$log; \
	bad=0; \
	for f in $$files; do \
	  if [ ! -f src/tests/$$f.cpp ]; then echo "MISSING test file src/tests/$$f.cpp" | tee -a $$log; bad=1; continue; fi; \
	  $(MAKE) --no-print-directory $(BUILD)/$$f > /dev/null || { echo "BUILD FAILED $$f" | tee -a $$log; bad=1; continue; }; \
	  ./$(BUILD)/$$f >> $$log 2>&1 || bad=1; \
	done; \
	gout=$$($(MAKE) --no-print-directory gate-check N=$(N) GATE=$(GATE) LOG=$$log); gc=$$?; \
	printf '%s\n' "$$gout"; printf '%s\n' "$$gout" | sed 's/^/gate: /' >> $$log; \
	[ $$gc -eq 0 ] || bad=1; \
	if [ $$bad -eq 0 ]; then echo "STAGE $(N): ALL REQUIRED TESTS PASS" | tee -a $$log; \
	else echo "STAGE $(N): NOT PASSED" | tee -a $$log; exit 1; fi

# make gate-check N=k [GATE=file LOG=file]: the ID rule of `stage` on an existing log (nothing is run, nothing is written).
# Entry `<stage> ID n` (stage <= k) passes iff exactly n log lines `ID` or `ID-*` end in " PASS", none contains " FAIL" and
# none contains "SKIPPED". Entry `<stage> ID` (no n, stage <= 12) passes iff a line "ID PASS" exists (old rule).
# For k >= 13 (S13 A2 step 2) NOT PASS, never ignored: an entry of stage >= 13 without n; a `file:` entry of stage >= 13;
# any non-blank, non-# line (any stage) with a field count other than 2 or 3, or a stage or n that is not a positive
# integer. For k <= 12 such lines are skipped as before. For every k also NOT PASS: a non-blank, non-# line whose stage
# field is not an integer in 1..13 (mistyped or out of range), and a gate file in which no entry is selected (empty or
# all-comment file). Output: `ID PASS (...)`, `ID NOT PASS (...)`, `line <i> NOT PASS (reason)` or `gate NOT PASS
# (reason)`; exit 1 if any, 2 on a missing file.
gate-check:
	@test -n "$(N)" || { echo "usage: make gate-check N=<1..13> [GATE=file LOG=file]"; exit 2; }
	@test -f "$(GATE)" || { echo "gate-check: cannot read GATE file $(GATE)"; exit 2; }
	@test -f "$(LOG)" || { echo "gate-check: cannot read LOG file $(LOG)"; exit 2; }
	@{ echo "SPEC|$(N)"; \
	awk -v k=$(N) ' \
	  /^[ \t]*$$/ || /^[ \t]*#/ { next } \
	  k >= 13 && (NF < 2 || NF > 3) { printf "BAD|%d|field count %d (need 2 or 3)\n", NR, NF; next } \
	  $$1 !~ /^[0-9]+$$/ || $$1 + 0 < 1 || $$1 + 0 > 13 { printf "BAD|%d|stage is not an integer in 1..13\n", NR; next } \
	  k >= 13 && NF == 3 && ($$3 !~ /^[0-9]+$$/ || $$3 + 0 < 1) { printf "BAD|%d|n is not a positive integer\n", NR; next } \
	  !(NF == 2 || NF == 3) { next } \
	  $$1 + 0 > k { next } \
	  k >= 13 && $$1 + 0 >= 13 && $$2 ~ /^file:/ { printf "BAD|%d|file: entry at stage >= 13 is not allowed\n", NR; next } \
	  k >= 13 && $$1 + 0 >= 13 && NF == 2 { printf "BAD|%d|entry without n at stage >= 13\n", NR; next } \
	  $$2 ~ /^file:/ { next } \
	  { printf "ENTRY|%s|%d\n", $$2, (NF == 3 ? $$3 : 0) }' "$(GATE)"; } | \
	awk -F'|' ' \
	  FNR == 1 { fileno++ } \
	  fileno == 1 { \
	    if ($$1 == "BAD") { printf "line %s NOT PASS (%s)\n", $$2, $$3; bad = 1 } \
	    else if ($$1 == "ENTRY") { ne++; id[ne] = $$2; need[ne] = $$3 + 0 } \
	    next } \
	  { for (i = 1; i <= ne; i++) { \
	      if (need[i] == 0 && index($$0, id[i] " PASS") == 1) legacy[i] = 1; \
	      if (index($$0, id[i]) == 1) { c = substr($$0, length(id[i]) + 1, 1); \
	        if (c == " " || c == "-") { \
	          if ($$0 ~ / PASS$$/) np[i]++; \
	          if (index($$0, " FAIL") > 0) nf[i]++; \
	          if (index($$0, "SKIPPED") > 0) ns[i]++ } } } } \
	  END { if (ne == 0 && !bad) { print "gate NOT PASS (no entry selected)"; bad = 1 } \
	    for (i = 1; i <= ne; i++) { \
	      if (need[i] == 0) { \
	        if (legacy[i]) printf "%s PASS\n", id[i]; \
	        else { printf "%s NOT PASS (missing, skipped or failed)\n", id[i]; bad = 1 } } \
	      else if (np[i] == need[i] && nf[i] == 0 && ns[i] == 0) \
	        printf "%s PASS (%d of %d required PASS lines, %d FAIL lines)\n", id[i], np[i], need[i], nf[i]; \
	      else { printf "%s NOT PASS (%d PASS lines, %d FAIL lines, %d SKIPPED lines; required exactly %d PASS, 0 FAIL, 0 SKIPPED)\n", \
	          id[i], np[i], nf[i], ns[i], need[i]; bad = 1 } } \
	    exit bad }' - "$(LOG)"

clean:
	rm -f $(BUILD)/*.o $(BUILD)/*.a
