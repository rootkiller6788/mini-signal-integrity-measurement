# Makefile — mini-differential-pair-skew-measurement
# Differential Pair Skew Measurement Library

CC       = gcc
CFLAGS   = -std=c11 -O2 -g
LDFLAGS  = -lm

INCDIR   = include
SRCDIR   = src
TESTDIR  = tests
EXDIR    = examples
BUILDDIR = build

CORE_SRCS = $(SRCDIR)/dp_skew_core.c \
            $(SRCDIR)/dp_skew_tdr.c \
            $(SRCDIR)/dp_skew_sparam.c \
            $(SRCDIR)/dp_skew_eye.c \
            $(SRCDIR)/dp_skew_jitter.c \
            $(SRCDIR)/dp_skew_compliance.c

CORE_OBJS = $(patsubst $(SRCDIR)/%.c,$(BUILDDIR)/%.o,$(CORE_SRCS))

TEST_SRCS = $(wildcard $(TESTDIR)/*.c)
TEST_BINS = $(patsubst $(TESTDIR)/%.c,$(BUILDDIR)/%,$(TEST_SRCS))

EXAMPLE_SRCS = $(wildcard $(EXDIR)/*.c)
EXAMPLE_BINS = $(patsubst $(EXDIR)/%.c,$(BUILDDIR)/%,$(EXAMPLE_SRCS))

.PHONY: all test examples clean

all: $(CORE_OBJS)
	@echo "Library objects built in $(BUILDDIR)/"
	@echo "Run 'make test' to build and execute tests."

$(BUILDDIR)/%.o: $(SRCDIR)/%.c
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

$(BUILDDIR)/%: $(TESTDIR)/%.c $(CORE_OBJS)
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) $< $(CORE_OBJS) -o $@ $(LDFLAGS)

$(BUILDDIR)/%: $(EXDIR)/%.c $(CORE_OBJS)
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) $< $(CORE_OBJS) -o $@ $(LDFLAGS)

test: $(TEST_BINS)
	@echo "================================================"
	@echo " Running Tests"
	@echo "================================================"
	@passed=0; failed=0; \
	for t in $(TEST_BINS); do \
		echo "--- $$(basename $$t) ---"; \
		if ./$$t; then \
			passed=$$((passed+1)); \
			echo "  [PASS] $$(basename $$t)"; \
		else \
			failed=$$((failed+1)); \
			echo "  [FAIL] $$(basename $$t)"; \
		fi; \
	done; \
	echo "================================================"; \
	echo "Results: $$passed passed, $$failed failed"; \
	if [ $$failed -gt 0 ]; then exit 1; fi

examples: $(EXAMPLE_BINS)
	@echo "Examples built in $(BUILDDIR)/"
	@for e in $(EXAMPLE_BINS); do \
		echo "Running $$(basename $$e)..."; \
		./$$e; \
		echo "---"; \
	done

clean:
	rm -rf $(BUILDDIR)

check:
	@for src in $(CORE_SRCS); do \
		echo "Checking $$src..."; \
		$(CC) $(CFLAGS) -I$(INCDIR) -fsyntax-only $$src || exit 1; \
	done
	@echo "All sources compile OK."
