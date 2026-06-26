# Makefile for mini-power-integrity-pdn-impedance
# PDN Impedance Analysis Library
#
# Reference: Smith & Bogatin "Principles of Power Integrity" (2017)
#            Swaminathan & Engin "Power Integrity Modeling" (2007)
#            Bogatin "Signal and Power Integrity Simplified" (2020)
#
# Course coverage: MIT 6.334, Stanford EE292, Berkeley EE290C,
#   Illinois ECE 451, Michigan EECS 411, Georgia Tech ECE 6360,
#   TU Munich HF, ETH 227-0455, Tsinghua EMC

CC = gcc
CFLAGS = -Wall -Wextra -std=c99 -O2 -I./include
LDFLAGS = -lm

SRCDIR = src
TESTDIR = tests
EXAMPLEDIR = examples
BUILDDIR = build

SRCS = $(wildcard $(SRCDIR)/*.c)
OBJS = $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)

TEST_SRCS = $(wildcard $(TESTDIR)/*.c)
TEST_BINS = $(TEST_SRCS:$(TESTDIR)/%.c=$(BUILDDIR)/%)

EXAMPLE_SRCS = $(wildcard $(EXAMPLEDIR)/*.c)
EXAMPLE_BINS = $(EXAMPLE_SRCS:$(EXAMPLEDIR)/%.c=$(BUILDDIR)/%)

.PHONY: all clean test examples

all: $(OBJS)
	@echo "PDN Impedance Library built: $(words $(OBJS)) object files."

$(BUILDDIR)/%.o: $(SRCDIR)/%.c
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

test: $(TEST_BINS)
	@echo "=== PDN Tests ==="
	@for t in $(TEST_BINS); do ./$$t && echo "PASS: $$t" || echo "FAIL: $$t"; done

$(BUILDDIR)/%: $(TESTDIR)/%.c $(OBJS)
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

examples: $(EXAMPLE_BINS)
	@echo "=== PDN Examples ==="
	@for e in $(EXAMPLE_BINS); do echo "--- $$e ---"; ./$$e; done

$(BUILDDIR)/%: $(EXAMPLEDIR)/%.c $(OBJS)
	@mkdir -p $(BUILDDIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

clean:
	rm -rf $(BUILDDIR)
