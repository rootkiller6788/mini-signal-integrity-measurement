# Makefile for mini-crosstalk-near-far-end-measure
CC      := gcc
CFLAGS  := -std=c11 -O2 -Iinclude -D_USE_MATH_DEFINES
LDFLAGS := -lm

SRCDIR  := src
INCDIR  := include
TESTDIR := tests
EXDIR   := examples

LIBSRCS := $(SRCDIR)/coupled_tline.c $(SRCDIR)/crosstalk_measure.c $(SRCDIR)/tdr_analysis.c $(SRCDIR)/s_parameter_utils.c
LIBOBJS := $(LIBSRCS:.c=.o)

TESTSRCS := $(TESTDIR)/test_crosstalk.c
TESTOBJS := $(TESTSRCS:.c=.o)

EXAMPLES := $(EXDIR)/ex1_microstrip_crosstalk $(EXDIR)/ex2_pcie_budget $(EXDIR)/ex3_tdr_crosstalk $(EXDIR)/ex4_differential_crosstalk

.PHONY: all clean test examples lib

all: lib test examples

lib: $(LIBOBJS)
	@echo "  AR    libcrosstalk.a"
	@ar rcs libcrosstalk.a $(LIBOBJS)

$(SRCDIR)/%.o: $(SRCDIR)/%.c $(INCDIR)/crosstalk_defs.h $(INCDIR)/coupled_tline.h
	@echo "  CC    $<"
	@$(CC) $(CFLAGS) -c $< -o $@

test: lib $(TESTOBJS)
	@echo "  LD    test_crosstalk"
	@$(CC) $(CFLAGS) $(TESTOBJS) -L. -lcrosstalk $(LDFLAGS) -o $(TESTDIR)/test_crosstalk
	@echo "  RUN   test_crosstalk"
	@$(TESTDIR)/test_crosstalk

$(TESTDIR)/%.o: $(TESTDIR)/%.c
	@echo "  CC    $<"
	@$(CC) $(CFLAGS) -c $< -o $@

examples: lib ex1 ex2 ex3 ex4

ex1: lib
	$(CC) $(CFLAGS) $(EXDIR)/ex1_microstrip_crosstalk.c -L. -lcrosstalk $(LDFLAGS) -o $(EXDIR)/ex1_microstrip_crosstalk

ex2: lib
	$(CC) $(CFLAGS) $(EXDIR)/ex2_pcie_budget.c -L. -lcrosstalk $(LDFLAGS) -o $(EXDIR)/ex2_pcie_budget

ex3: lib
	$(CC) $(CFLAGS) $(EXDIR)/ex3_tdr_crosstalk.c -L. -lcrosstalk $(LDFLAGS) -o $(EXDIR)/ex3_tdr_crosstalk

ex4: lib
	$(CC) $(CFLAGS) $(EXDIR)/ex4_differential_crosstalk.c -L. -lcrosstalk $(LDFLAGS) -o $(EXDIR)/ex4_differential_crosstalk

run-examples: examples
	@echo Running all examples...
	@$(EXDIR)/ex1_microstrip_crosstalk
	@$(EXDIR)/ex2_pcie_budget
	@$(EXDIR)/ex3_tdr_crosstalk
	@$(EXDIR)/ex4_differential_crosstalk

count:
	@echo "include/ + src/ lines:"
	@cat $(INCDIR)/*.h $(SRCDIR)/*.c | wc -l

clean:
	rm -f $(LIBOBJS) $(TESTOBJS) libcrosstalk.a $(TESTDIR)/test_crosstalk $(EXDIR)/ex1_microstrip_crosstalk $(EXDIR)/ex2_pcie_budget $(EXDIR)/ex3_tdr_crosstalk $(EXDIR)/ex4_differential_crosstalk
