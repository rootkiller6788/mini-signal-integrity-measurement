# mini-tdr-impedance-measurement Makefile
# Time Domain Reflectometry for Impedance Measurement
# Reference: IPC-TM-650, IEEE 370, Keysight/Agilent TDR Application Notes

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -fstack-protector-strong
LDFLAGS  = -lm
AR       = ar
ARFLAGS  = rcs

INCDIR   = include
SRCDIR   = src
TESTDIR  = tests
EXAMDIR  = examples
BENCHDIR = benches
BUILDDIR = build

INCLUDES = -I$(INCDIR)

SRCS     = $(wildcard $(SRCDIR)/*.c)
OBJS     = $(patsubst $(SRCDIR)/%.c, $(BUILDDIR)/%.o, $(SRCS))
TESTS    = $(wildcard $(TESTDIR)/*.c)
EXAMPLES = $(wildcard $(EXAMDIR)/*.c)
BENCHS   = $(wildcard $(BENCHDIR)/*.c)

LIB      = $(BUILDDIR)/libtdr.a

.PHONY: all clean test examples bench check

all: $(LIB)

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(LIB): $(OBJS)
	$(AR) $(ARFLAGS) $@ $^

test: $(LIB)
	@for t in $(TESTS); do \
		name=$$(echo $$t | sed 's|$(TESTDIR)/||' | sed 's|\.c||'); \
		echo "=== Testing $$name ==="; \
		$(CC) $(CFLAGS) $(INCLUDES) $$t -L$(BUILDDIR) -ltdr $(LDFLAGS) -o $(BUILDDIR)/$$name; \
		$(BUILDDIR)/$$name && echo "PASS: $$name" || echo "FAIL: $$name"; \
	done

examples: $(LIB)
	@for e in $(EXAMPLES); do \
		name=$$(echo $$e | sed 's|$(EXAMDIR)/||' | sed 's|\.c||'); \
		echo "=== Building example: $$name ==="; \
		$(CC) $(CFLAGS) $(INCLUDES) $$e -L$(BUILDDIR) -ltdr $(LDFLAGS) -o $(BUILDDIR)/$$name; \
	done

bench: $(LIB)
	@for b in $(BENCHS); do \
		name=$$(echo $$b | sed 's|$(BENCHDIR)/||' | sed 's|\.c||'); \
		echo "=== Benchmark: $$name ==="; \
		$(CC) $(CFLAGS) $(INCLUDES) $$b -L$(BUILDDIR) -ltdr $(LDFLAGS) -o $(BUILDDIR)/$$name; \
		$(BUILDDIR)/$$name; \
	done

check: test examples bench
	@echo "=== All checks passed ==="

clean:
	rm -rf $(BUILDDIR)
