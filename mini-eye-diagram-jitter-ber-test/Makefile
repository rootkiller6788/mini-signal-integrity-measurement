# Makefile — mini-eye-diagram-jitter-ber-test
# Builds library, tests, examples, demos, and benchmarks.
# Reference: SKILL.md §5.1

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g -Iinclude -D_USE_MATH_DEFINES
LDFLAGS  = -lm

# Source files for the library
LIB_SRCS = src/eye_diagram.c \
           src/jitter_analysis.c \
           src/ber_test.c \
           src/si_measurement.c \
           src/jitter_separation.c \
           src/pattern_analysis.c

LIB_OBJS = $(LIB_SRCS:.c=.o)

# Test
TEST_SRC   = tests/test_main.c
TEST_BIN   = tests/test_main

# Examples
EX_SRC1 = examples/example_eye_basic.c
EX_SRC2 = examples/example_jitter_ber.c
EX_SRC3 = examples/example_pcie_compliance.c
EX_BIN1 = examples/example_eye_basic
EX_BIN2 = examples/example_jitter_ber
EX_BIN3 = examples/example_pcie_compliance

# Demo
DEMO_SRC = demos/eye_diagram_demo.c
DEMO_BIN = demos/eye_diagram_demo

# Benchmark
BENCH_SRC = benches/bench_ber.c
BENCH_BIN = benches/bench_ber

.PHONY: all clean test examples run-examples

all: test examples

# ─── Library objects ───

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

# ─── Test ───

$(TEST_BIN): $(TEST_SRC) $(LIB_OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN)

# ─── Examples ───

$(EX_BIN1): $(EX_SRC1) $(LIB_OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

$(EX_BIN2): $(EX_SRC2) $(LIB_OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

$(EX_BIN3): $(EX_SRC3) $(LIB_OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

examples: $(EX_BIN1) $(EX_BIN2) $(EX_BIN3)

# ─── Demo ───

$(DEMO_BIN): $(DEMO_SRC) $(LIB_OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

demo: $(DEMO_BIN)

# ─── Benchmark ───

$(BENCH_BIN): $(BENCH_SRC) $(LIB_OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

bench: $(BENCH_BIN)

# ─── Run examples ───

run-example1: $(EX_BIN1)
	./$(EX_BIN1)

run-example2: $(EX_BIN2)
	./$(EX_BIN2)

run-example3: $(EX_BIN3)
	./$(EX_BIN3)

run-examples: run-example1 run-example2 run-example3

# ─── Clean ───

clean:
	rm -f src/*.o
	rm -f $(TEST_BIN).exe $(TEST_BIN)
	rm -f $(EX_BIN1).exe $(EX_BIN1)
	rm -f $(EX_BIN2).exe $(EX_BIN2)
	rm -f $(EX_BIN3).exe $(EX_BIN3)
	rm -f $(DEMO_BIN).exe $(DEMO_BIN)
	rm -f $(BENCH_BIN).exe $(BENCH_BIN)
