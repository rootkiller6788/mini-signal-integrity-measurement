# Makefile — mini-clock-jitter-phase-noise-measure
# Clock Jitter and Phase Noise Measurement
#
# Targets:
#   make          — build library and tests
#   make test     — run test suite
#   make examples — build all examples
#   make all      — build everything
#   make clean    — remove build artifacts

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g
INCLUDES = -Iinclude
LDFLAGS  = -lm

SRC_DIR  = src
TST_DIR  = tests
EX_DIR   = examples
DM_DIR   = demos
BN_DIR   = benches
BLD_DIR  = build

SRCS = $(SRC_DIR)/clock_jitter_types.c \
       $(SRC_DIR)/phase_noise_core.c \
       $(SRC_DIR)/jitter_measurement.c \
       $(SRC_DIR)/phase_noise_measurement.c \
       $(SRC_DIR)/jitter_decomposition.c \
       $(SRC_DIR)/allan_variance.c \
       $(SRC_DIR)/pll_noise_model.c \
       $(SRC_DIR)/jitter_application_utils.c

OBJS = $(SRCS:$(SRC_DIR)/%.c=$(BLD_DIR)/%.o)
LIB  = $(BLD_DIR)/libjitterpn.a

TEST_SRC = $(TST_DIR)/test_jitter_phase_noise.c
TEST_BIN = $(BLD_DIR)/test_jitter_phase_noise

EX1_SRC = $(EX_DIR)/example_jitter_measurement.c
EX2_SRC = $(EX_DIR)/example_phase_noise_analysis.c
EX3_SRC = $(EX_DIR)/example_jitter_decomposition.c
EX1_BIN = $(BLD_DIR)/example_jitter_measurement
EX2_BIN = $(BLD_DIR)/example_phase_noise_analysis
EX3_BIN = $(BLD_DIR)/example_jitter_decomposition

.PHONY: all test examples clean

all: $(LIB) $(TEST_BIN)

$(BLD_DIR):
	mkdir -p $(BLD_DIR)

$(LIB): $(BLD_DIR) $(OBJS)
	ar rcs $@ $(OBJS)

$(BLD_DIR)/%.o: $(SRC_DIR)/%.c
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(TEST_BIN): $(LIB) $(TEST_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(TEST_SRC) -L$(BLD_DIR) -ljitterpn $(LDFLAGS) -o $@

$(EX1_BIN): $(LIB) $(EX1_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(EX1_SRC) -L$(BLD_DIR) -ljitterpn $(LDFLAGS) -o $@

$(EX2_BIN): $(LIB) $(EX2_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(EX2_SRC) -L$(BLD_DIR) -ljitterpn $(LDFLAGS) -o $@

$(EX3_BIN): $(LIB) $(EX3_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(EX3_SRC) -L$(BLD_DIR) -ljitterpn $(LDFLAGS) -o $@

test: $(TEST_BIN)
	./$(TEST_BIN)

examples: $(EX1_BIN) $(EX2_BIN) $(EX3_BIN)

demo: $(EX1_BIN) $(EX2_BIN) $(EX3_BIN)
	./$(EX1_BIN)
	./$(EX2_BIN)
	./$(EX3_BIN)

bench: $(LIB)

clean:
	rm -rf $(BLD_DIR)
