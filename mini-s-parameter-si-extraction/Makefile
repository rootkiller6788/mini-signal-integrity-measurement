# Makefile for mini-s-parameter-si-extraction
CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g -Iinclude
LDFLAGS  = -lm

SRC = src/s_parameter.c src/deembed.c src/tdr.c src/eye_diagram.c src/si_metrics.c src/network_params.c
TESTS = tests/test_s_parameter.c tests/test_deembed.c tests/test_tdr.c tests/test_eye.c tests/test_si_metrics.c
EXAMPLES = examples/ex1_touchstone_load.c examples/ex2_trl_deembed.c examples/ex3_eye_diagram.c examples/ex4_impedance_profile.c

BUILD_DIR = build
LIB = $(BUILD_DIR)/libsi.a
OBJ = $(SRC:src/%.c=$(BUILD_DIR)/%.o)

.PHONY: all test examples clean count safety audit lean

all: $(LIB) test examples

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

$(BUILD_DIR)/%.o: src/%.c | $(BUILD_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(LIB): $(OBJ)
	ar rcs $@ $^

$(BUILD_DIR)/test_%: tests/test_%.c $(LIB) | $(BUILD_DIR)
	$(CC) $(CFLAGS) $< -L$(BUILD_DIR) -lsi $(LDFLAGS) -o $@

$(BUILD_DIR)/ex%: examples/ex%.c $(LIB) | $(BUILD_DIR)
	$(CC) $(CFLAGS) $< -L$(BUILD_DIR) -lsi $(LDFLAGS) -o $@

test: $(LIB)
	@echo "=== Building Tests ==="
	@for t in $(TESTS); do 		bn=$$(basename $$(basename $$t)); 		name=$${bn##*/}; 		echo "  Building $$name..."; 		$(CC) $(CFLAGS) $$t -L$(BUILD_DIR) -lsi $(LDFLAGS) -o $(BUILD_DIR)/$$name || exit 1; 	done
	@echo "=== Running Tests ==="
	@passed=0; total=0; 	for t in $(TESTS); do 		bn=$$(basename $$(basename $$t)); 		name=$${bn##*/}; 		echo; 		if $(BUILD_DIR)/$$name; then passed=$$((passed+1)); fi; 		total=$$((total+1)); 	done; 	echo; 	echo "=== $$passed/$$total test suites passed ==="

examples: $(LIB)
	@for e in $(EXAMPLES); do 		bn=$$(basename $$(basename $$e)); 		name=$${bn##*/}; 		echo "Building $$name..."; 		$(CC) $(CFLAGS) $$e -L$(BUILD_DIR) -lsi $(LDFLAGS) -o $(BUILD_DIR)/$$name; 	done
	@echo "=== Running Examples ==="
	@for e in $(EXAMPLES); do 		bn=$$(basename $$(basename $$e)); 		name=$${bn##*/}; 		echo; 		$(BUILD_DIR)/$$name; 	done

count:
	@echo "=== Line Count ==="
	@cat include/*.h src/*.c | wc -l
	@total=$$(cat include/*.h src/*.c | wc -l); 	if [ $$total -ge 3000 ]; then echo "PASS: >= 3000"; else echo "FAIL: < 3000"; fi

safety:
	@echo "=== Safety Review ==="
	@grep -rn "_fn[0-9]\|_aux[0-9]\|_ext[0-9]" include/ src/ tests/ 2>/dev/null || echo "No filler patterns (OK)"
	@grep -rn "TODO\|FIXME\|stub\|placeholder" include/ src/ tests/ 2>/dev/null && echo "WARNING" || echo "No TODO/FIXME (OK)"

clean:
	rm -rf $(BUILD_DIR) output.s2p

.PHONY: help
help:
	@echo "Targets: all test examples count safety clean"
