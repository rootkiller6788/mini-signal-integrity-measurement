# Makefile — mini-compliance-test-hdmi-usb-pcie
# Compliance test framework for HDMI, USB, and PCIe physical layers.
#
# Targets:
#   make all        — Build library and all examples
#   make test       — Build and run tests
#   make examples   — Build all example programs
#   make clean      — Remove built artifacts

CC      := gcc
CFLAGS  := -Wall -Wextra -std=c11 -O2 -g
INCLUDES := -Iinclude
LDFLAGS := -lm

SRC_DIR   := src
TEST_DIR  := tests
EXAMP_DIR := examples
BUILD_DIR := build

# Source files (exclude .lean from C compilation)
SRCS    := $(wildcard $(SRC_DIR)/*.c)
OBJS    := $(SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)

# Test files
TESTS_SRC := $(wildcard $(TEST_DIR)/*.c)
TESTS     := $(TESTS_SRC:$(TEST_DIR)/%.c=$(BUILD_DIR)/%)

# Example files
EXAMPLES_SRC := $(wildcard $(EXAMP_DIR)/*.c)
EXAMPLES     := $(EXAMPLES_SRC:$(EXAMP_DIR)/%.c=$(BUILD_DIR)/%)

# Library
LIB := $(BUILD_DIR)/libcompliance_test.a

.PHONY: all test examples clean

# Default target
all: $(LIB) $(EXAMPLES)

# Create build directory
$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

# Compile source files to objects
$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c | $(BUILD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

# Create static library
$(LIB): $(OBJS)
	$(AR) rcs $@ $^

# Build test executable
$(BUILD_DIR)/test_compliance: $(TEST_DIR)/test_compliance.c $(SRCS) | $(BUILD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -o $@ $(TEST_DIR)/test_compliance.c $(SRCS) $(LDFLAGS)

# Build example executables
$(BUILD_DIR)/example_hdmi_tmds_compliance: $(EXAMP_DIR)/example_hdmi_tmds_compliance.c $(SRCS) | $(BUILD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -o $@ $(EXAMP_DIR)/example_hdmi_tmds_compliance.c $(SRCS) $(LDFLAGS)

$(BUILD_DIR)/example_pcie_gen5_compliance: $(EXAMP_DIR)/example_pcie_gen5_compliance.c $(SRCS) | $(BUILD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -o $@ $(EXAMP_DIR)/example_pcie_gen5_compliance.c $(SRCS) $(LDFLAGS)

$(BUILD_DIR)/example_usb3_compliance: $(EXAMP_DIR)/example_usb3_compliance.c $(SRCS) | $(BUILD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -o $@ $(EXAMP_DIR)/example_usb3_compliance.c $(SRCS) $(LDFLAGS)

# Build all examples
examples: $(BUILD_DIR)/example_hdmi_tmds_compliance $(BUILD_DIR)/example_pcie_gen5_compliance $(BUILD_DIR)/example_usb3_compliance

# Build and run tests
test: $(BUILD_DIR)/test_compliance
	@echo "Running compliance test suite..."
	./$(BUILD_DIR)/test_compliance
	@echo "Test suite complete."

# Run all examples
run-examples: examples
	@echo "=== HDMI TMDS Compliance Example ==="
	./$(BUILD_DIR)/example_hdmi_tmds_compliance
	@echo ""
	@echo "=== PCIe Gen 5 Compliance Example ==="
	./$(BUILD_DIR)/example_pcie_gen5_compliance
	@echo ""
	@echo "=== USB 3.1 Gen 2 Compliance Example ==="
	./$(BUILD_DIR)/example_usb3_compliance

# Clean
clean:
	rm -rf $(BUILD_DIR)
