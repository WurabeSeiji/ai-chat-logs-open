# bitexact_v1_2_from_v1_1_octonion_cells_product_in_the_order_of_the_formula: macOS (Homebrew GMP, clang++) and Linux (system GMP, g++)
UNAME := $(shell uname -s)
ifeq ($(UNAME),Darwin)
CXX := clang++
GMP_PREFIX := $(shell brew --prefix gmp 2>/dev/null || echo /opt/homebrew/opt/gmp)
CXXFLAGS := -std=c++17 -O3 -Wall -Wextra -I$(GMP_PREFIX)/include
LDFLAGS := -L$(GMP_PREFIX)/lib -Wl,-rpath,$(GMP_PREFIX)/lib -lgmp -pthread
else
CXX := g++
CXXFLAGS := -std=c++17 -O3 -Wall -Wextra
LDFLAGS := -lgmp -pthread
endif

TARGET := tri_bitexact_octonion_product_in_the_order_of_the_formula_engine
SRC := tri_bitexact_octonion_product_in_the_order_of_the_formula_engine.cpp

all: $(TARGET)

$(TARGET): $(SRC)
	$(CXX) $(CXXFLAGS) -o $@ $< $(LDFLAGS)

clean:
	rm -f $(TARGET)

.PHONY: all clean
