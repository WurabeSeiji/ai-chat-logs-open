# bigexp_v0_5_sparse_seed_every_step_on_chosen_cells: macOS (Homebrew GMP, clang++) and Linux (system GMP, g++)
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

TARGET := tri_bigexp_sparse_seed_every_step_on_chosen_cells_engine
SRC := tri_bigexp_sparse_seed_every_step_on_chosen_cells_engine.cpp

all: $(TARGET)

$(TARGET): $(SRC)
	$(CXX) $(CXXFLAGS) -o $@ $< $(LDFLAGS)

clean:
	rm -f $(TARGET)

.PHONY: all clean
