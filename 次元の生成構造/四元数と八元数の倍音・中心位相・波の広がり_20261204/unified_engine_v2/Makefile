CXX := clang++
GMP_PREFIX := $(shell brew --prefix gmp 2>/dev/null || echo /opt/homebrew/opt/gmp)
CXXFLAGS := -std=c++17 -O3 -Wall -Wextra -I$(GMP_PREFIX)/include
LDFLAGS := -L$(GMP_PREFIX)/lib -Wl,-rpath,$(GMP_PREFIX)/lib -lgmp -pthread

TARGET := tri_unified_mp_engine
SRC := tri_unified_mp_engine.cpp

all: $(TARGET)

$(TARGET): $(SRC)
	$(CXX) $(CXXFLAGS) -o $@ $< $(LDFLAGS)

clean:
	rm -f $(TARGET)

.PHONY: all clean
