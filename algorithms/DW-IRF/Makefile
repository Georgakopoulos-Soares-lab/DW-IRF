CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17

all: build/dw_irf_center_select

build:
	mkdir -p build

build/dw_irf_center_select: src/dw_irf_center_select.cpp | build
	$(CXX) $(CXXFLAGS) $< -o $@

clean:
	rm -rf build/dw_irf_center_select build/*.o build/*.c build/*.exe

.PHONY: all clean build
