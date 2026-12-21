# Makefile for the SmogCast serial baseline (C++17).
#   make         build bin/serial
#   make test    build and run the tests
#   make clean   remove bin/
#   make bin/stencil_sweep   the layout experiment in 04_Baseline_Performance (not needed to run)
CXX      ?= c++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra -Wpedantic

LIB = src/model.cpp src/stats.cpp src/io.cpp src/forecast.cpp

all: bin/serial

bin:
	mkdir -p bin

bin/serial: src/serial.cpp $(LIB) src/smogcast.hpp | bin
	$(CXX) $(CXXFLAGS) -o $@ src/serial.cpp $(LIB)

bin/test_smogcast: tests/test_smogcast.cpp $(LIB) src/smogcast.hpp | bin
	$(CXX) $(CXXFLAGS) -o $@ tests/test_smogcast.cpp $(LIB)

bin/stencil_sweep: tools/stencil_sweep.cpp $(LIB) src/smogcast.hpp | bin
	$(CXX) $(CXXFLAGS) -o $@ tools/stencil_sweep.cpp $(LIB)

test: bin/test_smogcast
	./bin/test_smogcast

clean:
	rm -rf bin

.PHONY: all test clean
