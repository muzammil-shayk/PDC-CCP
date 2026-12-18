# Makefile for the SmogCast serial baseline.
#   make         build bin/serial
#   make test    build and run the tests
#   make clean   remove bin/
#   make bin/stencil_sweep   the layout experiment in 04_Baseline_Performance (not needed to run)
CC      ?= cc
CFLAGS  ?= -O2 -std=c11 -Wall -Wextra -Wpedantic
LDLIBS  = -lm

LIB = src/model.c src/stats.c src/io.c src/forecast.c

all: bin/serial

bin:
	mkdir -p bin

bin/serial: src/serial.c $(LIB) src/smogcast.h | bin
	$(CC) $(CFLAGS) -o $@ src/serial.c $(LIB) $(LDLIBS)

bin/test_smogcast: tests/test_smogcast.c $(LIB) src/smogcast.h | bin
	$(CC) $(CFLAGS) -o $@ tests/test_smogcast.c $(LIB) $(LDLIBS)

bin/stencil_sweep: tools/stencil_sweep.c $(LIB) src/smogcast.h | bin
	$(CC) $(CFLAGS) -o $@ tools/stencil_sweep.c $(LIB) $(LDLIBS)

test: bin/test_smogcast
	./bin/test_smogcast

clean:
	rm -rf bin

.PHONY: all test clean
