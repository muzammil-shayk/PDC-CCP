# Makefile for the SmogCast serial baseline.
#   make         build bin/serial and bin/gen_data
#   make test    build and run the tests
#   make clean   remove bin/
CC      ?= cc
CFLAGS  ?= -O2 -std=c11 -Wall -Wextra -Wpedantic
LDLIBS  = -lm

LIB = src/model.c src/stats.c src/io.c src/generator.c src/forecast.c

all: bin/serial bin/gen_data

bin:
	mkdir -p bin

bin/serial: src/serial.c $(LIB) src/smogcast.h | bin
	$(CC) $(CFLAGS) -o $@ src/serial.c $(LIB) $(LDLIBS)

bin/gen_data: src/gen_data.c $(LIB) src/smogcast.h | bin
	$(CC) $(CFLAGS) -o $@ src/gen_data.c $(LIB) $(LDLIBS)

bin/test_smogcast: tests/test_smogcast.c $(LIB) src/smogcast.h | bin
	$(CC) $(CFLAGS) -o $@ tests/test_smogcast.c $(LIB) $(LDLIBS)

test: bin/test_smogcast
	./bin/test_smogcast

clean:
	rm -rf bin

.PHONY: all test clean
