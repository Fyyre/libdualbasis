# libdualbasis - spectral SDN methods from Parker, NPS, 2015.
CC ?= gcc
CFLAGS ?= -std=c99 -Wall -Wextra -Wpedantic -O2 -g
CPPFLAGS += -Iinclude -Isrc
LDLIBS = -lm

SRC = \
	src/version.c \
	src/util.c \
	src/graph.c \
	src/eigen.c \
	src/spectrum.c \
	src/centrality.c \
	src/mesh.c \
	src/control.c \
	src/phantom.c \
	src/particle.c \
	src/cover.c \
	src/route.c

OBJ = $(SRC:.c=.o)

.PHONY: all test clean

all: libdualbasis.a examples/closed_loop examples/testbed

libdualbasis.a: $(OBJ)
	ar rcs $@ $(OBJ)

src/%.o: src/%.c include/dualbasis.h src/util.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -c -o $@ $<

tests/test_dualbasis: tests/test_dualbasis.c libdualbasis.a
	$(CC) $(CPPFLAGS) $(CFLAGS) -o $@ tests/test_dualbasis.c libdualbasis.a $(LDLIBS)

examples/closed_loop: examples/closed_loop.c libdualbasis.a
	$(CC) $(CPPFLAGS) $(CFLAGS) -o $@ examples/closed_loop.c libdualbasis.a $(LDLIBS)

examples/testbed: examples/testbed.c libdualbasis.a
	$(CC) $(CPPFLAGS) $(CFLAGS) -o $@ examples/testbed.c libdualbasis.a $(LDLIBS)

test: tests/test_dualbasis
	./tests/test_dualbasis

clean:
	rm -f $(OBJ) libdualbasis.a tests/test_dualbasis examples/closed_loop examples/testbed
