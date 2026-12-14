# Modified for DW-IRF in the 2026-11-26 source snapshot.
# Derived from the IRF 3.09 build file. See docs/licensing.md.
# Archit Patil's original DW-IRF contributions: AGPL-3.0-or-later.

CC ?= gcc
CFLAGS ?= -O2
LDFLAGS ?= -lm

TARGET = dw_irf
OBJS = irf.3.o easylife.o

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CC) $(OBJS) $(LDFLAGS) -o $@

irf.3.o: irf.3.c *.h
	$(CC) $(CFLAGS) -c irf.3.c -o $@

easylife.o: easylife.c easylife.h
	$(CC) $(CFLAGS) -c easylife.c -o $@

clean:
	rm -f $(TARGET) $(OBJS)

.PHONY: all clean
