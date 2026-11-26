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
