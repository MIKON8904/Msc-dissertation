# Makefile for building metis_reorder

CC = gcc
CFLAGS = -O2 -Wall -I/usr/local/include
LDFLAGS = -L/usr/local/lib -lmetis
TARGET = metis_reorder
SRC = metis.c mmio.c

all: $(TARGET)

$(TARGET): $(SRC)
	$(CC) $(CFLAGS) -o $@ $(SRC) $(LDFLAGS)

clean:
	rm -f $(TARGET)