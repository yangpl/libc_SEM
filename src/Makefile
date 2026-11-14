CC = mpicc
CFLAGS ?= -O2 -g -Wall
CPPFLAGS += -I../include
LDLIBS += -lfftw3 -lm -lmpi -fopenmp
BIN = ../bin
SRC = $(wildcard *.c)
OBJ = $(SRC:.c=.o)
DEP = $(OBJ:.o=.d)
HDR = $(wildcard ../include/*.h)

.PHONY: all sem2d clean test
all: sem2d
sem2d: $(BIN)/sem2d

$(BIN)/sem2d: $(OBJ)
	mkdir -p $(BIN)
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $(OBJ) $(LDLIBS)

%.o: %.c $(HDR)
	$(CC) $(CPPFLAGS) $(CFLAGS) -MMD -MP -c $< -o $@

-include $(DEP)

test:
	python3 ../tests/run_tests.py

clean:
	rm -f $(OBJ) $(DEP) $(BIN)/sem2d
