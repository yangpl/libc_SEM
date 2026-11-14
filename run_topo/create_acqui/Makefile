include Makefile.inc


SRC=$(wildcard *.f90)
OBJ=$(SRC:.f90=.o)
EXE=$(SRC:.f90=.x)
BIN=.

all: $(EXE)
#	mv *.x $(BIN)

%.x: %.o
	$(FC) $(FFLAGS) -o $@ $<

%.o: %.f90
	$(FC) $(FFLAGS) -c -o $@ $<

clean:
	$(RM)  $(BIN)/*.x *.o *.mod *~ \#* *_genmod.f90
