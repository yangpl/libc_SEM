CC=mpicc # Intel compiler
CFLAGS= -g -Wall 

FFTW_INC =/home/pyang/software_alias/external/gcc/include/fftw # /applis/site/stow/gcc_4.4.6/fftw_3.3.3/include
FFTW_LIB =/home/pyang/software_alias/external/gcc/lib64  # /applis/site/stow/gcc_4.4.6/fftw_3.3.3/lib

# NETCDF_INC =/home/pyang/software_alias/external/gcc/include/netcdf # /applis/site/stow/gcc_4.4.6/netcdf_3.3.3/include
# NETCDF_LIB =/home/pyang/software_alias/external/gcc/lib64  # /applis/site/stow/gcc_4.4.6/netcdf_3.3.3/lib


BIN = ../bin
LIB = 	-L$(FFTW_LIB) -lfftw3 	-lm -lmpi -fopenmp 
INC = -I../include -I$(FFTW_INC)
HDR = $(wildcard *.h)
SRC = $(wildcard *.c)
OBJ = $(SRC:.c=.o)




all: clean sem2d

#important to have lflags here to compile with openmp
%.o: %.c $(HDR)
	$(CC) $(CFLAGS) -c $< -o $@ $(INC) $(LIB)

sem2d:	$(OBJ)
	$(CC) $(CFLAGS) -o $(BIN)/sem2d  $(OBJ) $(LIB)

clean:
	find . -name "*.o"   -exec rm {} \;
	find . -name "*.c%"  -exec rm {} \;
	find . -name "*.bck" -exec rm {} \;
	find . -name "*~"    -exec rm {} \;
	find . -name "\#*"   -exec rm {} \;
	rm -f $(OBJ) $(BIN)/* 


