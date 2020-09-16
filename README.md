# libc_SEM: An SEM modelling and inversion library

libc_SEM is an elastic seismic modelling and inversion toolkit based on spectral element method (SEM). The code is in C programming language, borrows some routines from Seismic Unix for convenient parameter parsing. The code should be able to do both 2D and 3D simulation, both synthetic and field data inversion. It can automatically switch the mode in case the data in SU format is supplied to the code.  The code has been parallelized in a shot independent manner to maximize the scalability and efficiency. The design of this code is to deliver a minimalist software with all fundamental elements.

In the numerical simulation, Kaiser-windowed interpolation has been used to inject the source and extract the wavefield from receivers. To reduce the computational cost effectively, a computing box is utilized to restrict the size of modelling at each time step. To efficiently build the inversion gradient with low memory consumption, the incident field is reconstructed by optimal checkpointing strategy. The nonlinear optimization employs l-BFGS algorithm, which leads to fast convergence with good approximation of Hessian. The simple depth preconditioning is employed to account for geometrical spreading of seismic wave propagation in space.

-------------------------------------------------------------------------------

Copyright (c) Pengliang Yang, 2018, Universite Grenoble Alpes

Homepage: https://yangpl.wordpress.com

E-mail: ypl.2100@gmail.com  


-------------------------------------------------------------------------------

Instructions to installation:

* MPICH and FFTW3 must be installed before compiling this code!

* Seismic Unix may be installed to visualize the data for convenience!


-------------------------------------------------------------------------------

Compilation of the code:

* Currently we set up the GNU compiler "mpicc" and the corresponding compiling flags in "Makefile". The users can easily switch to other compilers, for example, using Intel compiler "mpiicc". The compilation flags might need to be modified.

* To compile:

  cd ./src

  make
  
  Then the executable will be placed at ./bin with a name "sem".


-------------------------------------------------------------------------------
Running the code:

* To run a modelling job,

  cd ./run

  Modify script make_input_file.sh to have "mode=0" and "vpfile=vp". It will automatically generate the input parameter file and lunch the modelling:

  bash make_input_file.sh

  The last line is a MPI execution using binary /bin/fdm: mpirun -np 4 ../bin/fdm $(cat inputpar.txt).  Here, we perform modeling for 4 shots (each process will be responsible for one shot). The simulated data are named as "dat_xxxx" where xxxx is the shot/process index. The data can be visualized by Seismic Unix:

  
  

