suwaveform type=ricker1 dt=0.0005 ns=2000 fpeak=8 |sustrip > fricker.bin

echo " 
===============================================================================
mode=0 //0, forward modeling; 1, FWI; 2, RTM; 3, source inversion; 4, FWI gradient

acquifile=acqui.txt
rhofile=models/rho.bin
vpfile=models/vp.bin
vsfile=models/vs.bin
wltfile=fricker.bin
topofile=topo.txt

nt=2000 //number of time steps
dt=0.0005 //temporal sampling
n1=141 //size of input FD model
n2=141 //size of input FD model
d1=5 //grid spacing of the input FD model
d2=5 //grid spacing of the input FD model
ne1=25 //number of SEM elements in z direction
ne2=25 //number of SEM elements in x direction
freqmax=20 //2.5*f0 is the maximum freq
dr=1 //exact discrete gradient; dr>1 requires an error study


===============================================================================
niter=50 //number of iterations using l-BFGS
nls=20 //number of line search per iteration
npair=5 //memory length in l-BFGS
invpar=1,2 //0,invert rho; 1,invert vp; 2, invert vs

bound=0 //bound the inversion parameters
minpar=1200,700 //lower bound for inversion parameters indexed above
maxpar=3700,2400 //upper bound for inversion parameters indexed above


===============================================================================
dxwdat=100 //dx for data weighting
xwdat=0,0.3,0.7,1,1 //weights for dx increment

===============================================================================
muteopt=0 //0, no mute; 1, front mute; 2, tail mute; 3, front and tail mute
ntaper=20 //number of points for taper
xmute1=50,775.8,2227.4 
tmute1=0.1,0.4,1 
xmute2=50,603.3,1954.3 
tmute2=0.3,0.64,1

" >inputpar.txt

#to run sem2d code: 
mpirun -np 1 ../bin/sem2d $(cat inputpar.txt)
