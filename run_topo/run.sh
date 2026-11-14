makevel nz=241 nx=257 v000=3000. > vp.bin
makevel nz=241 nx=257 v000=1732. > vs.bin
makevel nz=241 nx=257 v000=1000. > rho.bin

makevel nz=241 nx=257 v000=2700. > vp_init.bin
makevel nz=241 nx=257 v000=1632. > vs_init.bin


suwaveform type=ricker1 dt=0.001 ns=2000 fpeak=8 |sustrip > fricker.bin

echo "
===============================================================================
mode=1 //0, forward modeling; 1, FWI; 2, RTM; 3, source inversion; 4, FWI gradient
nt=2000 //number of time steps

n1=241
n2=257
d1=12.5
d2=12.5

acquifile=acqui
topofile=topo.txt
vpfile=vp_init.bin
vsfile=vs_init.bin
rhofile=rho.bin
wltfile=fricker.bin
freqmax=20 //2.5*f0 is the maximum freq

===============================================================================
idxpar=1,2 //rho=0, vp=1, vs=2
bound=1
minpar=1200,500
maxpar=3500,2800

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
mpirun -np 1 ../bin/sem2d `cat inputpar.txt`
