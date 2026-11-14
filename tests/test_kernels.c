/* Analytic checks for projection and diagonal mass assembly. */
#include "cstd.h"
#include "sem2d.h"

void gll_init(int,int,int,float*,float*,float**,int**,int**);
void mesh_init(acq_t*,sim_t*);
void mesh_proj(acq_t*,sim_t*,int,float**,float**);
void mass_matrix_init(sim_t*);
void mass_matrix_inverse(sim_t*);

static void check(int ok, const char *message)
{
  if(!ok) { fprintf(stderr, "FAIL: %s\n", message); exit(1); }
}

static float field(float x, float z)
{
  return 2.f + .3f*x - .2f*z + .01f*x*z;
}

static void run_case(float xmin, float zmin, int sloping)
{
  sim_t s = {0}; acq_t a = {0};
  s.N=4; s.ne1=s.ne2=2; s.ng1=s.ng2=9; s.ng12=81;
  s.n1=s.n2=11; s.d1=s.d2=1;
  a.xmin=xmin; a.zmin=zmin; a.zmax=zmin+10; a.xmax=xmin+10;
  s.xi=alloc1float(5); s.wi=alloc1float(5); s.dlag=alloc2float(5,5);
  s.w1=alloc1float(5); s.w2=alloc1float(5);
  s.map1=alloc2int(5,2); s.map2=alloc2int(5,2);
  s.coord=alloc4float(2,4,2,2); s.topo=alloc1float(3);
  for(int j=0;j<3;j++) s.topo[j]=zmin+(sloping ? .5f*j : 0.f);
  gll_init(4,2,2,s.xi,s.wi,s.dlag,s.map1,s.map2); mesh_init(&a,&s);
  float **fd=alloc2float(11,11), **sem=alloc2float(9,9);
  for(int ix=0;ix<11;ix++) for(int iz=0;iz<11;iz++)
    fd[ix][iz]=field(xmin+ix,zmin+iz);
  mesh_proj(&a,&s,1,fd,sem);
  float maxerr=0;
  for(int ix=0;ix<9;ix++) for(int iz=0;iz<9;iz++) {
    int ex=MIN(ix/4,1), kx=ix-4*ex;
    int ez=MIN(iz/4,1), kz=iz-4*ez;
    float x=xmin+5*(ex+.5f*(s.xi[kx]+1));
    float top=zmin+(sloping ? .1f*(x-xmin) : 0.f);
    float z=top+(a.zmax-top)*.5f*(ez+.5f*(s.xi[kz]+1));
    maxerr=fmaxf(maxerr,fabsf(sem[ix][iz]-field(x,z)));
  }
  check(maxerr<2.e-5f,"bilinear field must be exact at all SEM nodes, including boundaries");
  mesh_proj(&a,&s,0,fd,sem);
  for(int ix=0;ix<11;ix++) for(int iz=0;iz<11;iz++) {
    float x=xmin+ix,z=zmin+iz;
    float top=zmin+(sloping ? .1f*ix : 0.f);
    float expected=z<top ? 0.f : field(x,z);
    check(fabsf(fd[ix][iz]-expected)<3.e-5f,"SEM-to-grid projection and above-surface mask");
  }
  s.Je=alloc4float(5,5,2,2); s.xi_z=alloc4float(5,5,2,2); s.xi_x=alloc4float(5,5,2,2);
  s.eta_z=alloc4float(5,5,2,2); s.eta_x=alloc4float(5,5,2,2);
  s.Mz=alloc2float(9,9); s.Mx=alloc2float(9,9); s.rho=alloc2float(9,9);
  for(int j=0;j<81;j++) { s.rho[0][j]=2; s.Mz[0][j]=NAN; s.Mx[0][j]=NAN; }
  mass_matrix_init(&s);
  float saved[81]; memcpy(saved,s.Mz[0],sizeof saved);
  double total=0;
  for(int j=0;j<81;j++) {
    check(isfinite(saved[j]) && saved[j]>0,"positive finite mass");
    total+=saved[j];
  }
  check(fabs(total-(sloping ? 190.:200.))<1.e-4,"mass integrates density over physical area");
  mass_matrix_inverse(&s); mass_matrix_init(&s);
  check(memcmp(saved,s.Mz[0],sizeof saved)==0,"mass rebuild after inversion must be identical");
  for(int j=0;j<81;j++) s.rho[0][j]*=2;
  mass_matrix_init(&s);
  for(int j=0;j<81;j++) check(s.Mz[0][j]==2*saved[j],"new density must replace previous mass");
  printf("PASS projection/mass: origin=(%g,%g), slope=%d, projection max error=%g\n",xmin,zmin,sloping,maxerr);
  free2float(fd); free2float(sem); free1float(s.xi); free1float(s.wi); free2float(s.dlag);
  free1float(s.w1); free1float(s.w2); free2int(s.map1); free2int(s.map2);
  free4float(s.coord); free1float(s.topo); free4float(s.Je); free4float(s.xi_z);
  free4float(s.xi_x); free4float(s.eta_z); free4float(s.eta_x);
  free2float(s.Mz); free2float(s.Mx); free2float(s.rho);
}

int main(void)
{
  run_case(0,0,0); run_case(13,7,0); run_case(13,7,1);
  return 0;
}
