/* Finite differences and transpose tests of the implemented discrete FWI. */
#include <mpi.h>
#include "cstd.h"
#include "sem2d.h"
int iproc,nproc,ierr;
void sim_init(acq_t*,sim_t*);void sim_close(sim_t*);
void acq_init(acq_t*,sim_t*);void acq_close(acq_t*,sim_t*);
void mesh_init(acq_t*,sim_t*);void mesh_proj(acq_t*,sim_t*,int,float**,float**);
void fg_fwi_init(acq_t*,sim_t*,fwi_t*);void fg_fwi_close(void);float fg_fwi(float*,float*);
void setup_rho_cij(sim_t*);void examine_dt_dx(acq_t*,sim_t*);
void mass_matrix_init(sim_t*);void mass_matrix_abc(sim_t*);void mass_matrix_inverse(sim_t*);
void timestepping_init(sim_t*,int);void timestepping_close(sim_t*,int);
void computing_box_init(acq_t*,sim_t*,int);void computing_box_close(sim_t*,int);
void timestepping_prediction(sim_t*,int,int);void timestepping_resolution(sim_t*,int,int);
void timestepping_correction(sim_t*,int,int);void apply_abc(sim_t*,int);
void adjoint_step(sim_t*,int,float**,float**,int,float**,float**,float**,float**,float**,float**,float**);

static void check(int ok,const char *msg)
{
  if(!ok) {fprintf(stderr,"FAIL %s\n",msg);MPI_Abort(MPI_COMM_WORLD,1);}
}

static void transpose_test(sim_t *s,acq_t *a)
{
  setup_rho_cij(s);examine_dt_dx(a,s);mass_matrix_init(s);mass_matrix_abc(s);mass_matrix_inverse(s);
  timestepping_init(s,0);timestepping_init(s,1);
  computing_box_init(a,s,0);computing_box_init(a,s,1);
  float **qz=alloc2float(s->ng1,s->ng2),**qx=alloc2float(s->ng1,s->ng2);
  float *initial=alloc1float(4*s->ng12),*dual=alloc1float(4*s->ng12);
  float **state[]={s->fwd_uz,s->fwd_ux,s->fwd_vz,s->fwd_vx};
  float **adj[]={s->adj_uz,s->adj_ux,s->adj_vz,s->adj_vx};
  int times[]={0,17,s->nt-1};
  for(int t=0;t<3;t++){
    for(int k=0;k<4;k++)for(int i=0;i<s->ng12;i++){
      initial[k*s->ng12+i]=(k<2 ? .001f : 1.f)*sin(.73*(i+1)+k);
      dual[k*s->ng12+i]=(k<2 ? 1.f : .001f)*cos(.37*(i+1)+k);
      state[k][0][i]=initial[k*s->ng12+i];adj[k][0][i]=dual[k*s->ng12+i];
    }
    int it=times[t];
    timestepping_prediction(s,it,0);timestepping_resolution(s,it,0);apply_abc(s,0);timestepping_correction(s,it,0);
    double left=0,right=0;
    for(int k=0;k<4;k++)for(int i=0;i<s->ng12;i++)left+=(double)state[k][0][i]*dual[k*s->ng12+i];
    adjoint_step(s,it,qz,qx,0,NULL,NULL,NULL,NULL,NULL,NULL,NULL);
    for(int k=0;k<4;k++)for(int i=0;i<s->ng12;i++)right+=(double)initial[k*s->ng12+i]*adj[k][0][i];
    double rel=fabs(left-right)/fmax(fabs(left),fabs(right));
    check(rel<2.e-5,"time-step transpose dot product");
    if(!iproc) printf("PASS transpose it=%d relative error=%.3g\n",it,rel);
  }
  free1float(initial);free1float(dual);free2float(qz);free2float(qx);
  timestepping_close(s,0);timestepping_close(s,1);computing_box_close(s,0);computing_box_close(s,1);
}

int main(int argc,char **argv)
{
  MPI_Init(&argc,&argv);MPI_Comm_rank(MPI_COMM_WORLD,&iproc);MPI_Comm_size(MPI_COMM_WORLD,&nproc);
  initargs(argc,argv);sim_t s={0};acq_t a={0};fwi_t f={0};s.mode=4;
  sim_init(&a,&s);acq_init(&a,&s);mesh_init(&a,&s);
  mesh_proj(&a,&s,1,s.fdrho,s.rho);mesh_proj(&a,&s,1,s.fdvp,s.vp);mesh_proj(&a,&s,1,s.fdvs,s.vs);
  transpose_test(&s,&a);
  int ids[]={0,1,2};f.npar=3;f.idxpar=ids;f.n=3*s.ng12;fg_fwi_init(&a,&s,&f);
  float *x=alloc1float(f.n),*g=alloc1float(f.n),*q=alloc1float(f.n),*h=alloc1float(f.n),*v=alloc1float(f.n);
  for(int i=0;i<s.ng12;i++){x[i]=logf(s.rho[0][i]);x[i+s.ng12]=logf(s.vp[0][i]);x[i+2*s.ng12]=logf(s.vs[0][i]);}
  float f0=fg_fwi(x,g);
  float repeat=fg_fwi(x,h);
  check(repeat==f0 && !memcmp(g,h,f.n*sizeof(float)),"repeatability of objective and gradient");
  free1int(s.cpit);s.cpit=alloc1int(s.nt);s.nc=s.nt; /* dr=1 full storage reference */
  repeat=fg_fwi(x,h);
  check(repeat==f0 && !memcmp(g,h,f.n*sizeof(float)),"checkpoint gradient equals full storage");
  s.nc=1;repeat=fg_fwi(x,h);
  check(repeat==f0 && !memcmp(g,h,f.n*sizeof(float)),"one-checkpoint gradient equals full storage");
  s.nc=3;
  if(!iproc) puts("PASS objective/gradient repeatability and full-storage agreement");
  for(int k=0;k<5;k++){
    memset(v,0,f.n*sizeof(float));double gd=0;
    for(int par=0;par<3;par++)for(int j=0;j<s.ng2;j++)for(int i=0;i<s.ng1;i++){
      int p=par*s.ng12+j*s.ng1+i;
      if(k<3 && par==k) v[p]=sin(3.141592653589793*i/(s.ng1-1))*sin(3.141592653589793*j/(s.ng2-1));
      if(k==3) v[p]=.3+.2*cos(.31*i+.37*j+par); /* Includes absorbing boundaries. */
      if(k==4) v[p]=sin(.73*(p+1)); /* Independent nodal variations, including GLL interfaces. */
      gd+=(double)g[p]*v[p];
    }
    double best=INFINITY, remainder[3];
    for(int e=0;e<3;e++){
      float eps=.02f/(1<<e);double actual_linear=0;
      for(int p=0;p<f.n;p++){q[p]=x[p]+eps*v[p];actual_linear+=(double)g[p]*(q[p]-x[p]);}
      float fp=fg_fwi(q,h);
      remainder[e]=fabs((double)fp-f0-actual_linear);
      for(int p=0;p<f.n;p++)q[p]=x[p]-eps*v[p];
      float fm=fg_fwi(q,h);
      double fd=((double)fp-fm)/(2*eps),rel=fabs(gd-fd)/fmax(fabs(gd),fabs(fd));
      best=fmin(best,rel);
      if(!iproc) printf("Taylor direction=%d eps=%g adjoint=%.9g FD=%.9g relative=%.3g remainder=%.3g\n",k,eps,gd,fd,rel,remainder[e]);
    }
    check(best<5.e-3,"directional derivative agreement within single-precision tolerance");
    check(remainder[0]>3*remainder[1] && remainder[1]>3*remainder[2],"second-order Taylor remainder");
    if(!iproc) printf("PASS Taylor direction=%d, best relative error=%.3g\n",k,best);
  }
  /* Reject invalid optimizer trials without corrupting a subsequent evaluation. */
  memcpy(q,x,f.n*sizeof(float));q[s.ng12]=logf(1.f);
  check(isinf(fg_fwi(q,h)),"reject nonphysical vp <= vs");
  repeat=fg_fwi(x,h);
  check(repeat==f0 && !memcmp(g,h,f.n*sizeof(float)),"valid evaluation after invalid trial");
  fg_fwi_close();free1float(x);free1float(g);free1float(q);free1float(h);free1float(v);
  acq_close(&a,&s);sim_close(&s);
  MPI_Finalize();return 0;
}
