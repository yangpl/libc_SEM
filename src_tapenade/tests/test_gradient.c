/* Whole-objective AD tests; no handwritten reverse or checkpoint code. */
#include <mpi.h>
#include "cstd.h"
#include "sem2d.h"
int iproc,nproc,ierr;
void sim_init(acq_t*,sim_t*); void sim_close(sim_t*);
void acq_init(acq_t*,sim_t*); void acq_close(acq_t*,sim_t*);
void mesh_init(acq_t*,sim_t*); void mesh_proj(acq_t*,sim_t*,int,float**,float**);
void fg_fwi_init(acq_t*,sim_t*,fwi_t*); void fg_fwi_close(void);
float fg_fwi(float*,float*);

/* Link-time instrumentation observes the actual Tapenade runtime schedule. */
static long advances,saves,restores,turns;
int __real_adBinomial_next(int*,int*);
int __wrap_adBinomial_next(int *action,int *step)
{
  int more=__real_adBinomial_next(action,step);
  if(more){
    if(*action==1) saves++;
    if(*action==2 || *action==3) restores++;
    if(*action==4) advances++;
    if(*action==5 || *action==6) turns++;
  }
  return more;
}
static void check(int ok,const char *msg)
{
  if(!ok){fprintf(stderr,"FAIL %s\n",msg); MPI_Abort(MPI_COMM_WORLD,1);}
}
int main(int argc,char **argv)
{
  MPI_Init(&argc,&argv); MPI_Comm_rank(MPI_COMM_WORLD,&iproc); MPI_Comm_size(MPI_COMM_WORLD,&nproc);
  initargs(argc,argv); sim_t s={0}; acq_t a={0}; fwi_t f={0}; s.mode=4;
  sim_init(&a,&s); acq_init(&a,&s); mesh_init(&a,&s);
  mesh_proj(&a,&s,1,s.fdrho,s.rho); mesh_proj(&a,&s,1,s.fdvp,s.vp); mesh_proj(&a,&s,1,s.fdvs,s.vs);
  int ids[]={1,2}; f.npar=2; f.idxpar=ids; f.n=2*s.ng12;
  fg_fwi_init(&a,&s,&f);
  float *x=alloc1float(f.n),*g=alloc1float(f.n),*h=alloc1float(f.n),*q=alloc1float(f.n),*v=alloc1float(f.n);
  for(int j=0;j<s.ng12;j++){x[j]=logf(s.vp[0][j]);x[s.ng12+j]=logf(s.vs[0][j]);}
  float f0=fg_fwi(x,g),repeat=fg_fwi(x,h);
  check(f0==repeat && !memcmp(g,h,f.n*sizeof(float)),"repeated objective/gradient");
  int budgets[]={1,3,8,98}; long first=0,last=0;
  for(int k=0;k<4;k++){
    s.nc=budgets[k]; advances=saves=restores=turns=0;
    repeat=fg_fwi(x,h);
    check(f0==repeat && !memcmp(g,h,f.n*sizeof(float)),"binomial budgets give bitwise-equal gradients");
    check(saves>0 && restores>0 && turns>0,"generated binomial runtime is actually used");
    if(k==0) first=advances;
    if(k==3) last=advances;
    if(!iproc) printf("PASS nsnap=%d advances=%ld saves=%ld restores=%ld turns=%ld\n",s.nc,advances,saves,restores,turns);
  }
  check(last<first,"larger binomial budget reduces recomputation");
  s.nc=3;
  for(int direction=0;direction<4;direction++){
    double gd=0;
    memset(v,0,f.n*sizeof(float));
    for(int par=0;par<2;par++) for(int j=0;j<s.ng2;j++) for(int i=0;i<s.ng1;i++){
      int k=par*s.ng12+j*s.ng1+i;
      if(direction<2 && par==direction) v[k]=sin(M_PI*i/(s.ng1-1))*sin(M_PI*j/(s.ng2-1));
      if(direction==2) v[k]=.3+.2*cos(.31*i+.37*j+par);
      if(direction==3) v[k]=sin(.73*(k+1));
      gd+=(double)g[k]*v[k];
    }
    double best=INFINITY,remainder[3];
    for(int k=0;k<3;k++){
      float eps=.02f/(1<<k); double linear=0;
      for(int j=0;j<f.n;j++){q[j]=x[j]+eps*v[j];linear+=(double)g[j]*(q[j]-x[j]);}
      float fp=fg_fwi(q,h);
      remainder[k]=fabs((double)fp-f0-linear);
      for(int j=0;j<f.n;j++) q[j]=x[j]-eps*v[j];
      float fm=fg_fwi(q,h);
      double fd=((double)fp-fm)/(2*eps),error=fabs(fd-gd)/fmax(fabs(fd),fabs(gd));
      best=fmin(best,error);
      if(!iproc) printf("Taylor direction=%d eps=%g AD=%.9g FD=%.9g error=%.3g remainder=%.3g\n",direction,eps,gd,fd,error,remainder[k]);
    }
    check(best<5e-3,"whole-objective directional derivative");
    check(remainder[0]>3*remainder[1] && remainder[1]>3*remainder[2],"second-order Taylor remainder");
    if(!iproc) printf("PASS Taylor direction=%d best relative error=%.6g\n",direction,best);
  }
  memcpy(q,x,f.n*sizeof(float));q[0]=logf(1.f);
  check(isinf(fg_fwi(q,h)),"invalid trial rejected");
  repeat=fg_fwi(x,h);
  check(repeat==f0 && !memcmp(g,h,f.n*sizeof(float)),"valid result after invalid trial");
  /* Isolate the last recorded sample: its residual must be differentiated. */
  for(int r=0;r<a.nrec;r++) for(int it=0;it<s.nt-1;it++) a.wdat[r][it]=0;
  float terminal=fg_fwi(x,g),largest=0;
  for(int j=0;j<f.n;j++) largest=MAX(largest,fabsf(g[j]));
  check(terminal>0 && largest>0,"nonzero terminal-sample objective/gradient");
  double terminal_gd=0,best_terminal=INFINITY;
  for(int j=0;j<f.n;j++){v[j]=g[j]/largest;terminal_gd+=(double)g[j]*v[j];}
  for(int k=0;k<3;k++){
    float eps=.01f/(1<<k);
    for(int j=0;j<f.n;j++) q[j]=x[j]+eps*v[j];
    float fp=fg_fwi(q,h);
    for(int j=0;j<f.n;j++) q[j]=x[j]-eps*v[j];
    float fm=fg_fwi(q,h);
    double fd=((double)fp-fm)/(2*eps);
    best_terminal=fmin(best_terminal,fabs(fd-terminal_gd)/fmax(fabs(fd),fabs(terminal_gd)));
  }
  check(best_terminal<5e-3,"terminal-only misfit directional derivative");
  if(!iproc) printf("PASS terminal-only misfit relative error=%.6g\n",best_terminal);
  fg_fwi_close(); free1float(x);free1float(g);free1float(h);free1float(q);free1float(v);
  acq_close(&a,&s);sim_close(&s);
  if(!iproc) puts("PASS whole-objective gradient and checkpoint tests");
  MPI_Finalize(); return 0;
}
