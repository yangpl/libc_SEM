#include "cstd.h"
#include "opt.h"
static float quadratic(float *x,float *g) { g[0]=2*(x[0]-3); return (x[0]-3)*(x[0]-3); }
static float reject(float *x,float *g) { (void)x;g[0]=NAN;return INFINITY; }
static void check(int ok,const char *msg) { if(!ok) err("optimizer check failed: %s",msg); }
int main(void)
{
  opt_t o={0}; o.nls=10;o.c1=1.e-4;o.c2=.9;
  float x=0,g,d=6;o.fk=quadratic(&x,&g);
  line_search(1,&x,&g,&d,quadratic,&o);
  check(!o.ls_fail && x==3 && g==0 && o.fk==0 && o.alpha==.5,"unconstrained Wolfe step");
  float xmin=0,xmax=1;x=0;d=6;o.bound=1;o.xmin=&xmin;o.xmax=&xmax;o.fk=quadratic(&x,&g);
  line_search(1,&x,&g,&d,quadratic,&o);
  check(!o.ls_fail && x==1 && o.fk==4,"projected step to bound");
  x=0;d=6;o.bound=0;o.fk=quadratic(&x,&g);o.nls=2;
  line_search(1,&x,&g,&d,reject,&o);
  check(o.ls_fail && x==0 && g==-6 && o.fk==9 && o.alpha==0,"failed trial restores x,g,f");
  o.nls=1;line_search(1,&x,&g,&d,quadratic,&o);
  check(o.ls_fail && x==0 && g==-6 && o.fk==9,"exhausted search rejects a step without sufficient decrease");
  d=-6;line_search(1,&x,&g,&d,quadratic,&o);
  check(o.ls_fail && x==0,"reject ascent direction");
  float tiny[2]={1.e-30f,1.e-30f};
  check(l2norm(2,tiny)>1.e-30f,"norm avoids float multiplication underflow");
  float sx=0,sy=0,*sk[]={&sx},*yk[]={&sy};o.kpair=1;
  x=1;g=-1;lbfgs_update(1,&x,&g,sk,yk,&o);
  check(o.kpair==0,"negative-curvature pair discarded");
  float q=0,rho=0,alp=0;
  check(!lbfgs_descent1(1,&g,&q,&rho,&alp,sk,yk,&o) && q==g,"empty L-BFGS history uses gradient");
  puts("PASS optimizer: Wolfe, projected Armijo, rollback, curvature and small norms");
  return 0;
}
