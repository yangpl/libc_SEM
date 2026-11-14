/* interface to implement l-BFGS algorithm 

   The Wolfe conditions can be found in Nocedal, Numerical Optimization,
   2nd edition, p.33

   The linesearch method in this code is based first on a bracketing
   strategy, then on a dichotomy algorithm. See a full description in:
   Numerical Optimizationn Theoretical and  Practical Aspects,
   J.F.Bonnans, J.C.Gilbert,  C. Lemaréchal, C.A. Sagastizábal,
   Springer-Verlag

   Reference:
   [1] Numerical Optimization, Nocedal, 2nd edition, 2006
   Algorithm 7.4 p. 178, Algorithm 7.5 p. 179
   [2] https://en.wikipedia.org/wiki/Limited-memory_BFGS

   Copyright (c) Pengliang Yang, 2020, Harbin Institute of Technology, China
   Copyright (c) Pengliang Yang, 2018, University Grenoble Alpes, France
   Homepage: https://yangpl.wordpress.com
   E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "opt.h"

float l2norm(int n, float *a)
/*< L2 norm of a vector >*/
{
  int i;
  double sum=0.;

  for(i=0; i<n; i++)	sum += (double)a[i]*a[i];
  sum=sqrt(sum);
  
  return sum;
}

float dotprod(int n, float *a, float *b)
/*< dot product of two vectors >*/
{
  int i;
  double sum=0.;

  for (i=0; i<n; i++)	sum += (double)a[i]*b[i];
  return sum;
}

void flipsign(int n, float *a, float *b)
/*< reverse the sign of the vector >*/
{
  int i;
  for (i=0; i<n; i++)	b[i]=-a[i];
}


void lbfgs_save(int n, float *x, float *g, float **sk, float **yk, opt_t *opt)
/*< save current model and gient >*/
{
  int i;
  if(opt->kpair < opt->npair){
    //save x and g if number of stored pairs does not exceeds maximum number of buffers
    memcpy(sk[opt->kpair], x, n*sizeof(float));//sk[opt->kpair]<--x
    memcpy(yk[opt->kpair], g, n*sizeof(float));//yk[opt->kpair]<--g
    opt->kpair += 1; // always we have: kpair<=npair
  }else{
    // otherwise erase oldest pair and save the new one by shift
    for(i=0; i < opt->npair-1; i++){
      memcpy(sk[i], sk[i+1], n*sizeof(float)); //sk[i+1]<--sk[i]
      memcpy(yk[i], yk[i+1], n*sizeof(float)); //yk[i+1]<--yk[i]
    }
    memcpy(sk[opt->npair-1], x, n*sizeof(float));
    memcpy(yk[opt->npair-1], g, n*sizeof(float));
  }
}

void lbfgs_update(int n, float *x, float *g, float **sk, float **yk, opt_t *opt)
/*< update current sk and yk >*/
{
  int i,j;
  j=opt->kpair-1;// kpair has been stored, index ranges between 0 and kpair-1
  for(i=0; i<n; i++){
    sk[j][i]=x[i]-sk[j][i];
    yk[j][i]=g[i]-yk[j][i];
  }
  double sy=0, ss=0, yy=0;
  for(i=0; i<n; i++){
    sy += (double)sk[j][i]*yk[j][i];
    ss += (double)sk[j][i]*sk[j][i];
    yy += (double)yk[j][i]*yk[j][i];
  }
  /* Discard curvature pairs that cannot define a positive inverse Hessian. */
  if(!isfinite(sy) || !isfinite(ss) || !isfinite(yy) || sy <= 1.e-6*sqrt(ss*yy))
    opt->kpair--;
}

void lbfgs_descent(int n, float *g, float *d, float **sk, float **yk, opt_t *opt)
/*< calculate search direction (two-loop recursion) >*/
{
  int i, j;
  float *rho, *q, *alpha, tmp0, tmp1, gamma, beta;

  if(opt->kpair == 0){ flipsign(n, g, d); return; }
  // safeguard
  tmp0=l2norm(n, sk[opt->kpair-1]);
  tmp1=l2norm(n, yk[opt->kpair-1]);
  if(!( tmp0>0. && tmp1>0.)){
    flipsign(n, g, d); //descent direction= -gradient
    return;
  }

  q=alloc1float(n);
  rho=alloc1float(opt->kpair);
  alpha=alloc1float(opt->kpair);

  //store the gradient in vector q
  memcpy(q, g, n*sizeof(float));

  // first loop
  for(i=opt->kpair-1; i>=0; i--){
    // calculate rho
    tmp0=dotprod(n, yk[i], sk[i]);
    tmp1=dotprod(n, sk[i], q);
    rho[i]=1./tmp0;
    alpha[i]=rho[i]*tmp1;
    for(j=0; j<n; j++) q[j] -= alpha[i]*yk[i][j];
  }

  // tmp0=dotprod(n, yk[opt->kpair-1], sk[opt->kpair-1]); //same as 1./rho[opt->kpair-1]
  tmp0=1./rho[opt->kpair-1];
  tmp1=dotprod(n, yk[opt->kpair-1], yk[opt->kpair-1]);
  gamma=tmp0/tmp1;     // initial Hessian=gamma* I
  for (j=0; j<n; j++)	d[j]=gamma*q[j];

  // second loop
  for(i=0; i<opt->kpair; i++){
    tmp0=dotprod(n, yk[i], d);
    beta=rho[i]*tmp0;
    tmp1=alpha[i]-beta;
    for(j=0; j<n; j++) d[j] += tmp1*sk[i][j];
  }

  // descent direction = - H^(-1)*g
  for(j=0; j<n; j++)	d[j]=-d[j];

  // deallocate variables
  free1float(q);
  free1float(alpha);
  free1float(rho);
}

bool lbfgs_descent1(int n, float *g, float *q, float *rho, float *alpha,
		    float **sk, float **yk, opt_t *opt)
/*< calculate search direction (1st loop of the two-loop recursion) >*/
{
  bool loop1=false;
  int i, j;
  float tmp0, tmp1;

  // store gradient in vector q
  memcpy(q, g, n*sizeof(float));
  if(opt->kpair == 0) return false;

  // safeguard a descent direction from negative gradient
  // d=-q=-g
  tmp0=l2norm(n, opt->sk[opt->kpair-1]);
  tmp1=l2norm(n, opt->yk[opt->kpair-1]);
  if(!( tmp0>0. && tmp1>0.))	return loop1;

  for(i=opt->kpair-1; i>=0; i--){
    // calculate rho
    tmp0=dotprod(n, yk[i], sk[i]);
    tmp1=dotprod(n, sk[i], q);
    rho[i]=1./tmp0;
    alpha[i]=rho[i]*tmp1;
    for(j=0; j<n; j++) q[j] -= alpha[i]*yk[i][j];
  }
  loop1=true; //done the 1st loop
  return loop1;
}

void lbfgs_descent2(int n, float *g, float *q, float *rho, float *alpha,
		    float **sk, float **yk, opt_t *opt)
/*< calculate search direction (2nd loop of the two-loop recursion) >*/
{
  int i, j;
  float tmp0, tmp1, gamma, beta;

  // tmp0=dotprod(n, yk[opt->kpair-1], sk[opt->kpair-1]); //same as 1./rho[opt->kpair-1]
  tmp0=1./rho[opt->kpair-1];
  tmp1=dotprod(n, yk[opt->kpair-1], yk[opt->kpair-1]);
  gamma=tmp0/tmp1; // initial Hessian=gamma* I
  for (j=0; j<n; j++)	q[j]=gamma*q[j];

  // second loop
  for(i=0; i<opt->kpair; i++){
    tmp0=dotprod(n, yk[i], q);
    beta=rho[i]*tmp0;
    tmp1=alpha[i]-beta;
    for(j=0; j<n; j++) q[j] += tmp1*sk[i][j];
  }
}


void boundx(float *x, int n, float *xmin, float *xmax)
/*< clip x based on lower and upper bounds >*/
{
  int i;

  for(i=0; i<n; i++){
    if(x[i]<xmin[i]) x[i] = xmin[i];
    if(x[i]>xmax[i]) x[i] = xmax[i];
  }
}

void line_search(int n, //dimension of x
		 float *x, //input vector x
		 float *g, //gradient of misfit function
		 float *d, //descent direction
		 opt_fg fg, //subroutine to evaluation function and gradient
		 opt_t *opt) //pointer of l-BFGS optimization parameters
/*< Wolfe line search, or projected Armijo when bounds are enabled >*/
{
  float *xk=alloc1float(n), *gk=alloc1float(n);
  double slope=0, low=0, high=INFINITY;
  float alpha=1;
  memcpy(xk,x,n*sizeof(float)); memcpy(gk,g,n*sizeof(float));
  opt->ls_fail=1;
  opt->ils=0;
  for(int j=0;j<n;j++) slope += (double)gk[j]*d[j];
  if(!isfinite(slope) || slope >= 0) goto finish;

  for(int trial=0;trial<opt->nls;trial++){
    double displacement_slope=0, trial_slope=0;
    int changed=0, finite_gradient=1;
    for(int j=0;j<n;j++) x[j]=xk[j]+alpha*d[j];
    if(opt->bound) boundx(x,n,opt->xmin,opt->xmax);
    for(int j=0;j<n;j++){
      displacement_slope += (double)gk[j]*(x[j]-xk[j]);
      changed |= x[j] != xk[j];
    }
    if(!changed || displacement_slope >= 0) break;
    float cost=fg(x,g);
    opt->igrad++;
    opt->ils=trial+1;
    opt->alpha=alpha; /* The last evaluated step, not a proposed next step. */
    for(int j=0;j<n;j++){
      finite_gradient &= isfinite(g[j]);
      trial_slope += (double)g[j]*d[j];
    }
    int armijo=isfinite(cost) && finite_gradient &&
      cost <= opt->fk+opt->c1*displacement_slope;
    /* With projection the path has corners: use projected Armijo, not
       the Wolfe derivative along the original, unclipped direction. */
    if(armijo && (opt->bound || trial_slope >= opt->c2*slope)){
      opt->fk=cost; opt->ls_fail=0; break;
    }
    if(!armijo) high=alpha;
    else low=alpha;
    alpha=isfinite(high) ? .5*(low+high) : 5*alpha;
  }
finish:
  if(opt->ls_fail){
    memcpy(x,xk,n*sizeof(float)); memcpy(g,gk,n*sizeof(float));
    opt->alpha=0;
  }
  free1float(xk); free1float(gk);
}


void cg_solve(int n, //dimension of x
	      float *x, //input vector x
	      float *g, //gradient of misfit function
	      float *d, //descent direction
	      opt_Hv Hv, //subroutine to evaluation function and gradient
	      opt_t *opt) //pointer of l-BFGS optimization parameters
{
  int i,k;
  float rsold, rsnew, rs0, pAp, alp, beta;
  float tol = 1e-3;

  float *r = alloc1float(n);
  float *p = alloc1float(n);
  float *Ap = alloc1float(n);
  //assume x0=d=0; then r0=b-Ax0=b=-g
  memset(d, 0, n*sizeof(float));
  rsold = 0;
  for(i=0; i<n; i++) {
    r[i] = -g[i];  
    p[i] = r[i];
    rsold += r[i]*r[i];
  }
  rs0 = rsold;
  for(k=0; k<opt->ncg; k++){
    Hv(x, p, Ap);//compute Ap

    pAp = 0;
    for(i=0; i<n; i++) pAp += p[i]*Ap[i];
    alp = rsold/pAp;

    rsnew = 0;
    for(i=0; i<n; i++){
      d[i] += alp*p[i];
      r[i] -= alp*Ap[i];
      rsnew += r[i]*r[i];
    }

    if(rsnew<tol*rs0) break;

    beta = rsnew/rsold;
    for(i=0; i<n; i++) p[i] = r[i] + beta*p[i];
    rsold = rsnew;
  }

  free1float(r);
  free1float(p);
  free1float(Ap);
}
