#include "cstd.h"
#include "lbfgsb.h"

/* f = sum (x_i - 3)^2 with minimum at x = 3. */
static double quadratic(int n, const double *x, double *g, void *context)
{
  double f = 0;
  (void)context;
  for(int i = 0; i < n; i++){ double d = x[i]-3.; g[i] = 2.*d; f += d*d; }
  return f;
}
/* Coupled f = (x-3)^T A (x-3)/2, A = {{3,1},{1,1}}: one step is not enough. */
static double coupled(int n, const double *x, double *g, void *context)
{
  (void)n; (void)context;
  double u = x[0]-3., v = x[1]-3.;
  g[0] = 3.*u+v; g[1] = u+v;
  return 0.5*(3.*u*u+2.*u*v+v*v);
}
/* Trials beyond x[0] > 4 are rejected like CFL-violating models; the first
   unit step from the origin overshoots into that region. */
static double clipped(int n, const double *x, double *g, void *context)
{
  if(x[0] > 4.){ for(int i = 0; i < n; i++) g[i] = NAN; return INFINITY; }
  return quadratic(n, x, g, context);
}
static double reject(int n, const double *x, double *g, void *context)
{ (void)x; (void)context; for(int i = 0; i < n; i++) g[i] = NAN; return INFINITY; }
/* Only the origin is finite; every trial of a descent step is rejected. */
static double origin_only(int n, const double *x, double *g, void *context)
{
  if(x[0] != 0.) return reject(n, x, g, context);
  return quadratic(n, x, g, context);
}

static int calls;
static void count(int n, const double *x, const double *g, const lbfgsb_iteration *info, void *context)
{
  (void)x; (void)g; (void)context; (void)n;
  if(info->nit != calls || info->nfev < 1 || !(info->alpha > 0)) calls = -1;
  else calls++;
}
static void check(int ok,const char *msg)
{ if(!ok){ fprintf(stderr,"optimizer check failed: %s\n",msg); err("optimizer check failed: %s",msg);} }

int main(void)
{
  lbfgsb_options o = lbfgsb_default_options();
  lbfgsb_result r;
  lbfgsb_status s;
  double x[2], lower[2], upper[2];

  /* Unbounded Wolfe step: the quadratic minimum is reached exactly and the
     callback reports the initial point and every accepted step. */
  x[0] = 0; o.callback = count; calls = 0;
  s = lbfgsb_minimize(1,x,NULL,NULL,quadratic,NULL,&o,&r);
  check(s == LBFGSB_CONVERGED_GRADIENT && x[0] == 3 && r.fun == 0 && r.nit == 1,
        "unconstrained quadratic minimum");
  check(calls == 2 && r.nfev == 3 && r.n_updates == 1,"callback at start and accepted step");

  /* Projected step onto the active bound. */
  lower[0] = 0; upper[0] = 1; x[0] = 0; o.callback = NULL;
  s = lbfgsb_minimize(1,x,lower,upper,quadratic,NULL,&o,&r);
  check(s == LBFGSB_CONVERGED_GRADIENT && x[0] == 1 && r.fun == 4,"projected step to bound");

  /* A starting point outside the box is projected; equal bounds fix a
     variable while the other side stays unbounded. */
  lower[0] = upper[0] = 1; lower[1] = 0; upper[1] = INFINITY; x[0] = -5; x[1] = 0;
  s = lbfgsb_minimize(2,x,lower,upper,quadratic,NULL,&o,&r);
  check(s == LBFGSB_CONVERGED_GRADIENT && x[0] == 1 && x[1] == 3 && r.fun == 4,
        "fixed variable, one-sided bounds and starting projection");

  /* The unit step overshoots and is rejected; the shortened step still
     reaches the minimum exactly. */
  x[0] = 0;
  s = lbfgsb_minimize(1,x,NULL,NULL,clipped,NULL,&o,&r);
  check(s == LBFGSB_CONVERGED_GRADIENT && x[0] == 3 && r.nit == 1 && r.nfev == 3,
        "nonfinite trial rejected");

  /* Exhausted search restores x and f of the last accepted point. */
  x[0] = 0;
  s = lbfgsb_minimize(1,x,NULL,NULL,origin_only,NULL,&o,&r);
  check(s == LBFGSB_LINE_SEARCH_FAILED && x[0] == 0 && r.fun == 9 && r.nit == 0,
        "failed search restores x and f");
  x[0] = 0;
  s = lbfgsb_minimize(1,x,NULL,NULL,reject,NULL,&o,&r);
  check(s == LBFGSB_NONFINITE_INITIAL && x[0] == 0 && r.nfev == 1,"nonfinite initial misfit");

  /* Budgets keep the last accepted point. */
  o = lbfgsb_default_options(); o.maxfun = 2; x[0] = 0;
  s = lbfgsb_minimize(1,x,NULL,NULL,quadratic,NULL,&o,&r);
  check(s == LBFGSB_MAX_EVALUATIONS && x[0] == 0 && r.fun == 9 && r.nfev == 2,
        "evaluation budget exhausted");
  o = lbfgsb_default_options(); o.maxiter = 1; o.ftol = o.gtol = 0; x[0] = x[1] = 0;
  s = lbfgsb_minimize(2,x,NULL,NULL,coupled,NULL,&o,&r);
  check(s == LBFGSB_MAX_ITERATIONS && r.nit == 1 && r.fun > 0 && r.fun < 27,"iteration limit");
  x[0] = x[1] = 0;
  s = lbfgsb_minimize(2,x,NULL,NULL,coupled,NULL,NULL,&r);
  check(s == LBFGSB_CONVERGED_GRADIENT && fabs(x[0]-3) < 1e-4 && fabs(x[1]-3) < 1e-4,
        "coupled quadratic converges");

  /* Invalid arguments are rejected before x is touched. */
  lower[0] = 1; upper[0] = 0; x[0] = 0.5;
  s = lbfgsb_minimize(1,x,lower,upper,quadratic,NULL,NULL,&r);
  check(s == LBFGSB_INVALID_ARGUMENT && x[0] == 0.5 && r.nfev == 0,"crossed bounds rejected");
  o = lbfgsb_default_options(); o.maxcor = 0;
  s = lbfgsb_minimize(1,x,NULL,NULL,quadratic,NULL,&o,&r);
  check(s == LBFGSB_INVALID_ARGUMENT,"nonpositive memory rejected");
  check(lbfgsb_minimize(0,x,NULL,NULL,quadratic,NULL,&o,&r) == LBFGSB_INVALID_ARGUMENT &&
        lbfgsb_minimize(1,x,NULL,NULL,quadratic,NULL,&o,NULL) == LBFGSB_INVALID_ARGUMENT,
        "empty problem and missing result rejected");
  puts("PASS optimizer: L-BFGS-B Wolfe steps, active and fixed bounds, rejected trials, budgets and rollback");
  return 0;
}
