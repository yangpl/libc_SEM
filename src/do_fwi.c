/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include <mpi.h>
#include "cstd.h"
#include "lbfgsb.h"
#include "sem2d.h"
#include "mpi_info.h"

void invert_source(acq_t *acq, sim_t *sim);

void fg_fwi_init(acq_t *acq_, sim_t *sim_, fwi_t *fwi_);
void fg_fwi_close();
float fg_fwi(float *x, float *g);
void precondition(float *x);
void precondition_weights(int n, double *w);

void log_exp_scaling(int flag, int n, float *x, float *y);

/* State shared by the L-BFGS-B objective and iteration callback. The solver
   works in double precision on xt, while fg_fwi evaluates the float log
   parameters x = d*xt; d is the fixed diagonal depth metric of preco (NULL
   disables it) and gradients transform as gt = d*g. */
typedef struct {
  int n;
  const double *d;
  float *x, *g;
  FILE *fp;
  double f0;
} fwi_lbfgsb_t;

static double fwi_objective(int n, const double *xt, double *gt, void *context)
/*< misfit and gradient of FWI in the solver coordinates >*/
{
  fwi_lbfgsb_t *c = (fwi_lbfgsb_t *)context;
  int i;

  for(i = 0; i < n; i++) c->x[i] = (float)(c->d ? c->d[i]*xt[i] : xt[i]);
  float cost = fg_fwi(c->x, c->g);
  for(i = 0; i < n; i++) gt[i] = c->d ? c->d[i]*(double)c->g[i] : (double)c->g[i];
  return cost;
}


static void fwi_iteration(int n, const double *xt, const double *gt,
			  const lbfgsb_iteration *info, void *context)
/*< rank 0: save the accepted model and gradient, log the update >*/
{
  fwi_lbfgsb_t *c = (fwi_lbfgsb_t *)context;
  double norm = 0., ratio;
  FILE *fp;
  int i;

  for(i = 0; i < n; i++){
    c->x[i] = (float)(c->d ? c->d[i]*xt[i] : xt[i]);
    c->g[i] = (float)(c->d ? gt[i]/c->d[i] : gt[i]);
    norm += (double)c->g[i]*c->g[i];
  }
  norm = sqrt(norm);
  if(info->nit == 0) c->f0 = info->fun;
  ratio = c->f0 > 0 ? info->fun/c->f0 : 0;

  fp = fopen("param_final", "wb");
  fwrite(c->x, sizeof(float), n, fp);
  fclose(fp);
  fp = fopen("gradient_final", "wb");
  fwrite(c->g, sizeof(float), n, fp);
  fclose(fp);

  printf("iter = %d  fk/f0 = %g\n", info->nit, ratio);
  fprintf(c->fp, "%3d %.8e %.8e %.8e %.8e %3d %4d\n",
	  info->nit, info->fun, ratio, norm, info->alpha, info->nls, info->nfev);
  fflush(c->fp);
}


void do_fwi(sim_t *sim, acq_t *acq)
/*< perform FWI using l-BFGS-B optimization >*/
{
  int i, j, offset;
  int niter, nls, npair, bound, preco, verb, legacy = 0;
  float tol = 1e-8, c1 = 1e-4, c2 = 0.9;//legacy parameters, see below
  float ftol, gtol;
  float fcost = 0;
  float *x, *g, *xmin = NULL, *xmax = NULL;
  fwi_t *fwi;
  FILE *fp = NULL;

  fwi = (fwi_t *) calloc(1, sizeof(fwi_t));

  if(!getparint("niter", &niter)) niter = 50;//maximum number of iterations
  if(!getparint("nls", &nls)) nls = 20;//maximum number of line search trials
  if(!getparint("npair", &npair)) npair = 5; //l-BFGS memory length
  if(!getparint("bound", &bound)) bound = 0;//use bounds or not
  if(!getparint("preco", &preco)) preco = 0;
  if(!getparfloat("ftol", &ftol)) ftol = 0;//stop when relative misfit reduction <= ftol; 0 disables
  if(!getparfloat("gtol", &gtol)) gtol = 0;//stop when projected gradient norm <= gtol; 0 disables
  /* tol, c1 and c2 controlled the previous optimizer. They are still parsed
     so that old parameter files run unchanged, but L-BFGS-B fixes c1=1e-4,
     c2=0.9 and has no stopping test on fk/f0. */
  legacy += getparfloat("tol", &tol);
  legacy += getparfloat("c1", &c1);
  legacy += getparfloat("c2", &c2);
  verb = (iproc == 0);//output message only on process 0
  if(niter < 0 || nls < 1 || npair < 1 ||
     !(c1 > 0 && c1 < c2 && c2 < 1) || tol < 0 ||
     !(ftol >= 0 && isfinite(ftol)) || !(gtol >= 0 && isfinite(gtol)))
    err("invalid optimizer iteration counts, tolerances or Wolfe constants");
  if(verb && legacy)
    warn("tol, c1 and c2 are not used by L-BFGS-B; stopping uses niter, ftol and gtol");
  
  if(!(fwi->npar = countparval("idxpar")))
    err("must give inversion parameter index idxpar =  vector");
  fwi->idxpar = alloc1int(fwi->npar);
  getparint("idxpar",fwi->idxpar);
  for(i = 0; i<fwi->npar; i++){
    if(fwi->idxpar[i] < 0 || fwi->idxpar[i] > 2) err("idxpar must contain only 0, 1, 2");
    for(j = 0; j<i; j++) if(fwi->idxpar[j] == fwi->idxpar[i]) err("duplicate idxpar");
  }
  if(bound != 0) {
    if(!(j = countparval("minpar"))) 
      err("must give lower bound of parameters minpar =  vector");
    if(j != fwi->npar) err("must have length[idxpar] = length[minpar]");
    if(!(j = countparval("maxpar"))) 
      err("must give upper bound of parameters maxpar =  vector");
    if(j != fwi->npar) err("must have length[idxpar] = length[maxpar]");
    fwi->minpar = alloc1float(fwi->npar);
    fwi->maxpar = alloc1float(fwi->npar);
    getparfloat("minpar",fwi->minpar);
    getparfloat("maxpar",fwi->maxpar);
    for(i = 0; i<fwi->npar; i++)
      if(!isfinite(fwi->minpar[i]) || !isfinite(fwi->maxpar[i]) ||
         fwi->minpar[i] <= 0 || fwi->maxpar[i] <= fwi->minpar[i])
        err("bounds must be finite and satisfy 0 < minpar < maxpar");
  }

  fwi->n = sim->ng12*fwi->npar;
  x = alloc1float(fwi->n);
  g = alloc1float(fwi->n);
  if(bound != 0){
    xmin = alloc1float(fwi->n);
    xmax = alloc1float(fwi->n);
    for(i = 0; i<fwi->npar; i++){
      offset = i*sim->ng12;
      for(j = 0; j<sim->ng12; j++){
	xmin[j+offset] = logf(fwi->minpar[i]);
	xmax[j+offset] = logf(fwi->maxpar[i]);
      }
    }
  }

  if(sim->mode == 3) {//invert for source wavelet
    invert_source(acq, sim);
  }else if(sim->mode == 1||sim->mode == 4) {//FWI or simply output FWI gradient
    fg_fwi_init(acq, sim, fwi);
    //copy vs into x to avoid empty x to overwrite rho, vp and vs
    for(i = 0, offset=0; i<fwi->npar; i++){
      if(fwi->idxpar[i] == 0) {//parameter index=0, rho
	log_exp_scaling(1, sim->ng12, &sim->rho[0][0], x+offset);
	offset += sim->ng12;
      } else if(fwi->idxpar[i] == 1) {//parameter index=1, vp
	log_exp_scaling(1, sim->ng12, &sim->vp[0][0], x+offset);
	offset += sim->ng12;
      } else if(fwi->idxpar[i] == 2) {//parameter index=2, vs
	log_exp_scaling(1, sim->ng12, &sim->vs[0][0], x+offset);
	offset += sim->ng12;
      }
    }
    if(bound) for(i = 0; i<fwi->n; i++){//clip the initial model into the bounds
      if(x[i] < xmin[i]) x[i] = xmin[i];
      if(x[i] > xmax[i]) x[i] = xmax[i];
    }

    if(sim->mode == 4){//one gradient evaluation and its diagnostics
      fcost = fg_fwi(x, g);
      if(!isfinite(fcost)) err("invalid initial model for FWI (physics or CFL)");
      if(verb){
	fp = fopen("param_final", "wb");
	fwrite(x, sizeof(float), fwi->n, fp); fclose(fp);
	fp = fopen("gradient_final", "wb");
	fwrite(g, sizeof(float), fwi->n, fp); fclose(fp);
	if(preco){
	  float *p = alloc1float(fwi->n);
	  memcpy(p, g, fwi->n*sizeof(float));
	  precondition(p);
	  free1float(p);
	}
      }
    }else{
      /*---------------- L-BFGS-B optimization of the log parameters ----------------*/
      double *xt = alloc1double(fwi->n);
      double *lower = bound ? alloc1double(fwi->n) : NULL;
      double *upper = bound ? alloc1double(fwi->n) : NULL;
      double *d = NULL;
      double budget;
      lbfgsb_options o = lbfgsb_default_options();
      lbfgsb_result r;
      lbfgsb_status status;
      const char *message;
      fwi_lbfgsb_t drv = {fwi->n, NULL, x, g, NULL, 0.};

      if(preco){
	/* Fixed diagonal metric x = d*xt: L-BFGS-B then starts from the
	   depth-weighted initial inverse Hessian diag(w) of the previous
	   preconditioner. The weights get unit RMS so that the first step
	   has about the length of the unpreconditioned steepest-descent
	   step. */
	double s = 0., c;
	d = alloc1double(fwi->n);
	precondition_weights(fwi->n, d);
	for(i = 0; i<fwi->n; i++){
	  if(!(d[i] > 0) || !isfinite(d[i]))
	    err("nonpositive or nonfinite depth preconditioning weight");
	  s += d[i]*d[i];
	}
	c = sqrt(s/fwi->n);
	for(i = 0; i<fwi->n; i++) d[i] = sqrt(d[i]/c);
      }
      for(i = 0; i<fwi->n; i++){
	xt[i] = d ? x[i]/d[i] : x[i];
	if(bound){
	  lower[i] = d ? xmin[i]/d[i] : xmin[i];
	  upper[i] = d ? xmax[i]/d[i] : xmax[i];
	}
      }
      drv.d = d;
      o.maxcor = npair;
      o.ftol = ftol;
      o.gtol = gtol;
      o.maxiter = niter;
      o.maxls = nls;
      /* niter searches of at most nls trials each, with one restart from the
	 identity Hessian, as in the previous optimizer */
      budget = 1. + 2.*(double)niter*nls;
      o.maxfun = budget > INT_MAX ? INT_MAX : (int)budget;
      if(verb){
	fp = fopen("iterate.txt","w");
	if(!fp) err("cannot open iterate.txt");
	fprintf(fp,"==========================================================\n");
	fprintf(fp,"method: L-BFGS-B\n");
	fprintf(fp,"l-BFGS memory length: %d\n",npair);
	fprintf(fp,"Maximum number of iterations: %d\n",niter);
	fprintf(fp,"Convergence tolerances: ftol = %3.2e, gtol = %3.2e (0 disables)\n",
                ftol, gtol);
	fprintf(fp,"maximum number of line search: %d\n",nls);
	fprintf(fp,"initial step length: alpha = 1\n");
	fprintf(fp,"==========================================================\n");
	fprintf(fp,"iter    fk       fk/f0      ||gk||    alpha    nls   ngrad\n");
	drv.fp = fp;
	o.callback = fwi_iteration;
      }
      o.callback_context = &drv;
      status = lbfgsb_minimize(fwi->n, xt, lower, upper, fwi_objective, &drv, &o, &r);
      if(status == LBFGSB_NONFINITE_INITIAL)
	err("invalid initial model for FWI (physics or CFL)");
      if(verb){
	switch(status){
	case LBFGSB_CONVERGED_GRADIENT:
	case LBFGSB_CONVERGED_FUNCTION:
	  message = "Convergence reached!"; break;
	case LBFGSB_MAX_ITERATIONS:
	  message = "Maximum iteration number reached!"; break;
	case LBFGSB_MAX_EVALUATIONS:
	  message = "Maximum evaluation number reached!"; break;
	case LBFGSB_LINE_SEARCH_FAILED:
	  message = "Line search failed!"; break;
	default:
	  message = lbfgsb_status_string(status);
	}
	fprintf(fp, "==> %s\n", message);
	if(ferror(fp) || fclose(fp)) err("failed to write iterate.txt");
      }
      if(status >= LBFGSB_INVALID_ARGUMENT) err("%s", lbfgsb_status_string(status));
      free1double(xt); free1double(lower); free1double(upper); free1double(d);
    }
  }

  fg_fwi_close();
  free1int(fwi->idxpar);
  free1float(fwi->maxpar);
  free1float(fwi->minpar);

  free1float(x);
  free1float(g);
  if(bound != 0){
    free1float(xmin);
    free1float(xmax);
  }
  free(fwi);
}
