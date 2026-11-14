/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include <mpi.h>
#include "cstd.h"
#include "opt.h"
#include "sem2d.h"
#include "mpi_info.h"

void invert_source(acq_t *acq, sim_t *sim);

void fg_fwi_init(acq_t *acq_, sim_t *sim_, fwi_t *fwi_);
void fg_fwi_close();
float fg_fwi(float *x, float *g);
void precondition(float *x);

void log_exp_scaling(int flag, int n, float *x, float *y);


void do_fwi(sim_t *sim, acq_t *acq)
/*< perform FWI using l-BFGS optimization >*/
{
  int iter,offset,i,j;
  float fcost = 0;
  opt_t *opt; //pointer for opt_t parameters
  fwi_t *fwi;
  FILE *fp = NULL;

  fwi = (fwi_t *) calloc(1, sizeof(fwi_t));
  opt = (opt_t *) calloc(1, sizeof(opt_t));

  if(!getparint("niter", &opt->niter)) opt->niter = 50;//maximum number of iterations
  if(!getparint("nls", &opt->nls)) opt->nls = 5;//maximum number of line searches
  if(!getparfloat("tol", &opt->tol)) opt->tol = 1e-8;//convergence tolerance 
  if(!getparint("npair", &opt->npair)) opt->npair = 5; //l-BFGS memory length
  if(!getparfloat("c1", &opt->c1)) opt->c1 = 1e-4; //Nocedal value for Wolfe condition
  if(!getparfloat("c2", &opt->c2)) opt->c2 = 0.9;  //Nocedal value for Wolfe condition
  if(!getparint("bound", &opt->bound)) opt->bound = 0;//use bounds or not
  if(!getparint("preco", &opt->preco)) opt->preco = 0;
  opt->alpha = 1;
  if(opt->niter < 0 || opt->nls < 1 || opt->npair < 1 ||
     !(opt->c1 > 0 && opt->c1 < opt->c2 && opt->c2 < 1) || opt->tol < 0)
    err("invalid optimizer iteration counts, tolerance or Wolfe constants");
  opt->verb =(iproc==0)? 1:0;//output message only on process 0
  
  if(!(fwi->npar = countparval("idxpar")))
    err("must give inversion parameter index idxpar =  vector");
  fwi->idxpar = alloc1int(fwi->npar);
  getparint("idxpar",fwi->idxpar);
  for(i = 0; i<fwi->npar; i++){
    if(fwi->idxpar[i] < 0 || fwi->idxpar[i] > 2) err("idxpar must contain only 0, 1, 2");
    for(j = 0; j<i; j++) if(fwi->idxpar[j] == fwi->idxpar[i]) err("duplicate idxpar");
  }
  if(opt->bound != 0) {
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
  opt->x = alloc1float(fwi->n);
  opt->g = alloc1float(fwi->n);
  opt->d = alloc1float(fwi->n);
  opt->sk = alloc2float(fwi->n, opt->npair);
  opt->yk = alloc2float(fwi->n, opt->npair);
  if(opt->bound != 0){
    opt->xmin = alloc1float(fwi->n);
    opt->xmax = alloc1float(fwi->n);
    for(i = 0; i<fwi->npar; i++){
      offset = i*sim->ng12;
      for(j = 0; j<sim->ng12; j++){
	opt->xmin[j+offset] = logf(fwi->minpar[i]);
	opt->xmax[j+offset] = logf(fwi->maxpar[i]);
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
	log_exp_scaling(1, sim->ng12, &sim->rho[0][0], opt->x+offset);
	offset += sim->ng12;
      } else if(fwi->idxpar[i] == 1) {//parameter index=1, vp
	log_exp_scaling(1, sim->ng12, &sim->vp[0][0], opt->x+offset);
	offset += sim->ng12;
      } else if(fwi->idxpar[i] == 2) {//parameter index=2, vs
	log_exp_scaling(1, sim->ng12, &sim->vs[0][0], opt->x+offset);
	offset += sim->ng12;
      }
    }
    if(opt->bound) boundx(opt->x, fwi->n, opt->xmin, opt->xmax);
    fcost = fg_fwi(opt->x, opt->g);
    if(!isfinite(fcost)) err("invalid initial model for FWI (physics or CFL)");
    if(opt->verb){
      fp = fopen("param_final", "wb");
      fwrite(opt->x, sizeof(float), fwi->n, fp); fclose(fp);
      fp = fopen("gradient_final", "wb");
      fwrite(opt->g, sizeof(float), fwi->n, fp); fclose(fp);
      if(sim->mode == 4 && opt->preco){
        memcpy(opt->d, opt->g, fwi->n*sizeof(float));
        precondition(opt->d);
      }
    }
  }

  if(sim->mode == 1){//FWI
    //initialize all counters
    opt->f0 = opt->fk = fcost;
    opt->igrad = 1;
    opt->kpair = 0;
    opt->ils = 0;
    if(opt->verb){
      opt->gk_norm = l2norm(fwi->n, opt->g);
      fp = fopen("iterate.txt","w");
      fprintf(fp,"==========================================================\n");
      fprintf(fp,"l-BFGS memory length: %d\n",opt->npair);
      fprintf(fp,"Maximum number of iterations: %d\n",opt->niter);
      fprintf(fp,"Convergence tolerance: %3.2e\n", opt->tol);
      fprintf(fp,"maximum number of line search: %d\n",opt->nls);
      fprintf(fp,"initial step length: alpha = %g\n",opt->alpha);
      fprintf(fp,"==========================================================\n");
      fprintf(fp,"iter    fk       fk/f0      ||gk||    alpha    nls   ngrad\n");
      fprintf(fp,"%3d %.8e %.8e %.8e %.8e %3d %4d\n",
              0,opt->fk,opt->f0 > 0 ? opt->fk/opt->f0 : 0,
              opt->gk_norm,opt->alpha,opt->ils,opt->igrad);
      fclose(fp);
    }
    //l-BFGS optimization 
    for(iter = 0; iter<opt->niter; iter++){
      if(opt->verb)
        printf("iter = %d  fk/f0 = %g\n", iter,opt->f0 > 0 ? opt->fk/opt->f0 : 0);

      if(opt->fk == 0 || l2norm(fwi->n, opt->g) == 0) break;
      if(iter == 0){//first iteration, no stored gradient
	flipsign(fwi->n, opt->g, opt->d);//descent direction = -gradient
        if(opt->preco) precondition(opt->d);
      }else{
	// allocate vector q and  rho, alpha in lbfgs_descent1()
	// they will be freed in lbfgs_descent2()
	opt->q = alloc1float(fwi->n);
	opt->rho = alloc1float(opt->kpair);
	opt->alp = alloc1float(opt->kpair);

	lbfgs_update(fwi->n, opt->x, opt->g, opt->sk, opt->yk, opt);
	//---------------------------------------------------
	//1st loop of two-loop recursion
	opt->loop1 = lbfgs_descent1(fwi->n, opt->g, opt->q, opt->rho, opt->alp, opt->sk, opt->yk, opt);
	if(opt->preco) precondition(opt->q);
	//2nd loop of two-loop recursion if 1st loop was done
	if(opt->loop1) lbfgs_descent2(fwi->n, opt->g, opt->q, opt->rho, opt->alp, opt->sk, opt->yk, opt);
	flipsign(fwi->n, opt->q, opt->d); //descent direction d = -q where q = H^{-1}g

	//---------------------------------------------------
	//lbfgs_descent(n, opt->g, opt->d, opt->sk, opt->yk, opt);

	//free allocated vector q and rho, alpha in lbfgs_descent2()
	free1float(opt->q);
	free1float(opt->alp);
	free1float(opt->rho);
      } 
      if(opt->bound) for(i=0;i<fwi->n;i++){
        if((opt->x[i] <= opt->xmin[i] && opt->d[i] < 0) ||
           (opt->x[i] >= opt->xmax[i] && opt->d[i] > 0)) opt->d[i]=0;
      }
      if(dotprod(fwi->n, opt->g, opt->d) >= 0){
        opt->kpair = 0;
        flipsign(fwi->n, opt->g, opt->d);
        if(opt->bound) for(i=0;i<fwi->n;i++){
          if((opt->x[i] <= opt->xmin[i] && opt->d[i] < 0) ||
             (opt->x[i] >= opt->xmax[i] && opt->d[i] > 0)) opt->d[i]=0;
        }
      }
      if(l2norm(fwi->n,opt->d) == 0) break;
      lbfgs_save(fwi->n, opt->x, opt->g, opt->sk, opt->yk, opt);
      line_search(fwi->n, opt->x, opt->g, opt->d, fg_fwi, opt);

      if(opt->ls_fail){
	if(opt->verb) {
	  fp = fopen("iterate.txt","a");
	  fprintf(fp,"==> Line search failed!\n");
	  fclose(fp);
	}
	break;
      }
      //not break, then line search succeeds or descent direction accepted
      if(opt->verb) {
	fp = fopen("param_final","wb");
	fwrite(opt->x, fwi->n*sizeof(float),1,fp);
	fclose(fp);
	fp = fopen("gradient_final","wb");
	fwrite(opt->g, fwi->n*sizeof(float),1,fp);
	fclose(fp);
        opt->gk_norm = l2norm(fwi->n, opt->g);
        fp = fopen("iterate.txt", "a");
        fprintf(fp,"%3d %.8e %.8e %.8e %.8e %3d %4d\n",
                iter+1,opt->fk,opt->fk/opt->f0,opt->gk_norm,
                opt->alpha,opt->ils,opt->igrad);
        fclose(fp);
      }
      if(opt->fk < opt->tol * opt->f0){
	if(opt->verb){
	  fp = fopen("iterate.txt","a");
	  fprintf(fp,"==> Convergence reached!\n");
	  fclose(fp);
	}
	break;
      }
    } 
    if(opt->verb && iter == opt->niter) {
      fp = fopen("iterate.txt","a");
      fprintf(fp, " == >Maximum iteration number reached!\n");
      fclose(fp);
    }
  }

  fg_fwi_close();
  free1int(fwi->idxpar);
  free1float(fwi->maxpar);
  free1float(fwi->minpar);

  free1float(opt->x);
  free1float(opt->g);
  free1float(opt->d);
  free2float(opt->sk);
  free2float(opt->yk);
  if(opt->bound != 0){
    free1float(opt->xmin);
    free1float(opt->xmax);
  }
  free(opt);
  free(fwi);
}

