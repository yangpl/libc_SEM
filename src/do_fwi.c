/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include <mpi.h>
#include "cstd.h"
#include "lbfgs.h"
#include "sem2d.h"
#include "mpi_info.h"


void do_fwi(pbdir_t *pbdir, acqui_t *acqui)
/*< perform FWI using l-BFGS optimization >*/
{
  int iter,offset,i,j;
  float fcost;
  lbfgs_optim *opt; //pointer for lbfgs_optim parameters
  FILE *fp = NULL;

  opt = (lbfgs_optim *) malloc(sizeof(lbfgs_optim));
  if(!getparint("niter", &opt->niter)) opt->niter = 50;//maximum number of iterations
  if(!getparint("nls", &opt->nls)) opt->nls = 20;//maximum number of line searches
  if(!getparfloat("tol", &opt->tol)) opt->tol = 1e-8;//convergence tolerance 
  if(!getparint("npair", &opt->npair)) opt->npair = 5; //l-BFGS memory length
  if(!getparfloat("m1", &opt->m1)) opt->m1 = 1e-4; //Nocedal value for Wolfe condition
  if(!getparfloat("m2", &opt->m2)) opt->m2 = 0.9;  //Nocedal value for Wolfe condition
  if(!getparfloat("alpha", &opt->alpha)) opt->alpha = 1.;//initial step length
  if(!getparint("bound", &opt->bound)) opt->bound = 0;//use bounds or not
  if(iproc == 0) opt->verb = 1;//output message only on process 0
  else opt->verb = 0; //other process are silent.

  if(!(fwi->npar = countparval("invpar")))
    err("must give inversion parameter index invpar =  vector");
  fwi->invpar = alloc1int(fwi->npar);
  getparint("invpar",fwi->invpar);
  if(opt->bound != 0) {
    if(!(j = countparval("minpar"))) 
      err("must give lower bound of parameters minpar =  vector");
    if(j != fwi->npar) err("must have length[invpar] = length[minpar]");
    if(!(j = countparval("maxpar"))) 
      err("must give upper bound of parameters maxpar =  vector");
    if(j != fwi->npar) err("must have length[invpar] = length[maxpar]");
    fwi->minpar = alloc1float(fwi->npar);
    fwi->maxpar = alloc1float(fwi->npar);
    getparfloat("minpar",fwi->minpar);
    getparfloat("maxpar",fwi->maxpar);
  }

  fwi->n = pbdir->ng12*fwi->npar;
  opt->x = alloc1float(fwi->n);
  opt->g = alloc1float(fwi->n);
  opt->d = alloc1float(fwi->n);
  opt->sk = alloc2float(fwi->n, opt->npair);
  opt->yk = alloc2float(fwi->n, opt->npair);
  if(opt->bound != 0){
    opt->xmin = alloc1float(fwi->n);
    opt->xmax = alloc1float(fwi->n);
    for(i = 0; i<fwi->npar; i++){
      offset = i*pbdir->ng12;
      for(j = 0; j<pbdir->ng12; j++){
	opt->xmin[j+offset] = fwi->minpar[i];
	opt->xmax[j+offset] = fwi->maxpar[i];
      }
    }
  }
  fg_fwi_init(acqui, pbdir, fwi);
    
  if(pbdir->mode == 3) {//invert for source wavelet
    invert_source();
  }else if(pbdir->mode == 1||pbdir->mode == 4) {//FWI or simply output FWI gradient
    setup_rho_cij(pbdir);//setup parameters used in SEM modeling engine
    //copy vs into x to avoid empty x to overwrite rho, vp and vs
    offset = 0;
    for(i = 0; i<fwi->npar; i++){
      if(fwi->invpar[i] == 0) {
	memcpy(opt->x+offset, pbdir->rho[0], pbdir->ng12*sizeof(float));
	offset += pbdir->ng12;
      } else if(fwi->invpar[i] == 1) {		    
	memcpy(opt->x+offset, pbdir->vp[0], pbdir->ng12*sizeof(float));
	offset += pbdir->ng12;
      } else if(fwi->invpar[i] == 2) {		    
	memcpy(opt->x+offset, pbdir->vs[0], pbdir->ng12*sizeof(float));
	offset += pbdir->ng12;
      }
    }
    fp = fopen("param_init","wb");
    fwrite(opt->x, fwi->n*sizeof(float),1,fp);
    fclose(fp);
    //parameter_scaling(true, x, n);
    fcost = fg_fwi(opt->x, opt->g);
  }

  if(pbdir->mode == 1){//FWI
    //initialize all counters
    opt->f0 = opt->fk = fcost;
    opt->igrad = 0;
    opt->kpair = 0;
    opt->ils = 0;
    if(opt->verb){
      opt->gk_norm = l2norm(fwi->n, opt->g);
      fp = fopen("iterate.txt","w");
      fprintf(fp," == == == == == == == == == == == == == == == == == == == == == == == == == == == == == \n");
      fprintf(fp,"l-BFGS memory length: %d\n",opt->npair);
      fprintf(fp,"Maximum number of iterations: %d\n",opt->niter);
      fprintf(fp,"Convergence tolerance: %3.2e\n", opt->tol);
      fprintf(fp,"maximum number of line search: %d\n",opt->nls);
      fprintf(fp,"initial step length: alpha = %g\n",opt->alpha);
      fprintf(fp," == == == == == == == == == == == == == == == == == == == == == == == == == == == == == \n");
      fprintf(fp,"iter    fk       fk/f0      ||gk||    alpha    nls   ngrad\n");
      fclose(fp);
    }
    //l-BFGS optimization 
    for(iter = 0; iter<opt->niter; iter++){
      if(opt->verb){
	printf("iter = %d  fk/f0 = %g\n", iter,opt->fk/opt->f0);
	opt->gk_norm = l2norm(fwi->n, opt->g);
	fp = fopen("iterate.txt","a");
	fprintf(fp,"%3d   %3.2e  %3.2e   %3.2e  %3.2e  %3d  %4d\n",
		iter,opt->fk,opt->fk/opt->f0,opt->gk_norm,opt->alpha,opt->ils,opt->igrad);
	fclose(fp);
      }

      if(iter == 0){//first iteration, no stored gradient
	flipsign(fwi->n, opt->g, opt->d);//descent direction = -gradient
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
	if(opt->preco) {//precondition

	}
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
      lbfgs_save(fwi->n, opt->x, opt->g, opt->sk, opt->yk, opt);
      line_search(fwi->n, opt->x, opt->g, opt->d, fg_fwi, opt);

      if(opt->flag == 2){
	if(opt->verb) {
	  fp = fopen("iterate.txt","a");
	  fprintf(fp, " == >Line search failed!\n");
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
      }
      if(opt->fk < opt->tol * opt->f0){
	if(opt->verb){
	  fp = fopen("iterate.txt","a");
	  fprintf(fp, " == >Convergence reached!\n");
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
  free1int(fwi->invpar);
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
}

