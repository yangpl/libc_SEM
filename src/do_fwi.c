/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include <mpi.h>
#include "cstd.h"
#include "lbfgs.h"
#include "sem2d.h"

void do_fwi()
/*< perform FWI using l-BFGS optimization >*/
{
    int iter,offset,i,j;
    float fcost;
    lbfgs_optim *opt; //pointer for lbfgs_optim parameters
    FILE *fp=NULL;

    opt=alloc1(1, sizeof(lbfgs_optim));
    if(!getparint("niter", &opt->niter)) opt->niter=50;//maximum number of iterations
    if(!getparint("nls", &opt->nls)) opt->nls=20;//maximum number of line searches
    if(!getparfloat("tol", &opt->tol)) opt->tol=1e-8;//convergence tolerance 
    if(!getparint("npair", &opt->npair)) opt->npair=5; //l-BFGS memory length
    if(!getparfloat("m1", &opt->m1)) opt->m1=1e-4; //Nocedal value for Wolfe condition
    if(!getparfloat("m2", &opt->m2)) opt->m2=0.9;  //Nocedal value for Wolfe condition
    if(!getparfloat("alpha", &opt->alpha)) opt->alpha=1.;//initial step length
    if(!getparint("bound", &opt->bound)) opt->bound=0;//use bounds or not
    if(iproc==0) opt->verb=1;//output message only on process 0
    else opt->verb=0; //other process are silent.

    if(!(npar=countparval("invpar")))
	err("must give inversion parameter index invpar= vector");
    invpar=alloc1int(npar);
    getparint("invpar",invpar);
    if(opt->bound!=0) {
	if(!(j=countparval("minpar"))) 
	    err("must give lower bound of parameters minpar= vector");
	if(j!=npar) err("must have length[invpar]=length[minpar]");
	if(!(j=countparval("maxpar"))) 
	    err("must give upper bound of parameters maxpar= vector");
	if(j!=npar) err("must have length[invpar]=length[maxpar]");
	minpar=alloc1float(npar);
	maxpar=alloc1float(npar);
	getparfloat("minpar",minpar);
	getparfloat("maxpar",maxpar);
    }
    n=ng12*npar;

    opt->x=alloc1float(n);
    opt->g=alloc1float(n);
    opt->d=alloc1float(n);
    opt->sk=alloc2float(n, opt->npair);
    opt->yk=alloc2float(n, opt->npair);
    if(opt->bound!=0){
	opt->xmin=alloc1float(n);
	opt->xmax=alloc1float(n);
	for(i=0; i<npar; i++){
	    offset=i*ng12;
	    for(j=0; j<ng12; j++){
		opt->xmin[j+offset]=minpar[i];
		opt->xmax[j+offset]=maxpar[i];
	    }
	}
    }
    wfwd=alloc1(1,sizeof(wave_type));
    wadj=alloc1(1,sizeof(wave_type));
    dobs=alloc1(1,sizeof(data_type));
    dcal=alloc1(1,sizeof(data_type));
    dres=alloc1(1,sizeof(data_type));
    if(idat_vz==1) {
	dobs->dvz=alloc2float(nt, acqui->nrec);
	dcal->dvz=alloc2float(nt, acqui->nrec);
	dres->dvz=alloc2float(nt, acqui->nrec);
	memset(dobs->dvz[0],0,nt*acqui->nrec*sizeof(float));
	memset(dcal->dvz[0],0,nt*acqui->nrec*sizeof(float));
	memset(dres->dvz[0],0,nt*acqui->nrec*sizeof(float));
    }
    if(idat_vx==1) {
	dobs->dvx=alloc2float(nt, acqui->nrec);
	dcal->dvx=alloc2float(nt, acqui->nrec);
	dres->dvx=alloc2float(nt, acqui->nrec);
	memset(dobs->dvx[0],0,nt*acqui->nrec*sizeof(float));
	memset(dcal->dvx[0],0,nt*acqui->nrec*sizeof(float));
	memset(dres->dvx[0],0,nt*acqui->nrec*sizeof(float));
    }
    read_data(dobs);//read observed data
    setup_data_weight();
	
    if(mode==3) {//invert for source wavelet
	invert_source();
    }else if(mode==1||mode==4) {//FWI or simply output FWI gradient
	setup_rho_cij(rho, vp, vs);//setup parameters used in SEM modeling engine
	//copy vs into x to avoid empty x to overwrite rho, vp and vs
	offset=0;
	for(i=0; i<npar; i++){
	    if(invpar[i]==0) {
		memcpy(opt->x+offset, rho[0], ng12*sizeof(float)); offset+=ng12;
	    } else if(invpar[i]==1) {
		memcpy(opt->x+offset, vp[0], ng12*sizeof(float)); offset+=ng12;
	    } else if(invpar[i]==2) {
		memcpy(opt->x+offset, vs[0], ng12*sizeof(float)); offset+=ng12;
	    }
	}
	fp=fopen("param_init","wb");
	fwrite(opt->x,n*sizeof(float),1,fp);
	fclose(fp);
	//parameter_scaling(true, x, n);
	fg_fwi(opt->x, opt->g, &fcost);
    }

    if(mode==1){//FWI
	//initialize all counters
	opt->f0 = opt->fk = fcost;
	opt->igrad=0;
	opt->kpair=0;
	opt->ils=0;
	if(opt->verb){
	    opt->gk_norm=l2norm(n, opt->g);
	    fp=fopen("iterate.txt","w");
	    fprintf(fp,"==========================================================\n");
	    fprintf(fp,"l-BFGS memory length: %d\n",opt->npair);
	    fprintf(fp,"Maximum number of iterations: %d\n",opt->niter);
	    fprintf(fp,"Convergence tolerance: %3.2e\n", opt->tol);
	    fprintf(fp,"maximum number of line search: %d\n",opt->nls);
	    fprintf(fp,"initial step length: alpha=%g\n",opt->alpha);
	    fprintf(fp,"==========================================================\n");
	    fprintf(fp,"iter    fk       fk/f0      ||gk||    alpha    nls   ngrad\n");
	    fclose(fp);
	}
	//l-BFGS optimization 
	for(iter=0; iter<opt->niter; iter++){
	    if(opt->verb){
		printf("iter=%d  fk/f0=%g\n", iter,opt->fk/opt->f0);
		opt->gk_norm=l2norm(n, opt->g);
		fp=fopen("iterate.txt","a");
		fprintf(fp,"%3d   %3.2e  %3.2e   %3.2e  %3.2e  %3d  %4d\n",
			iter,opt->fk,opt->fk/opt->f0,opt->gk_norm,opt->alpha,opt->ils,opt->igrad);
		fclose(fp);
	    }

	    if(iter==0){//first iteration, no stored gradient
		flipsign(n, opt->g, opt->d);//descent direction=-gradient
	    }else{
		// allocate vector q and  rho, alpha in lbfgs_descent1()
		// they will be freed in lbfgs_descent2()
		opt->q=alloc1float(n);
		opt->rho=alloc1float(opt->kpair);
		opt->alp=alloc1float(opt->kpair);

		lbfgs_update(n, opt->x, opt->g, opt->sk, opt->yk, opt);
		//---------------------------------------------------
		//1st loop of two-loop recursion
		opt->loop1=lbfgs_descent1(n, opt->g, opt->q, opt->rho, opt->alp, opt->sk, opt->yk, opt);
		if(opt->preco) {//precondition

		}
		//2nd loop of two-loop recursion if 1st loop was done
		if(opt->loop1) lbfgs_descent2(n, opt->g, opt->q, opt->rho, opt->alp, opt->sk, opt->yk, opt);
		flipsign(n, opt->q, opt->d); //descent direction d=-q where q=H^{-1}g

		//---------------------------------------------------
		//lbfgs_descent(n, opt->g, opt->d, opt->sk, opt->yk, opt);

		//free allocated vector q and rho, alpha in lbfgs_descent2()
		free1float(opt->q);
		free1float(opt->alp);
		free1float(opt->rho);
	    } 
	    lbfgs_save(n, opt->x, opt->g, opt->sk, opt->yk, opt);
	    line_search(n, opt->x, opt->g, opt->d, fg_fwi, opt);

	    if(opt->flag==2){
		if(opt->verb) {
		    fp=fopen("iterate.txt","a");
		    fprintf(fp, "==>Line search failed!\n");
		    fclose(fp);
		}
		break;
	    }
	    //not break, then line search succeeds or descent direction accepted
	    if(opt->verb) {
		fp=fopen("param_final","wb");
		fwrite(opt->x,n*sizeof(float),1,fp);
		fclose(fp);
		fp=fopen("gradient_final","wb");
		fwrite(opt->g,n*sizeof(float),1,fp);
		fclose(fp);
	    }
	    if(opt->fk < opt->tol * opt->f0){
		if(opt->verb){
		    fp=fopen("iterate.txt","a");
		    fprintf(fp, "==>Convergence reached!\n");
		    fclose(fp);
		}
		break;
	    }
	} 
	if(opt->verb && iter==opt->niter) {
	    fp=fopen("iterate.txt","a");
	    fprintf(fp, "==>Maximum iteration number reached!\n");
	    fclose(fp);
	}
    }

    free1(wfwd);
    free1(wadj);
    if(idat_vz==1) {
	free2float(dobs->dvz);
	free2float(dcal->dvz);
	free2float(dres->dvz);
    }
    if(idat_vx==1) {
	free2float(dobs->dvx);
	free2float(dcal->dvx);
	free2float(dres->dvx);
    }
    free1(dobs);
    free1(dcal);
    free1(dres);
    free1int(invpar);
    free1float(maxpar);
    free1float(minpar);

    free1float(opt->x);
    free1float(opt->g);
    free1float(opt->d);
    free2float(opt->sk);
    free2float(opt->yk);
    if(opt->bound!=0){
	free1float(opt->xmin);
	free1float(opt->xmax);
    }
    free1(opt);
}

