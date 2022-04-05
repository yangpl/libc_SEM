/* least-squares minimization for constant Q approximation */
/*
  Copyright (c) Pengliang Yang, 2017, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com  
*/
#include "cstd.h"
#include "lbfgs.h"

int L,K;
float Q0inv;
float *wl,*yl, *w,*num,*den;

void lsq_init(int L_, float wmin, float wmax, float Q0, float *wl_, float *yl_)
/* initialization for least-squares constant Q approximation */
{

    int i;
    float tmp;

    L=L_;
    K=2*L-1;
    Q0inv=1./Q0;
    wl=wl_;
    yl=yl_;
    w=alloc1float(K);
    num=alloc1float(K);
    den=alloc1float(K);

    tmp=wmax/wmin;
    for(i=0; i<L; i++){
	yl[i]=0.001; //initial guess
	wl[i]=wmin*powf(tmp, (float)i/(L-1) );//logarithmic equal-distance
    }
    for(i=0; i<K; i++) w[i]=wmin*powf(tmp, (float)i/(K-1) );
}

void lsq_fg(float *yl, float *fcost, float *grad)
/* misfit function of constant Q minimization by least-squares */
{
    int il,ik;
    float a,b,ss,tt,tmp;

    //compute Jcost and gradient for Yl
    float Jcost=0.;
    for(ik=0; ik<K; ik++){
	ss=0.;
	tt=1.; //temporary summation
	for(il=0; il<L; il++){
	    a=w[ik]/wl[il];
	    b=yl[il]/(1.+a*a);
	    ss+=a*b;
	    tt-=b;
	}
	num[ik]=ss; 
	den[ik]=tt;
	//update cost function
	tmp=ss/tt-Q0inv;
	Jcost+= tmp*tmp;
    }
    *fcost=Jcost;

    //update gradient for each Yl
    for(il=0; il<L; il++){
	ss=0.; //temporary summation
	for(ik=0; ik<K; ik++){
	    a=w[ik]/wl[il];
	    b=1./(1.+a*a);
	    tt=(a*b*den[ik]+num[ik]*b)/den[ik]*den[ik];
	    ss=ss+(num[ik]/den[ik]-Q0inv)*tt;
	}
	grad[il]=2.*ss;
    }    
}

void lsq_close()
{
    free1float(w);
    free1float(num);
    free1float(den);
}

void lsq_lbfgs(int verb, float *yl_)
{
    int iter, n;
    lbfgs_optim *opt; //pointer for lbfgs_optim parameters
    float fcost;
    FILE *fp=NULL;

    n=L;
    opt=alloc1(1, sizeof(lbfgs_optim));
    opt->niter=100;//maximum number of iterations
    opt->nls=20;  //maximum number of line searches
    opt->tol=1e-8;//convergence tolerance 
    opt->npair=7; //l-BFGS memory length
    opt->m1=1e-4; //Nocedal value for Wolfe condition
    opt->m2=0.9;  //Nocedal value for Wolfe condition
    opt->alpha=1.;//initial step length
    opt->bound=0;//use bounds or not
    opt->vmin=0;
    opt->vmax=1;
    opt->verb=verb;
    opt->preco=0;//precondition

    //allocate 
    opt->x=yl_;
    opt->g=alloc1float(n);
    opt->d=alloc1float(n);
    opt->sk=alloc2float(n, opt->npair);
    opt->yk=alloc2float(n, opt->npair);

    lsq_fg(opt->x, &fcost, opt->g);
    opt->f0=opt->fk=fcost;
    opt->igrad=0;
    opt->kpair=0;
    opt->ils=0;
    if(opt->verb){
	fp=fopen("iterate.txt","w");
	opt->gk_norm=l2norm(n, opt->g);
	print_info(fp, 0, opt);
    }
    //l-BFGS optimization 
    for(iter=0; iter< opt->niter; iter++){
	if(opt->verb) printf("iteration=%d  fcost=%g\n", iter,opt->fk/opt->f0);

	if(iter==0){//first iteration, no stored gradient
	    flipsign(n, opt->g, opt->d);//descent direction=-gradient
	}else{
	    // allocate vector q and  rho, alpha in lbfgs_descent1()
	    // they will be freed in lbfgs_descent2()
	    opt->q=alloc1float(n);
	    opt->rho=alloc1float(opt->kpair);
	    opt->alp=alloc1float(opt->kpair);

	    lbfgs_update(n, opt->x, opt->g, opt->sk, opt->yk, opt);
	    /* 1. preconditioned lbfgs alg
	    //1st loop of two-loop recursion
	    opt->loop1=lbfgs_descent1(n, opt->g, opt->q, opt->rho, opt->alp, opt->sk, opt->yk, opt);
	    if(opt->preco) {//precondition

	    }
	    //2nd loop of two-loop recursion if 1st loop was done
	    if(opt->loop1) lbfgs_descent2(n, opt->g, opt->q, opt->rho, opt->alp, opt->sk, opt->yk, opt);
	    flipsign(n, opt->q, opt->d); //descent direction d=-q where q=H^{-1}g
	    */
	    // 2. unpreconditioned lbfgs alg
	    lbfgs_descent(n, opt->g, opt->d, opt->sk, opt->yk, opt);

	    // free allocated vector q and rho, alpha in lbfgs_descent2()
	    free1float(opt->q);
	    free1float(opt->alp);
	    free1float(opt->rho);
	} 
	lbfgs_save(n, opt->x, opt->g, opt->sk, opt->yk, opt);
	line_search(n, opt->x, opt->g, opt->d, lsq_fg, opt);
		
	if(opt->verb){
	    opt->gk_norm=l2norm(n, opt->g);
	    print_info(fp, iter+1, opt);
	}
	if(opt->flag==2){
	    if(opt->verb) fprintf(fp, "==> Line search failed!\n");
	    break;
	}
	if(opt->fk < opt->tol * opt->f0){
	    if(opt->verb) fprintf(fp, "==> Convergence reached!\n");
	    break;
	}
    } 
    if(opt->verb) {
	if(iter==opt->niter) fprintf(fp, "==> Maximum iteration number reached!\n");
	fclose(fp);
	printf("x[0]=%g  x[1]=%g x[2]=%g\n", opt->x[0], opt->x[1], opt->x[2]);
    }

    free1float(opt->g);
    free1float(opt->d);
    free2float(opt->sk);
    free2float(opt->yk);
    free1(opt);
}
