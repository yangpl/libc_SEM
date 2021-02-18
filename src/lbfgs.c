/* interface to implement l-BFGS algorithm */
/*
  Copyright (c) Pengliang Yang, 2017, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com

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
  [3] SEISCOPE OPTIMIZATION toolbox
*/
#include "cstd.h"
#include "lbfgs.h"

float l2norm(int n, float *a)
/*< L2 norm of a vector >*/
{
    int i;
    float sum = 0.;

    for(i = 0; i<n; i++)	sum  +=  a[i]*a[i];
    sum = sqrtf(sum);
    return sum;
}

float dotprod(int n, float *a, float *b)
/*< dot product of two vectors >*/
{
    int i;
    float sum = 0.;

    for (i = 0; i<n; i++)	sum  +=  a[i]*b[i];
    return sum;
}

void flipsign(int n, float *a, float *b)
/*< reverse the sign of the vector >*/
{
    int i;
    for (i = 0; i<n; i++)	b[i] = -a[i];
}


void lbfgs_save(int n, float *x, float *g, float **sk, float **yk, lbfgs_optim *opt)
/*< save current model and gient >*/
{
    int i;
    if(opt->kpair < opt->npair){
        //save x and g if number of stored pairs does not exceeds maximum number of buffers
        memcpy(sk[opt->kpair], x, n*sizeof(float));//sk[opt->kpair]<--x
        memcpy(yk[opt->kpair], g, n*sizeof(float));//yk[opt->kpair]<--g
        opt->kpair  +=  1; // always we have: kpair <= npair
    }else{
        // otherwise erase oldest pair and save the new one by shift
        for(i = 0; i < opt->npair-1; i++){
            memcpy(sk[i], sk[i+1], n*sizeof(float)); //sk[i+1]<--sk[i]
            memcpy(yk[i], yk[i+1], n*sizeof(float)); //yk[i+1]<--yk[i]
        }
        memcpy(sk[opt->npair-1], x, n*sizeof(float));
        memcpy(yk[opt->npair-1], g, n*sizeof(float));
    }
}

void lbfgs_update(int n, float *x, float *g, float **sk, float **yk, lbfgs_optim *opt)
/*< update current sk and yk >*/
{
    int i,j;
    j = opt->kpair-1;// kpair has been stored, index ranges between 0 and kpair-1
    for(i = 0; i<n; i++){
        sk[j][i] = x[i]-sk[j][i];
        yk[j][i] = g[i]-yk[j][i];
    }
}

void lbfgs_descent(int n, float *g, float *d, float **sk, float **yk, lbfgs_optim *opt)
/*< calculate search direction (two-loop recursion) >*/
{
    int i, j;
    float *rho, *q, *alpha, tmp0, tmp1, gamma, beta;

    // safeguard
    tmp0 = l2norm(n, sk[opt->kpair-1]);
    tmp1 = l2norm(n, yk[opt->kpair-1]);
    if(!( tmp0>0. && tmp1>0.)){
        flipsign(n, g, d); //descent direction =  -gradient
        return;
    }

    q = alloc1float(n);
    rho = alloc1float(opt->kpair);
    alpha = alloc1float(opt->kpair);

    //store the gradient in vector q
    memcpy(q, g, n*sizeof(float));

    // first loop
    for(i = opt->kpair-1; i >= 0; i--){
        // calculate rho
        tmp0 = dotprod(n, yk[i], sk[i]);
        tmp1 = dotprod(n, sk[i], q);
        rho[i] = 1./tmp0;
        alpha[i] = rho[i]*tmp1;
        for(j = 0; j<n; j++) q[j]  -=  alpha[i]*yk[i][j];
    }

    // tmp0 = dotprod(n, yk[opt->kpair-1], sk[opt->kpair-1]); //same as 1./rho[opt->kpair-1]
    tmp0 = 1./rho[opt->kpair-1];
    tmp1 = dotprod(n, yk[opt->kpair-1], yk[opt->kpair-1]);
    gamma = tmp0/tmp1;     // initial Hessian = gamma* I
    for (j = 0; j<n; j++)	d[j] = gamma*q[j];

    // second loop
    for(i = 0; i<opt->kpair; i++){
        tmp0 = dotprod(n, yk[i], d);
        beta = rho[i]*tmp0;
        tmp1 = alpha[i]-beta;
        for(j = 0; j<n; j++) d[j]  +=  tmp1*sk[i][j];
    }

    // descent direction = - H^(-1)*g
    for(j = 0; j<n; j++)	d[j] = -d[j];

    // deallocate variables
    free1float(q);
    free1float(alpha);
    free1float(rho);
}

int lbfgs_descent1(int n, float *g, float *q, float *rho, float *alpha,
		    float **sk, float **yk, lbfgs_optim *opt)
/*< calculate search direction (1st loop of the two-loop recursion) >*/
{
    int loop1 = 0;
    int i, j;
    float tmp0, tmp1;

    // store gradient in vector q
    memcpy(q, g, n*sizeof(float));

    // safeguard a descent direction from negative gradient
    // d = -q = -g
    tmp0 = l2norm(n, opt->sk[opt->kpair-1]);
    tmp1 = l2norm(n, opt->yk[opt->kpair-1]);
    if(!( tmp0>0. && tmp1>0.))	return loop1;

    for(i = opt->kpair-1; i >= 0; i--){
        // calculate rho
        tmp0 = dotprod(n, yk[i], sk[i]);
        tmp1 = dotprod(n, sk[i], q);
        rho[i] = 1./tmp0;
        alpha[i] = rho[i]*tmp1;
        for(j = 0; j<n; j++) q[j]  -=  alpha[i]*yk[i][j];
    }
    loop1 = 1; //done the 1st loop
    return loop1;
}

void lbfgs_descent2(int n, float *g, float *q, float *rho, float *alpha,
		    float **sk, float **yk, lbfgs_optim *opt)
/*< calculate search direction (2nd loop of the two-loop recursion) >*/
{
    int i, j;
    float tmp0, tmp1, gamma, beta;

    // tmp0 = dotprod(n, yk[opt->kpair-1], sk[opt->kpair-1]); //same as 1./rho[opt->kpair-1]
    tmp0 = 1./rho[opt->kpair-1];
    tmp1 = dotprod(n, yk[opt->kpair-1], yk[opt->kpair-1]);
    gamma = tmp0/tmp1; // initial Hessian = gamma* I
    for (j = 0; j<n; j++)	q[j] = gamma*q[j];

    // second loop
    for(i = 0; i<opt->kpair; i++){
        tmp0 = dotprod(n, yk[i], q);
        beta = rho[i]*tmp0;
        tmp1 = alpha[i]-beta;
        for(j = 0; j<n; j++) q[j]  +=  tmp1*sk[i][j];
    }
}


void boundx(float *x, int n, float *xmin, float *xmax)
/*< clip x based on lower and upper bounds >*/
{
    int i;

    for(i = 0; i<n; i++){
        if(x[i]<xmin[i]) x[i] = xmin[i];
        if(x[i]>xmax[i]) x[i] = xmax[i];
    }
}

void line_search(int n, //dimension of x
		 float *x, //input vector x
		 float *g, //gradient of misfit function
		 float *d, //descent direction
		 lbfgs_fg fg, //subroutine to evaluation function and gradient
		 lbfgs_optim *opt) //pointer of l-BFGS optimization parameters
/*< line search (Wolfe condition) >*/
{
    int i, j;
    float m1, m2, m3, fcost, fxx, alpha1 = 0., alpha2 = 0.;
    float *xk;

    xk = alloc1float(n);  // allocate memory for store current x
    memcpy(xk, x, n*sizeof(float)); // store x at k-th iteration
    //m3 = the slope of the function of alpha along search d
    m3 = dotprod(n, g, d);//<G[f(x)]|d>
    m1 = m3*opt->m1;//m1*<G[f(x)]|d>
    m2 = m3*opt->m2;//m2*<G[f(x)]|d>
    opt->ils = 0;
    for(i = 0; i<opt->nls; i++){
        for(j = 0; j<n; j++) x[j]  = xk[j] + opt->alpha*d[j];//update x

        //clip x by lower+upper bounds (l-BFGS-B, bounded l-BFGS)
        if(opt->bound == 1) boundx(x, n, opt->xmin, opt->xmax);

        fcost = fg(x, g);// function and gradient evaluation
        opt->igrad  +=  1; //update the counter for function and gradient evaluation in total

        //m3 = the slope of the function of alpha along search d
        m3 = dotprod(n, g, d);//<G[f(x+alp*d)]|d>
        fxx = opt->fk + opt->alpha * m1;

	//check Wolfe condition for current step length, see Nocedal book, eqn 3.6
        //eqn 3.6a: f(x + alp*d)  <=  f(x) + m1*alpha*<G[f(x)]|d>
        //eqn 3.6b: <G[f(x+alp*d)]|d>   >=  m2*<G[f(x)]|d>
        if(fcost <= fxx && m3  >=  m2){ //both 1 and 2 are satisfied
            opt->fk = fcost;
            opt->flag = 0; //line search succeeds, flag = 0
            break;
        }else{
	    opt->ils  +=  1; //increase the number of line search in total
	    if (fcost > fxx){ //first Wolfe condition not satisfied
		alpha2 = opt->alpha;
		opt->alpha = 0.5*(alpha1+alpha2);//shrink the search interval
	    }else{ //second Wolfe condition not satisfied
		alpha1 = opt->alpha;
		if(alpha2 > 0.) opt->alpha = 0.5*(alpha1+alpha2);//shrink the search interval
		else            opt->alpha  *=  10.; //extend the search interval if alpha2 == 0
	    }
	    if(opt->verb){
		printf("line search %d\n", opt->ils);
		printf("alp1 = %f   alp2 = %f    alp = %f\n",alpha1, alpha2, opt->alpha);
		printf("f(x+alp*d) = %e    f(x)+m1*alp*<G[f(x)]|d >= %e\n", fcost, fxx);
		printf("<G[f(x+alp*d)]|d >= %e    m2*<G[f(x)]|d >= %e\n", m3, m2);
		printf("------------------------------------------------\n");
	    }
	}
    }

    if(i == opt->nls){//if we reach the maximum number of line searches
        if(fcost < opt->fk) opt->flag = 1;//fcost was decreased, accept it
        else opt->flag = 2; //line search fails, exit
    }

    free1float(xk);
}

