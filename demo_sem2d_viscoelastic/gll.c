/*
  Copyright (c) Pengliang Yang, 2017, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com  

  Reference:
  [1] https://en.wikipedia.org/wiki/Gaussian_quadrature
*/
#include "cstd.h"

float lagrange_polynomial(float xx, float *x, int j, int N)
/*<compute lagrange interpolating function l_j(xx) of order N at point xx
        (xx-x[0]) *(xx-x[1])...  (xx-x[j-1]) *(xx-x[j+1])...  (xx-x[N])
l_j(xx)=----------------------------------------------------------------
        (x[j]-x[0])(x[j]-x[1])...(x[j]-x[j-1])(x[j]-x[j+1])...(x[j]-x[N]) >*/
{
    int k;
    float tmp;

    tmp=1.;
    for(k=0; k<=N; k++)
	if(k!=j) tmp *= (xx-x[k])/(x[j]-x[k]);
    return tmp;
}

float lagrange_derivative(int i, int j, int N, float *xi)
/*< compute the derivative of the j-th polynomial at GLL point i: l_j^'(xi_i)
  asume xi[N+1] has been allocated and initialized correctly >*/
{
    int k;
    float tmp;
  
    if (j==i) {
	tmp=0.;
	for(k=0; k<=N; k++){
	    if(k!=j) tmp += 1./(xi[j]-xi[k]);
	}
    }else{
	tmp=1./(xi[j]-xi[i]);
	for(k=0; k<=N; k++){
	    if(k!=i && k!=j) tmp*=(xi[i]-xi[k])/(xi[j]-xi[k]);
	}
    }

    return tmp;
}

void gll_init(int N, float *xi, float *wi)
/*< initialize abscissas and weights for polynomial of order N using Gauss-Lobatto rule
 https://en.wikipedia.org/wiki/Gaussian_quadrature: Gauss–Lobatto rules
 */
{
    if(N==2){
	xi[0]=-1.;
	xi[1]=0.;
	xi[2]=1.;
	wi[0]=0.3333333333333;
	wi[1]=1.3333333333333;
	wi[2]=0.3333333333333;

    }else if(N==3) {
	xi[0]=-1.;
	xi[1]=-0.4472135954999579;
	xi[2]=0.4472135954999579;
	xi[3]=1.;
	wi[0]=0.1666666666666;
	wi[1]=0.8333333333333;
	wi[2]=0.8333333333333;
	wi[3]=0.1666666666666;

    }else if(N==4) {
	xi[0]=-1.;
	xi[1]=-0.6546536707079772;
	xi[2]=0.;
	xi[3]=0.6546536707079772;
	xi[4]=1.;
	wi[0]=0.1;
	wi[1]=0.5444444444444;
	wi[2]=0.7111111111111;
	wi[3]=0.5444444444444;
	wi[4]=0.1;

    }else if(N==5) {
	xi[0]=-1.;
	xi[1]=-0.7650553239294647;
	xi[2]=-0.2852315164806451;
	xi[3]=0.2852315164806451;
	xi[4]=0.7650553239294647;
	xi[5]=1.;
	wi[0]=0.0666666666666667;
	wi[1]=0.3784749562978470;
	wi[2]=0.5548583770354862;
	wi[3]=0.5548583770354862;
	wi[4]=0.3784749562978470;
	wi[5]=0.0666666666666667;

    }else if(N==6) {
	xi[0]=-1.;
	xi[1]=-0.830223896278567;
	xi[2]=-0.468848793470714;
	xi[3]=0.;
	xi[4]=0.468848793470714;
	xi[5]=0.830223896278567;
	xi[6]=1.;
	wi[0]=0.0476190476190476;
	wi[1]=0.276826047361566;
	wi[2]=0.431745381209863;
	wi[3]=0.487619047619048;
	wi[4]=0.431745381209863;
	wi[5]=0.276826047361566;
	wi[6]=0.0476190476190476;
    } else {
        err("unsupported GLL polynomial degree N=%d; supported values are 2..6", N);
    }
}
