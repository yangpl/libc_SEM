/*
  Copyright (c) Pengliang Yang, 2017, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com  

  Reference:
  [1] https://en.wikipedia.org/wiki/Gaussian_quadrature
*/
#include "cstd.h"
#include "sem2d.h"

void lagrange_interp(float *weight, float xx, float *x, int N)
/*<lagrange interpolation based on input xx and the roots in x[]>*/
{
    int j, k;
    float nom,den;

    for(j = 0; j <= N; j++){
	/*<compute lagrange function l_j(xx) of order N at point xx
          (xx-x[0]) *(xx-x[1])...  (xx-x[j-1]) *(xx-x[j+1])...  (xx-x[N])
  l_j(xx) = ----------------------------------------------------------------
          (x[j]-x[0])(x[j]-x[1])...(x[j]-x[j-1])(x[j]-x[j+1])...(x[j]-x[N]) >*/
	nom = den = 1.;
	for(k = 0; k <= N; k++){
	    if(k != j) {
		nom *= (xx-x[k]);
		den *= (x[j]-x[k]);
	    }
	}
	weight[j] = nom/den;
    }
}

float lagrange_derivative(int i, int j, int N, float *xi)
/*< compute the derivative of the j-th polynomial at GLL point i: l_j^'(xi_i)
   asume xi[N+1] has been allocated and initialized correctly >*/
{
    int k;
    float tmp;
  
    if (j == i) {
	tmp = 0.;
	for(k = 0; k <= N; k++){
	    if(k != j) tmp  +=  1./(xi[j]-xi[k]);
	}
    }else{
	tmp = 1./(xi[j]-xi[i]);
	for(k = 0; k <= N; k++){
	    if(k != i && k != j) tmp *= (xi[i]-xi[k])/(xi[j]-xi[k]);
	}
    }

    return tmp;
}

void gll_init(int N, int ne1, int ne2, float *xi, float *wi, float **dlag, int **map1, int **map2)
/*< initialize abscissas and weights for polynomial of order N using Gauss-Lobatto rule
 https://en.wikipedia.org/wiki/Gaussian_quadrature: Gauss–Lobatto rules
 */
{
    int ie1, ie2, igll1, igll2, i, j;

    if(N == 2){
	xi[0] = -1.;
	xi[1] = 0.;
	xi[2] = 1.;
	wi[0] = 0.3333333333333;
	wi[1] = 1.3333333333333;
	wi[2] = 0.3333333333333;

    }else if(N == 3) {
	xi[0] = -1.;
	xi[1] = -0.4472135954999579;
	xi[2] = 0.4472135954999579;
	xi[3] = 1.;
	wi[0] = 0.1666666666666;
	wi[1] = 0.8333333333333;
	wi[2] = 0.8333333333333;
	wi[3] = 0.1666666666666;

    }else if(N == 4) {
	xi[0] = -1.;
	xi[1] = -0.6546536707079772;
	xi[2] = 0.;
	xi[3] = 0.6546536707079772;
	xi[4] = 1.;
	wi[0] = 0.1;
	wi[1] = 0.5444444444444;
	wi[2] = 0.7111111111111;
	wi[3] = 0.5444444444444;
	wi[4] = 0.1;

    }else if(N == 5) {
	xi[0] = -1.;
	xi[1] = -0.7650553239294647;
	xi[2] = -0.2852315164806451;
	xi[3] = 0.2852315164806451;
	xi[4] = 0.7650553239294647;
	xi[5] = 1.;
	wi[0] = 0.0666666666666667;
	wi[1] = 0.3784749562978470;
	wi[2] = 0.5548583770354862;
	wi[3] = 0.5548583770354862;
	wi[4] = 0.3784749562978470;
	wi[5] = 0.0666666666666667;

    }else if(N == 6) {
	xi[0] = -1.;
	xi[1] = -0.830223896278567;
	xi[2] = -0.468848793470714;
	xi[3] = 0.;
	xi[4] = 0.468848793470714;
	xi[5] = 0.830223896278567;
	xi[6] = 1.;
	wi[0] = 0.0476190476190476;
	wi[1] = 0.276826047361566;
	wi[2] = 0.431745381209863;
	wi[3] = 0.487619047619048;
	wi[4] = 0.431745381209863;
	wi[5] = 0.276826047361566;
	wi[6] = 0.0476190476190476;
    }

    //store derivative of Lagrange polynomials in a table dlag
    for(j = 0; j <= N; j++)
	for(i = 0; i <= N; i++)
	    dlag[j][i] = lagrange_derivative(i,j,N,xi); //l_j(xi_i)
    //precomute map table to store global index
    for(ie1 = 0; ie1<ne1; ie1++)
	for(igll1 = 0; igll1 <= N; igll1++)
	    map1[ie1][igll1] = igll1+ie1*N;
    for(ie2 = 0; ie2<ne2; ie2++)
	for(igll2 = 0; igll2 <= N; igll2++)
	    map2[ie2][igll2] = igll2+ie2*N;
}

