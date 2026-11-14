/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"

void log_exp_scaling(int flag, int n, float *x, float *y)
/*< parameter scaling using log transformation >*/
{
    int i;

    if(flag==1){
	for(i = 0; i<n; i++) y[i] = logf(x[i]);	
    }else if(flag==2) {
	for(i = 0; i<n; i++) y[i] = expf(x[i]);	
    }
}
