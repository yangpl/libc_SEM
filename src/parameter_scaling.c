/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"

void parameter_scaling(int logtran, float *x, int n)
/*< parameter scaling using log transformation >*/
{
    int i;

    if(logtran){//log transform from physical value to dimensionless value
	for(i = 0; i<n; i++) x[i] = logf(x[i]);	
    }else {//exp transform from dimensionless value to physical value
	for(i = 0; i<n; i++) x[i] = expf(x[i]);	
    }
}
