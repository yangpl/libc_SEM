/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"

void setup_rho_cij(float **rho, float **vp, float **vs)
/*< set up rho + cij in SEM modeling engine with physics check >*/
{
    int i1,i2;

    for(i2=0; i2<ng2; i2++){
        for(i1=0; i1<ng1; i1++){
	    //check physics consistency according to given vp and vs
	    if(vp[i2][i1]<vs[i2][i1]) err("code stopped because vp<vs is detected!");
	    //check elastic matrix C is positive definite
	    if(vs[i2][i1]<=0) err("code stopped because vs<=0 is detected");

            c11[i2][i1]=c33[i2][i1]=rho[i2][i1]*vp[i2][i1]*vp[i2][i1];
            c13[i2][i1]=rho[i2][i1]*(vp[i2][i1]*vp[i2][i1]-2.*vs[i2][i1]*vs[i2][i1]);
            c55[i2][i1]=rho[i2][i1]*vs[i2][i1]*vs[i2][i1];

	    if(c11[i2][i1]*c33[i2][i1]<=c13[i2][i1]*c13[i2][i1]) 
		err("code stopped because c11*c33<=c13 is detected");
        }
    }
}

