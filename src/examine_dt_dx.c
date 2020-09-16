/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "sem2d.h"

float examine_dt_dx()
/*< check dt and dx for CFL condition and resolution requirement >*/
{
    int i1,i2;
    float vpmin,vpmax,vsmin,vsmax,rhomin,rhomax,h,dxmin,cfl,val,lambda_min;

    vpmin=vpmax=vp[0][0];
    vsmin=vsmax=vs[0][0];
    rhomin=rhomax=rho[0][0];
    for(i2=0; i2<ng2; i2++){
	for(i1=0; i1<ng1; i1++){
	    vpmin=MIN(vpmin,vp[i2][i1]);
	    vpmax=MAX(vpmax,vp[i2][i1]);
	    vsmin=MIN(vsmin,vs[i2][i1]);
	    vsmax=MAX(vsmax,vs[i2][i1]);
	    rhomin=MIN(rhomin,rho[i2][i1]);
	    rhomax=MAX(rhomax,rho[i2][i1]);
	}
    }

    h=MIN(acqui->dze,acqui->dxe);//minimum element size in z- and x- axis
    dxmin=0.5*(xi[N]-xi[N-1])*h;
    cfl=dt*vpmax/dxmin;

    lambda_min=vsmin/freqmax; //freqmax=2.5*f0 for Ricker
    h=MAX(acqui->dze,acqui->dxe);//maximum element size in z- and x- axis
    val=N*lambda_min/h;

    if(iproc==0){
	printf("[vpmin,vpmax]=[%.2f,%.2f]\n",vpmin,vpmax);
	printf("[vsmin,vsmax]=[%.2f,%.2f]\n",vsmin,vsmax);
	printf("[rhomin,rhomax]=[%.2f,%.2f]\n",rhomin,rhomax);
	printf("cfl=%.2f  cflmax=%.2f\n",cfl,cflmax);
	printf("number of points per wavelength=%.2f\n",val);
    }

    if(cfl>=cflmax) err("CFL condition not satisfied!");
    if(val <5) err("N*lambda_min/h>=5 not satisfied!");

    return vpmax;
}
