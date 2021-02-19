/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"
#include "mpi_info.h"

void examine_dt_dx(pbdir_t *pbdir)
/*< check dt and dx for CFL condition and resolution requirement >*/
{
  int i1,i2;
  float h,dxmin,cfl,val,lambda_min;

  pbdir->vpmin = pbdir->vpmax = pbdir->vp[0][0];
  pbdir->vsmin = pbdir->vsmax = pbdir->vs[0][0];
  pbdir->rhomin = pbdir->rhomax = pbdir->rho[0][0];
  for(i2 = 0; i2<pbdir->ng2; i2++){
    for(i1 = 0; i1<pbdir->ng1; i1++){
      pbdir->vpmin = MIN(pbdir->vpmin,pbdir->vp[i2][i1]);
      pbdir->vpmax = MAX(pbdir->vpmax,pbdir->vp[i2][i1]);
      pbdir->vsmin = MIN(pbdir->vsmin,pbdir->vs[i2][i1]);
      pbdir->vsmax = MAX(pbdir->vsmax,pbdir->vs[i2][i1]);
      pbdir->rhomin = MIN(pbdir->rhomin,pbdir->rho[i2][i1]);
      pbdir->rhomax = MAX(pbdir->rhomax,pbdir->rho[i2][i1]);
    }
  }

  h = MIN(acqui->dze,acqui->dxe);//minimum element size in z- and x- axis
  dxmin = 0.5*(pbdir->xi[pbdir->N]-pbdir->xi[pbdir->N-1])*h;
  cfl = pbdir->dt*pbdir->vpmax/dxmin;

  lambda_min = pbdir->vsmin/pbdir->freqmax; //freqmax = 2.5*f0 for Ricker
  h = MAX(acqui->dze,acqui->dxe);//maximum element size in z- and x- axis
  val = pbdir->N*lambda_min/h;

  if(iproc == 0){
    printf("[vpmin,vpmax] = [%.2f,%.2f]\n",pbdir->vpmin,pbdir->vpmax);
    printf("[vsmin,vsmax] = [%.2f,%.2f]\n",pbdir->vsmin,pbdir->vsmax);
    printf("[rhomin,rhomax] = [%.2f,%.2f]\n",pbdir->rhomin,pbdir->rhomax);
    printf("cfl = %.2f  cflmax = %.2f\n",cfl, pbdir->cflmax);
    printf("number of points per wavelength = %.2f\n",val);
  }

  if(cfl >= pbdir->cflmax) err("CFL condition not satisfied!");
  //if(val <5) err("N*lambda_min/h >= 5 not satisfied!");

}
