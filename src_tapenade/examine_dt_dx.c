/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"
#include "mpi_info.h"

void examine_dt_dx(acq_t *acq, sim_t *sim)
/*< check dt and dx for CFL condition and resolution requirement >*/
{
  int i1,i2;
  float h,dxmin,cfl,val,lambda_min;

  sim->vpmin = sim->vpmax = sim->vp[0][0];
  sim->vsmin = sim->vsmax = sim->vs[0][0];
  sim->rhomin = sim->rhomax = sim->rho[0][0];
  for(i2 = 0; i2<sim->ng2; i2++){
    for(i1 = 0; i1<sim->ng1; i1++){
      sim->vpmin = MIN(sim->vpmin,sim->vp[i2][i1]);
      sim->vpmax = MAX(sim->vpmax,sim->vp[i2][i1]);
      sim->vsmin = MIN(sim->vsmin,sim->vs[i2][i1]);
      sim->vsmax = MAX(sim->vsmax,sim->vs[i2][i1]);
      sim->rhomin = MIN(sim->rhomin,sim->rho[i2][i1]);
      sim->rhomax = MAX(sim->rhomax,sim->rho[i2][i1]);
    }
  }

  h = sim->mesh_hmin;//mapped minimum length, including topographic skew
  dxmin = 0.5*(sim->xi[sim->N]-sim->xi[sim->N-1])*h;
  cfl = sim->dt*sim->vpmax/dxmin;

  lambda_min = sim->vsmin/sim->freqmax; //freqmax = 2.5*f0 for Ricker
  h = MAX(acq->dze,acq->dxe);//maximum element size in z- and x- axis
  val = sim->N*lambda_min/h;

  if(iproc == 0){
    printf("[vpmin,vpmax] = [%.2f,%.2f]\n",sim->vpmin,sim->vpmax);
    printf("[vsmin,vsmax] = [%.2f,%.2f]\n",sim->vsmin,sim->vsmax);
    printf("[rhomin,rhomax] = [%.2f,%.2f]\n",sim->rhomin,sim->rhomax);
    printf("cfl = %.2f  cflmax = %.2f\n",cfl, sim->cflmax);
    printf("number of points per wavelength = %.2f\n",val);
  }

  if(cfl >= sim->cflmax) err("CFL condition not satisfied!");
  //if(val <5) err("N*lambda_min/h >= 5 not satisfied!");

}
