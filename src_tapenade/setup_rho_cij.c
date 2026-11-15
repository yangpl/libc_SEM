/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"

void setup_rho_cij(sim_t *sim)
/*< set up rho + cij in SEM modeling engine with physics check >*/
{
  int i1,i2;

  for(i2 = 0; i2<sim->ng2; i2++){
    for(i1 = 0; i1<sim->ng1; i1++){
      //check physics consistency according to given vp and vs
      if(!isfinite(sim->rho[i2][i1]) || sim->rho[i2][i1] <= 0 ||
         !isfinite(sim->vp[i2][i1]) || !isfinite(sim->vs[i2][i1]) ||
         sim->vp[i2][i1] <= sim->vs[i2][i1])
        err("model must have finite rho > 0 and vp > vs > 0");
      //check elastic matrix C is positive definite
      if(sim->vs[i2][i1] <= 0) err("code stopped because vs <= 0 is detected");

      sim->c11[i2][i1] = sim->c33[i2][i1] = sim->rho[i2][i1]*sim->vp[i2][i1]*sim->vp[i2][i1];
      sim->c13[i2][i1] = sim->rho[i2][i1]*(sim->vp[i2][i1]*sim->vp[i2][i1]-2.*sim->vs[i2][i1]*sim->vs[i2][i1]);
      sim->c55[i2][i1] = sim->rho[i2][i1]*sim->vs[i2][i1]*sim->vs[i2][i1];

      if(sim->c11[i2][i1]*sim->c33[i2][i1] <= sim->c13[i2][i1]*sim->c13[i2][i1]) 
	err("code stopped because c11*c33 <= c13^2 is detected");
    }
  }
}

