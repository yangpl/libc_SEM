/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include <mpi.h>
#include "sem2d.h"

void lagrange_interp(float *weight, float xx, float *x, int N);

float fwi_adjoint_source(acq_t *acq, sim_t *sim)
/*< compute fcost and adjoint source in FWI >*/
{
  int ir,it;
  float res;
  double f0;

  f0 = 0;
  if(sim->idat_vz == 1){
    for(ir = 0; ir<acq->nrec; ir++){
      for(it = 0; it<sim->nt; it++){
	res = (sim->dcal_vz[ir][it]-sim->dobs_vz[ir][it])*acq->wdat[ir][it];
	f0 += (double)res*res;
	sim->dres_vz[ir][it] = res*acq->wdat[ir][it];//adjoint source
      }
    }
  }
  if(sim->idat_vx == 1){
    for(ir = 0; ir<acq->nrec; ir++){
      for(it = 0; it<sim->nt; it++){
	res = (sim->dcal_vx[ir][it]-sim->dobs_vx[ir][it])*acq->wdat[ir][it];
	f0 += (double)res*res;
	sim->dres_vx[ir][it] = res*acq->wdat[ir][it];//adjoint source
      }
    }
  }

  return 0.5*f0;//return total misfit
}

void rtm_adjoint_source(acq_t *acq, sim_t *sim)
/*< use observed data as the adjoint source for RTM, 
  mute direct arrival by weighting the data >*/
{
  int ir,it;

  if(sim->idat_vz == 1){
    for(ir = 0; ir<acq->nrec; ir++){
      for(it = 0; it<sim->nt; it++){
	sim->dres_vz[ir][it] = sim->dobs_vz[ir][it]*acq->wdat[ir][it];
      }
    }
  }
  if(sim->idat_vx == 1){
    for(ir = 0; ir<acq->nrec; ir++){
      for(it = 0; it<sim->nt; it++){
	sim->dres_vx[ir][it] = sim->dobs_vx[ir][it]*acq->wdat[ir][it];
      }
    }
  }
}


void add_adjoint_source(acq_t *acq, sim_t *sim, int it)
/*< add data residual as adjoint source in FWI >*/
{
  int ir,i1,i2,ie1,ie2,igll1,igll2;

  if(sim->idat_vz == 1){
    for(ir = 0; ir<acq->nrec; ir++){
      lagrange_interp(sim->w1, sim->xir1[ir], sim->xi, sim->N);
      lagrange_interp(sim->w2, sim->xir2[ir], sim->xi, sim->N);
      ie1 = sim->ier1[ir];
      ie2 = sim->ier2[ir];
      for(igll2 = 0; igll2 <= sim->N; igll2++){
	i2 = sim->map2[ie2][igll2];
	for(igll1 = 0; igll1 <= sim->N; igll1++){
	  i1 = sim->map1[ie1][igll1];
	  sim->adj_uz[i2][i1] += sim->dres_vz[ir][it]*sim->w1[igll1]*sim->w2[igll2];
	}
      }
    }
  }
  if(sim->idat_vx == 1){
    for(ir = 0; ir<acq->nrec; ir++){
      lagrange_interp(sim->w1, sim->xir1[ir], sim->xi, sim->N);
      lagrange_interp(sim->w2, sim->xir2[ir], sim->xi, sim->N);
      ie1 = sim->ier1[ir];
      ie2 = sim->ier2[ir];
      for(igll2 = 0; igll2 <= sim->N; igll2++){
	i2 = sim->map2[ie2][igll2];
	for(igll1 = 0; igll1 <= sim->N; igll1++){
	  i1 = sim->map1[ie1][igll1];
	  sim->adj_ux[i2][i1] += sim->dres_vx[ir][it]*sim->w1[igll1]*sim->w2[igll2];
	}
      }
    }
  }

}
