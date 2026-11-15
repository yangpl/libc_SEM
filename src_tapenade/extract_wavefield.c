/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "sem2d.h"

void lagrange_interp(float *weight, float xx, float *x, int N);

void extract_wavefield(acq_t *acq, sim_t *sim, int it)
/*< extract data from wavefield using Lagrange interpolation >*/
{
  int irec,i1,i2,ie1,ie2,igll1,igll2;
  float ss;

  if(sim->idat_vz == 1){
    for(irec = 0; irec<acq->nrec; irec++){
      lagrange_interp(sim->w1, sim->xir1[irec], sim->xi, sim->N);
      lagrange_interp(sim->w2, sim->xir2[irec], sim->xi, sim->N);
	    
      ie1 = sim->ier1[irec];
      ie2 = sim->ier2[irec];
      ss = 0;
      for(igll2 = 0; igll2 <= sim->N; igll2++){
	//i2 = igll2+sim->N*ie2;
	i2 = sim->map2[ie2][igll2];
	for(igll1 = 0; igll1 <= sim->N; igll1++){
	  //i1 = igll1+sim->N*ie1;
	  i1 = sim->map1[ie1][igll1];
	  ss += sim->w1[igll1]*sim->w2[igll2]*sim->fwd_uz[i2][i1];
	}
      }
      sim->dcal_vz[irec][it] = ss;
    }
  }
  if(sim->idat_vx == 1){
    for(irec = 0; irec<acq->nrec; irec++){
      lagrange_interp(sim->w1, sim->xir1[irec], sim->xi, sim->N);
      lagrange_interp(sim->w2, sim->xir2[irec], sim->xi, sim->N);
      ie1 = sim->ier1[irec];
      ie2 = sim->ier2[irec];
      ss = 0;
      for(igll2 = 0; igll2 <= sim->N; igll2++){
	//i2 = igll2+sim->N*ie2;
	i2 = sim->map2[ie2][igll2];
	for(igll1 = 0; igll1 <= sim->N; igll1++){
	  //i1 = igll1+sim->N*ie1;
	  i1 = sim->map1[ie1][igll1];
	  ss += sim->w1[igll1]*sim->w2[igll2]*sim->fwd_ux[i2][i1];
	}
      }
      sim->dcal_vx[irec][it] = ss;
    }
  }
}
