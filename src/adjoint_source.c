/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include <mpi.h>
#include "sem2d.h"

float fwi_adjoint_source(acqui_t *acqui, pbdir_t *pbdir)
/*< compute fcost and adjoint source in FWI >*/
{
  int ir,it;
  float res, f0;

  f0 = 0;
  if(pbdir->idat_vz == 1){
    for(ir = 0; ir<acqui->nrec; ir++){
      for(it = 0; it<pbdir->nt; it++){
	res = (pbdir->dobs_vz[ir][it]-pbdir->dcal_vz[ir][it])*acqui->wdat[ir][it];
	f0 += res*res;
	pbdir->dres_vz[ir][it] = res*acqui->wdat[ir][it];//adjoint source
      }
    }
  }
  if(pbdir->idat_vx == 1){
    for(ir = 0; ir<acqui->nrec; ir++){
      for(it = 0; it<pbdir->nt; it++){
	res = (pbdir->dobs_vx[ir][it]-pbdir->dcal_vx[ir][it])*acqui->wdat[ir][it];
	f0 += res*res;
	pbdir->dres_vx[ir][it] = res*acqui->wdat[ir][it];//adjoint source
      }
    }
  }

  return f0;//return total misfit
}

void rtm_adjoint_source(acqui_t *acqui, pbdir_t *pbdir)
/*< use observed data as the adjoint source for RTM, 
  mute direct arrival by weighting the data >*/
{
  int ir,it;

  if(pbdir->idat_vz == 1){
    for(ir = 0; ir<acqui->nrec; ir++){
      for(it = 0; it<pbdir->nt; it++){
	pbdir->dres_vz[ir][it] = pbdir->dobs_vz[ir][it]*acqui->wdat[ir][it];
      }
    }
  }
  if(pbdir->idat_vx == 1){
    for(ir = 0; ir<acqui->nrec; ir++){
      for(it = 0; it<pbdir->nt; it++){
	pbdir->dres_vx[ir][it] = pbdir->dobs_vx[ir][it]*acqui->wdat[ir][it];
      }
    }
  }
}


void add_adjoint_source(acqui_t *acqui, pbdir_t *pbdir, int it)
/*< add data residual as adjoint source in FWI >*/
{
  int ir,i1,i2,ie1,ie2,igll1,igll2;

  if(pbdir->idat_vz == 1){
    for(ir = 0; ir<acqui->nrec; ir++){
      lagrange_interp(pbdir->w1, acqui->xir1[ir], pbdir->xi, pbdir->N);
      lagrange_interp(pbdir->w2, acqui->xir2[ir], pbdir->xi, pbdir->N);
      ie1 = acqui->ier1[ir];
      ie2 = acqui->ier2[ir];
      for(igll2 = 0; igll2 <= pbdir->N; igll2++){
	i2 = pbdir->map2[ie2][igll2];
	for(igll1 = 0; igll1 <= pbdir->N; igll1++){
	  i1 = pbdir->map1[ie1][igll1];
	  pbdir->adj_az[i2][i1] += pbdir->dres_vz[ir][it]*pbdir->w1[igll1]*pbdir->w2[igll2];
	}
      }
    }
  }
  if(pbdir->idat_vx == 1){
    for(ir = 0; ir<acqui->nrec; ir++){
      lagrange_interp(pbdir->w1, acqui->xir1[ir], pbdir->xi, pbdir->N);
      lagrange_interp(pbdir->w2, acqui->xir2[ir], pbdir->xi, pbdir->N);
      ie1 = acqui->ier1[ir];
      ie2 = acqui->ier2[ir];
      for(igll2 = 0; igll2 <= pbdir->N; igll2++){
	i2 = pbdir->map2[ie2][igll2];
	for(igll1 = 0; igll1 <= pbdir->N; igll1++){
	  i1 = pbdir->map1[ie1][igll1];
	  pbdir->adj_ax[i2][i1] += pbdir->dres_vx[ir][it]*pbdir->w1[igll1]*pbdir->w2[igll2];
	}
      }
    }
  }

}
