/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "sem2d.h"

void extract_wavefield(pbdir_t *pbdir, int it)
/*< extract data from wavefield using Lagrange interpolation >*/
{
  int irec,i1,i2,ie1,ie2,igll1,igll2;
  float ss;

  if(pbdir->idat_vz == 1){
    for(irec = 0; irec<acqui->nrec; irec++){
      lagrange_interp(pbdir->w1, acqui->xir1[irec], pbdir->xi, pbdir->N);
      lagrange_interp(pbdir->w2, acqui->xir2[irec], pbdir->xi, pbdir->N);
	    
      ie1 = acqui->ier1[irec];
      ie2 = acqui->ier2[irec];
      ss = 0;
      for(igll2 = 0; igll2 <= pbdir->N; igll2++){
	//i2 = igll2+pbdir->N*ie2;
	i2 = pbdir->map2[ie2][igll2];
	for(igll1 = 0; igll1 <= pbdir->N; igll1++){
	  //i1 = igll1+pbdir->N*ie1;
	  i1 = pbdir->map1[ie1][igll1];
	  ss += pbdir->w1[igll1]*pbdir->w2[igll2]*pbdir->fwd_uz[i2][i1];
	}
      }
      pbdir->dcal_vz[irec][it] = ss;
    }
  }
  if(pbdir->idat_vx == 1){
    for(irec = 0; irec<acqui->nrec; irec++){
      lagrange_interp(pbdir->w1, acqui->xir1[irec], pbdir->xi, pbdir->N);
      lagrange_interp(pbdir->w2, acqui->xir2[irec], pbdir->xi, pbdir->N);
      ie1 = acqui->ier1[irec];
      ie2 = acqui->ier2[irec];
      ss = 0;
      for(igll2 = 0; igll2 <= pbdir->N; igll2++){
	//i2 = igll2+pbdir->N*ie2;
	i2 = pbdir->map2[ie2][igll2];
	for(igll1 = 0; igll1 <= pbdir->N; igll1++){
	  //i1 = igll1+pbdir->N*ie1;
	  i1 = pbdir->map1[ie1][igll1];
	  ss += pbdir->w1[igll1]*pbdir->w2[igll2]*pbdir->fwd_ux[i2][i1];
	}
      }
      pbdir->dcal_vx[irec][it] = ss;
    }
  }
}
