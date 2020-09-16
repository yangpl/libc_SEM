/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "sem2d.h"

void extract_wavefield(wave_type *wfwd, data_type *dat, int it)
/*< extract data from wavefield using Lagrange interpolation >*/
{
    int irec,i1,i2,ie1,ie2,igll1,igll2;
    float ss;

    if(idat_vz==1){
	for(irec=0; irec<acqui->nrec; irec++){
	    lagrange_interp(w1, acqui->xir1[irec], xi, N);
	    lagrange_interp(w2, acqui->xir2[irec], xi, N);
	    
	    ie1=acqui->ier1[irec];
	    ie2=acqui->ier2[irec];
	    ss=0;
	    for(igll2=0; igll2<=N; igll2++){
		//i2=igll2+N*ie2;
		i2=map2[ie2][igll2];
		for(igll1=0; igll1<=N; igll1++){
		    //i1=igll1+N*ie1;
		    i1=map1[ie1][igll1];
		    ss+=w1[igll1]*w2[igll2]*wfwd->uz[i2][i1];
		}
	    }
	    dat->dvz[irec][it]=ss;
	}
    }
    if(idat_vx==1){
	for(irec=0; irec<acqui->nrec; irec++){
	    lagrange_interp(w1, acqui->xir1[irec], xi, N);
	    lagrange_interp(w2, acqui->xir2[irec], xi, N);
	    ie1=acqui->ier1[irec];
	    ie2=acqui->ier2[irec];
	    ss=0;
	    for(igll2=0; igll2<=N; igll2++){
		//i2=igll2+N*ie2;
		i2=map2[ie2][igll2];
		for(igll1=0; igll1<=N; igll1++){
		    //i1=igll1+N*ie1;
		    i1=map1[ie1][igll1];
		    ss+=w1[igll1]*w2[igll2]*wfwd->ux[i2][i1];
		}
	    }
	    dat->dvx[irec][it]=ss;
	}
    }
}
