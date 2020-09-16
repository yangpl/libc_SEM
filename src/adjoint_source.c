/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include <mpi.h>
#include "sem2d.h"

float fwi_adjoint_source()
/*< compute fcost and adjoint source in FWI >*/
{
    int ir,it;
    float res,f0=0;

    if(idat_vz==1){
	for(ir=0; ir<acqui->nrec; ir++){
	    for(it=0; it<nt; it++){
		res=(dobs->dvz[ir][it]-dcal->dvz[ir][it])*acqui->wdat[ir][it];
		f0+=res*res;
		dres->dvz[ir][it]=res*acqui->wdat[ir][it];//adjoint source
	    }
	}
    }
    if(idat_vx==1){
	for(ir=0; ir<acqui->nrec; ir++){
	    for(it=0; it<nt; it++){
		res=(dobs->dvx[ir][it]-dcal->dvx[ir][it])*acqui->wdat[ir][it];
		f0+=res*res;
		dres->dvx[ir][it]=res*acqui->wdat[ir][it];//adjoint source
	    }
	}
    }
    f0*=dt;
    MPI_Allreduce(&f0,&res,1,MPI_FLOAT,MPI_SUM,MPI_COMM_WORLD);//sum over all shots
    f0=res;

    return f0;//return total misfit
}

void rtm_adjoint_source()
/*< use observed data as the adjoint source for RTM, 
  mute direct arrival by weighting the data >*/
{
    int ir,it;

    if(idat_vz==1){
	for(ir=0; ir<acqui->nrec; ir++){
	    for(it=0; it<nt; it++){
		dres->dvz[ir][it]=dobs->dvz[ir][it]*acqui->wdat[ir][it];
	    }
	}
    }
    if(idat_vx==1){
	for(ir=0; ir<acqui->nrec; ir++){
	    for(it=0; it<nt; it++){
		dres->dvx[ir][it]=dobs->dvx[ir][it]*acqui->wdat[ir][it];
	    }
	}
    }
}


void add_adjoint_source(acqui_type *acqui, float **az, float **ax, int it)
/*< add data residual as adjoint source in FWI >*/
{
    int ir,i1,i2,ie1,ie2,igll1,igll2;

    if(idat_vz==1){
	for(ir=0; ir<acqui->nrec; ir++){
	    lagrange_interp(w1, acqui->xir1[ir], xi, N);
	    lagrange_interp(w2, acqui->xir2[ir], xi, N);
	    ie1=acqui->ier1[ir];
	    ie2=acqui->ier2[ir];
	    for(igll2=0; igll2<=N; igll2++){
		i2=map2[ie2][igll2];
		for(igll1=0; igll1<=N; igll1++){
		    i1=map1[ie1][igll1];
		    az[i2][i1]+=dres->dvz[ir][it]*w1[igll1]*w2[igll2];
		}
	    }
	}
    }
    if(idat_vx==1){
	for(ir=0; ir<acqui->nrec; ir++){
	    lagrange_interp(w1, acqui->xir1[ir], xi, N);
	    lagrange_interp(w2, acqui->xir2[ir], xi, N);
	    ie1=acqui->ier1[ir];
	    ie2=acqui->ier2[ir];
	    for(igll2=0; igll2<=N; igll2++){
		i2=map2[ie2][igll2];
		for(igll1=0; igll1<=N; igll1++){
		    i1=map1[ie1][igll1];
		    ax[i2][i1]+=dres->dvx[ir][it]*w1[igll1]*w2[igll2];
		}
	    }
	}
    }

}
