/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"

void computing_box_init(acq_t *acq, sim_t *sim, int adj)
/*< specify computing box to do simulation efficiently >*/
{
    int irec,isrc,it,nxe,nze;
    float t;
    
    if(adj){
	sim->ie1min_adj = alloc1int(sim->nt);
	sim->ie1max_adj = alloc1int(sim->nt);
	sim->ie2min_adj = alloc1int(sim->nt);
	sim->ie2max_adj = alloc1int(sim->nt);
	sim->ie1min_adj[sim->nt-1] = sim->ie1max_adj[sim->nt-1] = sim->ier1[0];
	sim->ie2min_adj[sim->nt-1] = sim->ie2max_adj[sim->nt-1] = sim->ier2[0];
	for(irec = 0; irec<acq->nrec; irec++){
	    sim->ie1min_adj[sim->nt-1] = MIN(sim->ie1min_adj[sim->nt-1],sim->ier1[irec]);
	    sim->ie1max_adj[sim->nt-1] = MAX(sim->ie1max_adj[sim->nt-1],sim->ier1[irec]);
	    sim->ie2min_adj[sim->nt-1] = MIN(sim->ie2min_adj[sim->nt-1],sim->ier2[irec]);
	    sim->ie2max_adj[sim->nt-1] = MAX(sim->ie2max_adj[sim->nt-1],sim->ier2[irec]);
	}
	for(it = sim->nt-2; it >= 0; it--){
	    t = (sim->nt-1-it)*sim->dt;
	    nxe = NINT(sim->vpmax*t/acq->dxe)+1;
	    nze = NINT(sim->vpmax*t/acq->dze)+1; 
	    sim->ie1min_adj[it] = MAX(sim->ie1min_adj[sim->nt-1]-nze,0);
	    sim->ie1max_adj[it] = MIN(sim->ie1max_adj[sim->nt-1]+nze,sim->ne1-1);
	    sim->ie2min_adj[it] = MAX(sim->ie2min_adj[sim->nt-1]-nxe,0);
	    sim->ie2max_adj[it] = MIN(sim->ie2max_adj[sim->nt-1]+nxe,sim->ne2-1);
	}
    }else{
	sim->ie1min_fwd = alloc1int(sim->nt);
	sim->ie1max_fwd = alloc1int(sim->nt);
	sim->ie2min_fwd = alloc1int(sim->nt);
	sim->ie2max_fwd = alloc1int(sim->nt);
	sim->ie1min_fwd[0] = sim->ie1max_fwd[0] = sim->ies1[0];
	sim->ie2min_fwd[0] = sim->ie2max_fwd[0] = sim->ies2[0];
	for(isrc = 0; isrc<acq->nsrc; isrc++){
	    sim->ie1min_fwd[0] = MIN(sim->ie1min_fwd[0],sim->ies1[isrc]);
	    sim->ie1max_fwd[0] = MAX(sim->ie1max_fwd[0],sim->ies1[isrc]);
	    sim->ie2min_fwd[0] = MIN(sim->ie2min_fwd[0],sim->ies2[isrc]);
	    sim->ie2max_fwd[0] = MAX(sim->ie2max_fwd[0],sim->ies2[isrc]);
	}
	for(it = 1; it<sim->nt; it++){
	    t = it*sim->dt;
	    nxe = NINT(sim->vpmax*t/acq->dxe)+1;
	    nze = NINT(sim->vpmax*t/acq->dze)+1; 
	    sim->ie1min_fwd[it] = MAX(sim->ie1min_fwd[0]-nze,0);
	    sim->ie1max_fwd[it] = MIN(sim->ie1max_fwd[0]+nze,sim->ne1-1);
	    sim->ie2min_fwd[it] = MAX(sim->ie2min_fwd[0]-nxe,0);
	    sim->ie2max_fwd[it] = MIN(sim->ie2max_fwd[0]+nxe,sim->ne2-1);
	}
    }
    if(!sim->computing_box){
      int *lo1=adj ? sim->ie1min_adj : sim->ie1min_fwd;
      int *hi1=adj ? sim->ie1max_adj : sim->ie1max_fwd;
      int *lo2=adj ? sim->ie2min_adj : sim->ie2min_fwd;
      int *hi2=adj ? sim->ie2max_adj : sim->ie2max_fwd;
      for(it=0;it<sim->nt;it++){
        lo1[it]=lo2[it]=0; hi1[it]=sim->ne1-1; hi2[it]=sim->ne2-1;
      }
    }

}

void computing_box_close(sim_t *sim, int adj)
{
    if(adj){
	free1int(sim->ie1min_adj);
	free1int(sim->ie1max_adj);
	free1int(sim->ie2min_adj);
	free1int(sim->ie2max_adj);
    }else{
	free1int(sim->ie1min_fwd);
	free1int(sim->ie1max_fwd);
	free1int(sim->ie2min_fwd);
	free1int(sim->ie2max_fwd);
    }
}
