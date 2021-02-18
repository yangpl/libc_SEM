/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"

void computing_box_init(acqui_t *acqui, pbdir_t *pbdir, int adj)
/*< specify computing box to do simulation efficiently >*/
{
    int irec,isrc,it,nxe,nze;
    float t;
    
    if(adj){
	acqui->ie1min_adj = alloc1int(pbdir->nt);
	acqui->ie1max_adj = alloc1int(pbdir->nt);
	acqui->ie2min_adj = alloc1int(pbdir->nt);
	acqui->ie2max_adj = alloc1int(pbdir->nt);
	acqui->ie1min_adj[pbdir->nt-1] = acqui->ie1max_adj[pbdir->nt-1] = acqui->ier1[0];
	acqui->ie2min_adj[pbdir->nt-1] = acqui->ie2max_adj[pbdir->nt-1] = acqui->ier2[0];
	for(irec = 0; irec<acqui->nrec; irec++){
	    acqui->ie1min_adj[pbdir->nt-1] = MIN(acqui->ie1min_adj[pbdir->nt-1],acqui->ier1[irec]);
	    acqui->ie1max_adj[pbdir->nt-1] = MAX(acqui->ie1max_adj[pbdir->nt-1],acqui->ier1[irec]);
	    acqui->ie2min_adj[pbdir->nt-1] = MIN(acqui->ie2min_adj[pbdir->nt-1],acqui->ier2[irec]);
	    acqui->ie2max_adj[pbdir->nt-1] = MAX(acqui->ie2max_adj[pbdir->nt-1],acqui->ier2[irec]);
	}
	for(it = pbdir->nt-2; it >= 0; it--){
	    t = (pbdir->nt-1-it)*pbdir->dt;
	    nxe = NINT(pbdir->vpmax*t/acqui->dxe)+1;
	    nze = NINT(pbdir->vpmax*t/acqui->dze)+1; 
	    acqui->ie1min_adj[it] = MAX(acqui->ie1min_adj[pbdir->nt-1]-nze,0);
	    acqui->ie1max_adj[it] = MIN(acqui->ie1max_adj[pbdir->nt-1]+nze,pbdir->ne1-1);
	    acqui->ie2min_adj[it] = MAX(acqui->ie2min_adj[pbdir->nt-1]-nxe,0);
	    acqui->ie2max_adj[it] = MIN(acqui->ie2max_adj[pbdir->nt-1]+nxe,pbdir->ne2-1);
	}
    }else{
	acqui->ie1min_fwd = alloc1int(pbdir->nt);
	acqui->ie1max_fwd = alloc1int(pbdir->nt);
	acqui->ie2min_fwd = alloc1int(pbdir->nt);
	acqui->ie2max_fwd = alloc1int(pbdir->nt);
	acqui->ie1min_fwd[0] = acqui->ie1max_fwd[0] = acqui->ies1[0];
	acqui->ie2min_fwd[0] = acqui->ie2max_fwd[0] = acqui->ies2[0];
	for(isrc = 0; isrc<acqui->nsrc; isrc++){
	    acqui->ie1min_fwd[0] = MIN(acqui->ie1min_fwd[0],acqui->ies1[isrc]);
	    acqui->ie1max_fwd[0] = MAX(acqui->ie1max_fwd[0],acqui->ies1[isrc]);
	    acqui->ie2min_fwd[0] = MIN(acqui->ie2min_fwd[0],acqui->ies2[isrc]);
	    acqui->ie2max_fwd[0] = MAX(acqui->ie2max_fwd[0],acqui->ies2[isrc]);
	}
	for(it = 1; it<pbdir->nt; it++){
	    t = it*pbdir->dt;
	    nxe = NINT(pbdir->vpmax*t/acqui->dxe)+1;
	    nze = NINT(pbdir->vpmax*t/acqui->dze)+1; 
	    acqui->ie1min_fwd[it] = MAX(acqui->ie1min_fwd[0]-nze,0);
	    acqui->ie1max_fwd[it] = MIN(acqui->ie1max_fwd[0]+nze,pbdir->ne1-1);
	    acqui->ie2min_fwd[it] = MAX(acqui->ie2min_fwd[0]-nxe,0);
	    acqui->ie2max_fwd[it] = MIN(acqui->ie2max_fwd[0]+nxe,pbdir->ne2-1);
	}
    }
}

void computing_box_close(acqui_t *acqui, int adj)
{
    if(adj){
	free1int(acqui->ie1min_adj);
	free1int(acqui->ie1max_adj);
	free1int(acqui->ie2min_adj);
	free1int(acqui->ie2max_adj);
    }else{
	free1int(acqui->ie1min_fwd);
	free1int(acqui->ie1max_fwd);
	free1int(acqui->ie2min_fwd);
	free1int(acqui->ie2max_fwd);
    }
}
