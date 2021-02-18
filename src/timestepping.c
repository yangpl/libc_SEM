/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"

void timestepping_init(pbdir_t *pbdir, int adj)
/*< allocate and initialize wavefield >*/
{
  if(adj){
    pbdir->adj_uz = alloc2float(pbdir->ng1, pbdir->ng2);
    pbdir->adj_ux = alloc2float(pbdir->ng1, pbdir->ng2);
    pbdir->adj_vz = alloc2float(pbdir->ng1, pbdir->ng2);
    pbdir->adj_vx = alloc2float(pbdir->ng1, pbdir->ng2);
    pbdir->adj_az = alloc2float(pbdir->ng1, pbdir->ng2);
    pbdir->adj_ax = alloc2float(pbdir->ng1, pbdir->ng2);
    memset(pbdir->adj_uz[0], 0, pbdir->ng1*pbdir->ng2*sizeof(float));
    memset(pbdir->adj_ux[0], 0, pbdir->ng1*pbdir->ng2*sizeof(float));
    memset(pbdir->adj_vz[0], 0, pbdir->ng1*pbdir->ng2*sizeof(float));
    memset(pbdir->adj_vx[0], 0, pbdir->ng1*pbdir->ng2*sizeof(float));
    memset(pbdir->adj_az[0], 0, pbdir->ng1*pbdir->ng2*sizeof(float));
    memset(pbdir->adj_ax[0], 0, pbdir->ng1*pbdir->ng2*sizeof(float));
  }else{
    pbdir->fwd_uz = alloc2float(pbdir->ng1, pbdir->ng2);
    pbdir->fwd_ux = alloc2float(pbdir->ng1, pbdir->ng2);
    pbdir->fwd_vz = alloc2float(pbdir->ng1, pbdir->ng2);
    pbdir->fwd_vx = alloc2float(pbdir->ng1, pbdir->ng2);
    pbdir->fwd_az = alloc2float(pbdir->ng1, pbdir->ng2);
    pbdir->fwd_ax = alloc2float(pbdir->ng1, pbdir->ng2);
    memset(pbdir->fwd_uz[0], 0, pbdir->ng1*pbdir->ng2*sizeof(float));
    memset(pbdir->fwd_ux[0], 0, pbdir->ng1*pbdir->ng2*sizeof(float));
    memset(pbdir->fwd_vz[0], 0, pbdir->ng1*pbdir->ng2*sizeof(float));
    memset(pbdir->fwd_vx[0], 0, pbdir->ng1*pbdir->ng2*sizeof(float));
    memset(pbdir->fwd_az[0], 0, pbdir->ng1*pbdir->ng2*sizeof(float));
    memset(pbdir->fwd_ax[0], 0, pbdir->ng1*pbdir->ng2*sizeof(float));
  }
  
}

void timestepping_close(pbdir_t *pbdir, int adj)
/*< free the allocated wavefield >*/
{
  if(adj){
    free2float(pbdir->adj_uz);
    free2float(pbdir->adj_ux);
    free2float(pbdir->adj_vz);
    free2float(pbdir->adj_vx);
    free2float(pbdir->adj_az);
    free2float(pbdir->adj_ax);
  }else{
    free2float(pbdir->fwd_uz);
    free2float(pbdir->fwd_ux);
    free2float(pbdir->fwd_vz);
    free2float(pbdir->fwd_vx);
    free2float(pbdir->fwd_az);
    free2float(pbdir->fwd_ax);
  }
  
}


void timestepping_prediction(pbdir_t *pbdir, int it, int adj)
/*< forward modeling using Newmark scheme - prediction step >*/
{
  int i1,i2;
  int i1min,i1max,i2min,i2max;
  float **uz, **ux, **vz, **vx;

  if(adj){
    i1min = acqui->ie1min_adj[it]*pbdir->N;
    i1max = MIN((acqui->ie1max_adj[it]+1)*pbdir->N, pbdir->ng1-1);
    i2min = acqui->ie2min_adj[it]*pbdir->N;
    i2max = MIN((acqui->ie2max_adj[it]+1)*pbdir->N, pbdir->ng2-1);
    uz = pbdir->adj_uz;
    ux = pbdir->adj_ux;
    vz = pbdir->adj_vz;
    vx = pbdir->adj_vx;
  
  }else{
    i1min = acqui->ie1min_fwd[it]*pbdir->N;
    i1max = MIN((acqui->ie1max_fwd[it]+1)*pbdir->N, pbdir->ng1-1);
    i2min = acqui->ie2min_fwd[it]*pbdir->N;
    i2max = MIN((acqui->ie2max_fwd[it]+1)*pbdir->N, pbdir->ng2-1);
    uz = pbdir->fwd_uz;
    ux = pbdir->fwd_ux;
    vz = pbdir->fwd_vz;
    vx = pbdir->fwd_vx;
  
  }

  //1. prediction
  for(i2 = i2min; i2 <= i2max; i2++){
    for(i1 = i1min; i1 <= i1max; i1++){
      uz[i2][i1]  +=  0.5*pbdir->dt*vz[i2][i1];
      ux[i2][i1]  +=  0.5*pbdir->dt*vx[i2][i1];
    }
  }
  
}

void timestepping_resolution(pbdir_t *pbdir, int it, int adj)
/*< forward modeling using Newmark scheme - resolution step 
  Ma = f-Ku, where a = \partial_t^2 u, v = \partial_t u >*/
{
  int ie1,ie2,igll1,igll2,i1,i2,k1,k2,k;
  float sigma_xx, sigma_xz, sigma_zx, sigma_zz;
  float dxi_dz, dxi_dx, deta_dz, deta_dx,jac2d;
  float duz_dxi, duz_deta, dux_dxi, dux_deta;
  float duz_dz, duz_dx, dux_dz, dux_dx;
  float s1,s2;
  int ie1min,ie1max,ie2min,ie2max;
  float **uz, **ux, **az, **ax;
  
  if(adj){
    ie1min = acqui->ie1min_adj[it];
    ie1max = acqui->ie1max_adj[it];
    ie2min = acqui->ie2min_adj[it];
    ie2max = acqui->ie2max_adj[it];
    uz = pbdir->adj_uz;
    ux = pbdir->adj_ux;
    az = pbdir->adj_az;
    ax = pbdir->adj_ax;
  }else{
    ie1min = acqui->ie1min_fwd[it];
    ie1max = acqui->ie1max_fwd[it];
    ie2min = acqui->ie2min_fwd[it];
    ie2max = acqui->ie2max_fwd[it];
    uz = pbdir->fwd_uz;
    ux = pbdir->fwd_ux;
    az = pbdir->fwd_az;
    ax = pbdir->fwd_ax;
  }

  memset(az[0], 0, pbdir->ng12*sizeof(float)); //Ma stored in a
  memset(ax[0], 0, pbdir->ng12*sizeof(float)); //Ma stored in a
  for(ie2 = ie2min; ie2 <= ie2max; ie2++){//loop over elements
    for(ie1 = ie1min; ie1 <= ie1max; ie1++){//loop over elements

      //1. construct tmpz1, tmpx1, tmpz2, tmpx2
      for(igll2 = 0; igll2 <= pbdir->N; igll2++){
	i2 = pbdir->map2[ie2][igll2];
	//i2 = ie2*pbdir->N+igll2;
	for(igll1 = 0; igll1 <= pbdir->N; igll1++){
	  i1 = pbdir->map1[ie1][igll1]; //global index (i1,i2)
	  //i1 = ie1*pbdir->N+igll1;

	  dxi_dz = pbdir->xi_z[ie2][ie1][igll2][igll1];
	  deta_dz = pbdir->eta_z[ie2][ie1][igll2][igll1];
	  dxi_dx = pbdir->xi_x[ie2][ie1][igll2][igll1];
	  deta_dx = pbdir->eta_x[ie2][ie1][igll2][igll1];

	  duz_dxi = 0;
	  duz_deta = 0;
	  dux_dxi = 0;
	  dux_deta = 0;
	  for(k = 0; k <= pbdir->N; k++){
	    k1 = pbdir->map1[ie1][k];
	    //k1 = ie1*pbdir->N+k;
	    k2 = pbdir->map2[ie2][k];
	    //k2 = ie2*pbdir->N+k;
	    duz_dxi  +=  uz[i2][k1]*pbdir->dlag[k][igll1];
	    duz_deta +=  uz[k2][i1]*pbdir->dlag[k][igll2];
	    dux_dxi  +=  ux[i2][k1]*pbdir->dlag[k][igll1];
	    dux_deta +=  ux[k2][i1]*pbdir->dlag[k][igll2];
	  }

	  duz_dx = duz_dxi*dxi_dx + duz_deta*deta_dx;
	  duz_dz = duz_dxi*dxi_dz + duz_deta*deta_dz;
	  dux_dx = dux_dxi*dxi_dx + dux_deta*deta_dx;
	  dux_dz = dux_dxi*dxi_dz + dux_deta*deta_dz;

	  //stresses combined with memory variables
	  sigma_xx = pbdir->c11[i2][i1]*dux_dx +pbdir->c13[i2][i1]*duz_dz;
	  sigma_zz = pbdir->c13[i2][i1]*dux_dx +pbdir->c33[i2][i1]*duz_dz;
	  sigma_zx = pbdir->c55[i2][i1]*(duz_dx+dux_dz);
	  sigma_xz = sigma_zx;

	  jac2d = pbdir->Je[ie2][ie1][igll2][igll1];
	  pbdir->tmpz1[igll2][igll1] = pbdir->wi[igll2]*jac2d*(sigma_zx* dxi_dx  + sigma_zz* dxi_dz);
	  pbdir->tmpz2[igll2][igll1] = pbdir->wi[igll1]*jac2d*(sigma_zx* deta_dx + sigma_zz* deta_dz);
	  pbdir->tmpx1[igll2][igll1] = pbdir->wi[igll2]*jac2d*(sigma_xx* dxi_dx  + sigma_xz* dxi_dz);
	  pbdir->tmpx2[igll2][igll1] = pbdir->wi[igll1]*jac2d*(sigma_xx* deta_dx + sigma_xz* deta_dz);
	}
      }

      //2. assemble memory variables, stiffness applied to vector: -Ku--> a
      for(igll2 = 0; igll2 <= pbdir->N; igll2++){
	i2 = pbdir->map2[ie2][igll2];
	//i2 = ie2*pbdir->N+igll2;
	for(igll1 = 0; igll1 <= pbdir->N; igll1++){
	  i1 = pbdir->map1[ie1][igll1]; //global index (i1,i2)
	  //i1 = ie1*pbdir->N+igll1;

	  s1 = 0;
	  s2 = 0;
	  // update global Ma by assembling -Ku for local stiffness matrix applied to vector
	  for(k = 0; k <= pbdir->N; k++){
	    s1 += pbdir->wi[k]*( pbdir->dlag[igll1][k]*pbdir->tmpz1[igll2][k]
				+pbdir->dlag[igll2][k]*pbdir->tmpz2[k][igll1]);
	    s2 += pbdir->wi[k]*( pbdir->dlag[igll1][k]*pbdir->tmpx1[igll2][k]
				+pbdir->dlag[igll2][k]*pbdir->tmpx2[k][igll1]);
	  }
	  az[i2][i1] -= s1;
	  ax[i2][i1] -= s2;
	}
      }
    }
  }//now a = -K*u

}

void add_source(pbdir_t *pbdir, int it, int adj)
/*< add source term in forward modeling at step [it]>*/
{
  int k,is,i1,i2,ie1,ie2,igll1,igll2;
  float src,s1,s2;
  float dxi_dz, dxi_dx, deta_dz, deta_dx,jac2d;
  float **az, **ax;
  
  if(adj){
    az = pbdir->adj_az;
    ax = pbdir->adj_ax;
  }else{
    az = pbdir->fwd_az;
    ax = pbdir->fwd_ax;
  }
  src = pbdir->wlt[it];

  //1. source - point force
  if(pbdir->isrc_vz == 1){
    for(is = 0; is<acqui->nsrc; is++){
      lagrange_interp(pbdir->w1, acqui->xis1[is], pbdir->xi, pbdir->N);
      lagrange_interp(pbdir->w2, acqui->xis2[is], pbdir->xi, pbdir->N);
      ie1 = acqui->ies1[is];
      ie2 = acqui->ies2[is];
      for(igll2 = 0; igll2 <= pbdir->N; igll2++){
	i2 = pbdir->map2[ie2][igll2];
	for(igll1 = 0; igll1 <= pbdir->N; igll1++){
	  i1 = pbdir->map1[ie1][igll1];
	  az[i2][i1] += src*pbdir->w1[igll1]*pbdir->w2[igll2];
	}
      }
    }
  }
  if(pbdir->isrc_vx == 1){
    for(is = 0; is<acqui->nsrc; is++){
      lagrange_interp(pbdir->w1, acqui->xis1[is], pbdir->xi, pbdir->N);
      lagrange_interp(pbdir->w2, acqui->xis2[is], pbdir->xi, pbdir->N);
      ie1 = acqui->ies1[is];
      ie2 = acqui->ies2[is];
      for(igll2 = 0; igll2 <= pbdir->N; igll2++){
	i2 = pbdir->map2[ie2][igll2];
	for(igll1 = 0; igll1 <= pbdir->N; igll1++){
	  i1 = pbdir->map1[ie1][igll1];
	  ax[i2][i1] += src*pbdir->w1[igll1]*pbdir->w2[igll2];
	}
      }
    }
  }

  //2. source - moment tensor
  for(is = 0; is<acqui->nsrc; is++){
    lagrange_interp(pbdir->w1, acqui->xis1[is], pbdir->xi, pbdir->N);
    lagrange_interp(pbdir->w2, acqui->xis2[is], pbdir->xi, pbdir->N);
    ie1 = acqui->ies1[is];
    ie2 = acqui->ies2[is];

    //1. construct tmpz1, tmpx1, tmpz2, tmpx2
    for(igll2 = 0; igll2 <= pbdir->N; igll2++){
      i2 = pbdir->map2[ie2][igll2];
      //i2 = ie2*pbdir->N+igll2;
      for(igll1 = 0; igll1 <= pbdir->N; igll1++){
	i1 = pbdir->map1[ie1][igll1]; //global index (i1,i2)
	//i1 = ie1*pbdir->N+igll1;

	dxi_dz = pbdir->xi_z[ie2][ie1][igll2][igll1];
	deta_dz = pbdir->eta_z[ie2][ie1][igll2][igll1];
	dxi_dx = pbdir->xi_x[ie2][ie1][igll2][igll1];
	deta_dx = pbdir->eta_x[ie2][ie1][igll2][igll1];

	jac2d = pbdir->Je[ie2][ie1][igll2][igll1];
	pbdir->tmpz1[igll2][igll1] = pbdir->wi[igll2]*jac2d*(pbdir->mzx* dxi_dx  + pbdir->mzz* dxi_dz);
	pbdir->tmpz2[igll2][igll1] = pbdir->wi[igll1]*jac2d*(pbdir->mzx* deta_dx + pbdir->mzz* deta_dz);
	pbdir->tmpx1[igll2][igll1] = pbdir->wi[igll2]*jac2d*(pbdir->mxx* dxi_dx  + pbdir->mzx* dxi_dz);
	pbdir->tmpx2[igll2][igll1] = pbdir->wi[igll1]*jac2d*(pbdir->mxx* deta_dx + pbdir->mzx* deta_dz);
      }
    }

    //2. assemble moment tensor applied to vector: -K\partial_p phi_{ij}
    for(igll2 = 0; igll2 <= pbdir->N; igll2++){
      i2 = pbdir->map2[ie2][igll2];
      //i2 = ie2*pbdir->N+igll2;
      for(igll1 = 0; igll1 <= pbdir->N; igll1++){
	i1 = pbdir->map1[ie1][igll1]; //global index (i1,i2)
	//i1 = ie1*pbdir->N+igll1;

	s1 = 0;
	s2 = 0;
	//inject contributions from different components of moment tensor
	//note that the minus sign comes from integration by parts for j in  m_{ij,j}
	//following the same strategy as in the term Ku by replacing sigma_ij with m_ij
	for(k = 0; k <= pbdir->N; k++){
	  s1 += pbdir->wi[k]*( pbdir->dlag[igll1][k]*pbdir->tmpz1[igll2][k]
			      +pbdir->dlag[igll2][k]*pbdir->tmpz2[k][igll1]);
	  s2 += pbdir->wi[k]*( pbdir->dlag[igll1][k]*pbdir->tmpx1[igll2][k]
			      +pbdir->dlag[igll2][k]*pbdir->tmpx2[k][igll1]);
	}
	az[i2][i1] -= s1*src;// /normalization[isrc]
	ax[i2][i1] -= s2*src;// /normalization[isrc]
      }
    }
  }
}

void timestepping_correction(pbdir_t *pbdir, int it, int adj)
/*< forward modeling using Newmark scheme - correction step >*/
{
  int i1,i2;
  int i1min,i1max,i2min,i2max;
  float **ux, **uz, **vx, **vz, **ax, **az;
  
  if(adj){
    i1min = acqui->ie1min_adj[it]*pbdir->N;
    i1max = MIN((acqui->ie1max_adj[it]+1)*pbdir->N,pbdir->ng1-1);
    i2min = acqui->ie2min_adj[it]*pbdir->N;
    i2max = MIN((acqui->ie2max_adj[it]+1)*pbdir->N,pbdir->ng2-1);
    uz = pbdir->adj_uz;
    ux = pbdir->adj_ux;
    vz = pbdir->adj_vz;
    vx = pbdir->adj_vx;
    az = pbdir->adj_az;
    ax = pbdir->adj_ax;
  }else{
    i1min = acqui->ie1min_fwd[it]*pbdir->N;
    i1max = MIN((acqui->ie1max_fwd[it]+1)*pbdir->N,pbdir->ng1-1);
    i2min = acqui->ie2min_fwd[it]*pbdir->N;
    i2max = MIN((acqui->ie2max_fwd[it]+1)*pbdir->N,pbdir->ng2-1);
    uz = pbdir->fwd_uz;
    ux = pbdir->fwd_ux;
    vz = pbdir->fwd_vz;
    vx = pbdir->fwd_vx;
    az = pbdir->fwd_az;
    ax = pbdir->fwd_ax;
  }

  //3. correction
  for(i2 = i2min; i2 <= i2max; i2++){
    for(i1 = i1min; i1 <= i1max; i1++){
      az[i2][i1] *= pbdir->Mz[i2][i1]; //multiply inverse mass matrix M^{-1}
      ax[i2][i1] *= pbdir->Mx[i2][i1]; //multiply inverse mass matrix M^{-1}
      vz[i2][i1] += pbdir->dt*az[i2][i1];
      vx[i2][i1] += pbdir->dt*ax[i2][i1];
      uz[i2][i1] += 0.5*pbdir->dt*vz[i2][i1];
      ux[i2][i1] += 0.5*pbdir->dt*vx[i2][i1];
    }
  }
}
