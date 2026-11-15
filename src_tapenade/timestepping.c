/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"

void lagrange_interp(float *weight, float xx, float *x, int N);

void timestepping_init(sim_t *sim, int adj)
/*< allocate and initialize wavefield >*/
{
  if(adj){
    sim->adj_uz = alloc2float(sim->ng1, sim->ng2);
    sim->adj_ux = alloc2float(sim->ng1, sim->ng2);
    sim->adj_vz = alloc2float(sim->ng1, sim->ng2);
    sim->adj_vx = alloc2float(sim->ng1, sim->ng2);
    sim->adj_az = alloc2float(sim->ng1, sim->ng2);
    sim->adj_ax = alloc2float(sim->ng1, sim->ng2);
    memset(sim->adj_uz[0], 0, sim->ng12*sizeof(float));
    memset(sim->adj_ux[0], 0, sim->ng12*sizeof(float));
    memset(sim->adj_vz[0], 0, sim->ng12*sizeof(float));
    memset(sim->adj_vx[0], 0, sim->ng12*sizeof(float));
    memset(sim->adj_az[0], 0, sim->ng12*sizeof(float));
    memset(sim->adj_ax[0], 0, sim->ng12*sizeof(float));
  }else{
    sim->fwd_uz = alloc2float(sim->ng1, sim->ng2);
    sim->fwd_ux = alloc2float(sim->ng1, sim->ng2);
    sim->fwd_vz = alloc2float(sim->ng1, sim->ng2);
    sim->fwd_vx = alloc2float(sim->ng1, sim->ng2);
    sim->fwd_az = alloc2float(sim->ng1, sim->ng2);
    sim->fwd_ax = alloc2float(sim->ng1, sim->ng2);
    memset(sim->fwd_uz[0], 0, sim->ng12*sizeof(float));
    memset(sim->fwd_ux[0], 0, sim->ng12*sizeof(float));
    memset(sim->fwd_vz[0], 0, sim->ng12*sizeof(float));
    memset(sim->fwd_vx[0], 0, sim->ng12*sizeof(float));
    memset(sim->fwd_az[0], 0, sim->ng12*sizeof(float));
    memset(sim->fwd_ax[0], 0, sim->ng12*sizeof(float));
  }
  
}

void timestepping_close(sim_t *sim, int adj)
/*< free the allocated wavefield >*/
{
  if(adj){
    free2float(sim->adj_uz);
    free2float(sim->adj_ux);
    free2float(sim->adj_vz);
    free2float(sim->adj_vx);
    free2float(sim->adj_az);
    free2float(sim->adj_ax);
  }else{
    free2float(sim->fwd_uz);
    free2float(sim->fwd_ux);
    free2float(sim->fwd_vz);
    free2float(sim->fwd_vx);
    free2float(sim->fwd_az);
    free2float(sim->fwd_ax);
  }
  
}


void timestepping_prediction(sim_t *sim, int it, int adj)
/*< forward modeling using Newmark scheme - prediction step >*/
{
  int i1,i2;
  int i1min,i1max,i2min,i2max;
  float **uz, **ux, **vz, **vx;

  if(adj){
    i1min = sim->ie1min_adj[it]*sim->N;
    i1max = MIN((sim->ie1max_adj[it]+1)*sim->N, sim->ng1-1);
    i2min = sim->ie2min_adj[it]*sim->N;
    i2max = MIN((sim->ie2max_adj[it]+1)*sim->N, sim->ng2-1);
    uz = sim->adj_uz;
    ux = sim->adj_ux;
    vz = sim->adj_vz;
    vx = sim->adj_vx;
  }else{
    i1min = sim->ie1min_fwd[it]*sim->N;
    i1max = MIN((sim->ie1max_fwd[it]+1)*sim->N, sim->ng1-1);
    i2min = sim->ie2min_fwd[it]*sim->N;
    i2max = MIN((sim->ie2max_fwd[it]+1)*sim->N, sim->ng2-1);
    uz = sim->fwd_uz;
    ux = sim->fwd_ux;
    vz = sim->fwd_vz;
    vx = sim->fwd_vx;
  }

  //1. prediction
  for(i2 = i2min; i2 <= i2max; i2++){
    for(i1 = i1min; i1 <= i1max; i1++){
      uz[i2][i1]  +=  0.5*sim->dt*vz[i2][i1];
      ux[i2][i1]  +=  0.5*sim->dt*vx[i2][i1];
    }
  }
  
}

void timestepping_resolution(sim_t *sim, int it, int adj)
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
    ie1min = sim->ie1min_adj[it];
    ie1max = sim->ie1max_adj[it];
    ie2min = sim->ie2min_adj[it];
    ie2max = sim->ie2max_adj[it];
    uz = sim->adj_uz;
    ux = sim->adj_ux;
    az = sim->adj_az;
    ax = sim->adj_ax;
  }else{
    ie1min = sim->ie1min_fwd[it];
    ie1max = sim->ie1max_fwd[it];
    ie2min = sim->ie2min_fwd[it];
    ie2max = sim->ie2max_fwd[it];
    uz = sim->fwd_uz;
    ux = sim->fwd_ux;
    az = sim->fwd_az;
    ax = sim->fwd_ax;
  }

  memset(az[0], 0, sim->ng12*sizeof(float)); //Ma stored in a
  memset(ax[0], 0, sim->ng12*sizeof(float)); //Ma stored in a
  for(ie2 = ie2min; ie2 <= ie2max; ie2++){//loop over elements
    for(ie1 = ie1min; ie1 <= ie1max; ie1++){//loop over elements

      //1. construct tmpz1, tmpx1, tmpz2, tmpx2
      for(igll2 = 0; igll2 <= sim->N; igll2++){
	i2 = sim->map2[ie2][igll2];
	//i2 = ie2*sim->N+igll2;
	for(igll1 = 0; igll1 <= sim->N; igll1++){
	  i1 = sim->map1[ie1][igll1]; //global index (i1,i2)
	  //i1 = ie1*sim->N+igll1;

	  dxi_dz = sim->xi_z[ie2][ie1][igll2][igll1];
	  deta_dz = sim->eta_z[ie2][ie1][igll2][igll1];
	  dxi_dx = sim->xi_x[ie2][ie1][igll2][igll1];
	  deta_dx = sim->eta_x[ie2][ie1][igll2][igll1];

	  duz_dxi = 0;
	  duz_deta = 0;
	  dux_dxi = 0;
	  dux_deta = 0;
	  for(k = 0; k <= sim->N; k++){
	    k1 = sim->map1[ie1][k];
	    //k1 = ie1*sim->N+k;
	    k2 = sim->map2[ie2][k];
	    //k2 = ie2*sim->N+k;
	    duz_dxi  +=  uz[i2][k1]*sim->dlag[k][igll1];
	    duz_deta +=  uz[k2][i1]*sim->dlag[k][igll2];
	    dux_dxi  +=  ux[i2][k1]*sim->dlag[k][igll1];
	    dux_deta +=  ux[k2][i1]*sim->dlag[k][igll2];
	  }

	  duz_dx = duz_dxi*dxi_dx + duz_deta*deta_dx;
	  duz_dz = duz_dxi*dxi_dz + duz_deta*deta_dz;
	  dux_dx = dux_dxi*dxi_dx + dux_deta*deta_dx;
	  dux_dz = dux_dxi*dxi_dz + dux_deta*deta_dz;

	  //stresses combined with memory variables
	  sigma_xx = sim->c11[i2][i1]*dux_dx +sim->c13[i2][i1]*duz_dz;
	  sigma_zz = sim->c13[i2][i1]*dux_dx +sim->c33[i2][i1]*duz_dz;
	  sigma_zx = sim->c55[i2][i1]*(duz_dx+dux_dz);
	  sigma_xz = sigma_zx;

	  jac2d = sim->Je[ie2][ie1][igll2][igll1];
	  sim->tmpz1[igll2][igll1] = sim->wi[igll2]*jac2d*(sigma_zx* dxi_dx  + sigma_zz* dxi_dz);
	  sim->tmpz2[igll2][igll1] = sim->wi[igll1]*jac2d*(sigma_zx* deta_dx + sigma_zz* deta_dz);
	  sim->tmpx1[igll2][igll1] = sim->wi[igll2]*jac2d*(sigma_xx* dxi_dx  + sigma_xz* dxi_dz);
	  sim->tmpx2[igll2][igll1] = sim->wi[igll1]*jac2d*(sigma_xx* deta_dx + sigma_xz* deta_dz);
	}
      }

      //2. assemble memory variables, stiffness applied to vector: -Ku--> a
      for(igll2 = 0; igll2 <= sim->N; igll2++){
	i2 = sim->map2[ie2][igll2];
	//i2 = ie2*sim->N+igll2;
	for(igll1 = 0; igll1 <= sim->N; igll1++){
	  i1 = sim->map1[ie1][igll1]; //global index (i1,i2)
	  //i1 = ie1*sim->N+igll1;

	  s1 = 0;
	  s2 = 0;
	  // update global Ma by assembling -Ku for local stiffness matrix applied to vector
	  for(k = 0; k <= sim->N; k++){
	    s1 += sim->wi[k]*( sim->dlag[igll1][k]*sim->tmpz1[igll2][k]
				+sim->dlag[igll2][k]*sim->tmpz2[k][igll1]);
	    s2 += sim->wi[k]*( sim->dlag[igll1][k]*sim->tmpx1[igll2][k]
				+sim->dlag[igll2][k]*sim->tmpx2[k][igll1]);
	  }
	  az[i2][i1] -= s1;
	  ax[i2][i1] -= s2;
	}
      }
    }
  }//now a = -K*u

}

void add_source(acq_t *acq, sim_t *sim, int it)
/*< add source term in forward modeling at step [it]>*/
{
  int k,is,i1,i2,ie1,ie2,igll1,igll2;
  float src,s1,s2;
  float dxi_dz, dxi_dx, deta_dz, deta_dx,jac2d;
  float **az, **ax;
  
  az = sim->fwd_az;
  ax = sim->fwd_ax;
  src = sim->wlt[it];


  //1. source - point force
  if(sim->isrc_vz == 1){
    for(is = 0; is<acq->nsrc; is++){
      lagrange_interp(sim->w1, sim->xis1[is], sim->xi, sim->N);
      lagrange_interp(sim->w2, sim->xis2[is], sim->xi, sim->N);
      ie1 = sim->ies1[is];
      ie2 = sim->ies2[is];
      for(igll2 = 0; igll2 <= sim->N; igll2++){
	i2 = sim->map2[ie2][igll2];
	for(igll1 = 0; igll1 <= sim->N; igll1++){
	  i1 = sim->map1[ie1][igll1];
	  az[i2][i1] += src*sim->w1[igll1]*sim->w2[igll2];
	}
      }
    }
  }
  if(sim->isrc_vx == 1){
    for(is = 0; is<acq->nsrc; is++){
      lagrange_interp(sim->w1, sim->xis1[is], sim->xi, sim->N);
      lagrange_interp(sim->w2, sim->xis2[is], sim->xi, sim->N);
      ie1 = sim->ies1[is];
      ie2 = sim->ies2[is];
      for(igll2 = 0; igll2 <= sim->N; igll2++){
	i2 = sim->map2[ie2][igll2];
	for(igll1 = 0; igll1 <= sim->N; igll1++){
	  i1 = sim->map1[ie1][igll1];
	  ax[i2][i1] += src*sim->w1[igll1]*sim->w2[igll2];
	}
      }
    }
  }

  //2. source - moment tensor
  for(is = 0; is<acq->nsrc; is++){
    lagrange_interp(sim->w1, sim->xis1[is], sim->xi, sim->N);
    lagrange_interp(sim->w2, sim->xis2[is], sim->xi, sim->N);
    ie1 = sim->ies1[is];
    ie2 = sim->ies2[is];

    //1. construct tmpz1, tmpx1, tmpz2, tmpx2
    for(igll2 = 0; igll2 <= sim->N; igll2++){
      i2 = sim->map2[ie2][igll2];
      //i2 = ie2*sim->N+igll2;
      for(igll1 = 0; igll1 <= sim->N; igll1++){
	i1 = sim->map1[ie1][igll1]; //global index (i1,i2)
	//i1 = ie1*sim->N+igll1;

	dxi_dz = sim->xi_z[ie2][ie1][igll2][igll1];
	deta_dz = sim->eta_z[ie2][ie1][igll2][igll1];
	dxi_dx = sim->xi_x[ie2][ie1][igll2][igll1];
	deta_dx = sim->eta_x[ie2][ie1][igll2][igll1];

	jac2d = sim->Je[ie2][ie1][igll2][igll1];
	sim->tmpz1[igll2][igll1] = sim->wi[igll2]*jac2d*(sim->mzx* dxi_dx  + sim->mzz* dxi_dz);
	sim->tmpz2[igll2][igll1] = sim->wi[igll1]*jac2d*(sim->mzx* deta_dx + sim->mzz* deta_dz);
	sim->tmpx1[igll2][igll1] = sim->wi[igll2]*jac2d*(sim->mxx* dxi_dx  + sim->mzx* dxi_dz);
	sim->tmpx2[igll2][igll1] = sim->wi[igll1]*jac2d*(sim->mxx* deta_dx + sim->mzx* deta_dz);
      }
    }

    //2. assemble moment tensor applied to vector: -K\partial_p phi_{ij}
    for(igll2 = 0; igll2 <= sim->N; igll2++){
      i2 = sim->map2[ie2][igll2];
      //i2 = ie2*sim->N+igll2;
      for(igll1 = 0; igll1 <= sim->N; igll1++){
	i1 = sim->map1[ie1][igll1]; //global index (i1,i2)
	//i1 = ie1*sim->N+igll1;

	s1 = 0;
	s2 = 0;
	//inject contributions from different components of moment tensor
	//note that the minus sign comes from integration by parts for j in  m_{ij,j}
	//following the same strategy as in the term Ku by replacing sigma_ij with m_ij
	for(k = 0; k <= sim->N; k++){
	  s1 += sim->wi[k]*( sim->dlag[igll1][k]*sim->tmpz1[igll2][k]
			      +sim->dlag[igll2][k]*sim->tmpz2[k][igll1]);
	  s2 += sim->wi[k]*( sim->dlag[igll1][k]*sim->tmpx1[igll2][k]
			      +sim->dlag[igll2][k]*sim->tmpx2[k][igll1]);
	}
	az[i2][i1] -= s1*src;// /normalization[isrc]
	ax[i2][i1] -= s2*src;// /normalization[isrc]
      }
    }
  }
}

void timestepping_correction(sim_t *sim, int it, int adj)
/*< forward modeling using Newmark scheme - correction step >*/
{
  int i1,i2;
  int i1min,i1max,i2min,i2max;
  float **ux, **uz, **vx, **vz, **ax, **az;
  
  if(adj){
    i1min = sim->ie1min_adj[it]*sim->N;
    i1max = MIN((sim->ie1max_adj[it]+1)*sim->N,sim->ng1-1);
    i2min = sim->ie2min_adj[it]*sim->N;
    i2max = MIN((sim->ie2max_adj[it]+1)*sim->N,sim->ng2-1);
    uz = sim->adj_uz;
    ux = sim->adj_ux;
    vz = sim->adj_vz;
    vx = sim->adj_vx;
    az = sim->adj_az;
    ax = sim->adj_ax;
  }else{
    i1min = sim->ie1min_fwd[it]*sim->N;
    i1max = MIN((sim->ie1max_fwd[it]+1)*sim->N,sim->ng1-1);
    i2min = sim->ie2min_fwd[it]*sim->N;
    i2max = MIN((sim->ie2max_fwd[it]+1)*sim->N,sim->ng2-1);
    uz = sim->fwd_uz;
    ux = sim->fwd_ux;
    vz = sim->fwd_vz;
    vx = sim->fwd_vx;
    az = sim->fwd_az;
    ax = sim->fwd_ax;
  }

  //3. correction
  for(i2 = i2min; i2 <= i2max; i2++){
    for(i1 = i1min; i1 <= i1max; i1++){
      az[i2][i1] *= sim->Mz[i2][i1]; //multiply inverse mass matrix M^{-1}
      ax[i2][i1] *= sim->Mx[i2][i1]; //multiply inverse mass matrix M^{-1}
      vz[i2][i1] += sim->dt*az[i2][i1];
      vx[i2][i1] += sim->dt*ax[i2][i1];
      uz[i2][i1] += 0.5*sim->dt*vz[i2][i1];
      ux[i2][i1] += 0.5*sim->dt*vx[i2][i1];
    }
  }
}
