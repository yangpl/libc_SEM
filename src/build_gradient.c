/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"

void build_gradient_rho(acq_t *acq, sim_t *sim, float **grho, int it)
/*< differentiate the discrete mass matrix; adj_u holds the RHS adjoint q >*/
{
  (void)acq; (void)it;
  /* M is assembled over the complete mesh, including shared edge nodes. */
  for(int e2=0;e2<sim->ne2;e2++) for(int e1=0;e1<sim->ne1;e1++)
    for(int g2=0;g2<=sim->N;g2++) for(int g1=0;g1<=sim->N;g1++){
      int i2=sim->map2[e2][g2], i1=sim->map1[e1][g1];
      float w=sim->dr*sim->wi[g1]*sim->wi[g2]*sim->Je[e2][e1][g2][g1];
      grho[i2][i1] -= w*(sim->fwd_az[i2][i1]*sim->adj_uz[i2][i1]
                         +sim->fwd_ax[i2][i1]*sim->adj_ux[i2][i1]);
    }
}

void build_gradient_cij(acq_t *acq, sim_t *sim, float **gc11,float **gc13,float **gc33,float **gc55, int it)
/*< differentiate the discrete stiffness matrix at the midpoint displacement >*/
{
  int ie1,ie2,igll1,igll2,i1,i2,k1,k2,k;
  float dxi_dz, dxi_dx, deta_dz, deta_dx;
  float duz1_dxi, duz1_deta, dux1_dxi, dux1_deta;
  float duz1_dz, duz1_dx, dux1_dz, dux1_dx;
  float duz2_dxi, duz2_deta, dux2_dxi, dux2_deta;
  float duz2_dz, duz2_dx, dux2_dz, dux2_dx;
  int ie1min,ie1max,ie2min,ie2max;

  (void)acq;
  /* Differentiate the exact stiffness operator used by the forward step. */
  ie1min = sim->ie1min_fwd[it]; ie1max = sim->ie1max_fwd[it];
  ie2min = sim->ie2min_fwd[it]; ie2max = sim->ie2max_fwd[it];
  for(ie2 = ie2min; ie2 <= ie2max; ie2++){//loop over elements
    for(ie1 = ie1min; ie1 <= ie1max; ie1++){//loop over elements
      for(igll2 = 0; igll2 <= sim->N; igll2++){
	i2 = sim->map2[ie2][igll2];
	//i2 = ie2*N+igll2;
	for(igll1 = 0; igll1 <= sim->N; igll1++){
	  i1 = sim->map1[ie1][igll1]; //global index (i1,i2)
	  //i1 = ie1*N+igll1;
	  //------------------------------------------------
	  dxi_dz  = sim->xi_z[ie2][ie1][igll2][igll1];
	  deta_dz = sim->eta_z[ie2][ie1][igll2][igll1];
	  dxi_dx  = sim->xi_x[ie2][ie1][igll2][igll1];
	  deta_dx = sim->eta_x[ie2][ie1][igll2][igll1];

	  duz1_dxi = 0;
	  duz1_deta = 0;
	  dux1_dxi = 0;
	  dux1_deta = 0;
	  duz2_dxi = 0;
	  duz2_deta = 0;
	  dux2_dxi = 0;
	  dux2_deta = 0;
	  for(k = 0; k <= sim->N; k++){
	    k1 = sim->map1[ie1][k];
	    //k1 = ie1*N+k;
	    k2 = sim->map2[ie2][k];
	    //k2 = ie2*N+k;
	    duz1_dxi  +=  sim->fwd_uz[i2][k1]*sim->dlag[k][igll1];
	    duz1_deta +=  sim->fwd_uz[k2][i1]*sim->dlag[k][igll2];
	    dux1_dxi  +=  sim->fwd_ux[i2][k1]*sim->dlag[k][igll1];
	    dux1_deta +=  sim->fwd_ux[k2][i1]*sim->dlag[k][igll2];
	    duz2_dxi  +=  sim->adj_uz[i2][k1]*sim->dlag[k][igll1];
	    duz2_deta +=  sim->adj_uz[k2][i1]*sim->dlag[k][igll2];
	    dux2_dxi  +=  sim->adj_ux[i2][k1]*sim->dlag[k][igll1];
	    dux2_deta +=  sim->adj_ux[k2][i1]*sim->dlag[k][igll2];
	  }
	  duz1_dx = duz1_dxi*dxi_dx + duz1_deta*deta_dx;
	  duz1_dz = duz1_dxi*dxi_dz + duz1_deta*deta_dz;
	  dux1_dx = dux1_dxi*dxi_dx + dux1_deta*deta_dx;
	  dux1_dz = dux1_dxi*dxi_dz + dux1_deta*deta_dz;

	  duz2_dx = duz2_dxi*dxi_dx + duz2_deta*deta_dx;
	  duz2_dz = duz2_dxi*dxi_dz + duz2_deta*deta_dz;
	  dux2_dx = dux2_dxi*dxi_dx + dux2_deta*deta_dx;
	  dux2_dz = dux2_dxi*dxi_dz + dux2_deta*deta_dz;

	  //Voigt index: 11->1, 22->2, 33->3, 23 = 32->4, 13 = 31->5,12 = 21 = 6
	  float w = -sim->dr*sim->wi[igll1]*sim->wi[igll2]*sim->Je[ie2][ie1][igll2][igll1];
	  gc11[i2][i1] += w*dux2_dx*dux1_dx;//c1111, e11_adj*e11_fwd
	  gc33[i2][i1] += w*duz2_dz*duz1_dz;//c3333, e33_adj*e33_fwd
	  //c1133 = c3311, e11_adj*e33_fwd+e33_adj*e11_fwd
	  gc13[i2][i1] += w*(dux2_dx*duz1_dz+duz2_dz*dux1_dx);
	  //c1313 = c3131 = c3113 = c1331, (e13_adj+e31_adj)*(e13_fwd+e31_fwd)
	  gc55[i2][i1] += w*(dux2_dz+duz2_dx)*(dux1_dz+duz1_dx);
	  //------------------------------------------------
	}
      }
    }
  }
}

void convert_gradient(sim_t *sim, float **grho, float **gc11, float **gc13, float **gc33, float **gc55,
		      float **gvp, float **gvs)
/*< convert gradient from parameterization (rho,cij) to (rho,vp,vs) using chain rule >*/
{
  int i1,i2;
  float cvp,cvs,crho,cvp2,cvs2;

  for(i2 = 0; i2<sim->ng2; i2++){
    for(i1 = 0; i1<sim->ng1; i1++){
      cvp = sim->vp[i2][i1]; 
      cvs = sim->vs[i2][i1];
      crho = sim->rho[i2][i1];
      cvp2 = cvp*cvp;
      cvs2 = cvs*cvs;

      grho[i2][i1] += (gc11[i2][i1]+gc33[i2][i1])*cvp2
	+gc13[i2][i1]*(cvp2-2.*cvs2)+cvs2*gc55[i2][i1];
      gvp[i2][i1] += (gc11[i2][i1]+gc13[i2][i1]+gc33[i2][i1])*2.*crho*cvp;
      gvs[i2][i1] += 2.*crho*cvs*(gc55[i2][i1]-2.*gc13[i2][i1]);
    }
  }
}
