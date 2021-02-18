/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"

void build_gradient_rho(acqui_t *acqui, pbdir_t *pbdir, float **grho, int it)
/*< build gradient is w.r.t. rho with temporal sampling dr*dt >*/
{
  int i1,i2;
  int i1min,i1max,i2min,i2max;

  //compute only overlapped area between source field and receiver field
  i1min = MAX(acqui->ie1min_fwd[it]*pbdir->N, acqui->ie1min_adj[it]*pbdir->N);
  i1max = MIN(MIN((acqui->ie1max_fwd[it]+1)*pbdir->N, pbdir->ng1-1),
	      MIN((acqui->ie1max_adj[it]+1)*pbdir->N, pbdir->ng1-1));
  i2min = MAX(acqui->ie2min_fwd[it]*pbdir->N, acqui->ie2min_adj[it]*pbdir->N);
  i2max = MIN(MIN((acqui->ie2max_fwd[it]+1)*pbdir->N, pbdir->ng2-1),
	      MIN((acqui->ie2max_adj[it]+1)*pbdir->N, pbdir->ng2-1));
  for(i2 = i2min; i2 <= i2max; i2++){
    for(i1 = i1min; i1 <= i1max; i1++){
      grho[i2][i1] -= pbdir->fwd_vz[i2][i1]*pbdir->adj_vz[i2][i1] + pbdir->fwd_vx[i2][i1]*pbdir->adj_vx[i2][i1];
    }
  }
}

void build_gradient_cij(acqui_t *acqui, pbdir_t *pbdir,
			float **gc11,float **gc13,float **gc33,float **gc55,
			int it)
/*< build gradient w.r.t. cij with temporal sampling dr*dt >*/
{
  int ie1,ie2,igll1,igll2,i1,i2,k1,k2,k;
  float dxi_dz, dxi_dx, deta_dz, deta_dx;
  float duz1_dxi, duz1_deta, dux1_dxi, dux1_deta;
  float duz1_dz, duz1_dx, dux1_dz, dux1_dx;
  float duz2_dxi, duz2_deta, dux2_dxi, dux2_deta;
  float duz2_dz, duz2_dx, dux2_dz, dux2_dx;
  int ie1min,ie1max,ie2min,ie2max;

  //compute only overlapped area between source field and receiver field
  ie1min = MAX(acqui->ie1min_fwd[it], acqui->ie1min_adj[it]);
  ie1max = MIN(acqui->ie1max_fwd[it], acqui->ie1max_adj[it]);
  ie2min = MAX(acqui->ie2min_fwd[it], acqui->ie2min_adj[it]);
  ie2max = MIN(acqui->ie2max_fwd[it], acqui->ie2max_adj[it]);
  for(ie2 = ie2min; ie2 <= ie2max; ie2++){//loop over elements
    for(ie1 = ie1min; ie1 <= ie1max; ie1++){//loop over elements
      for(igll2 = 0; igll2 <= pbdir->N; igll2++){
	i2 = pbdir->map2[ie2][igll2];
	//i2 = ie2*N+igll2;
	for(igll1 = 0; igll1 <= pbdir->N; igll1++){
	  i1 = pbdir->map1[ie1][igll1]; //global index (i1,i2)
	  //i1 = ie1*N+igll1;
	  //------------------------------------------------
	  dxi_dz  = pbdir->xi_z[ie2][ie1][igll2][igll1];
	  deta_dz = pbdir->eta_z[ie2][ie1][igll2][igll1];
	  dxi_dx  = pbdir->xi_x[ie2][ie1][igll2][igll1];
	  deta_dx = pbdir->eta_x[ie2][ie1][igll2][igll1];

	  duz1_dxi = 0;
	  duz1_deta = 0;
	  dux1_dxi = 0;
	  dux1_deta = 0;
	  duz2_dxi = 0;
	  duz2_deta = 0;
	  dux2_dxi = 0;
	  dux2_deta = 0;
	  for(k = 0; k <= pbdir->N; k++){
	    k1 = pbdir->map1[ie1][k];
	    //k1 = ie1*N+k;
	    k2 = pbdir->map2[ie2][k];
	    //k2 = ie2*N+k;
	    duz1_dxi  +=  pbdir->fwd_uz[i2][k1]*pbdir->dlag[k][igll1];
	    duz1_deta +=  pbdir->fwd_uz[k2][i1]*pbdir->dlag[k][igll2];
	    dux1_dxi  +=  pbdir->fwd_ux[i2][k1]*pbdir->dlag[k][igll1];
	    dux1_deta +=  pbdir->fwd_ux[k2][i1]*pbdir->dlag[k][igll2];
	    duz2_dxi  +=  pbdir->adj_uz[i2][k1]*pbdir->dlag[k][igll1];
	    duz2_deta +=  pbdir->adj_uz[k2][i1]*pbdir->dlag[k][igll2];
	    dux2_dxi  +=  pbdir->adj_ux[i2][k1]*pbdir->dlag[k][igll1];
	    dux2_deta +=  pbdir->adj_ux[k2][i1]*pbdir->dlag[k][igll2];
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
	  gc11[i2][i1] += dux2_dx*dux1_dx;//c1111, e11_adj*e11_fwd
	  gc33[i2][i1] += duz2_dz*duz1_dz;//c3333, e33_adj*e33_fwd
	  //c1133 = c3311, e11_adj*e33_fwd+e33_adj*e11_fwd
	  gc13[i2][i1] += dux2_dx*duz1_dz+duz2_dz*dux1_dx;
	  //c1313 = c3131 = c3113 = c1331, (e13_adj+e31_adj)*(e13_fwd+e31_fwd)
	  gc55[i2][i1] += (dux2_dz+duz2_dx)*(dux1_dz+duz1_dx);
	  //------------------------------------------------
	}
      }
    }
  }
}

void scale_gradient(pbdir_t *pbdir, float **valence, float **grho, 
		    float **gc11, float **gc13, float **gc33, float **gc55)
/*< multiply dr*dt due to temporal sampling at Nyquist >*/
{
  int i1,i2;
  float tmp;
  float factor = pbdir->dr*pbdir->dt;

  for(i2 = 0; i2<pbdir->ng2; i2++){
    for(i1 = 0; i1<pbdir->ng1; i1++){
      grho[i2][i1] *= factor;
      tmp = factor*valence[i2][i1]; //scale with the valence
      gc11[i2][i1] *= tmp;
      gc13[i2][i1] *= tmp;
      gc33[i2][i1] *= tmp;
      gc55[i2][i1] *= tmp;
    }
  }
}

void convert_gradient(float **grho, float **gc11, float **gc13, float **gc33, float **gc55,
		      float **gvp, float **gvs)
/*< convert gradient from parameterization (rho,cij) to (rho,vp,vs) using chain rule >*/
{
  int i1,i2;
  float cvp,cvs,crho,cvp2,cvs2;

  for(i2 = 0; i2<pbdir->ng2; i2++){
    for(i1 = 0; i1<pbdir->ng1; i1++){
      cvp = pbdir->vp[i2][i1]; 
      cvs = pbdir->vs[i2][i1];
      crho = pbdir->rho[i2][i1];
      cvp2 = cvp*cvp;
      cvs2 = cvs*cvs;

      grho[i2][i1] += (gc11[i2][i1]+gc33[i2][i1])*cvp2
	+gc13[i2][i1]*(cvp2-2.*cvs2)+cvs2*gc55[i2][i1];
      gvp[i2][i1] = (gc11[i2][i1]+gc13[i2][i1]+gc33[i2][i1])*2.*crho*cvp;
      gvs[i2][i1] = 2.*crho*cvs*(gc55[i2][i1]-2.*gc13[i2][i1]);
    }
  }
}
