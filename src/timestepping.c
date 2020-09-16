/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "sem2d.h"

void timestepping_init(wave_type *wave)
/*< allocate and initialize wavefield >*/
{
    wave->uz=alloc2float(ng1, ng2);
    wave->ux=alloc2float(ng1, ng2);
    wave->vz=alloc2float(ng1, ng2);
    wave->vx=alloc2float(ng1, ng2);
    wave->az=alloc2float(ng1, ng2);
    wave->ax=alloc2float(ng1, ng2);
    memset(wave->uz[0], 0, ng1*ng2*sizeof(float));
    memset(wave->ux[0], 0, ng1*ng2*sizeof(float));
    memset(wave->vz[0], 0, ng1*ng2*sizeof(float));
    memset(wave->vx[0], 0, ng1*ng2*sizeof(float));
    memset(wave->az[0], 0, ng1*ng2*sizeof(float));
    memset(wave->ax[0], 0, ng1*ng2*sizeof(float));
}

void timestepping_close(wave_type *wave)
/*< free the allocated wavefield >*/
{
    free2float(wave->uz);
    free2float(wave->ux);
    free2float(wave->vz);
    free2float(wave->vx);
    free2float(wave->az);
    free2float(wave->ax);
}


void timestepping_prediction(float **uz,float **ux, float **vz, float **vx, int it, bool adj)
/*< forward modeling using Newmark scheme - prediction step >*/
{
    int i1,i2;
    int i1min,i1max,i2min,i2max;
    
    if(adj){
	i1min=acqui->ie1min_adj[it]*N;
	i1max=MIN((acqui->ie1max_adj[it]+1)*N,ng1-1);
	i2min=acqui->ie2min_adj[it]*N;
	i2max=MIN((acqui->ie2max_adj[it]+1)*N,ng2-1);
    }else{
	i1min=acqui->ie1min_fwd[it]*N;
	i1max=MIN((acqui->ie1max_fwd[it]+1)*N,ng1-1);
	i2min=acqui->ie2min_fwd[it]*N;
	i2max=MIN((acqui->ie2max_fwd[it]+1)*N,ng2-1);
    }

    //1. prediction
    for(i2=i2min; i2<=i2max; i2++){
	for(i1=i1min; i1<=i1max; i1++){
	    uz[i2][i1] += 0.5*dt*vz[i2][i1];
	    ux[i2][i1] += 0.5*dt*vx[i2][i1];
	}
    }
}

void timestepping_resolution(float **uz, float **ux, float **az, float **ax, int it, bool adj)
/*< forward modeling using Newmark scheme - resolution step 
  Ma=f-Ku, where a=\partial_t^2 u, v=\partial_t u >*/
{
    int ie1,ie2,igll1,igll2,i1,i2,k1,k2,k;
    float sigma_xx, sigma_xz, sigma_zx, sigma_zz;
    float dxi_dz, dxi_dx, deta_dz, deta_dx,jac2d;
    float duz_dxi, duz_deta, dux_dxi, dux_deta;
    float duz_dz, duz_dx, dux_dz, dux_dx;
    float s1,s2;

    int ie1min,ie1max,ie2min,ie2max;
    if(adj){
	ie1min=acqui->ie1min_adj[it];
	ie1max=acqui->ie1max_adj[it];
	ie2min=acqui->ie2min_adj[it];
	ie2max=acqui->ie2max_adj[it];
    }else{
	ie1min=acqui->ie1min_fwd[it];
	ie1max=acqui->ie1max_fwd[it];
	ie2min=acqui->ie2min_fwd[it];
	ie2max=acqui->ie2max_fwd[it];
    }

    memset(az[0], 0, ng1*ng2*sizeof(float)); //Ma stored in a
    memset(ax[0], 0, ng1*ng2*sizeof(float)); //Ma stored in a
    for(ie2=ie2min; ie2<=ie2max; ie2++){//loop over elements
	for(ie1=ie1min; ie1<=ie1max; ie1++){//loop over elements

	    //1. construct tmpz1, tmpx1, tmpz2, tmpx2
	    for(igll2=0; igll2<=N; igll2++){
		i2=map2[ie2][igll2];
		//i2=ie2*N+igll2;
		for(igll1=0; igll1<=N; igll1++){
		    i1=map1[ie1][igll1]; //global index (i1,i2)
		    //i1=ie1*N+igll1;

		    dxi_dz=xi_z[ie2][ie1][igll2][igll1];
		    deta_dz=eta_z[ie2][ie1][igll2][igll1];
		    dxi_dx=xi_x[ie2][ie1][igll2][igll1];
		    deta_dx=eta_x[ie2][ie1][igll2][igll1];

		    duz_dxi=0;
		    duz_deta=0;
		    dux_dxi=0;
		    dux_deta=0;
		    for(k=0; k<=N; k++){
			k1=map1[ie1][k];
			//k1=ie1*N+k;
			k2=map2[ie2][k];
			//k2=ie2*N+k;
			duz_dxi += uz[i2][k1]*dlag[k][igll1];
			duz_deta+= uz[k2][i1]*dlag[k][igll2];
			dux_dxi += ux[i2][k1]*dlag[k][igll1];
			dux_deta+= ux[k2][i1]*dlag[k][igll2];
		    }

		    duz_dx=duz_dxi*dxi_dx + duz_deta*deta_dx;
		    duz_dz=duz_dxi*dxi_dz + duz_deta*deta_dz;
		    dux_dx=dux_dxi*dxi_dx + dux_deta*deta_dx;
		    dux_dz=dux_dxi*dxi_dz + dux_deta*deta_dz;

		    //stresses combined with memory variables
		    sigma_xx=c11[i2][i1]*dux_dx +c13[i2][i1]*duz_dz;
		    sigma_zz=c13[i2][i1]*dux_dx +c33[i2][i1]*duz_dz;
		    sigma_zx=c55[i2][i1]*(duz_dx+dux_dz);
		    sigma_xz=sigma_zx;

		    jac2d=Je[ie2][ie1][igll2][igll1];
		    tmpz1[igll2][igll1]=wi[igll2]*jac2d*(sigma_zx* dxi_dx  + sigma_zz* dxi_dz);
		    tmpz2[igll2][igll1]=wi[igll1]*jac2d*(sigma_zx* deta_dx + sigma_zz* deta_dz);
		    tmpx1[igll2][igll1]=wi[igll2]*jac2d*(sigma_xx* dxi_dx  + sigma_xz* dxi_dz);
		    tmpx2[igll2][igll1]=wi[igll1]*jac2d*(sigma_xx* deta_dx + sigma_xz* deta_dz);
		}
	    }

	    //2. assemble memory variables, stiffness applied to vector: -Ku--> a
	    for(igll2=0; igll2<=N; igll2++){
		i2=map2[ie2][igll2];
		//i2=ie2*N+igll2;
		for(igll1=0; igll1<=N; igll1++){
		    i1=map1[ie1][igll1]; //global index (i1,i2)
		    //i1=ie1*N+igll1;

		    s1=0;
		    s2=0;
		    // update global Ma by assembling -Ku for local stiffness matrix applied to vector
		    for(k=0; k<=N; k++){
			s1+=wi[k]*(dlag[igll1][k]*tmpz1[igll2][k]+dlag[igll2][k]*tmpz2[k][igll1]);
			s2+=wi[k]*(dlag[igll1][k]*tmpx1[igll2][k]+dlag[igll2][k]*tmpx2[k][igll1]);
		    }
		    az[i2][i1]-=s1;
		    ax[i2][i1]-=s2;
		}
	    }
	}
    }//now a=-K*u
}

void add_source(float **az, float **ax, int it)
/*< add source term in forward modeling at step [it]>*/
{
    int k,is,i1,i2,ie1,ie2,igll1,igll2;
    float src,s1,s2;
    float dxi_dz, dxi_dx, deta_dz, deta_dx,jac2d;

    src=wlt[it];

    //1. source - point force
    if(isrc_vz==1){
	for(is=0; is<acqui->nsrc; is++){
	    lagrange_interp(w1, acqui->xis1[is], xi, N);
	    lagrange_interp(w2, acqui->xis2[is], xi, N);
	    ie1=acqui->ies1[is];
	    ie2=acqui->ies2[is];
	    for(igll2=0; igll2<=N; igll2++){
		i2=map2[ie2][igll2];
		for(igll1=0; igll1<=N; igll1++){
		    i1=map1[ie1][igll1];
		    az[i2][i1]+=src*w1[igll1]*w2[igll2];
		}
	    }
	}
    }
    if(isrc_vx==1){
	for(is=0; is<acqui->nsrc; is++){
	    lagrange_interp(w1, acqui->xis1[is], xi, N);
	    lagrange_interp(w2, acqui->xis2[is], xi, N);
	    ie1=acqui->ies1[is];
	    ie2=acqui->ies2[is];
	    for(igll2=0; igll2<=N; igll2++){
		i2=map2[ie2][igll2];
		for(igll1=0; igll1<=N; igll1++){
		    i1=map1[ie1][igll1];
		    ax[i2][i1]+=src*w1[igll1]*w2[igll2];
		}
	    }
	}
    }

    //2. source - moment tensor
    for(is=0; is<acqui->nsrc; is++){
	lagrange_interp(w1, acqui->xis1[is], xi, N);
	lagrange_interp(w2, acqui->xis2[is], xi, N);
	ie1=acqui->ies1[is];
	ie2=acqui->ies2[is];

	//1. construct tmpz1, tmpx1, tmpz2, tmpx2
	for(igll2=0; igll2<=N; igll2++){
	    i2=map2[ie2][igll2];
	    //i2=ie2*N+igll2;
	    for(igll1=0; igll1<=N; igll1++){
		i1=map1[ie1][igll1]; //global index (i1,i2)
		//i1=ie1*N+igll1;

		dxi_dz=xi_z[ie2][ie1][igll2][igll1];
		deta_dz=eta_z[ie2][ie1][igll2][igll1];
		dxi_dx=xi_x[ie2][ie1][igll2][igll1];
		deta_dx=eta_x[ie2][ie1][igll2][igll1];

		jac2d=Je[ie2][ie1][igll2][igll1];
		tmpz1[igll2][igll1]=wi[igll2]*jac2d*(mzx* dxi_dx  + mzz* dxi_dz);
		tmpz2[igll2][igll1]=wi[igll1]*jac2d*(mzx* deta_dx + mzz* deta_dz);
		tmpx1[igll2][igll1]=wi[igll2]*jac2d*(mxx* dxi_dx  + mzx* dxi_dz);
		tmpx2[igll2][igll1]=wi[igll1]*jac2d*(mxx* deta_dx + mzx* deta_dz);
	    }
	}

	//2. assemble moment tensor applied to vector: -K\partial_p phi_{ij}
	for(igll2=0; igll2<=N; igll2++){
	    i2=map2[ie2][igll2];
	    //i2=ie2*N+igll2;
	    for(igll1=0; igll1<=N; igll1++){
		i1=map1[ie1][igll1]; //global index (i1,i2)
		//i1=ie1*N+igll1;

		s1=0;
		s2=0;
		//inject contributions from different components of moment tensor
		//note that the minus sign comes from integration by parts for j in  m_{ij,j}
		//following the same strategy as in the term Ku by replacing sigma_ij with m_ij
		for(k=0; k<=N; k++){
		    s1+=wi[k]*(dlag[igll1][k]*tmpz1[igll2][k]+dlag[igll2][k]*tmpz2[k][igll1]);
		    s2+=wi[k]*(dlag[igll1][k]*tmpx1[igll2][k]+dlag[igll2][k]*tmpx2[k][igll1]);
		}
		az[i2][i1]-=s1*src;// /normalization[isrc]
		ax[i2][i1]-=s2*src;// /normalization[isrc]
	    }
	}
    }
}

void timestepping_correction(float **uz, float **ux, float **vz, float **vx, float **az, float **ax, int it, bool adj)
/*< forward modeling using Newmark scheme - correction step >*/
{
    int i1,i2;
    int i1min,i1max,i2min,i2max;
    
    if(adj){
	i1min=acqui->ie1min_adj[it]*N;
	i1max=MIN((acqui->ie1max_adj[it]+1)*N,ng1-1);
	i2min=acqui->ie2min_adj[it]*N;
	i2max=MIN((acqui->ie2max_adj[it]+1)*N,ng2-1);
    }else{
	i1min=acqui->ie1min_fwd[it]*N;
	i1max=MIN((acqui->ie1max_fwd[it]+1)*N,ng1-1);
	i2min=acqui->ie2min_fwd[it]*N;
	i2max=MIN((acqui->ie2max_fwd[it]+1)*N,ng2-1);
    }

    //3. correction
    for(i2=i2min; i2<=i2max; i2++){
	for(i1=i1min; i1<=i1max; i1++){
	    az[i2][i1]*=Mz[i2][i1]; //multiply inverse mass matrix M^{-1}
	    ax[i2][i1]*=Mx[i2][i1]; //multiply inverse mass matrix M^{-1}
	    vz[i2][i1]+=dt*az[i2][i1];
	    vx[i2][i1]+=dt*ax[i2][i1];
	    uz[i2][i1]+=0.5*dt*vz[i2][i1];
	    ux[i2][i1]+=0.5*dt*vx[i2][i1];
	}
    }
}
