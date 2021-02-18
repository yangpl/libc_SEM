/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
/* Absorbing boundary condition (ABC) 
   traction = - impedance * velocity
   --> adds a term C*v to the equation at the boundary node
   The mass matrix needs to be modified at the boundary for the
   implicit treatment of the term C*v.
*/
#include "cstd.h"
#include "sem2d.h"

void apply_abc(pbdir_t *pbdir, int adj)
/*< apply ABC at each time step >*/
{
  int ie1, ie2, igll1, igll2, i1, i2;
  float jac1d,tz,tx,tmp,dz_deta,dx_deta,dz_dxi,dx_dxi,nz,nx;
  float **rho, **vp, **vs, ****Je, ****xi_x, ****xi_z, ****eta_x, ****eta_z;
  float **az, **ax, **vz, **vx;


  rho = pbdir->rho;
  vp = pbdir->vp;
  vs = pbdir->vs;
  Je = pbdir->Je;
  xi_x = pbdir->xi_x;
  xi_z = pbdir->xi_z;
  eta_x = pbdir->eta_x;
  eta_z = pbdir->eta_z;
  if(adj){
    vz = pbdir->adj_vz;
    vx = pbdir->adj_vx;
    az = pbdir->adj_az;
    ax = pbdir->adj_ax;
  }else{
    vz = pbdir->fwd_vz;
    vx = pbdir->fwd_vx;
    az = pbdir->fwd_az;
    ax = pbdir->fwd_ax;
  }
    
  //absorbing boundary condition
  //----------------------------------------------------------------------------
  //calculation of direction cosines:
  //http://www.softeng.rl.ac.uk/st/projects/felib3/Docs/html/Intro/intro-node64.html
  //tangential t = (dz/du,dx/du), where the parameter u can be xi or eta;
  //ds = sqrt( (dx/du)^2 + (dz/du)^2 )
  //normal n = (nz,nx) = (-dx/du, dz/du)/sqrt( (dx/du)^2 + (dz/du)^2 )
  if(!pbdir->freesurf){//top
    ie1 = 0;
    for(ie2 = 0; ie2<pbdir->ne2; ie2++){
      igll1 = 0;
      i1 = pbdir->map1[ie1][igll1];
      //i1 = ie1*pbdir->N+igll1;
      for(igll2 = 0; igll2 <= pbdir->N; igll2++){
	i2 = pbdir->map2[ie2][igll2];
	//i2 = ie2*pbdir->N+igll2;

	if(i2 != 0 && i2 != pbdir->ng2-1){//exclude corner points where normal in z and x conflict
	  dz_deta = -xi_x[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
	  dx_deta = xi_z[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
	  jac1d = sqrt(dx_deta*dx_deta + dz_deta*dz_deta);
	  //normal pointing top -n, n = (nz,nx) = (-dx/du, dz/du)/sqrt( (dx/du)^2 + (dz/du)^2 )
	  nz = -dx_deta/jac1d;
	  nx = +dz_deta/jac1d;
	  //T = T_normal + T_tangetial
	  tmp = vx[i2][i1]*nx + vz[i2][i1]*nz;
	  tz = rho[i2][i1]*(vp[i2][i1]*tmp*nz + vs[i2][i1]*(vz[i2][i1]-tmp*nz));
	  tx = rho[i2][i1]*(vp[i2][i1]*tmp*nx + vs[i2][i1]*(vx[i2][i1]-tmp*nx));

	  az[i2][i1] -=  tz*jac1d*pbdir->wi[igll2];
	  ax[i2][i1] -=  tx*jac1d*pbdir->wi[igll2];
	}
      }
    }
  }
  //bottom
  ie1 = pbdir->ne1-1;
  for(ie2 = 0; ie2<pbdir->ne2; ie2++){
    igll1 = pbdir->N;
    i1 = pbdir->map1[ie1][igll1];
    //i1 = ie1*pbdir->N+igll1;
    for(igll2 = 0; igll2 <= pbdir->N; igll2++){
      i2 = pbdir->map2[ie2][igll2];
      //i2 = ie2*pbdir->N+igll2;

      if(i2 != 0 && i2 != pbdir->ng2-1){//exclude corner points where normal in z and x conflict
	dz_deta = -xi_x[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
	dx_deta = xi_z[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
	jac1d = sqrt(dx_deta*dx_deta + dz_deta*dz_deta);
	//normal pointing right +n, n = (nz,nx) = (-dx/du, dz/du)/sqrt( (dx/du)^2 + (dz/du)^2 )
	nz = +dx_deta/jac1d;
	nx = -dz_deta/jac1d;
	//T = T_normal + T_tangetial
	tmp = vx[i2][i1]*nx + vz[i2][i1]*nz;
	tz = rho[i2][i1]*(vp[i2][i1]*tmp*nz + vs[i2][i1]*(vz[i2][i1]-tmp*nz));
	tx = rho[i2][i1]*(vp[i2][i1]*tmp*nx + vs[i2][i1]*(vx[i2][i1]-tmp*nx));

	az[i2][i1] -=  tz*jac1d*pbdir->wi[igll2];
	ax[i2][i1] -=  tx*jac1d*pbdir->wi[igll2];
      }
    }
  }
  //left
  ie2 = 0;
  for(ie1 = 0; ie1<pbdir->ne1; ie1++){
    igll2 = 0;
    i2 = pbdir->map2[ie2][igll2];
    //i2 = ie2*pbdir->N+igll2;
    for(igll1 = 0; igll1 <= pbdir->N; igll1++){
      i1 = pbdir->map1[ie1][igll1];
      //i1 = ie1*pbdir->N+igll1;

      if(i1 != 0 && i1 != pbdir->ng1-1){//exclude corner points where normal in z and x conflict
	dz_dxi = eta_x[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
	dx_dxi = -eta_z[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
	jac1d = sqrt(dx_dxi*dx_dxi + dz_dxi*dz_dxi);
	//normal pointing left -n, n = (nz,nx) = (-dx/du, dz/du)/sqrt( (dx/du)^2 + (dz/du)^2 )
	nz =  +dx_dxi/jac1d;
	nx =  -dz_dxi/jac1d;
	//T = T_normal + T_tangetial
	tmp = vx[i2][i1]*nx + vz[i2][i1]*nz;
	tz = rho[i2][i1]*(vp[i2][i1]*tmp*nz + vs[i2][i1]*(vz[i2][i1]-tmp*nz));
	tx = rho[i2][i1]*(vp[i2][i1]*tmp*nx + vs[i2][i1]*(vx[i2][i1]-tmp*nx));

	az[i2][i1] -=  tz*jac1d*pbdir->wi[igll1];
	ax[i2][i1] -=  tx*jac1d*pbdir->wi[igll1];
      }
    }
  }
  //right
  ie2 = pbdir->ne2-1;
  for(ie1 = 0; ie1<pbdir->ne1; ie1++){
    igll2 = pbdir->N;
    i2 = pbdir->map2[ie2][igll2];
    //i2 = ie2*pbdir->N+igll2;
    for(igll1 = 0; igll1 <= pbdir->N; igll1++){
      i1 = pbdir->map1[ie1][igll1];
      //i1 = ie1*pbdir->N+igll1;

      if(i1 != 0 && i1 != pbdir->ng1-1){//exclude corner points where normal in z and x conflict
	dz_dxi = eta_x[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
	dx_dxi = -eta_z[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
	jac1d = sqrt(dx_dxi*dx_dxi + dz_dxi*dz_dxi);
	//normal pointing right +n, n = (nz,nx) = (-dx/du, dz/du)/sqrt( (dx/du)^2 + (dz/du)^2 )
	nz =  -dx_dxi/jac1d;
	nx =  +dz_dxi/jac1d;
	//T = T_normal + T_tangetial
	tmp = vx[i2][i1]*nx + vz[i2][i1]*nz;
	tz = rho[i2][i1]*(vp[i2][i1]*tmp*nz + vs[i2][i1]*(vz[i2][i1]-tmp*nz));
	tx = rho[i2][i1]*(vp[i2][i1]*tmp*nx + vs[i2][i1]*(vx[i2][i1]-tmp*nx));

	az[i2][i1] -=  tz*jac1d*pbdir->wi[igll1];
	ax[i2][i1] -=  tx*jac1d*pbdir->wi[igll1];
      }
    }
  }
  
}
