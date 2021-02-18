/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"

void mass_matrix_init(pbdir_t *pbdir)
/*< initialize mass matrix for SEM >*/
{
  int ie1,ie2,igll1,igll2,i1,i2;
  float z0,z1,z2,z3,x0,x1,x2,x3,eta_,xi_;
  float dz_dxi,dz_deta,dx_dxi,dx_deta,jac2d;
  float dxi_dz,dxi_dx,deta_dz,deta_dx;

  // fill the matrices, global assembly done here due to possible repeated indices
  for(ie2 = 0; ie2<pbdir->ne2; ie2++){
    for(ie1 = 0; ie1<pbdir->ne1; ie1++){
      /* the numbering for element (ie1,ie2) is counterclockwise!
	 0---------3---x
	 |         |
	 |(ie1,ie2)|  (ie1,ie2+1)
	 |         |
	 1---------2
	 | (ie1+1,ie2)
	 z
	 coordinates specified by (z0,x0), (z1,x1), (z2,x2), (z3,x3)
      */
      z0 = pbdir->coord[ie2][ie1][0][0]; 
      x0 = pbdir->coord[ie2][ie1][0][1]; 
      z1 = pbdir->coord[ie2][ie1][1][0]; 
      x1 = pbdir->coord[ie2][ie1][1][1]; 
      z2 = pbdir->coord[ie2][ie1][2][0]; 
      x2 = pbdir->coord[ie2][ie1][2][1]; 
      z3 = pbdir->coord[ie2][ie1][3][0]; 
      x3 = pbdir->coord[ie2][ie1][3][1]; 
      for(igll2 = 0; igll2 <= pbdir->N; igll2++){
	eta_ = pbdir->xi[igll2];
	i2 = pbdir->map2[ie2][igll2];
	//i2 = ie2*N+igll2;
	for(igll1 = 0; igll1 <= pbdir->N; igll1++){
	  xi_ = pbdir->xi[igll1];
	  i1 = pbdir->map1[ie1][igll1];
	  //i1 = ie1*N+igll1;
	  /*
	    z = 0.25 * (   z0 * (1.-xi_)*(1.-eta_) + z1 * (1.+xi_)*(1.-eta_)
	    + z2 * (1.+xi_)*(1.+eta_) + z3 * (1.-xi_)*(1.+eta_) );
	    x = 0.25 * (   x0 * (1.-xi_)*(1.-eta_) + x1 * (1.+xi_)*(1.-eta_)
	    + x2 * (1.+xi_)*(1.+eta_) + x3 * (1.-xi_)*(1.+eta_) );
	  */
	  //1. precompute components of Jac matrix and its inverse at (z,x)
	  //compute Jac matrix: J = D(z,x)/D(xi,eta)
	  dz_dxi = 0.25 * ( (z1-z0) *(1.-eta_) + (z2-z3) *(1.+eta_));
	  dz_deta = 0.25 * ( (z2-z1) * (1.+xi_)  + (z3-z0) * (1.-xi_) );
	  dx_dxi = 0.25 * ( (x1-x0) *(1.-eta_) + (x2-x3) *(1.+eta_));
	  dx_deta = 0.25 * ( (x2-x1) * (1.+xi_)  + (x3-x0) * (1.-xi_) );

	  //compute inverse Jacobian matrix: invJ = D(xi,eta)/D(z,x), J*invJ = I
	  // | dz_dxi dz_deta |     | dxi_dz  dxi_dx |    | 1   0|
	  // | dx_dxi dx_deta |  *  | deta_dz deta_dx|  = | 0   1|
	  //determinant of Jacobian, make sure it is positive
	  jac2d = dz_dxi*dx_deta -dx_dxi*dz_deta;
	  dxi_dz = dx_deta/jac2d;
	  dxi_dx = -dz_deta/jac2d;
	  deta_dz = -dx_dxi/jac2d;
	  deta_dx = dz_dxi/jac2d;

	  //store it in arrays
	  pbdir->Je[ie2][ie1][igll2][igll1] = jac2d;
	  pbdir->xi_z[ie2][ie1][igll2][igll1] = dxi_dz;
	  pbdir->xi_x[ie2][ie1][igll2][igll1] = dxi_dx;
	  pbdir->eta_z[ie2][ie1][igll2][igll1] = deta_dz;
	  pbdir->eta_x[ie2][ie1][igll2][igll1] = deta_dx;

	  //2. precompute mass matrix and the source term with global index (i1,i2)
	  pbdir->Mz[i2][i1] += pbdir->wi[igll1]*pbdir->wi[igll2]*jac2d*pbdir->rho[i2][i1];
	  pbdir->Mx[i2][i1] = pbdir->Mz[i2][i1];//Mz = Mx right now
	  //Fg[i2][i1] += wi[igll1]*wi[igll2]*jac2d;
	}
      }
    }
  }
}

void mass_matrix_inverse(pbdir_t *pbdir)
/*< invert mass matrix >*/
{
  int i1,i2;

  //now precompute inverse mass matrix
  for(i2 = 0; i2<pbdir->ng2; i2++){
    for(i1 = 0; i1<pbdir->ng1; i1++){
      pbdir->Mz[i2][i1] = 1./pbdir->Mz[i2][i1];
      pbdir->Mx[i2][i1] = 1./pbdir->Mx[i2][i1];
    }
  }
}

/* Absorbing boundary condition with traction = - impedance * velocity
   --> adds a term C*v to the equation at the boundary node
   The mass matrix needs to be modified at the boundary for the
   implicit treatment of the term C*v.
*/
void mass_matrix_abc(pbdir_t *pbdir)
/*< modify mass matrix at ABC zone, mass matrice in x- and z- 
  are different due to absorbing boundary condition >*/
{
  int ie1, ie2, igll1, igll2, i1, i2;
  float jac1d,tz,tx,tmpvz,tmpvx,tmp,dz_deta,dx_deta,dz_dxi,dx_dxi,nz,nx;

  if(!pbdir->freesurf){//top
    ie1 = 0;
    for(ie2 = 0; ie2<pbdir->ne2; ie2++){
      igll1 = 0;
      i1 = pbdir->map1[ie1][igll1];
      //i1 = ie1*N+igll1;
      for(igll2 = 0; igll2 <= pbdir->N; igll2++){
	i2 = pbdir->map2[ie2][igll2];
	//i2 = ie2*N+igll2;

	if(i2 != 0 && i2 != pbdir->ng2-1){
	  dz_deta = -pbdir->xi_x[ie2][ie1][igll2][igll1]*pbdir->Je[ie2][ie1][igll2][igll1];
	  dx_deta =  pbdir->xi_z[ie2][ie1][igll2][igll1]*pbdir->Je[ie2][ie1][igll2][igll1];
	  jac1d = sqrt(dx_deta*dx_deta + dz_deta*dz_deta);
	  //normal pointing top -n, n = (nz,nx) = (-dx/du, dz/du)/sqrt( (dx/du)^2 + (dz/du)^2 )
	  nz = -dx_deta/jac1d;
	  nx = +dz_deta/jac1d;
	  //T = T_normal + T_tangetial
	  tmpvx = tmpvz = 0.5*pbdir->dt;
	  tmp = tmpvx*nx + tmpvz*nz;
	  tz = pbdir->rho[i2][i1]*(pbdir->vp[i2][i1]*tmp*nz + pbdir->vs[i2][i1]*(tmpvz-tmp*nz));
	  tx = pbdir->rho[i2][i1]*(pbdir->vp[i2][i1]*tmp*nx + pbdir->vs[i2][i1]*(tmpvx-tmp*nx));

	  pbdir->Mz[i2][i1] +=  tz*jac1d*pbdir->wi[igll2];
	  pbdir->Mx[i2][i1] +=  tx*jac1d*pbdir->wi[igll2];
	}
      }
    }
  }
  //bottom
  ie1 = pbdir->ne1-1;
  for(ie2 = 0; ie2<pbdir->ne2; ie2++){
    igll1 = pbdir->N;
    i1 = pbdir->map1[ie1][igll1];
    //i1 = ie1*N+igll1;
    for(igll2 = 0; igll2 <= pbdir->N; igll2++){
      i2 = pbdir->map2[ie2][igll2];
      //i2 = ie2*N+igll2;
      if(i2 != 0 && i2 != pbdir->ng2-1){//exclude corner points where normal in z and x conflict
	dz_deta = -pbdir->xi_x[ie2][ie1][igll2][igll1]*pbdir->Je[ie2][ie1][igll2][igll1];
	dx_deta =  pbdir->xi_z[ie2][ie1][igll2][igll1]*pbdir->Je[ie2][ie1][igll2][igll1];
	jac1d = sqrt(dx_deta*dx_deta + dz_deta*dz_deta);
	//normal pointing bottom +n, n = (nz,nx) = (-dx/du, dz/du)/sqrt( (dx/du)^2 + (dz/du)^2 )
	nz = +dx_deta/jac1d;
	nx = -dz_deta/jac1d;
	//T = T_normal + T_tangetial
	tmpvx = tmpvz = 0.5*pbdir->dt;
	tmp = tmpvx*nx + tmpvz*nz;
	tz = pbdir->rho[i2][i1]*(pbdir->vp[i2][i1]*tmp*nz + pbdir->vs[i2][i1]*(tmpvz-tmp*nz));
	tx = pbdir->rho[i2][i1]*(pbdir->vp[i2][i1]*tmp*nx + pbdir->vs[i2][i1]*(tmpvx-tmp*nx));

	pbdir->Mz[i2][i1] +=  tz*jac1d*pbdir->wi[igll2];
	pbdir->Mx[i2][i1] +=  tx*jac1d*pbdir->wi[igll2];
      }
    }
  }
  //left
  ie2 = 0;
  for(ie1 = 0; ie1<pbdir->ne1; ie1++){
    igll2 = 0;
    i2 = pbdir->map2[ie2][igll2];
    //i2 = ie2*N+igll2;
    for(igll1 = 0; igll1 <= pbdir->N; igll1++){
      i1 = pbdir->map1[ie1][igll1];
      //i1 = ie1*N+igll1;
      if(i1 != 0 && i1 != pbdir->ng1-1){//exclude corner points where normal in z and x conflict
	dz_dxi =  pbdir->eta_x[ie2][ie1][igll2][igll1]*pbdir->Je[ie2][ie1][igll2][igll1];
	dx_dxi = -pbdir->eta_z[ie2][ie1][igll2][igll1]*pbdir->Je[ie2][ie1][igll2][igll1];
	jac1d = sqrt(dx_dxi*dx_dxi + dz_dxi*dz_dxi);
	//normal pointing left -n, n = (nz,nx) = (-dx/du,dz/du)/jac1d
	nz = +dx_dxi/jac1d;
	nx = -dz_dxi/jac1d;
	//T = T_normal + T_tangetial
	tmpvx = tmpvz = 0.5*pbdir->dt;
	tmp = tmpvx*nx + tmpvz*nz;
	tz = pbdir->rho[i2][i1]*(pbdir->vp[i2][i1]*tmp*nz + pbdir->vs[i2][i1]*(tmpvz-tmp*nz));
	tx = pbdir->rho[i2][i1]*(pbdir->vp[i2][i1]*tmp*nx + pbdir->vs[i2][i1]*(tmpvx-tmp*nx));

	pbdir->Mz[i2][i1] +=  tz*jac1d*pbdir->wi[igll1];
	pbdir->Mx[i2][i1] +=  tx*jac1d*pbdir->wi[igll1];
      }
    }
  }
  //right
  ie2 = pbdir->ne2-1;
  for(ie1 = 0; ie1<pbdir->ne1; ie1++){
    igll2 = pbdir->N;
    i2 = pbdir->map2[ie2][igll2];
    //i2 = ie2*N+igll2;
    for(igll1 = 0; igll1 <= pbdir->N; igll1++){
      i1 = pbdir->map1[ie1][igll1];
      //i1 = ie1*N+igll1;
      if(i1 != 0 && i1 != pbdir->ng1-1){//exclude corner points where normal in z and x conflict
	dz_dxi =  pbdir->eta_x[ie2][ie1][igll2][igll1]*pbdir->Je[ie2][ie1][igll2][igll1];
	dx_dxi = -pbdir->eta_z[ie2][ie1][igll2][igll1]*pbdir->Je[ie2][ie1][igll2][igll1];
	jac1d = sqrt(dx_dxi*dx_dxi + dz_dxi*dz_dxi);
	//normal pointing right n, n = (nz,nx) = (-dx/du,dz/du)/jac1d
	nz = -dx_dxi/jac1d;
	nx = +dz_dxi/jac1d;
	//T = T_normal + T_tangetial
	tmpvx = tmpvz = 0.5*pbdir->dt;
	tmp = tmpvx*nx + tmpvz*nz;
	tz = pbdir->rho[i2][i1]*(pbdir->vp[i2][i1]*tmp*nz + pbdir->vs[i2][i1]*(tmpvz-tmp*nz));
	tx = pbdir->rho[i2][i1]*(pbdir->vp[i2][i1]*tmp*nx + pbdir->vs[i2][i1]*(tmpvx-tmp*nx));

	pbdir->Mz[i2][i1] +=  tz*jac1d*pbdir->wi[igll1];
	pbdir->Mx[i2][i1] +=  tx*jac1d*pbdir->wi[igll1];
      }
    }
  }
}
