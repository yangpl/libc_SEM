/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"

void mass_matrix_init(sim_t *sim)
/*< initialize mass matrix for SEM >*/
{
  int ie1,ie2,igll1,igll2,i1,i2;
  float z0,z1,z2,z3,x0,x1,x2,x3,eta_,xi_;
  float dz_dxi,dz_deta,dx_dxi,dx_deta,jac2d;
  float dxi_dz,dxi_dx,deta_dz,deta_dx;

  /* Each model evaluation rebuilds M, possibly after M was inverted. */
  memset(sim->Mz[0], 0, sim->ng12*sizeof(float));
  memset(sim->Mx[0], 0, sim->ng12*sizeof(float));

  // fill the matrices, global assembly done here due to possible repeated indices
  for(ie2 = 0; ie2<sim->ne2; ie2++){
    for(ie1 = 0; ie1<sim->ne1; ie1++){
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
      z0 = sim->coord[ie2][ie1][0][0]; 
      x0 = sim->coord[ie2][ie1][0][1]; 
      z1 = sim->coord[ie2][ie1][1][0]; 
      x1 = sim->coord[ie2][ie1][1][1]; 
      z2 = sim->coord[ie2][ie1][2][0]; 
      x2 = sim->coord[ie2][ie1][2][1]; 
      z3 = sim->coord[ie2][ie1][3][0]; 
      x3 = sim->coord[ie2][ie1][3][1]; 
      for(igll2 = 0; igll2 <= sim->N; igll2++){
	eta_ = sim->xi[igll2];
	i2 = sim->map2[ie2][igll2];
	//i2 = ie2*N+igll2;
	for(igll1 = 0; igll1 <= sim->N; igll1++){
	  xi_ = sim->xi[igll1];
	  i1 = sim->map1[ie1][igll1];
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
	  if(!isfinite(jac2d) || jac2d <= 0)
	    err("non-positive or invalid Jacobian in element (%d,%d)", ie1, ie2);
	  dxi_dz = dx_deta/jac2d;
	  dxi_dx = -dz_deta/jac2d;
	  deta_dz = -dx_dxi/jac2d;
	  deta_dx = dz_dxi/jac2d;

	  //store it in arrays
	  sim->Je[ie2][ie1][igll2][igll1] = jac2d;
	  sim->xi_z[ie2][ie1][igll2][igll1] = dxi_dz;
	  sim->xi_x[ie2][ie1][igll2][igll1] = dxi_dx;
	  sim->eta_z[ie2][ie1][igll2][igll1] = deta_dz;
	  sim->eta_x[ie2][ie1][igll2][igll1] = deta_dx;

	  //2. precompute mass matrix and the source term with global index (i1,i2)
	  sim->Mz[i2][i1] += sim->wi[igll1]*sim->wi[igll2]*jac2d*sim->rho[i2][i1];
	  sim->Mx[i2][i1] = sim->Mz[i2][i1];//Mz = Mx right now
	  //Fg[i2][i1] += wi[igll1]*wi[igll2]*jac2d;
	}
      }
    }
  }
}

void mass_matrix_inverse(sim_t *sim)
/*< invert mass matrix >*/
{
  int i1,i2;

  //now precompute inverse mass matrix
  for(i2 = 0; i2<sim->ng2; i2++){
    for(i1 = 0; i1<sim->ng1; i1++){
      sim->Mz[i2][i1] = 1./sim->Mz[i2][i1];
      sim->Mx[i2][i1] = 1./sim->Mx[i2][i1];
    }
  }
}

/* Absorbing boundary condition with traction = - impedance * velocity
   --> adds a term C*v to the equation at the boundary node
   The mass matrix needs to be modified at the boundary for the
   implicit treatment of the term C*v.
*/
void mass_matrix_abc(sim_t *sim)
/*< modify mass matrix at ABC zone, mass matrice in x- and z- 
  are different due to absorbing boundary condition >*/
{
  int ie1, ie2, igll1, igll2, i1, i2;
  float jac1d,tz,tx,tmpvz,tmpvx,tmp,dz_deta,dx_deta,dz_dxi,dx_dxi,nz,nx;

  if(!sim->freesurf){//top
    ie1 = 0;
    for(ie2 = 0; ie2<sim->ne2; ie2++){
      igll1 = 0;
      i1 = sim->map1[ie1][igll1];
      //i1 = ie1*N+igll1;
      for(igll2 = 0; igll2 <= sim->N; igll2++){
	i2 = sim->map2[ie2][igll2];
	//i2 = ie2*N+igll2;

	if(i2 != 0 && i2 != sim->ng2-1){
	  dz_deta = -sim->xi_x[ie2][ie1][igll2][igll1]*sim->Je[ie2][ie1][igll2][igll1];
	  dx_deta =  sim->xi_z[ie2][ie1][igll2][igll1]*sim->Je[ie2][ie1][igll2][igll1];
	  jac1d = sqrt(dx_deta*dx_deta + dz_deta*dz_deta);
	  //normal pointing top -n, n = (nz,nx) = (-dx/du, dz/du)/sqrt( (dx/du)^2 + (dz/du)^2 )
	  nz = -dx_deta/jac1d;
	  nx = +dz_deta/jac1d;
	  //T = T_normal + T_tangetial
	  tmpvx = tmpvz = 0.5*sim->dt;
	  tmp = tmpvx*nx + tmpvz*nz;
	  tz = sim->rho[i2][i1]*(sim->vp[i2][i1]*tmp*nz + sim->vs[i2][i1]*(tmpvz-tmp*nz));
	  tx = sim->rho[i2][i1]*(sim->vp[i2][i1]*tmp*nx + sim->vs[i2][i1]*(tmpvx-tmp*nx));

	  sim->Mz[i2][i1] +=  tz*jac1d*sim->wi[igll2];
	  sim->Mx[i2][i1] +=  tx*jac1d*sim->wi[igll2];
	}
      }
    }
  }
  //bottom
  ie1 = sim->ne1-1;
  for(ie2 = 0; ie2<sim->ne2; ie2++){
    igll1 = sim->N;
    i1 = sim->map1[ie1][igll1];
    //i1 = ie1*N+igll1;
    for(igll2 = 0; igll2 <= sim->N; igll2++){
      i2 = sim->map2[ie2][igll2];
      //i2 = ie2*N+igll2;
      if(i2 != 0 && i2 != sim->ng2-1){//exclude corner points where normal in z and x conflict
	dz_deta = -sim->xi_x[ie2][ie1][igll2][igll1]*sim->Je[ie2][ie1][igll2][igll1];
	dx_deta =  sim->xi_z[ie2][ie1][igll2][igll1]*sim->Je[ie2][ie1][igll2][igll1];
	jac1d = sqrt(dx_deta*dx_deta + dz_deta*dz_deta);
	//normal pointing bottom +n, n = (nz,nx) = (-dx/du, dz/du)/sqrt( (dx/du)^2 + (dz/du)^2 )
	nz = +dx_deta/jac1d;
	nx = -dz_deta/jac1d;
	//T = T_normal + T_tangetial
	tmpvx = tmpvz = 0.5*sim->dt;
	tmp = tmpvx*nx + tmpvz*nz;
	tz = sim->rho[i2][i1]*(sim->vp[i2][i1]*tmp*nz + sim->vs[i2][i1]*(tmpvz-tmp*nz));
	tx = sim->rho[i2][i1]*(sim->vp[i2][i1]*tmp*nx + sim->vs[i2][i1]*(tmpvx-tmp*nx));

	sim->Mz[i2][i1] +=  tz*jac1d*sim->wi[igll2];
	sim->Mx[i2][i1] +=  tx*jac1d*sim->wi[igll2];
      }
    }
  }
  //left
  ie2 = 0;
  for(ie1 = 0; ie1<sim->ne1; ie1++){
    igll2 = 0;
    i2 = sim->map2[ie2][igll2];
    //i2 = ie2*N+igll2;
    for(igll1 = 0; igll1 <= sim->N; igll1++){
      i1 = sim->map1[ie1][igll1];
      //i1 = ie1*N+igll1;
      if(i1 != 0 && i1 != sim->ng1-1){//exclude corner points where normal in z and x conflict
	dz_dxi =  sim->eta_x[ie2][ie1][igll2][igll1]*sim->Je[ie2][ie1][igll2][igll1];
	dx_dxi = -sim->eta_z[ie2][ie1][igll2][igll1]*sim->Je[ie2][ie1][igll2][igll1];
	jac1d = sqrt(dx_dxi*dx_dxi + dz_dxi*dz_dxi);
	//normal pointing left -n, n = (nz,nx) = (-dx/du,dz/du)/jac1d
	nz = +dx_dxi/jac1d;
	nx = -dz_dxi/jac1d;
	//T = T_normal + T_tangetial
	tmpvx = tmpvz = 0.5*sim->dt;
	tmp = tmpvx*nx + tmpvz*nz;
	tz = sim->rho[i2][i1]*(sim->vp[i2][i1]*tmp*nz + sim->vs[i2][i1]*(tmpvz-tmp*nz));
	tx = sim->rho[i2][i1]*(sim->vp[i2][i1]*tmp*nx + sim->vs[i2][i1]*(tmpvx-tmp*nx));

	sim->Mz[i2][i1] +=  tz*jac1d*sim->wi[igll1];
	sim->Mx[i2][i1] +=  tx*jac1d*sim->wi[igll1];
      }
    }
  }
  //right
  ie2 = sim->ne2-1;
  for(ie1 = 0; ie1<sim->ne1; ie1++){
    igll2 = sim->N;
    i2 = sim->map2[ie2][igll2];
    //i2 = ie2*N+igll2;
    for(igll1 = 0; igll1 <= sim->N; igll1++){
      i1 = sim->map1[ie1][igll1];
      //i1 = ie1*N+igll1;
      if(i1 != 0 && i1 != sim->ng1-1){//exclude corner points where normal in z and x conflict
	dz_dxi =  sim->eta_x[ie2][ie1][igll2][igll1]*sim->Je[ie2][ie1][igll2][igll1];
	dx_dxi = -sim->eta_z[ie2][ie1][igll2][igll1]*sim->Je[ie2][ie1][igll2][igll1];
	jac1d = sqrt(dx_dxi*dx_dxi + dz_dxi*dz_dxi);
	//normal pointing right n, n = (nz,nx) = (-dx/du,dz/du)/jac1d
	nz = -dx_dxi/jac1d;
	nx = +dz_dxi/jac1d;
	//T = T_normal + T_tangetial
	tmpvx = tmpvz = 0.5*sim->dt;
	tmp = tmpvx*nx + tmpvz*nz;
	tz = sim->rho[i2][i1]*(sim->vp[i2][i1]*tmp*nz + sim->vs[i2][i1]*(tmpvz-tmp*nz));
	tx = sim->rho[i2][i1]*(sim->vp[i2][i1]*tmp*nx + sim->vs[i2][i1]*(tmpvx-tmp*nx));

	sim->Mz[i2][i1] +=  tz*jac1d*sim->wi[igll1];
	sim->Mx[i2][i1] +=  tx*jac1d*sim->wi[igll1];
      }
    }
  }
}
