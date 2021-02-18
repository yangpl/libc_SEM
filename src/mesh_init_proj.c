/*
  Copyright (c) Pengliang Yang, 2017, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"

void mesh_init(pbdir_t *pbdir, acqui_t *acqui)
/*< initialize SEM coordinate based on acquisition and mesh geometry >*/
{
  int ie1,ie2;
  float z0,z1,z2,z3,x0,x1,x2,x3;
  float zmin,zmax,xmin,xmax;

  zmax = acqui->zmax;
  xmin = acqui->xmin;
  xmax = acqui->xmax;
  //define the mesh through the control points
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
      zmin = pbdir->topo[ie2];
      z0 = zmin+(zmax-zmin)*ie1/pbdir->ne1;
      z1 = zmin+(zmax-zmin)*(ie1+1)/pbdir->ne1;
      zmin = pbdir->topo[ie2+1];
      z2 = zmin+(zmax-zmin)*(ie1+1)/pbdir->ne1;
      z3 = zmin+(zmax-zmin)*ie1/pbdir->ne1;

      x0 = xmin+(xmax-xmin)*ie2/pbdir->ne2;
      x1 = x0;
      x2 = xmin+(xmax-xmin)*(ie2+1)/pbdir->ne2;
      x3 = x2;
      pbdir->coord[ie2][ie1][0][0] = z0;
      pbdir->coord[ie2][ie1][0][1] = x0;
      pbdir->coord[ie2][ie1][1][0] = z1;
      pbdir->coord[ie2][ie1][1][1] = x1;
      pbdir->coord[ie2][ie1][2][0] = z2;
      pbdir->coord[ie2][ie1][2][1] = x2;
      pbdir->coord[ie2][ie1][3][0] = z3;
      pbdir->coord[ie2][ie1][3][1] = x3;
    }
  }

}


void mesh_valence_init(pbdir_t *pbdir)
{
  int ie1,ie2,igll1,igll2,i1,i2;

  //count the number of repeated times gridpoint [i2][i1]
  memset(pbdir->valence[0], 0, pbdir->ng12*sizeof(float));
  for(ie2 = 0; ie2<pbdir->ne2; ie2++){
    for(ie1 = 0; ie1<pbdir->ne1; ie1++){
      for(igll2 = 0; igll2 <= pbdir->N; igll2++){
	i2 = pbdir->map2[ie2][igll2];
	//i2 = ie2*N+igll2;
	for(igll1 = 0; igll1 <= pbdir->N; igll1++){
	  i1 = pbdir->map1[ie1][igll1];
	  pbdir->valence[i2][i1] += 1;
	}
      }
    }
  }
  //valence is the inverse of the repeated times of each gridpoint
  for(i2 = 0; i2<pbdir->ng2; i2++){
    for(i1 = 0; i1<pbdir->ng1; i1++){
      pbdir->valence[i2][i1] = 1./pbdir->valence[i2][i1];
    }
  }
}

void mesh_proj(pbdir_t *pbdir, int fd2sem, float **field_fd, float **field_sem)
/*< project from SEM mesh to FD grid or vice versa >*/
{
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
  float z0,x0,z1,x1,z2,x2,z3,x3,z,x,wz,wx;
  float dxe,dze,zmin,zmax,tmp1,tmp2,eta_,xi_,ss;
  int i1,i2,iz,ix,ie1,ie2,igll1,igll2;
  float dz = pbdir->d1;
  float dx = pbdir->d2;
  int nz = pbdir->n1;
  int nx = pbdir->n2;

  if(fd2sem){//from regular FD grid to irregular SEM mesh
    memset(field_sem[0], 0, pbdir->ng12*sizeof(float));//initialize with 0 everywhere
    for(i2 = 0; i2<pbdir->ng2; i2++){
      ie2 = i2/pbdir->N;
      igll2 = i2%pbdir->N;
      if(i2 == pbdir->ng2-1){ ie2 = pbdir->ne2-1; igll2 = pbdir->N; }
      wx = 0.5*(pbdir->xi[igll2]+1.);
	
      for(i1 = 0; i1<pbdir->ng1; i1++){
	ie1 = i1/pbdir->N;
	igll1 = i1%pbdir->N;
	if(i1 == pbdir->ng1-1){ ie1 = pbdir->ne1-1; igll1 = pbdir->N; }
	wz = 0.5*(pbdir->xi[igll1]+1.);

	z0 = pbdir->coord[ie2][ie1][0][0]; 
	z1 = pbdir->coord[ie2][ie1][1][0]; 
	z2 = pbdir->coord[ie2][ie1][2][0]; 
	z3 = pbdir->coord[ie2][ie1][3][0]; 
	x0 = pbdir->coord[ie2][ie1][0][1]; 
	x1 = pbdir->coord[ie2][ie1][1][1]; 
	x2 = pbdir->coord[ie2][ie1][2][1]; 
	x3 = pbdir->coord[ie2][ie1][3][1]; 

	z = z0*(1.-wz)*(1.-wx)+z1*wz*(1.-wx)+z2*wz*wx+z3*(1.-wz)*wx;
	x = x0*(1.-wz)*(1.-wx)+x1*wz*(1.-wx)+x2*wz*wx+x3*(1.-wz)*wx;

	tmp1 = (z-acqui->zmin)/dz;
	tmp2 = (x-acqui->xmin)/dx;
	iz = (int)tmp1;
	ix = (int)tmp2;
	wz = tmp1-iz;
	wx = tmp2-ix;

	if(iz >= 0 && iz+1<nz && ix >= 0 && ix+1<nx) {
	  field_sem[i2][i1] = field_fd[ix][iz]*(1.-wz)*(1.-wx) +field_fd[ix][iz+1]*wz*(1.-wx)
	    +field_fd[ix+1][iz+1]*wz*wx+field_fd[ix+1][iz]*(1.-wz)*wx;
	}else{
	  if(iz >= nz-1) iz = nz-1;
	  if(iz <= 0) iz = 0;
	  if(ix >= nx-1) ix = nx-1;
	  if(ix <= 0) ix = 0;
	  field_sem[i2][i1] = field_fd[ix][iz];
	}
      }
    }

  }else{//from irregular SEM mesh to FD regular grid
    memset(field_fd[0], 0, nx*nz*sizeof(float));//initialize with 0 everywhere
    zmax = pbdir->coord[pbdir->ne2-1][pbdir->ne1-1][2][0];
    dxe = pbdir->coord[0][0][2][1]-pbdir->coord[0][0][1][1];//[][][][z = 0,x = 1]
    for(ix = 0; ix<nx; ix++){
      x = ix*dx;
      tmp2 = x/dxe;
      ie2 = (int)tmp2;
      wx = tmp2-ie2;
      if(ie2<0) { ie2 = 0; wx = 0; }
      else if(ie2>pbdir->ne2-1) { ie2 = pbdir->ne2-1; wx = 1; }
      eta_ = 2.*wx -1.;
      lagrange_interp(pbdir->w2, eta_, pbdir->xi, pbdir->N);

      zmin = (1.-wx)*pbdir->coord[ie2][0][0][0] + wx*pbdir->coord[ie2][0][3][0];//topo at [i2][i1]	    
      dze = (zmax-zmin)/pbdir->ne1;	    
      for(iz = 0; iz<nz; iz++){
	z = iz*dz;

	if(z >= zmin){//below the topography, above = 0
	  tmp1 = (z-zmin)/dze;
	  ie1 = (int)tmp1;
	  wz = tmp1-ie1;
	  if(ie1<0) { ie1 = 0; wz = 0; }
	  else if(ie1>pbdir->ne1-1) { ie1 = pbdir->ne1-1; wz = 1; }
	  xi_ = 2.*wz-1;
	  lagrange_interp(pbdir->w1, xi_, pbdir->xi, pbdir->N);
		    
	  ss = 0;
	  for(igll2 = 0; igll2 <= pbdir->N; igll2++){
	    i2 = igll2+pbdir->N*ie2;
	    for(igll1 = 0; igll1 <= pbdir->N; igll1++){
	      i1 = igll1+pbdir->N*ie1;
	      ss += pbdir->w1[igll1]*pbdir->w2[igll2]*field_sem[i2][i1];
	    }
	  }
	  field_fd[ix][iz] = ss;
	}
      }
    }
  }
}

void save_wavefield(pbdir_t *pbdir, char *filename, float **uz, float **ux)
/*< save wavefield for plotting using matlab based on true coordinates >*/
{
  int i1,i2,ie1,ie2,igll1,igll2;
  float xi_,eta_,zmax,xmax;
  float z0,x0,z1,x1,z2,x2,z3,x3,z,x;
  FILE *fp;

  zmax = pbdir->coord[pbdir->ne2-1][pbdir->ne1-1][2][0];
  xmax = pbdir->coord[pbdir->ne2-1][pbdir->ne1-1][2][1];
  fp = fopen(filename,"w");
  for(i2 = 0; i2<pbdir->ng2; i2++){
    ie2 = i2/pbdir->N;
    igll2 = i2%pbdir->N;
    if(ie2 == pbdir->ne2){ ie2 = pbdir->ne2-1; igll2 = pbdir->N; x = xmax;}
    eta_ = pbdir->xi[igll2];
	
    for(i1 = 0; i1<pbdir->ng1; i1++){
      ie1 = i1/pbdir->N;
      igll1 = i1%pbdir->N;
      if(ie1 == pbdir->ne1){ ie1 = pbdir->ne1-1; igll1 = pbdir->N; z = zmax;}
      xi_ = pbdir->xi[igll1];	    

      z0 = pbdir->coord[ie2][ie1][0][0]; 
      x0 = pbdir->coord[ie2][ie1][0][1]; 
      z1 = pbdir->coord[ie2][ie1][1][0]; 
      x1 = pbdir->coord[ie2][ie1][1][1]; 
      z2 = pbdir->coord[ie2][ie1][2][0]; 
      x2 = pbdir->coord[ie2][ie1][2][1]; 
      z3 = pbdir->coord[ie2][ie1][3][0]; 
      x3 = pbdir->coord[ie2][ie1][3][1]; 	    
      if(ie1 >= 0 && ie1<pbdir->ne1 && ie2 >= 0 && ie2<pbdir->ne2){
	z = 0.25 * (   z0 * (1.-xi_)*(1.-eta_) + z1 * (1.+xi_)*(1.-eta_)
		       + z2 * (1.+xi_)*(1.+eta_) + z3 * (1.-xi_)*(1.+eta_) );
	x = 0.25 * (   x0 * (1.-xi_)*(1.-eta_) + x1 * (1.+xi_)*(1.-eta_)
		       + x2 * (1.+xi_)*(1.+eta_) + x3 * (1.-xi_)*(1.+eta_) );
      }
      fprintf(fp,"%f \t %f \t %.7e \t %.7e\n",z,x, uz[i2][i1], ux[i2][i1]);
    }
  }
  fclose(fp);

}

