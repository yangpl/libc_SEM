/*
  Copyright (c) Pengliang Yang, 2017, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"
#include "sem2d.h"

void lagrange_interp(float *weight, float xx, float *x, int N);

void mesh_init(acq_t *acq, sim_t *sim)
/*< initialize SEM coordinate based on acquisition and mesh geometry >*/
{
  int ie1,ie2;
  float z0,z1,z2,z3,x0,x1,x2,x3;
  float zmin,zmax,xmin,xmax;

  zmax = acq->zmax;
  xmin = acq->xmin;
  xmax = acq->xmax;
  sim->mesh_hmin=INFINITY;
  //define the mesh through the control points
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
      zmin = sim->topo[ie2];
      z0 = zmin+(zmax-zmin)*ie1/sim->ne1;
      z1 = zmin+(zmax-zmin)*(ie1+1)/sim->ne1;
      zmin = sim->topo[ie2+1];
      z2 = zmin+(zmax-zmin)*(ie1+1)/sim->ne1;
      z3 = zmin+(zmax-zmin)*ie1/sim->ne1;

      x0 = xmin+(xmax-xmin)*ie2/sim->ne2;
      x1 = x0;
      x2 = xmin+(xmax-xmin)*(ie2+1)/sim->ne2;
      x3 = x2;
      sim->coord[ie2][ie1][0][0] = z0;
      sim->coord[ie2][ie1][0][1] = x0;
      sim->coord[ie2][ie1][1][0] = z1;
      sim->coord[ie2][ie1][1][1] = x1;
      sim->coord[ie2][ie1][2][0] = z2;
      sim->coord[ie2][ie1][2][1] = x2;
      sim->coord[ie2][ie1][3][0] = z3;
      sim->coord[ie2][ie1][3][1] = x3;
      /* Twice the smallest singular value of the mapping Jacobian at
         element corners. This accounts for terrain-induced compression and
         skew; on a rectangle it reduces to min(height,width). */
      for(int corner=0;corner<4;corner++){
        double xi=(corner==1 || corner==2)?1.:-1.;
        double eta=(corner>=2)?1.:-1.;
        double a=.25*((z1-z0)*(1-eta)+(z2-z3)*(1+eta));
        double b=.25*((z2-z1)*(1+xi)+(z3-z0)*(1-xi));
        double d=.5*(x3-x0), det=a*d;
        if(!(det>0) || !isfinite(det)) err("invalid topographic element geometry");
        double trace=a*a+b*b+d*d;
        double largest=.5*(trace+sqrt(fmax(0.,trace*trace-4*det*det)));
        double h=2*det/sqrt(largest);
        sim->mesh_hmin=fmin(sim->mesh_hmin,h);
      }
    }
  }

}


void mesh_valence_init(sim_t *sim)
{
  int ie1,ie2,igll1,igll2,i1,i2;

  //count the number of repeated times gridpoint [i2][i1]
  memset(sim->valence[0], 0, sim->ng12*sizeof(float));
  for(ie2 = 0; ie2<sim->ne2; ie2++){
    for(ie1 = 0; ie1<sim->ne1; ie1++){
      for(igll2 = 0; igll2 <= sim->N; igll2++){
	i2 = sim->map2[ie2][igll2];
	//i2 = ie2*N+igll2;
	for(igll1 = 0; igll1 <= sim->N; igll1++){
	  i1 = sim->map1[ie1][igll1];
	  sim->valence[i2][i1] += 1;
	}
      }
    }
  }
  //valence is the inverse of the repeated times of each gridpoint
  for(i2 = 0; i2<sim->ng2; i2++){
    for(i1 = 0; i1<sim->ng1; i1++){
      sim->valence[i2][i1] = 1./sim->valence[i2][i1];
    }
  }
}

void mesh_proj(acq_t *acq, sim_t *sim, int fd2sem, float **field_fd, float **field_sem)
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
  float dxe,dze,zmin,zmax,tmp1,tmp2,eta_,xi_,ss,wx_element;
  int i1,i2,iz,ix,ie1,ie2,igll1,igll2;
  float dz = sim->d1;
  float dx = sim->d2;
  int nz = sim->n1;
  int nx = sim->n2;

  if(nx < 2 || nz < 2 || dx <= 0 || dz <= 0)
    err("mesh projection requires at least two samples and positive spacing per axis");

  if(fd2sem){//from regular FD grid to irregular SEM mesh
    memset(field_sem[0], 0, sim->ng12*sizeof(float));//initialize with 0 everywhere
    for(i2 = 0; i2<sim->ng2; i2++){
      ie2 = i2/sim->N;
      igll2 = i2%sim->N;
      if(i2 == sim->ng2-1){ ie2 = sim->ne2-1; igll2 = sim->N; }
      wx_element = 0.5*(sim->xi[igll2]+1.);
	
      for(i1 = 0; i1<sim->ng1; i1++){
	ie1 = i1/sim->N;
	igll1 = i1%sim->N;
	if(i1 == sim->ng1-1){ ie1 = sim->ne1-1; igll1 = sim->N; }
	wz = 0.5*(sim->xi[igll1]+1.);
	wx = wx_element;

	z0 = sim->coord[ie2][ie1][0][0]; 
	z1 = sim->coord[ie2][ie1][1][0]; 
	z2 = sim->coord[ie2][ie1][2][0]; 
	z3 = sim->coord[ie2][ie1][3][0]; 
	x0 = sim->coord[ie2][ie1][0][1]; 
	x1 = sim->coord[ie2][ie1][1][1]; 
	x2 = sim->coord[ie2][ie1][2][1]; 
	x3 = sim->coord[ie2][ie1][3][1]; 

	z = z0*(1.-wz)*(1.-wx)+z1*wz*(1.-wx)+z2*wz*wx+z3*(1.-wz)*wx;
	x = x0*(1.-wz)*(1.-wx)+x1*wz*(1.-wx)+x2*wz*wx+x3*(1.-wz)*wx;

	/* Clamp to the input domain, preserving interpolation along edges. */
	tmp1 = MAX(0., MIN((z-acq->zmin)/dz, nz-1.));
	tmp2 = MAX(0., MIN((x-acq->xmin)/dx, nx-1.));
	iz = MIN((int)tmp1, nz-2);
	ix = MIN((int)tmp2, nx-2);
	wz = tmp1-iz;
	wx = tmp2-ix;

	field_sem[i2][i1] = field_fd[ix][iz]*(1.-wz)*(1.-wx) +field_fd[ix][iz+1]*wz*(1.-wx)
	  +field_fd[ix+1][iz+1]*wz*wx+field_fd[ix+1][iz]*(1.-wz)*wx;
      }
    }

  }else{//from irregular SEM mesh to FD regular grid
    memset(field_fd[0], 0, nx*nz*sizeof(float));//initialize with 0 everywhere
    zmax = sim->coord[sim->ne2-1][sim->ne1-1][2][0];
    dxe = sim->coord[0][0][2][1]-sim->coord[0][0][1][1];//[][][][z = 0,x = 1]
    for(ix = 0; ix<nx; ix++){
      x = acq->xmin+ix*dx;
      tmp2 = (x-acq->xmin)/dxe;
      ie2 = (int)tmp2;
      wx = tmp2-ie2;
      if(ie2<0) { ie2 = 0; wx = 0; }
      else if(ie2>sim->ne2-1) { ie2 = sim->ne2-1; wx = 1; }
      eta_ = 2.*wx -1.;
      lagrange_interp(sim->w2, eta_, sim->xi, sim->N);

      zmin = (1.-wx)*sim->coord[ie2][0][0][0] + wx*sim->coord[ie2][0][3][0];//topo at [i2][i1]	    
      dze = (zmax-zmin)/sim->ne1;	    
      for(iz = 0; iz<nz; iz++){
	z = acq->zmin+iz*dz;

	if(z >= zmin){//below the topography, above = 0
	  tmp1 = (z-zmin)/dze;
	  ie1 = (int)tmp1;
	  wz = tmp1-ie1;
	  if(ie1<0) { ie1 = 0; wz = 0; }
	  else if(ie1>sim->ne1-1) { ie1 = sim->ne1-1; wz = 1; }
	  xi_ = 2.*wz-1;
	  lagrange_interp(sim->w1, xi_, sim->xi, sim->N);
		    
	  ss = 0;
	  for(igll2 = 0; igll2 <= sim->N; igll2++){
	    i2 = igll2+sim->N*ie2;
	    for(igll1 = 0; igll1 <= sim->N; igll1++){
	      i1 = igll1+sim->N*ie1;
	      ss += sim->w1[igll1]*sim->w2[igll2]*field_sem[i2][i1];
	    }
	  }
	  field_fd[ix][iz] = ss;
	}
      }
    }
  }
}

void save_wavefield(sim_t *sim, char *filename, float **uz, float **ux)
/*< save wavefield for plotting using matlab based on true coordinates >*/
{
  int i1,i2,ie1,ie2,igll1,igll2;
  float xi_,eta_;
  float z0,x0,z1,x1,z2,x2,z3,x3,z,x;
  FILE *fp;

  fp = fopen(filename,"w");
  if(!fp) err("cannot write wavefield file: %s", filename);
  for(i2 = 0; i2<sim->ng2; i2++){
    ie2 = i2/sim->N;
    igll2 = i2%sim->N;
    if(ie2 == sim->ne2){ ie2 = sim->ne2-1; igll2 = sim->N;}
    eta_ = sim->xi[igll2];
	
    for(i1 = 0; i1<sim->ng1; i1++){
      ie1 = i1/sim->N;
      igll1 = i1%sim->N;
      if(ie1 == sim->ne1){ ie1 = sim->ne1-1; igll1 = sim->N;}
      xi_ = sim->xi[igll1];	    

      z0 = sim->coord[ie2][ie1][0][0]; 
      x0 = sim->coord[ie2][ie1][0][1]; 
      z1 = sim->coord[ie2][ie1][1][0]; 
      x1 = sim->coord[ie2][ie1][1][1]; 
      z2 = sim->coord[ie2][ie1][2][0]; 
      x2 = sim->coord[ie2][ie1][2][1]; 
      z3 = sim->coord[ie2][ie1][3][0]; 
      x3 = sim->coord[ie2][ie1][3][1]; 	    
	z = 0.25 * (   z0 * (1.-xi_)*(1.-eta_) + z1 * (1.+xi_)*(1.-eta_)
		       + z2 * (1.+xi_)*(1.+eta_) + z3 * (1.-xi_)*(1.+eta_) );
	x = 0.25 * (   x0 * (1.-xi_)*(1.-eta_) + x1 * (1.+xi_)*(1.-eta_)
		       + x2 * (1.+xi_)*(1.+eta_) + x3 * (1.-xi_)*(1.+eta_) );
      fprintf(fp,"%f \t %f \t %.7e \t %.7e\n",z,x, uz[i2][i1], ux[i2][i1]);
    }
  }
  fclose(fp);

}

