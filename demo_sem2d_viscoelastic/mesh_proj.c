/*
  Copyright (c) Pengliang Yang, 2017, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"

void mesh_proj(bool fd2sem, float ****coord, float **field_fd, float **field_sem, 
		 float *topo, float *xi, float dz, float dx, 
		 int ng1, int ng2, int ne1, int ne2, int N, int nnz, int nnx)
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
    float z0,x0,wz,wx,re1,re2,dxe,dze,zmin,zmax;
    int i1,i2,iz,ix,ie1,ie2,igll1,igll2;

    dxe=coord[0][0][2][1]-coord[0][0][1][1];//[][][][z=0,x=1]
    zmax=coord[ne2-1][ne1-1][2][0];

    if(fd2sem){//from regular FD grid to irregular SEM mesh
	memset(field_sem[0], 0, nnx*nnz*sizeof(float));//initialize with 0 everywhere
	for(i2=0; i2<ng2; i2++){
	    ie2=i2/N;
	    igll2=i2%N; 
	    wx=0.5*(1.+xi[igll2]);
	    zmin=(1.-wx)*topo[ie2] + wx*topo[ie2+1];//topo at [i2][i1]

	    for(i1=0; i1<ng1-1; i1++){
		ie1=i1/N;
		igll1=i1%N;
		wz=0.5*(1.+xi[igll1]);

		x0=coord[ie2][ie1][0][1];
		z0=coord[ie2][ie1][0][0];
		if(i2==ng2-1){//right edge
		    ie2=ne2-1;
		    igll2=N; 
		    x0=coord[ie2][ie1][2][1];//=coord[ie2][ie1][3][1];
		}
		if(i1==ng1-1){//bottom edge
		    ie1=ne1-1;
		    igll1=N;
		    z0=coord[ie2][ie1][2][0];//=coord[ie2][ie1][1][0];
		}
		
		if(z0>=zmin){//only project values below the topography, above=0
		    ix=x0/dx;
		    if(ix+1>nnx) ix=nnx-1;
		    else if(ix<=0) ix=0;
		    iz=z0/dz;
		    if(iz+1>nnz) iz=nnz-1;
		    else if(iz<=0) iz=0;

		    if(iz+1<=nnz && iz>=0 && ix+1<=nnx && ix>=0){
			//bilinear interpolation at interior
			field_sem[i2][i1]=(1.-wz)*(1.-wx)*field_fd[ix][iz] + (1-wz)*wx*field_fd[ix+1][iz]
			    +wz*(1.-wx)*field_fd[ix][iz+1] + wz*wx*field_fd[ix+1][iz+1];
		    }else{ //extend the boundary values
			field_sem[i2][i1]=field_fd[ix][iz];
		    }
		}
	    }
	}
    }else{//from irregular SEM mesh to FD regular grid
	memset(field_fd[0], 0, nnx*nnz*sizeof(float));//initialize with 0 everywhere
	for(ix=0; ix<nnx; ix++){
	    for(iz=0; iz<nnz; iz++){
		x0=ix*dx;
		z0=iz*dz;
		
		ie2=x0/dxe;
		re2=x0-ie2*dxe;
		igll2=0;
		if(re2>0){
		    for(igll2=0; igll2<=N; igll2++){
			if(0.5*(xi[igll2]+1)*dxe +ie2*dxe >x0) break;
		    }
		    igll2-=1;
		}
		wx=0.5*(xi[igll2]+1.);
		i2=igll2+ie2*N;

		zmin=(1.-wx)*topo[ie2] + wx*topo[ie2+1];//topo at [i2][i1]
		if(z0>=zmin){//below the topography, above=0
		    dze=(zmax-zmin)/ne1;
		    ie1=(z0-zmin)/dze;
		    re1=z0-zmin-ie1*dze;
		    igll1=0;
		    if(re1>0){
			for(igll1=0; igll1<=N; igll1++){
			    if(0.5*(xi[igll1]+1)*dze +ie1*dze >z0-zmin) break;
			}
			igll1-=1;
		    }
		    wz=0.5*(xi[igll1]+1.);
		    i1=igll1+ie1*N;

		    if(i1>=0 && i1+1<ng1 && i2>=0 && i2+1<ng2){
			field_fd[ix][iz]=(1.-wx)*(1.-wz)*field_sem[i2][i1]
			    +(1.-wx)*wz*field_sem[i2][i1+1]
			    +wx*(1.-wz)*field_sem[i2+1][i1]
			    +wx*wz*field_sem[i2+1][i1+1];
		    }else{
			field_fd[ix][iz]=field_sem[i2][i1];
		    }
		}
	    }
	}
    }
}

void save_wavefield(char *filename, float **uz, float **ux, float ****coord, 
		    float *xi, int ng1, int ng2, int ne1, int ne2, int N)
/*< for plotting using matlab based on true coordinates >*/
{
    int i1,i2,ie1,ie2,igll1,igll2;
    float xi_,eta_,zmax,xmax;
    float z0,x0,z1,x1,z2,x2,z3,x3,z,x;
    FILE *fp;

    zmax=coord[ne2-1][ne1-1][2][0];
    xmax=coord[ne2-1][ne1-1][2][1];
    fp=fopen(filename,"w");
    for(i2=0; i2<ng2; i2++){
	ie2=i2/N;
	igll2=i2%N;
	if(ie2==ne2){ ie2=ne2-1; igll2=N; x=xmax;}
	eta_=xi[igll2];
	
	for(i1=0; i1<ng1; i1++){
	    ie1=i1/N;
	    igll1=i1%N;
	    if(ie1==ne1){ ie1=ne1-1; igll1=N; z=zmax;}
	    xi_=xi[igll1];	    

            z0=coord[ie2][ie1][0][0]; 
            x0=coord[ie2][ie1][0][1]; 
            z1=coord[ie2][ie1][1][0]; 
            x1=coord[ie2][ie1][1][1]; 
            z2=coord[ie2][ie1][2][0]; 
            x2=coord[ie2][ie1][2][1]; 
            z3=coord[ie2][ie1][3][0]; 
            x3=coord[ie2][ie1][3][1]; 	    
	    if(ie1>=0 && ie1<ne1 && ie2>=0 && ie2<ne2){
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

