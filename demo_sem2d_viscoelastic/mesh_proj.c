/*
  Copyright (c) Pengliang Yang, 2017, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include "cstd.h"

static void sem_index_to_element_gll(int idx, int N, int ne, int *ie, int *igll)
{
    int elem = idx / N;

    if (elem >= ne) {
        *ie = ne - 1;
        *igll = N;
        return;
    }

    *ie = elem;
    *igll = idx - elem * N;
}

static void clamp_fd_index(float coord, float dcoord, int ncoord, int *icell, float *weight)
{
    float grid_coord;
    int cell;

    grid_coord = coord / dcoord;
    cell = (int)grid_coord;

    if (cell <= 0) {
        *icell = 0;
        *weight = (ncoord > 1) ? grid_coord : 0.f;
        if (*weight < 0.f) *weight = 0.f;
        if (*weight > 1.f) *weight = 1.f;
        return;
    }
    if (cell >= ncoord - 1) {
        *icell = ncoord - 2;
        *weight = 1.f;
        return;
    }

    *icell = cell;
    *weight = grid_coord - cell;
}

static void find_gll_interval(float ref, float *xi, int N, int *ileft, float *weight)
{
    int i;

    if (ref <= xi[0]) {
        *ileft = 0;
        *weight = 0.f;
        return;
    }
    if (ref >= xi[N]) {
        *ileft = N - 1;
        *weight = 1.f;
        return;
    }

    for (i = 0; i < N; i++) {
        if (ref <= xi[i + 1]) {
            *ileft = i;
            *weight = (ref - xi[i]) / (xi[i + 1] - xi[i]);
            return;
        }
    }

    *ileft = N - 1;
    *weight = 1.f;
}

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
    float z0,x0,wz,wx,xi_,eta_,dxe,dze,zmin,zmax,xmax;
    float zc0,xc0,zc1,xc1,zc2,xc2,zc3,xc3;
    int i1,i2,iz,ix,ie1,ie2,igll1,igll2;

    dxe=coord[0][0][2][1]-coord[0][0][1][1];//[][][][z=0,x=1]
    zmax=coord[ne2-1][ne1-1][2][0];
    xmax=coord[ne2-1][ne1-1][2][1];

    if(fd2sem){//from regular FD grid to irregular SEM mesh
	memset(field_sem[0], 0, ng1*ng2*sizeof(float));//initialize with 0 everywhere
	for(i2=0; i2<ng2; i2++){
	    sem_index_to_element_gll(i2, N, ne2, &ie2, &igll2);
	    eta_=xi[igll2];
	    wx=0.5f*(1.f+eta_);
	    zmin=(1.f-wx)*topo[ie2] + wx*topo[ie2+1];//topo at [i2][i1]

	    for(i1=0; i1<ng1; i1++){
		sem_index_to_element_gll(i1, N, ne1, &ie1, &igll1);
		xi_=xi[igll1];

		zc0=coord[ie2][ie1][0][0];
		xc0=coord[ie2][ie1][0][1];
		zc1=coord[ie2][ie1][1][0];
		xc1=coord[ie2][ie1][1][1];
		zc2=coord[ie2][ie1][2][0];
		xc2=coord[ie2][ie1][2][1];
		zc3=coord[ie2][ie1][3][0];
		xc3=coord[ie2][ie1][3][1];

		z0 = 0.25f * (   zc0 * (1.f-xi_)*(1.f-eta_) + zc1 * (1.f+xi_)*(1.f-eta_)
			       + zc2 * (1.f+xi_)*(1.f+eta_) + zc3 * (1.f-xi_)*(1.f+eta_) );
		x0 = 0.25f * (   xc0 * (1.f-xi_)*(1.f-eta_) + xc1 * (1.f+xi_)*(1.f-eta_)
			       + xc2 * (1.f+xi_)*(1.f+eta_) + xc3 * (1.f-xi_)*(1.f+eta_) );

		if(z0>=zmin){//only project values below the topography, above=0
		    clamp_fd_index(x0, dx, nnx, &ix, &wx);
		    clamp_fd_index(z0, dz, nnz, &iz, &wz);

		    field_sem[i2][i1]=(1.f-wz)*(1.f-wx)*field_fd[ix][iz]
			+(1.f-wz)*wx*field_fd[ix+1][iz]
			+wz*(1.f-wx)*field_fd[ix][iz+1]
			+wz*wx*field_fd[ix+1][iz+1];
		}
	    }
	}
    }else{//from irregular SEM mesh to FD regular grid
	memset(field_fd[0], 0, nnx*nnz*sizeof(float));//initialize with 0 everywhere
	for(ix=0; ix<nnx; ix++){
	    for(iz=0; iz<nnz; iz++){
		x0=ix*dx;
		z0=iz*dz;
		if(x0>xmax) x0=xmax;
		if(z0>zmax) z0=zmax;
		
		ie2=(int)(x0/dxe);
		if(ie2>=ne2) ie2=ne2-1;
		wx=(x0-ie2*dxe)/dxe;
		if(wx<0.f) wx=0.f;
		if(wx>1.f) wx=1.f;
		eta_=2.f*wx-1.f;

		zmin=(1.f-wx)*topo[ie2] + wx*topo[ie2+1];//topo at [i2][i1]
		if(z0>=zmin){//below the topography, above=0
		    dze=(zmax-zmin)/ne1;
		    ie1=(int)((z0-zmin)/dze);
		    if(ie1>=ne1) ie1=ne1-1;
		    wz=(z0-zmin-ie1*dze)/dze;
		    if(wz<0.f) wz=0.f;
		    if(wz>1.f) wz=1.f;
		    xi_=2.f*wz-1.f;

		    find_gll_interval(eta_, xi, N, &igll2, &wx);
		    find_gll_interval(xi_, xi, N, &igll1, &wz);
		    i2=igll2+ie2*N;
		    i1=igll1+ie1*N;

		    field_fd[ix][iz]=(1.f-wx)*(1.f-wz)*field_sem[i2][i1]
			+(1.f-wx)*wz*field_sem[i2][i1+1]
			+wx*(1.f-wz)*field_sem[i2+1][i1]
			+wx*wz*field_sem[i2+1][i1+1];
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
