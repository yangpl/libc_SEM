/* main program to implement SEM simulation */
/*
  Copyright (c) Pengliang Yang, 2017, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com

  Reference:
  [1] Dimitri Komatitsch, Jean-Pierre Vilotte, The spectral element method:
  An efficient tool to simulate the seismic response of 2D and 3D
  geological structures, BSSA, 88 (2) 368-392
  [2] Dimitri Komatitsch, Jeroen Tromp, Introduction to the spectral
  element method for three-dimensional seismic wave propagation,
  GJI 139 (3) 806-822
*/
#include <mpi.h>
#include <omp.h>
#include "cstd.h"


#define PI 3.14159265


int iproc,nproc; //index of MPI process
int mode; //mode=0, modeling; mode=1, FWI; mode=2, RTM; mode=3, source estimation; mode=4, gradient


char *facqui;
int freesurf;
float *xi, *wi; // GLL points and weights
float **dlag; // derivative of lagrange polynomial, stored in a 2D table

float *topo;
float *wlt; // source wavelet
float **rho, **vp, **vs, **c11, **c13, **c33, **c44;
float ****coord, ****Je, ****xi_z, ****xi_x, ****eta_z, ****eta_x;//Jacobian matrix and components for each elements
float **Mz, **Mx, **Fg; //global mass matrix (stored as vector due to diagonal matrix) and source vector

// input model defined on physical domain
float xmin,xmax,zmin,zmax,fm,dt;
float vp0, vs0,rho0;
int nt,N,ne1,ne2,ng1,ng2,isz,isx;
int npar;

typedef struct {
    int nsrc, nrec;//number of sources and receivers on each processor
    float *s1, *s2, *s3;//physical coordinates
    int *is1, *is2, *is3; //index of elements
    float *r1, *r2, *r3;//physical coordinates
    int *ir1, *ir2, *ir3; //index of elements    
} acquisition;

acquisition acqui;
void acqui_init(char *facqui, acquisition acqui, float ****coord, 
		float *topo, int ne1, int ne2, int N);

void lagrange_interp(float *weight, float xx, float *x, int N);
float lagrange_derivative(int i, int j, int N, float *xi);
/*< compute the derivative of the j-th polynomial at GLL point i: l_j^'(xi_i) 
  asume xi[N+1] has been allocated and initialized correctly >*/

void gll_init(int N, float *xi, float *wi);
/*< initialize polynomial order N, allocate memory for xi and wi >*/


void mesh_init(float ****coord, float *topo, float zmin, float zmax,
			 float xmin, float xmax, int ne1, int ne2);

void mesh_proj(bool fd2sem, float ****coord, float **field_fd, float **field_sem, 
		  float *topo, float *xi, float dz, float dx, 
		  int ng1, int ng2, int ne1, int ne2, int N, int nz, int nx);
void save_wavefield(char *filename, float **uz, float **ux, float ****coord, float *xi,
		    int ng1, int ng2, int ne1, int ne2, int N);


void mass_matrix_init();

void mass_matrix_abc(int freesurf, float **Mz, float **Mx, float *wi, float **rho, float **vp, float **vs,
		     float ****xi_x, float ****xi_z, float ****eta_x, float ****eta_z, float ****Je,
		     float dt, int ne1, int ne2, int N);
void apply_abc(int freesurf, float **az, float **ax, float **vz, float **vx, float *wi, 
	       float **rho, float **vp, float **vs,
	       float ****xi_x, float ****xi_z, float ****eta_x, float ****eta_z, float ****Je,
	       int ne1, int ne2, int N); 


void step_forward_init();
void step_forward_close();
void step_forward(int it, float **uz,float **ux, float **vz, float **vx, float **az, float **ax);

void estimate_source();

void lsq_init(int L_, float wmin, float wmax, float Q0, float *wl_, float *yl_);
void lsq_lbfgs(int verb, float *yl_);
void lsq_close();

int main (int argc, char **argv)
{
    int iproc,nproc; //index of MPI process

    float *xi, *wi; // GLL points and weights
    float **dlag; // derivative of lagrange polynomial, stored in a 2D table
    int **map1, **map2; //map from local GLL points to global index

    float *wlt; // source wavelet
    float **rho, **vp, **vs, **c11, **c13, **c33, **c44, **Qinv;
    float **uz, **ux, **vz, **vx, **az, **ax; //displacement, particle velocity, acceleration
    float *****memzz, *****memxx, *****memzx;//global memory variables
    float ****coord, ****Je, ****xi_z, ****xi_x, ****eta_z, ****eta_x;//Jacobian matrix and components for each elements
    float **Mz, **Mx, **Fg; //global mass matrix (stored as vector due to diagonal matrix) and source vector
    float **tmpx1, **tmpx2, **tmpz1, **tmpz2;//local intermediate matrices
    float *topo;

    int it;
    int ie1, ie2, igll1, igll2, i1,i2, i, j, k,k1,k2;
    float xi_, eta_,jac1d, jac2d,nz,nx,tmp,tz,tx,tmpvx,tmpvz;
    float z0, z1, z2, z3, x0, x1, x2, x3;
    float dz_dxi, dz_deta, dx_dxi, dx_deta, dxi_dz, dxi_dx, deta_dz, deta_dx;
    float duz_dxi, duz_deta, dux_dxi, dux_deta, duz_dz, duz_dx, dux_dz, dux_dx;
    float sigma_xx, sigma_zz, sigma_xz, sigma_zx;
    FILE *fp;
    bool top=false;
    static float pi=3.14159265;

    // input model defined on physical domain
    float xmin=0;
    float xmax=3200;
    float zmin=0;
    float zmax=3000;
    int nt=600; // number of time steps
    float dt=0.0011; // temporal interval
    float vp0=3000.; // P-wave velocity
    float vs0=vp0/1.732; //S-wave velocity
    float rho0=2700.; // density
    float fm=10.; // domainant frequency for Ricker wavelet
    int N=4; // degree of lagrange polynomial, N+1 points for degree N
    int ne1=60; // number of elements in 1st dimension
    int ne2=64; // number of elements in 2nd dimension
    int ng1=ne1*N+1; // global number of degree of freedom
    int ng2=ne2*N+1; // global number of degree of freedom
    int isz=ng1/2; //source location for z-axis
    int isx=ng2/2; //source location for x-axis

    MPI_Init(&argc,&argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &iproc);
    MPI_Comm_size(MPI_COMM_WORLD, &nproc);

    // N+1 points for Lagrange polynomial of degree N
    xi=alloc1float(N+1); // GLL points
    wi=alloc1float(N+1); // GLL weights
    dlag=alloc2float(N+1, N+1); //derivatives of Lagrange polynomial
    map1=alloc2int(N+1, ne1);
    map2=alloc2int(N+1, ne2);
    wlt=alloc1float(nt);// source wavelet
    rho=alloc2float(ng1, ng2);
    vp=alloc2float(ng1, ng2);
    vs=alloc2float(ng1, ng2);
    c11=alloc2float(ng1, ng2);
    c13=alloc2float(ng1, ng2);
    c33=alloc2float(ng1, ng2);
    c44=alloc2float(ng1, ng2);
    Qinv=alloc2float(ng1, ng2);
    Mz=alloc2float(ng1, ng2);
    Mx=alloc2float(ng1, ng2);
    Fg=alloc2float(ng1, ng2);
    uz=alloc2float(ng1, ng2);
    ux=alloc2float(ng1, ng2);
    vz=alloc2float(ng1, ng2);
    vx=alloc2float(ng1, ng2);
    az=alloc2float(ng1, ng2);
    ax=alloc2float(ng1, ng2);
    tmpz1=alloc2float(N+1, N+1);
    tmpx1=alloc2float(N+1, N+1);
    tmpz2=alloc2float(N+1, N+1);
    tmpx2=alloc2float(N+1, N+1);
    Je=alloc4float(N+1, N+1, ne1, ne2);
    xi_z=alloc4float(N+1, N+1, ne1, ne2);
    xi_x=alloc4float(N+1, N+1, ne1, ne2);
    eta_z=alloc4float(N+1, N+1, ne1, ne2);
    eta_x=alloc4float(N+1, N+1, ne1, ne2);
    coord=alloc4float(2, 4, ne1, ne2);
    topo=alloc1float(ne2+1);
    memzz=alloc5float(3, N+1, N+1, ng1, ng2);
    memxx=alloc5float(3, N+1, N+1, ng1, ng2);
    memzx=alloc5float(3, N+1, N+1, ng1, ng2);

    //-----------------------------------------------------------
    int L=3;
    float wmin=2.*PI*1;
    float wmax=2.*PI*40;
    float Q0=100;
    float wl[3],yl[3],a[3],b[3],mmxx[3],mmzz[3],mmzx[3],sxx,szz,szx;
    int verb=0;//do not print verbose info by default
    lsq_init(L, wmin, wmax, Q0, wl, yl);
    lsq_lbfgs(verb, yl);
    lsq_close();
    //-----------------------------------------------------------
    a[0]=exp(-wl[0]*dt); b[0]=1.-a[0];
    a[1]=exp(-wl[1]*dt); b[1]=1.-a[1];
    a[2]=exp(-wl[2]*dt); b[2]=1.-a[2];

    if(iproc==0){
        printf("a0=%g a1=%g a2=%g\n",a[0], a[1], a[2]);
        printf("y0=%g y1=%g y2=%g\n",yl[0], yl[1], yl[2]);
    }

    // Ricker wavelet as the source
    for(it=0; it<nt; it++){
        tmp=PI*fm*(it*dt-1.0/fm);tmp=tmp*tmp;
        wlt[it]=(1.0-2.0*tmp)*expf(-tmp);
    }
    for(i2=0; i2<ng2; i2++){
        for(i1=0; i1<ng1; i1++){
            rho[i2][i1]=rho0;
            vp[i2][i1]=vp0;
            vs[i2][i1]=vs0;
            c11[i2][i1]=c33[i2][i1]=rho0*vp0*vp0;
            c13[i2][i1]=rho0*(vp0*vp0-2.*vs0*vs0);
            c44[i2][i1]=rho0*vs0*vs0;
            Qinv[i2][i1]=0.01;
        }
    }
    // GLL points, weights and the derivates of Lagrange polynomial
    gll_init(N, xi, wi);
    // store derivative of Lagrange polynomials in a table dlag
    for(j=0; j<=N; j++)
	for(i=0; i<=N; i++)
	    dlag[j][i]=lagrange_derivative(i,j,N,xi); //l_j(xi_i)
    //2.5 x period in sinusoidal shape
    for(ie2=0; ie2<=ne2; ie2++)
	topo[ie2]=300 *(1.+0.7*cos(2.*pi* 2.5*ie2/ne2));
    //memset(topo, 0, (ne2+1)*sizeof(float));
    if(iproc==0){ //output source wavelet on master process
	fp=fopen("topo.txt","w");
	for(ie2=0; ie2<=ne2; ie2++) {
	    x0=ie2*(xmax-xmin)/ne2;
	    z0=topo[ie2];
	    fprintf(fp,"%f \t %f\n", z0, x0);
	}
	fclose(fp);
    }

    //define the mesh through the control points
    for(ie2=0; ie2<ne2; ie2++){
	for(ie1=0; ie1<ne1; ie1++){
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
	    zmin=topo[ie2];
	    z0=zmin+(zmax-zmin)*ie1/ne1;
	    z1=zmin+(zmax-zmin)*(ie1+1)/ne1;
	    zmin=topo[ie2+1];
	    z2=zmin+(zmax-zmin)*(ie1+1)/ne1;
	    z3=zmin+(zmax-zmin)*ie1/ne1;
	    x0=xmin+(xmax-xmin)*ie2/ne2;
	    x1=x0;
	    x2=xmin+(xmax-xmin)*(ie2+1)/ne2;
	    x3=x2;
	    coord[ie2][ie1][0][0]=z0;
	    coord[ie2][ie1][0][1]=x0;
	    coord[ie2][ie1][1][0]=z1;
	    coord[ie2][ie1][1][1]=x1;
	    coord[ie2][ie1][2][0]=z2;
	    coord[ie2][ie1][2][1]=x2;
	    coord[ie2][ie1][3][0]=z3;
	    coord[ie2][ie1][3][1]=x3;
	}
    }

    // precomute map table to store global index
    for(ie1=0; ie1<ne1; ie1++)
        for(igll1=0; igll1<=N; igll1++)
            map1[ie1][igll1]=igll1+ie1*N;
    for(ie2=0; ie2<ne2; ie2++)
        for(igll2=0; igll2<=N; igll2++)
            map2[ie2][igll2]=igll2+ie2*N;
    // fill the matrices, global assembly done here due to possible repeated indices
    memset(Mz[0], 0, ng1*ng2*sizeof(float));
    memset(Mx[0], 0, ng1*ng2*sizeof(float));
    memset(Fg[0], 0, ng1*ng2*sizeof(float));
    memset(uz[0], 0, ng1*ng2*sizeof(float));
    memset(ux[0], 0, ng1*ng2*sizeof(float));
    memset(vz[0], 0, ng1*ng2*sizeof(float));
    memset(vx[0], 0, ng1*ng2*sizeof(float));
    memset(az[0], 0, ng1*ng2*sizeof(float));
    memset(ax[0], 0, ng1*ng2*sizeof(float));
    memset(memzz[0][0][0][0], 0, 3*(N+1)*(N+1)*ng1*ng2*sizeof(float));
    memset(memxx[0][0][0][0], 0, 3*(N+1)*(N+1)*ng1*ng2*sizeof(float));
    memset(memzx[0][0][0][0], 0, 3*(N+1)*(N+1)*ng1*ng2*sizeof(float));

    for(ie2=0; ie2<ne2; ie2++){
        for(ie1=0; ie1<ne1; ie1++){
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
            z0=coord[ie2][ie1][0][0];
            x0=coord[ie2][ie1][0][1];
            z1=coord[ie2][ie1][1][0];
            x1=coord[ie2][ie1][1][1];
            z2=coord[ie2][ie1][2][0];
            x2=coord[ie2][ie1][2][1];
            z3=coord[ie2][ie1][3][0];
            x3=coord[ie2][ie1][3][1];
            for(igll2=0; igll2<=N; igll2++){
                eta_=xi[igll2];
		i2=map2[ie2][igll2];
                for(igll1=0; igll1<=N; igll1++){
                    xi_=xi[igll1];
                    i1=map1[ie1][igll1];
		    /*
		      z = 0.25 * (   z0 * (1.-xi_)*(1.-eta_) + z1 * (1.+xi_)*(1.-eta_)
		      + z2 * (1.+xi_)*(1.+eta_) + z3 * (1.-xi_)*(1.+eta_) );
		      x = 0.25 * (   x0 * (1.-xi_)*(1.-eta_) + x1 * (1.+xi_)*(1.-eta_)
		      + x2 * (1.+xi_)*(1.+eta_) + x3 * (1.-xi_)*(1.+eta_) );
		    */
                    //1. precompute components of Jac matrix and its inverse at (z,x)
                    //compute Jac matrix: J=D(z,x)/D(xi,eta)
                    dz_dxi=0.25 * ( (z1-z0) *(1.-eta_) + (z2-z3) *(1.+eta_));
                    dz_deta=0.25 * ( (z2-z1) * (1.+xi_)  + (z3-z0) * (1.-xi_) );
                    dx_dxi=0.25 * ( (x1-x0) *(1.-eta_) + (x2-x3) *(1.+eta_));
                    dx_deta=0.25 * ( (x2-x1) * (1.+xi_)  + (x3-x0) * (1.-xi_) );

                    //compute inverse Jacobian matrix: invJ=D(xi,eta)/D(z,x), J*invJ=I
                    // | dz_dxi dz_deta |     | dxi_dz  dxi_dx |    | 1   0|
                    // | dx_dxi dx_deta |  *  | deta_dz deta_dx| =  | 0   1|
                    //determinant of Jacobian, make sure it is positive
                    jac2d=dz_dxi*dx_deta -dx_dxi*dz_deta;
                    dxi_dz=dx_deta/jac2d;
                    dxi_dx=-dz_deta/jac2d;
                    deta_dz=-dx_dxi/jac2d;
                    deta_dx=dz_dxi/jac2d;

                    //store it in arrays
                    Je[ie2][ie1][igll2][igll1]=jac2d;
                    xi_z[ie2][ie1][igll2][igll1]=dxi_dz;
                    xi_x[ie2][ie1][igll2][igll1]=dxi_dx;
                    eta_z[ie2][ie1][igll2][igll1]=deta_dz;
                    eta_x[ie2][ie1][igll2][igll1]=deta_dx;

		    //if(jac2d<0) printf("jac=%f\n",jac2d);

                    //2. precompute mass matrix and the source term with global index (i1,i2)
                    Mz[i2][i1]+=wi[igll1]*wi[igll2]*jac2d*rho[i2][i1];
                    Mx[i2][i1]=Mz[i2][i1];//Mz=Mx right now
                    Fg[i2][i1]+=wi[igll1]*wi[igll2]*jac2d;
                }
            }
        }
    }
    /* Absorbing boundary condition with traction = - impedance * velocity
       --> adds a term C*v to the equation at the boundary node
       The mass matrix needs to be modified at the boundary for the
       implicit treatment of the term C*v.
    */
    if(top){//top
        ie1=0;
        for(ie2=0; ie2<ne2; ie2++){
            igll1=0;
            i1=map1[ie1][igll1];
            for(igll2=0; igll2<=N; igll2++){
                i2=map2[ie2][igll2];

		if(i2!=0 && i2!=ng2-1){
		    dz_deta=-xi_x[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
		    dx_deta= xi_z[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
		    jac1d=sqrt(dx_deta*dx_deta + dz_deta*dz_deta);
		    //normal pointing top -n, n=(nz,nx)=(-dx/du, dz/du)/sqrt( (dx/du)^2 + (dz/du)^2 )
		    nz=-dx_deta/jac1d;
		    nx=+dz_deta/jac1d;
		    //T=T_normal + T_tangetial
		    tmpvx=tmpvz=0.5*dt;
		    tmp=tmpvx*nx + tmpvz*nz;
		    tz=rho[i2][i1]*(vp[i2][i1]*tmp*nz + vs[i2][i1]*(tmpvz-tmp*nz));
		    tx=rho[i2][i1]*(vp[i2][i1]*tmp*nx + vs[i2][i1]*(tmpvx-tmp*nx));

		    Mz[i2][i1]+= tz*jac1d*wi[igll2];
		    Mx[i2][i1]+= tx*jac1d*wi[igll2];
		}
            }
        }
    }
    //bottom
    ie1=ne1-1;
    for(ie2=0; ie2<ne2; ie2++){
        igll1=N;
        i1=map1[ie1][igll1];
        for(igll2=0; igll2<=N; igll2++){
            i2=map2[ie2][igll2];

	    if(i2!=0 && i2!=ng2-1){//exclude corner points where normal in z and x conflict
		dz_deta=-xi_x[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
		dx_deta= xi_z[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
		jac1d=sqrt(dx_deta*dx_deta + dz_deta*dz_deta);
		//normal pointing bottom +n, n=(nz,nx)=(-dx/du, dz/du)/sqrt( (dx/du)^2 + (dz/du)^2 )
		nz=+dx_deta/jac1d;
		nx=-dz_deta/jac1d;
		//T=T_normal + T_tangetial
		tmpvx=tmpvz=0.5*dt;
		tmp=tmpvx*nx + tmpvz*nz;
		tz=rho[i2][i1]*(vp[i2][i1]*tmp*nz + vs[i2][i1]*(tmpvz-tmp*nz));
		tx=rho[i2][i1]*(vp[i2][i1]*tmp*nx + vs[i2][i1]*(tmpvx-tmp*nx));

		Mz[i2][i1]+= tz*jac1d*wi[igll2];
		Mx[i2][i1]+= tx*jac1d*wi[igll2];
	    }
        }
    }
    //left
    ie2=0;
    for(ie1=0; ie1<ne1; ie1++){
        igll2=0;
        i2=map2[ie2][igll2];
        for(igll1=0; igll1<=N; igll1++){
            i1=map1[ie1][igll1];

	    if(i1!=0 && i1!=ng1-1){//exclude corner points where normal in z and x conflict
		dz_dxi= eta_x[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
		dx_dxi=-eta_z[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
		jac1d=sqrt(dx_dxi*dx_dxi + dz_dxi*dz_dxi);
		//normal pointing left -n, n=(nz,nx)=(-dx/du,dz/du)/jac1d
		nz=+dx_dxi/jac1d;
		nx=-dz_dxi/jac1d;
		//T=T_normal + T_tangetial
		tmpvx=tmpvz=0.5*dt;
		tmp=tmpvx*nx + tmpvz*nz;
		tz=rho[i2][i1]*(vp[i2][i1]*tmp*nz + vs[i2][i1]*(tmpvz-tmp*nz));
		tx=rho[i2][i1]*(vp[i2][i1]*tmp*nx + vs[i2][i1]*(tmpvx-tmp*nx));

		Mz[i2][i1]+= tz*jac1d*wi[igll1];
		Mx[i2][i1]+= tx*jac1d*wi[igll1];
	    }
        }
    }
    //right
    ie2=ne2-1;
    for(ie1=0; ie1<ne1; ie1++){
        igll2=N;
        i2=map2[ie2][igll2];
        for(igll1=0; igll1<=N; igll1++){
            i1=map1[ie1][igll1];

	    if(i1!=0 && i1!=ng1-1){//exclude corner points where normal in z and x conflict
		dz_dxi= eta_x[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
		dx_dxi=-eta_z[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
		jac1d=sqrt(dx_dxi*dx_dxi + dz_dxi*dz_dxi);
		//normal pointing right n, n=(nz,nx)=(-dx/du,dz/du)/jac1d
		nz=-dx_dxi/jac1d;
		nx=+dz_dxi/jac1d;
		//T=T_normal + T_tangetial
		tmpvx=tmpvz=0.5*dt;
		tmp=tmpvx*nx + tmpvz*nz;
		tz=rho[i2][i1]*(vp[i2][i1]*tmp*nz + vs[i2][i1]*(tmpvz-tmp*nz));
		tx=rho[i2][i1]*(vp[i2][i1]*tmp*nx + vs[i2][i1]*(tmpvx-tmp*nx));

		Mz[i2][i1]+= tz*jac1d*wi[igll1];
		Mx[i2][i1]+= tx*jac1d*wi[igll1];
	    }
        }
    }
    //now precompute inverse mass matrix
    for(i2=0; i2<ng2; i2++){
        for(i1=0; i1<ng1; i1++){
            Mz[i2][i1]=1./Mz[i2][i1];
            Mx[i2][i1]=1./Mx[i2][i1];
        }
    }

    for(it=0; it<nt; it++){
        if(iproc==0 && it%10==0) fprintf(stderr, "step it=%d\n", it);

        //1. prediction
        for(i2=0; i2<ng2; i2++){
            for(i1=0; i1<ng1; i1++){
                uz[i2][i1] += 0.5*dt*vz[i2][i1];
                ux[i2][i1] += 0.5*dt*vx[i2][i1];
            }
        }

        //2. resolution: Ma=f-Ku, where aa=\partial_t^2 uu, vv=\partial_t uu
        memset(az[0], 0, ng1*ng2*sizeof(float)); //Ma stored in aa
        memset(ax[0], 0, ng1*ng2*sizeof(float)); //Ma stored in aa
        for(ie2=0; ie2<ne2; ie2++){//loop over elements
            for(ie1=0; ie1<ne1; ie1++){//loop over elements

                //1. construct tmpz1, tmpx1, tmpz2, tmpx2
                for(igll2=0; igll2<=N; igll2++){
                    i2=map2[ie2][igll2];
                    for(igll1=0; igll1<=N; igll1++){
                        i1=map1[ie1][igll1]; //global index (i1,i2)

                        duz_dxi=0;
                        duz_deta=0;
                        dux_dxi=0;
                        dux_deta=0;
                        for(k=0; k<=N; k++){
                            k1=map1[ie1][k];
                            k2=map2[ie2][k];
                            duz_dxi += uz[i2][k1]*dlag[k][igll1];
                            duz_deta+= uz[k2][i1]*dlag[k][igll2];
                            dux_dxi += ux[i2][k1]*dlag[k][igll1];
                            dux_deta+= ux[k2][i1]*dlag[k][igll2];
                        }

                        dxi_dz=xi_z[ie2][ie1][igll2][igll1];
                        deta_dz=eta_z[ie2][ie1][igll2][igll1];
                        dxi_dx=xi_x[ie2][ie1][igll2][igll1];
                        deta_dx=eta_x[ie2][ie1][igll2][igll1];

                        duz_dx=duz_dxi*dxi_dx + duz_deta*deta_dx;
                        duz_dz=duz_dxi*dxi_dz + duz_deta*deta_dz;
                        dux_dx=dux_dxi*dxi_dx + dux_deta*deta_dx;
                        dux_dz=dux_dxi*dxi_dz + dux_deta*deta_dz;

			/*
			  sigma_xx=c11[i2][i1]*dux_dx +c13[i2][i1]*duz_dz;
			  sigma_zz=c13[i2][i1]*dux_dx +c33[i2][i1]*duz_dz;
			  sigma_zx=c44[i2][i1]*(duz_dx+dux_dz);
			  sigma_xz=sigma_zx;
			*/

			//summation of memory variables
			mmzz[0]=memzz[ie2][ie1][igll2][igll1][0];
			mmzz[1]=memzz[ie2][ie1][igll2][igll1][1];
			mmzz[2]=memzz[ie2][ie1][igll2][igll1][2];
			mmxx[0]=memxx[ie2][ie1][igll2][igll1][0];
			mmxx[1]=memxx[ie2][ie1][igll2][igll1][1];
			mmxx[2]=memxx[ie2][ie1][igll2][igll1][2];
			mmzx[0]=memzx[ie2][ie1][igll2][igll1][0];
			mmzx[1]=memzx[ie2][ie1][igll2][igll1][1];
			mmzx[2]=memzx[ie2][ie1][igll2][igll1][2];
                        memzz[ie2][ie1][igll2][igll1][0]=a[0]*mmzz[0]+b[0]*duz_dz;
                        memzz[ie2][ie1][igll2][igll1][1]=a[1]*mmzz[1]+b[1]*duz_dz;
                        memzz[ie2][ie1][igll2][igll1][2]=a[2]*mmzz[2]+b[2]*duz_dz;
                        memxx[ie2][ie1][igll2][igll1][0]=a[0]*mmxx[0]+b[0]*dux_dx;
                        memxx[ie2][ie1][igll2][igll1][1]=a[1]*mmxx[1]+b[1]*dux_dx;
                        memxx[ie2][ie1][igll2][igll1][2]=a[2]*mmxx[2]+b[2]*dux_dx;
                        memzx[ie2][ie1][igll2][igll1][0]=a[0]*mmzx[0]+b[0]*(duz_dx+dux_dz);
                        memzx[ie2][ie1][igll2][igll1][1]=a[1]*mmzx[1]+b[1]*(duz_dx+dux_dz);
                        memzx[ie2][ie1][igll2][igll1][2]=a[2]*mmzx[2]+b[2]*(duz_dx+dux_dz);
                        mmzz[0]+=memzz[ie2][ie1][igll2][igll1][0];
                        mmzz[1]+=memzz[ie2][ie1][igll2][igll1][1];
                        mmzz[2]+=memzz[ie2][ie1][igll2][igll1][2];
                        mmxx[0]+=memxx[ie2][ie1][igll2][igll1][0];
                        mmxx[1]+=memxx[ie2][ie1][igll2][igll1][1];
                        mmxx[2]+=memxx[ie2][ie1][igll2][igll1][2];
                        mmzx[0]+=memzx[ie2][ie1][igll2][igll1][0];
                        mmzx[1]+=memzx[ie2][ie1][igll2][igll1][1];
                        mmzx[2]+=memzx[ie2][ie1][igll2][igll1][2];
                        szz=mmzz[0]*yl[0]+mmzz[1]*yl[1]+mmzz[2]*yl[2];
                        sxx=mmxx[0]*yl[0]+mmxx[1]*yl[1]+mmxx[2]*yl[2];
                        szx=mmzx[0]*yl[0]+mmzx[1]*yl[1]+mmzx[2]*yl[2];

                        szz=duz_dz-0.5*szz*Qinv[i2][i1];
                        sxx=dux_dx-0.5*sxx*Qinv[i2][i1];
                        szx=duz_dx+dux_dz-0.5*szx*Qinv[i2][i1];

                        //stresses combined with memory variables
                        sigma_xx=c11[i2][i1]*sxx +c13[i2][i1]*szz;
                        sigma_zz=c13[i2][i1]*sxx +c33[i2][i1]*szz;
                        sigma_xz=sigma_zx=c44[i2][i1]*szx;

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
                    for(igll1=0; igll1<=N; igll1++){
                        i1=map1[ie1][igll1]; //global index (i1,i2)
                        // update global Ma by assembling -Ku for local stiffness matrix applied to vector
                        for(k=0; k<=N; k++){
                            az[i2][i1]-=wi[k]*(dlag[igll1][k]*tmpz1[igll2][k]+dlag[igll2][k]*tmpz2[k][igll1]);
                            ax[i2][i1]-=wi[k]*(dlag[igll1][k]*tmpx1[igll2][k]+dlag[igll2][k]*tmpx2[k][igll1]);
                        }
                    }
                }
            }
        }//now a=-K*u
        //add the source term to aa:
        az[isx][isz]+=wlt[it]*Fg[isx][isz];// now a=f-K*u which is M*a

        //absorbing boundary condition
        //----------------------------------------------------------------------------
        //calculation of direction cosines:
        //http://www.softeng.rl.ac.uk/st/projects/felib3/Docs/html/Intro/intro-node64.html
        //tangential t=(dz/du,dx/du), where the parameter u can be xi or eta;
        //ds=sqrt( (dx/du)^2 + (dz/du)^2 )
        //normal n=(nz,nx)=(-dx/du, dz/du)/sqrt( (dx/du)^2 + (dz/du)^2 )
	if(top){//top
            ie1=0;
            for(ie2=0; ie2<ne2; ie2++){
                igll1=0;
                i1=map1[ie1][igll1];
                for(igll2=0; igll2<=N; igll2++){
                    i2=map2[ie2][igll2];

		    if(i2!=0 && i2!=ng2-1){//exclude corner points where normal in z and x conflict
			dz_deta=-xi_x[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
			dx_deta=xi_z[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
			jac1d=sqrt(dx_deta*dx_deta + dz_deta*dz_deta);
			//normal pointing top -n, n=(nz,nx)=(-dx/du, dz/du)/sqrt( (dx/du)^2 + (dz/du)^2 )
			nz=-dx_deta/jac1d;
			nx=+dz_deta/jac1d;
			//T=T_normal + T_tangetial
			tmp=vx[i2][i1]*nx + vz[i2][i1]*nz;
			tz=rho[i2][i1]*(vp[i2][i1]*tmp*nz + vs[i2][i1]*(vz[i2][i1]-tmp*nz));
			tx=rho[i2][i1]*(vp[i2][i1]*tmp*nx + vs[i2][i1]*(vx[i2][i1]-tmp*nx));

			az[i2][i1]-= tz*jac1d*wi[igll2];
			ax[i2][i1]-= tx*jac1d*wi[igll2];
		    }
                }
            }
        }
        //bottom
        ie1=ne1-1;
        for(ie2=0; ie2<ne2; ie2++){
            igll1=N;
            i1=map1[ie1][igll1];
            for(igll2=0; igll2<=N; igll2++){
                i2=map2[ie2][igll2];

		if(i2!=0 && i2!=ng2-1){//exclude corner points where normal in z and x conflict
		    dz_deta=-xi_x[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
		    dx_deta=xi_z[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
		    jac1d=sqrt(dx_deta*dx_deta + dz_deta*dz_deta);
		    //normal pointing right +n, n=(nz,nx)=(-dx/du, dz/du)/sqrt( (dx/du)^2 + (dz/du)^2 )
		    nz=+dx_deta/jac1d;
		    nx=-dz_deta/jac1d;
		    //T=T_normal + T_tangetial
		    tmp=vx[i2][i1]*nx + vz[i2][i1]*nz;
		    tz=rho[i2][i1]*(vp[i2][i1]*tmp*nz + vs[i2][i1]*(vz[i2][i1]-tmp*nz));
		    tx=rho[i2][i1]*(vp[i2][i1]*tmp*nx + vs[i2][i1]*(vx[i2][i1]-tmp*nx));

		    az[i2][i1]-= tz*jac1d*wi[igll2];
		    ax[i2][i1]-= tx*jac1d*wi[igll2];
		}
            }
        }
        //left
        ie2=0;
        for(ie1=0; ie1<ne1; ie1++){
            igll2=0;
            i2=map2[ie2][igll2];
            for(igll1=0; igll1<=N; igll1++){
                i1=map1[ie1][igll1];

		if(i1!=0 && i1!=ng1-1){//exclude corner points where normal in z and x conflict
		    dz_dxi=eta_x[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
		    dx_dxi=-eta_z[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
		    jac1d=sqrt(dx_dxi*dx_dxi + dz_dxi*dz_dxi);
		    //normal pointing left -n, n=(nz,nx)=(-dx/du, dz/du)/sqrt( (dx/du)^2 + (dz/du)^2 )
		    nz= +dx_dxi/jac1d;
		    nx= -dz_dxi/jac1d;
		    //T=T_normal + T_tangetial
		    tmp=vx[i2][i1]*nx + vz[i2][i1]*nz;
		    tz=rho[i2][i1]*(vp[i2][i1]*tmp*nz + vs[i2][i1]*(vz[i2][i1]-tmp*nz));
		    tx=rho[i2][i1]*(vp[i2][i1]*tmp*nx + vs[i2][i1]*(vx[i2][i1]-tmp*nx));

		    az[i2][i1]-= tz*jac1d*wi[igll1];
		    ax[i2][i1]-= tx*jac1d*wi[igll1];
		}
            }
        }
        //right
        ie2=ne2-1;
        for(ie1=0; ie1<ne1; ie1++){
            igll2=N;
            i2=map2[ie2][igll2];
            for(igll1=0; igll1<=N; igll1++){
                i1=map1[ie1][igll1];

		if(i1!=0 && i1!=ng1-1){//exclude corner points where normal in z and x conflict
		    dz_dxi=eta_x[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
		    dx_dxi=-eta_z[ie2][ie1][igll2][igll1]*Je[ie2][ie1][igll2][igll1];
		    jac1d=sqrt(dx_dxi*dx_dxi + dz_dxi*dz_dxi);
		    //normal pointing right +n, n=(nz,nx)=(-dx/du, dz/du)/sqrt( (dx/du)^2 + (dz/du)^2 )
		    nz= -dx_dxi/jac1d;
		    nx= +dz_dxi/jac1d;
		    //T=T_normal + T_tangetial
		    tmp=vx[i2][i1]*nx + vz[i2][i1]*nz;
		    tz=rho[i2][i1]*(vp[i2][i1]*tmp*nz + vs[i2][i1]*(vz[i2][i1]-tmp*nz));
		    tx=rho[i2][i1]*(vp[i2][i1]*tmp*nx + vs[i2][i1]*(vx[i2][i1]-tmp*nx));

		    az[i2][i1]-= tz*jac1d*wi[igll1];
		    ax[i2][i1]-= tx*jac1d*wi[igll1];
		}
            }
        }
        //----------------------------------------------------------------------------

        //3. correction
        for(i2=0; i2<ng2; i2++){
            for(i1=0; i1<ng1; i1++){
                az[i2][i1]*=Mz[i2][i1]; //multiply inverse mass matrix M^{-1}
                ax[i2][i1]*=Mx[i2][i1]; //multiply inverse mass matrix M^{-1}
                vz[i2][i1]+=dt*az[i2][i1];
                vx[i2][i1]+=dt*ax[i2][i1];
                uz[i2][i1]+=0.5*dt*vz[i2][i1];
                ux[i2][i1]+=0.5*dt*vx[i2][i1];
            }
        }

        if(iproc==0 && it==580){
	    /*
	      fp = fopen("uz.bin","wb");
	      if (fp == NULL){ printf("Error! opening file"); exit(1);}
	      fwrite(uz[0], ng1*ng2*sizeof(float), 1, fp);
	      fclose(fp);
	      fp = fopen("ux.bin","wb");
	      if (fp == NULL){ printf("Error! opening file"); exit(1);}
	      fwrite(ux[0], ng1*ng2*sizeof(float), 1, fp);
	      fclose(fp);
	    */
	    int nnz,nnx;
	    float dz,dx;
	    float **field_fd;
	    nnz=nnx=501;
	    dx=xmax/(nnx-1);
	    dz=zmax/(nnz-1);
	    field_fd=alloc2float(nnz, nnx);

	    mesh_proj(false, coord, field_fd, uz, topo, xi, dz, dx, ng1, ng2, ne1, ne2, N, nnz, nnx);
            fp = fopen("uz.bin","wb");
            fwrite(field_fd[0], nnz*nnx*sizeof(float), 1, fp);
            fclose(fp);

	    mesh_proj(false, coord, field_fd, ux, topo, xi, dz, dx, ng1, ng2, ne1, ne2, N, nnz, nnx);
            fp = fopen("ux.bin","wb");
            fwrite(field_fd[0], nnz*nnx*sizeof(float), 1, fp);
            fclose(fp);

	    printf("FD grid size=%d x %d\n", nnz, nnx);
	    printf("FD dz=%g  dx=%g\n", dz, dx);

	    free2float(field_fd);
	    save_wavefield("uzux.txt", uz, ux, coord, xi, ng1, ng2, ne1, ne2, N);
        }
    }
    if(iproc==0){
	printf("ng1=%d ng2=%d\n", ng1, ng2);
	printf("topo length=%d\n", ne2+1);
    }

    free1float(xi);
    free1float(wi);
    free2float(dlag);
    free2int(map1);
    free2int(map2);
    free1float(wlt);
    free2float(rho);
    free2float(vp);
    free2float(vs);
    free2float(c11);
    free2float(c13);
    free2float(c33);
    free2float(c44);
    free2float(Qinv);
    free2float(Mz);
    free2float(Mx);
    free2float(Fg);
    free2float(uz);
    free2float(ux);
    free2float(vz);
    free2float(vx);
    free2float(az);
    free2float(ax);
    free2float(tmpz1);
    free2float(tmpx1);
    free2float(tmpz2);
    free2float(tmpx2);
    free4float(Je);
    free4float(xi_z);
    free4float(xi_x);
    free4float(eta_z);
    free4float(eta_x);
    free4float(coord);
    free1float(topo);
    free5float(memzz);
    free5float(memxx);
    free5float(memzx);

    MPI_Finalize();
    return 0;
}
