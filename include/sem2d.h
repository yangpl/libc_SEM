#ifndef sem2d_h
#define sem2d_h

typedef struct {

  int nsrc, nrec;//number of sources and receivers on each processor
  float zmin, zmax, xmin, xmax;
  float dze,dxe;//minumum size of the element
  float *xweight;//1D data weights only in x-axis
  float **wdat;//data weights of size [nt,nrec]

  //sources
  float *s1, *s2, *s3;//physical coordinates for sources

  //receivers
  float *r1, *r2, *r3;//physical coordinates

} acq_t;

typedef struct{

  int mode; //mode=0, modeling; mode=1, FWI; mode=2, RTM;
  //mode=3, source estimation; mode=4, gradient
  int idat_su; //idat_su=1, input SU data; =0, input bindary data
  int idat_vz,idat_vx; //flag=1/0, record (or not) data from vz; 
  //flag=1/0, inject (or not) moment tensor source
  int isrc_mxx, isrc_mzz, isrc_mzx, isrc_vx, isrc_vz;
  float mxx, mzz, mzx;//source strength: moment tensor

  int freesurf;
  int computing_box; // 0: full domain, 1: expanding region (approximation)
  int nt,N,ne1,ne2,ng1,ng2,ng12,n;
  int n1,n2,n12;//FD grid size
  int **map1,**map2;
  float *wlt; // source wavelet/source time function
  float dt,cflmax,d1,d2,freqmax;
  float mesh_hmin; // minimum mapped element length for the CFL diagnostic
  float *xi, *wi; // GLL points and weights
  float **dlag; // derivative of lagrange polynomial, stored in a 2D table
  //Jacobian matrix and components for each elements
  float ****coord, ****Je, ****xi_z, ****xi_x, ****eta_z, ****eta_x;
  float *topo;
  
  float *w1, *w2;//weights for Lagrange interpolation
  //local intermediate matrices in forward simulation
  float **tmpx1, **tmpx2, **tmpz1, **tmpz2;

  float **fdvp, **fdvs, **fdrho;
  float **rho, **vp, **vs, **c11, **c13, **c33, **c55;
  float **Mz, **Mx; //global mass matrice (x- is different from z due to ABC)
  float **valence;//valence for SEM grid point 

  float vpmin,vpmax,vsmin,vsmax,rhomin,rhomax;
  int dr; //gradient sampling interval; dr=1 is the exact discrete derivative
  int nc; //number of checkpoints
  int *cpit; //time step index of checkpoints
  float ***cp_uz, ***cp_ux, ***cp_vz, ***cp_vx;
 
  /* forward fields */
  float **fwd_uz, **fwd_ux;//displacement
  float **fwd_vz, **fwd_vx;//particle velocity
  float **fwd_az, **fwd_ax;//acceleration
  /* discrete adjoint variables (Euclidean derivatives of u and v) */
  float **adj_uz, **adj_ux;//displacement
  float **adj_vz, **adj_vx;//particle velocity
  float **adj_az, **adj_ax;//acceleration
  /* displacement data; vz/vx names retained for file compatibility */
  float **dobs_vz, **dobs_vx;
  float **dcal_vz, **dcal_vx;
  float **dres_vz, **dres_vx;

  //computing box
  int *ie1min_fwd, *ie1max_fwd, *ie2min_fwd, *ie2max_fwd;
  int *ie1min_adj, *ie1max_adj, *ie2min_adj, *ie2max_adj;

  int *ies1,*ies2, *ies3; //index of elements for sources
  float *xis1,*xis2,*xis3;//local coordinate (xi, eta, gamma) for sources
  int *ier1, *ier2, *ier3; //index of elements
  float *xir1,*xir2,*xir3;//local coordinate (xi, eta, gamma) for receivers

  int isrcpershot;// estimate source per shot or not
  
} sim_t;

typedef struct {
  int n;//total number of unknowns in inversion
  int npar;//number of parameters to invert by FWI
  int *idxpar;//index of the inversion parameters
  float *maxpar, *minpar; //upper and lower bounds of inversion parameters

} fwi_t;


#endif
