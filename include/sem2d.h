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
  int *ies1,*ies2, *ies3; //index of elements for sources
  float *xis1,*xis2,*xis3;//local coordinate (xi, eta, gamma) for sources

  //receivers
  float *r1, *r2, *r3;//physical coordinates
  int *ier1, *ier2, *ier3; //index of elements    
  float *xir1,*xir2,*xir3;//local coordinate (xi, eta, gamma) for receivers

  //computing box 
  int *ie1min_fwd, *ie1max_fwd, *ie2min_fwd, *ie2max_fwd;
  int *ie1min_adj, *ie1max_adj, *ie2min_adj, *ie2max_adj;
} acqui_t;

typedef struct{

  int mode; //mode=0, modeling; mode=1, FWI; mode=2, RTM;
  //mode=3, source estimation; mode=4, gradient
  int idat_su; //idat_su=1, input SU data; =0, input bindary data
  int idat_vz,idat_vx; //flag=1/0, record (or not) data from vz; 
  //flag=1/0, inject (or not) moment tensor source
  int isrc_mxx, isrc_mzz, isrc_mzx, isrc_vx, isrc_vz;
  float mxx, mzz, mzx;//source strength: moment tensor

  int freesurf;
  int nt,N,ne1,ne2,ng1,ng2,ng12,n;
  int n1,n2,n12;//FD grid size
  int **map1,**map2;
  float *wlt; // source wavelet/source time function
  float dt,cflmax,d1,d2,freqmax;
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
  int dr; //decimation ratio to move from CFL to Nyquist
  int nc; //number of checkpoints
  int *cpit; //time step index of checkpoints
  float ***cp_uz, ***cp_ux, ***cp_vz, ***cp_vx;
 
  /* forward fields */
  float **fwd_uz, **fwd_ux;//displacement
  float **fwd_vz, **fwd_vx;//particle velocity
  float **fwd_az, **fwd_ax;//acceleration
  /* adjoint fields */
  float **adj_uz, **adj_ux;//displacement
  float **adj_vz, **adj_vx;//particle velocity
  float **adj_az, **adj_ax;//acceleration
  /* data components vz, vx */
  float **dobs_vz, **dobs_vx;
  float **dcal_vz, **dcal_vx;
  float **dres_vz, **dres_vx;

  int isrcpershot;// estimate source per shot or not
  
} pbdir_t;

typedef struct {
  int n;//total number of unknowns in inversion
  int npar;//number of parameters to invert by FWI
  int *idxpar;//index of the inversion parameters
  float *maxpar, *minpar; //upper and lower bounds of inversion parameters

} fwi_t;

extern acqui_t *acqui;
extern pbdir_t *pbdir;
extern fwi_t *fwi;

void do_modeling(pbdir_t *pbdir, acqui_t *acqui);
void do_rtm(pbdir_t *pbdir, acqui_t *acqui);
void do_fwi(pbdir_t *pbdir, acqui_t *acqui);

void pbdir_init(pbdir_t *pbdir);
void pbdir_close(pbdir_t *pbdir);

//==================================================================
void acqui_init(pbdir_t *pbdir, acqui_t *acqui);
void acqui_close(acqui_t *acqui);
void su_data_init(char *filename, acqui_t *acqui);

//==================================================================
void lagrange_interp(float *weight, float xx, float *x, int N);
float lagrange_derivative(int i, int j, int N, float *xi);
void gll_init(int N, int ne1, int ne2, float *xi, float *wi, float **dlag, int **map1, int **map2);

//==================================================================
void mesh_init(pbdir_t *pbdir, acqui_t *acqui);
void mesh_valence_init(pbdir_t *pbdir);
void mesh_proj(pbdir_t *pbdir, int fd2sem, float **field_fd, float **field_sem);
void save_wavefield(pbdir_t *pbdir, char *filename, float **uz, float **ux);

//==================================================================
void mass_matrix_init(pbdir_t *pbdir);
void mass_matrix_inverse();
void mass_matrix_abc(pbdir_t *pbdir);
void apply_abc(pbdir_t *pbdir, int adj);


//==================================================================
void examine_dt_dx(pbdir_t *pbdir);

//==================================================================
void timestepping_init(pbdir_t *pbdir, int adj);
void timestepping_close(pbdir_t *pbdir, int adj);
void timestepping_prediction(pbdir_t *pbdir, int it, int adj);
void timestepping_resolution(pbdir_t *pbdir, int it, int adj);
void add_source(pbdir_t *pbdir, int it);
void timestepping_correction(pbdir_t *pbdir, int it, int adj);

//==================================================================
void computing_box_init(acqui_t *acqui, pbdir_t *pbdir, int adj);
void computing_box_close(acqui_t *acqui, int adj);

//==================================================================
void extract_wavefield(pbdir_t *pbdir, int it);
void invert_source();

//==================================================================
void read_data(pbdir_t *pbdir);
void write_data(pbdir_t *pbdir);
void setup_rho_cij(pbdir_t *pbdir);

//==================================================================
float fwi_adjoint_source(acqui_t *acqui, pbdir_t *pbdir);
void rtm_adjoint_source(acqui_t *acqui, pbdir_t *pbdir);
void add_adjoint_source(acqui_t *acqui, pbdir_t *pbdir, int it);

//==================================================================
void fg_fwi_init(acqui_t *acqui_, pbdir_t *pbdir_, fwi_t *fwi_);
void fg_fwi_close();
float fg_fwi(float *x, float *g);
void precondition(float *x);

//==================================================================
void cp_binomial_redistribute(int *p, int l, int c);
int cp_steps(int nt, int nc, int *levels);
void checkpoint_init(pbdir_t *pbdir);
void checkpoint_close(pbdir_t *pbdir);
void checkpoint_transfer(pbdir_t *pbdir, int c2w, int ic);

//==================================================================
void setup_data_weight(acqui_t *acqui, pbdir_t *pbdir);

//==================================================================
void gradient_quotient(float **quotient);
void build_gradient_cij(acqui_t *acqui, pbdir_t *pbdir,
			float **gc11,float **gc13,float **gc33,float **gc55, int it);
void build_gradient_rho(acqui_t *acqui, pbdir_t *pbdir, float **grho, int it);
void scale_gradient(pbdir_t *pbdir, float **quotient, float **grho, 
		    float **gc11, float **gc13, float **gc33, float **gc55);
void convert_gradient(float **grho, float **gc11, float **gc13, float **gc33, float **gc55,
		      float **gvp, float **gvs);

void log_exp_scaling(int flag, int n, float *x, float *y);

#endif
