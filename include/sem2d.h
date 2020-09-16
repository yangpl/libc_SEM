#include "cstd.h"

//================================================================
typedef struct {
    int nsrc, nrec;//number of sources and receivers on each processor
    float zmin, zmax, xmin, xmax;
    float *topo;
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
} acqui_type;
acqui_type *acqui;

//================================================================
typedef struct {
    float **uz, **ux;//displacement
    float **vz, **vx;//particle velocity
    float **az, **ax;//acceleration
} wave_type;
wave_type *wfwd,*wadj;

//================================================================
typedef struct {
    float **dvz, **dvx;//data components vz, vx
} data_type;
data_type *dcal,*dobs,*dres;//calculated and observed data, data residual

//================================================================
int iproc,nproc; //index of MPI process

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

float *w1, *w2;//weights for Lagrange interpolation
//local intermediate matrices in forward simulation
float **tmpx1, **tmpx2, **tmpz1, **tmpz2;

float **fdvp, **fdvs, **fdrho;
float **rho, **vp, **vs, **c11, **c13, **c33, **c55;
float **Mz, **Mx; //global mass matrice (x- is different from z due to ABC)
float **valence;//valence for SEM grid point 


int nc; //number of checkpoints
int *cpit; //time step index of checkpoints
int dr; //decimation ratio to move from CFL to Nyquist
int npar;//number of parameters to invert by FWI
int *invpar;//index of the inversion parameters
float *maxpar, *minpar; //upper and lower bounds of inversion parameters
int isrcpershot;// estimate source per shot or not

//==================================================================
void lagrange_interp(float *weight, float xx, float *x, int N);
float lagrange_derivative(int i, int j, int N, float *xi);
void gll_init(int N, int ne1, int ne2, float *xi, float *wi, float **dlag, int **map1, int **map2);

//==================================================================
void mesh_init(float ****coord, acqui_type *acqui, int ne1, int ne2);
void mesh_valence_init();
void mesh_proj(bool fd2sem, float **field_fd, float **field_sem, 
	       float dz, float dx, int nz, int nx);
void save_wavefield(char *filename, float **uz, float **ux);

//==================================================================
void mass_matrix_init();
void mass_matrix_inverse();
void mass_matrix_abc(float **rho, float **vp, float **vs);
void apply_abc(float **az, float **ax, float **vz, float **vx,float **rho, float **vp, float **vs);

//==================================================================
void acqui_init(char *acqui_file, acqui_type *acqui);
void acqui_close(acqui_type *acqui);
void su_data_init(char *filename, acqui_type *acqui);

//==================================================================
float examine_dt_dx();

//==================================================================
void timestepping_init(wave_type *wave);
void timestepping_close(wave_type *wave);
void timestepping_prediction(float **uz,float **ux, float **vz, float **vx, int it, bool adj);
void timestepping_resolution(float **uz,float **ux, float **az, float **ax, int it, bool adj);
void add_source(float **az, float **ax, int it);
void timestepping_correction(float **uz,float **ux, float **vz, float **vx, float **az, float **ax, int it, bool adj);

//==================================================================
void computing_box_init(float vpmax, bool adj);
void computing_box_close(bool adj);

//==================================================================
void extract_wavefield(wave_type *wfwd, data_type *dat, int it);
void invert_source();

//==================================================================
void read_data(data_type *dobs);
void write_data(data_type *dcal);
void setup_rho_cij(float **rho, float **vp, float **vs);

//==================================================================
float fwi_adjoint_source();
void rtm_adjoint_source();
void add_adjoint_source(acqui_type *acqui, float **az, float **ax, int it);

//==================================================================
void fg_fwi(float *x, float *g, float *fcost);

//==================================================================
void cp_binomial_redistribute(int *p, int l, int c);
int cp_steps(int nt,int nc, int *levels);
void checkpoint_init();
void checkpoint_close();
void checkpoint_transfer(bool c2w, wave_type *wfwd, int ic);

//==================================================================
void setup_data_weight();

//==================================================================
void gradient_quotient(float **quotient);
void build_gradient_cij(float **uz1, float **ux1, float **uz2, float **ux2,
			float **gc11,float **gc13,float **gc33,float **gc55, int it);
void build_gradient_rho(float **vz1, float **vx1, float **vz2, float **vx2, float **grho, int it);
void scale_gradient(int dr, float dt, float **quotient, float **grho, 
		    float **gc11, float **gc13, float **gc33, float **gc55);
void convert_gradient(float **grho, float **gc11, float **gc13, float **gc33, float **gc55,
		      float **gvp, float **gvs);

void parameter_scaling(bool logtran, float *x, int n);
