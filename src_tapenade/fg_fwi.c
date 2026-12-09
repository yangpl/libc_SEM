/* Optimizer callback. Physics, residual derivatives and binomial replay are
 * generated together from sem_objective(fcost)/(vp,vs). */
#include <mpi.h>
#include "cstd.h"
#include "sem2d.h"
#include "mpi_info.h"
#include "engine.h"

static acq_t *acq;
static sim_t *sim;
static fwi_t *fwi;
static engine_t engine;
static float *gvp, *gvs;
static double objective_scale;
static int scale_initialized;

void read_data(acq_t *,sim_t *);
void setup_data_weight(acq_t *,sim_t *);
void setup_rho_cij(sim_t *);
void mass_matrix_init(sim_t *);
void examine_dt_dx(acq_t *,sim_t *);
void computing_box_init(acq_t *,sim_t *,int);
void computing_box_close(sim_t *,int);

void fg_fwi_init(acq_t *a,sim_t *s,fwi_t *f)
{
  acq=a; sim=s; fwi=f;
  objective_scale=1.; scale_initialized=0;
  for(int i=0;i<f->npar;i++)
    if(f->idxpar[i]!=1 && f->idxpar[i]!=2) err("only Vp/Vs controls (idxpar=1,2) are supported");
  int stride=1,nsnap=-1;
  getparint("dr",&stride);
  if(stride!=1) err("full-misfit AD requires dr=1");
  s->dr=1;
  int has_nc=getparint("nc",&s->nc);
  if(getparint("nsnap",&nsnap)){
    if(has_nc && s->nc!=nsnap) err("nc and nsnap must agree when both are given");
    s->nc=nsnap;
  }else if(!has_nc) s->nc=s->nt==1 ? 0 : MIN(98,MAX(1,NINT(log(s->nt)/log(2.))));
  if(s->nc<0 || s->nc>98 || (s->nt>1 && s->nc<1))
    err("Tapenade binomial budget requires 1 <= nsnap (or nc) <= 98; nt=1 also permits zero");
  engine_init(&engine,a,s);
  s->dobs_vz=engine.dobs_z; s->dobs_vx=engine.dobs_x;
  read_data(a,s); setup_data_weight(a,s);
  gvp=alloc1float(s->ng12); gvs=alloc1float(s->ng12);
  /* Geometry is passive. Material and inverse boundary mass are rebuilt
     INSIDE the differentiated objective for every parameter evaluation. */
  mass_matrix_init(s);
}

void fg_fwi_close(void)
{
  engine_close(&engine);
  sim->dobs_vz=NULL; sim->dobs_vx=NULL;
  free1float(gvp); free1float(gvs);
  free1float(acq->xweight); free2float(acq->wdat);
}

float fg_fwi(float *x,float *g)
{
  for(int k=0;k<fwi->npar;k++){
    float *model=fwi->idxpar[k]==1 ? sim->vp[0] : sim->vs[0];
    for(int j=0;j<sim->ng12;j++) model[j]=expf(x[k*sim->ng12+j]);
  }
  float vpmax=0;
  for(int j=0;j<sim->ng12;j++){
    float vp=sim->vp[0][j],vs=sim->vs[0][j],rho=sim->rho[0][j];
    if(!isfinite(vp)||!isfinite(vs)||!isfinite(rho)||rho<=0||vs<=0||vp<=vs){
      memset(g,0,fwi->n*sizeof(float)); return INFINITY;
    }
    vpmax=MAX(vpmax,vp);
  }
  float dxmin=.5f*(sim->xi[sim->N]-sim->xi[sim->N-1])*sim->mesh_hmin;
  if(sim->dt*vpmax/dxmin>=sim->cflmax){
    memset(g,0,fwi->n*sizeof(float)); return INFINITY;
  }
  setup_rho_cij(sim); examine_dt_dx(acq,sim);
  computing_box_init(acq,sim,0);
  double local=engine_objective(&engine,acq,sim,1,gvp,gvs),cost=0;
  computing_box_close(sim,0);
  MPI_Allreduce(&local,&cost,1,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE,gvp,sim->ng12,MPI_FLOAT,MPI_SUM,MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE,gvs,sim->ng12,MPI_FLOAT,MPI_SUM,MPI_COMM_WORLD);
  if(iproc==0){
    FILE *fp=fopen("gvp.bin","wb");
    if(!fp) err("cannot write gvp.bin");
    fwrite(gvp,sizeof(float),sim->ng12,fp); fclose(fp);
    fp=fopen("gvs.bin","wb");
    if(!fp) err("cannot write gvs.bin");
    fwrite(gvs,sizeof(float),sim->ng12,fp); fclose(fp);
  }
  /* Only optimizer coordinates change here: dJ/dlog(v) = v*dJ/dv. */
  for(int k=0;k<fwi->npar;k++){
    float *model=fwi->idxpar[k]==1 ? sim->vp[0] : sim->vs[0];
    float *deriv=fwi->idxpar[k]==1 ? gvp : gvs;
    for(int j=0;j<sim->ng12;j++) g[k*sim->ng12+j]=model[j]*deriv[j];
  }
  if(sim->mode==1 && !scale_initialized){
    double sx=0,sg=0;
    for(int j=0;j<fwi->n;j++){sx+=fabs(x[j]); sg+=fabs(g[j]);}
    objective_scale=sg>0 ? 5e-4*sx/sg : 1.; scale_initialized=1;
  }
  if(scale_initialized){
    cost*=objective_scale;
    for(int j=0;j<fwi->n;j++) g[j]*=objective_scale;
  }
  if(iproc==0) printf("obj = %.9e\n",cost);
  return (float)cost;
}


static float node_depth(int i1, int i2)
/*< depth of SEM node (i1,i2), interpolated from its element corners >*/
{
  int ie2 = i2/sim->N, igll2 = i2%sim->N;
  int ie1 = i1/sim->N, igll1 = i1%sim->N;
  float z0,z1,z2,z3,wz,wx;

  if(i2 == sim->ng2-1){ ie2 = sim->ne2-1; igll2 = sim->N; }
  wx = 0.5*(sim->xi[igll2]+1.);
  if(i1 == sim->ng1-1){ ie1 = sim->ne1-1; igll1 = sim->N; }
  wz = 0.5*(sim->xi[igll1]+1.);

  z0 = sim->coord[ie2][ie1][0][0];
  z1 = sim->coord[ie2][ie1][1][0];
  z2 = sim->coord[ie2][ie1][2][0];
  z3 = sim->coord[ie2][ie1][3][0];

  return z0*(1.-wz)*(1.-wx)+z1*wz*(1.-wx)+z2*wz*wx+z3*(1.-wz)*wx;
}


void precondition_weights(int n, double *w)
/*< positive depth weights w = max(d1, depth - zmin) of the preconditioner,
    ordered like the optimizer vector; mode 1 uses them as the fixed diagonal
    metric of L-BFGS-B (see do_fwi.c) >*/
{
  int i1, i2, j, ipar;

  if(n != fwi->n) err("precondition_weights: length differs from the parameter vector");
  j = 0;
  for(ipar=0; ipar<fwi->npar; ++ipar){
    for(i2=0; i2<sim->ng2; i2++){
      for(i1=0; i1<sim->ng1; i1++) w[j++] = MAX(sim->d1, node_depth(i1, i2)-acq->zmin);
    }
  }
}


void precondition(float *x)
/*< precondition vector x of size n >*/
{
  int i1, i2, j, ipar;
  double s1, s2, scaling;

  for(s1=0.0,j=0; j<fwi->n; ++j) s1 += (double)x[j]*x[j];
  s1 = sqrt(s1);/* norm of vector x */
  
  j = 0;
  for(ipar=0; ipar<fwi->npar; ++ipar){
    for(i2=0; i2<sim->ng2; i2++){
      for(i1=0; i1<sim->ng1; i1++){
	x[j++] *= MAX(sim->d1, node_depth(i1, i2)-acq->zmin);
      }
    }
  }/* end for ipar */

  /* final norm of the vector */
  for(s2=0.0,j=0; j<fwi->n; ++j) s2 += (double)x[j]*x[j];
  s2 = sqrt(s2);/* norm of vector x */

  scaling = (s2 > 0) ? s1/s2 : 1.;
  for(j=0; j<fwi->n; ++j) x[j] *= scaling;

  /* only print out when checking gradient and its precondition */
  if(iproc==0 && sim->mode!=1){
    const char *names[] = {"gradient_rho_preco", "gradient_vp_preco", "gradient_vs_preco"};
    for(ipar = 0; ipar<fwi->npar; ipar++){
      FILE *fp = fopen(names[fwi->idxpar[ipar]], "wb");
      fwrite(x+ipar*sim->ng12, sizeof(float), sim->ng12, fp);
      fclose(fp);
    }

  }
}
