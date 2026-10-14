/*
  Copyright (c) Pengliang Yang, 2018, Univ. Grenoble Alpes
  Homepage: https://yangpl.wordpress.com
  E-mail: ypl.2100@gmail.com
*/
#include <mpi.h>
#include "cstd.h"
#include "sem2d.h"
#include "mpi_info.h"

acq_t *acq;
sim_t *sim;
fwi_t *fwi;


void mesh_init(acq_t *acq, sim_t *sim);
void mesh_valence_init(sim_t *sim);
void mesh_proj(acq_t *acq, sim_t *sim, int fd2sem, float **field_fd, float **field_sem);
void save_wavefield(sim_t *sim, char *filename, float **uz, float **ux);

void gradient_quotient(float **quotient);
void build_gradient_cij(acq_t *acq, sim_t *sim,
			float **gc11,float **gc13,float **gc33,float **gc55, int it);
void build_gradient_rho(acq_t *acq, sim_t *sim, float **grho, int it);
void scale_gradient(sim_t *sim, float **quotient, float **grho, 
		    float **gc11, float **gc13, float **gc33, float **gc55);
void convert_gradient(sim_t *sim, float **grho, float **gc11, float **gc13, float **gc33, float **gc55,
		      float **gvp, float **gvs);

void lagrange_interp(float *weight, float xx, float *x, int N);
float lagrange_derivative(int i, int j, int N, float *xi);
void gll_init(int N, int ne1, int ne2, float *xi, float *wi, float **dlag, int **map1, int **map2);

void mass_matrix_init(sim_t *sim);
void mass_matrix_inverse();
void mass_matrix_abc(sim_t *sim);
void apply_abc(sim_t *sim, int adj);

void examine_dt_dx(acq_t *acq, sim_t *sim);

void timestepping_init(sim_t *sim, int adj);
void timestepping_close(sim_t *sim, int adj);
void timestepping_prediction(sim_t *sim, int it, int adj);
void timestepping_resolution(sim_t *sim, int it, int adj);
void timestepping_correction(sim_t *sim, int it, int adj);
void add_source(acq_t *acq, sim_t *sim, int it);

void computing_box_init(acq_t *acq, sim_t *sim, int adj);
void computing_box_close(sim_t *sim, int adj);

void extract_wavefield(acq_t *acq, sim_t *sim, int it);

void read_data(acq_t *acq, sim_t *sim);
void write_data(acq_t *acq, sim_t *sim);
void setup_rho_cij(sim_t *sim);

float fwi_adjoint_source(acq_t *acq, sim_t *sim);
void rtm_adjoint_source(acq_t *acq, sim_t *sim);
void add_adjoint_source(acq_t *acq, sim_t *sim, int it);

void cp_binomial_redistribute(int *p, int l, int c);
int cp_steps(int nt, int nc, int *levels);
void checkpoint_init(sim_t *sim);
void checkpoint_close(sim_t *sim);
void checkpoint_transfer(sim_t *sim, int c2w, int ic);

void setup_data_weight(acq_t *acq, sim_t *sim);

void log_exp_scaling(int flag, int n, float *x, float *y);


void fg_fwi_init(acq_t *acq_, sim_t *sim_, fwi_t *fwi_)
{
  acq = acq_;
  sim = sim_;
  fwi = fwi_;
  
  if(!getparint("nc", &sim->nc)) sim->nc = NINT(log(sim->nt)/log(2.));
  //number of checkpoints,default = optimal value
  if(!getparint("dr", &sim->dr)) sim->dr = 8;//decimation ratio from CFL to Nyquist
  if(sim->nt%sim->dr != 0) err("nt must be a multiple of dr!");

  sim->cpit = alloc1int(sim->nc);
  sim->valence = alloc2float(sim->ng1, sim->ng2);
  mesh_valence_init(sim);
  if(sim->idat_vz == 1) {
    sim->dobs_vz = alloc2float(sim->nt, acq->nrec);
    sim->dcal_vz = alloc2float(sim->nt, acq->nrec);
    sim->dres_vz = alloc2float(sim->nt, acq->nrec);
    memset(sim->dobs_vz[0],0,sim->nt*acq->nrec*sizeof(float));
    memset(sim->dcal_vz[0],0,sim->nt*acq->nrec*sizeof(float));
    memset(sim->dres_vz[0],0,sim->nt*acq->nrec*sizeof(float));
  }
  if(sim->idat_vx == 1) {
    sim->dobs_vx = alloc2float(sim->nt, acq->nrec);
    sim->dcal_vx = alloc2float(sim->nt, acq->nrec);
    sim->dres_vx = alloc2float(sim->nt, acq->nrec);
    memset(sim->dobs_vx[0],0,sim->nt*acq->nrec*sizeof(float));
    memset(sim->dcal_vx[0],0,sim->nt*acq->nrec*sizeof(float));
    memset(sim->dres_vx[0],0,sim->nt*acq->nrec*sizeof(float));
  }

  read_data(acq, sim);//read observed data
  setup_data_weight(acq, sim);

}

void fg_fwi_close()
{
  free1int(sim->cpit);
  free2float(sim->valence);

  if(sim->idat_vz == 1) {
    free2float(sim->dobs_vz);
    free2float(sim->dcal_vz);
    free2float(sim->dres_vz);
  }
  if(sim->idat_vx == 1) {
    free2float(sim->dobs_vx);
    free2float(sim->dcal_vx);
    free2float(sim->dres_vx);
  }

}


float fg_fwi(float *x, float *g)
/*< misfit function and gradient evaluation of FWI >*/
{
  int adj, it,ic,itt,l,c,offset,i,i1,i2,steps;
  float s1,s2, fcost, fcost_dat;
  float **grho,**gc11,**gc13,**gc33,**gc55,**gvp,**gvs;
  FILE *fp;

  static float alpha = 1.;//scaling factor for FWI objective function
  static int alphainit = false;//alpha initialized or not 

  //switch from dimensionless to physical variables
  for(i = 0,offset = 0; i<fwi->npar; i++){
    if(fwi->idxpar[i] == 0) {//parameter index=0, rho
      log_exp_scaling(2, sim->ng12, x+offset, &sim->rho[0][0]);
      offset += sim->ng12;
    } else if(fwi->idxpar[i] == 1) {//parameter index=1, vp
      log_exp_scaling(2, sim->ng12, x+offset, &sim->vp[0][0]);
      offset += sim->ng12;
    } else if(fwi->idxpar[i] == 2) {//parameter index=2, vs
      log_exp_scaling(2, sim->ng12, x+offset, &sim->vs[0][0]);
      offset += sim->ng12;
    }
  }
    
  grho = alloc2float(sim->ng1, sim->ng2);
  gc11 = alloc2float(sim->ng1, sim->ng2);
  gc13 = alloc2float(sim->ng1, sim->ng2);
  gc33 = alloc2float(sim->ng1, sim->ng2);
  gc55 = alloc2float(sim->ng1, sim->ng2);
  gvp = alloc2float(sim->ng1, sim->ng2);
  gvs = alloc2float(sim->ng1, sim->ng2);
  memset(grho[0], 0, sim->ng12*sizeof(float));
  memset(gc11[0], 0, sim->ng12*sizeof(float));
  memset(gc13[0], 0, sim->ng12*sizeof(float));
  memset(gc33[0], 0, sim->ng12*sizeof(float));
  memset(gc55[0], 0, sim->ng12*sizeof(float));
  memset(gvp[0], 0, sim->ng12*sizeof(float));
  memset(gvs[0], 0, sim->ng12*sizeof(float));

  setup_rho_cij(sim);
  examine_dt_dx(acq, sim);
  mass_matrix_init(sim);
  mass_matrix_abc(sim);
  mass_matrix_inverse(sim);
  adj = 1;
  timestepping_init(sim, adj);
  computing_box_init(acq, sim, adj);
  adj = 0;
  timestepping_init(sim, adj);
  computing_box_init(acq, sim, adj);

  //Part I: Forward simulation
  checkpoint_init(sim);
  cp_binomial_redistribute(sim->cpit, sim->nt/sim->dr, sim->nc);
  //for(it=0; it<sim->nc; it++) printf("%d\n", sim->cpit[it]*sim->dr);
  steps = 0; ic = 0;
  for(it = 0; it<sim->nt; it++){
    if(iproc == 0 && it%50 == 0) printf("it-----%d\n", it);

    timestepping_prediction(sim, it, adj);
    timestepping_resolution(sim, it, adj);
    add_source(acq, sim, it);
    apply_abc(sim, adj);
    timestepping_correction(sim, it, adj);

    /*
    if(iproc == 0 && it == 500){
      mesh_proj(sim, 0, sim->fdrho, sim->fwd_uz);
      fp = fopen("uz_new.bin","wb");
      fwrite(sim->fdrho[0], sim->n12*sizeof(float),1,fp);
      fclose(fp);
      mesh_proj(sim, 0, sim->fdrho, sim->fwd_ux);
      fp = fopen("ux_new.bin","wb");
      fwrite(sim->fdrho[0], sim->n12*sizeof(float),1,fp);
      fclose(fp);
      fflush(stdout);
      //save_wavefield("uzux.txt",wfwd->uz,wfwd->ux,coord,xi,ng1,ng2,ne1,ne2,N);
    }
    */
    extract_wavefield(acq, sim, it);
    if(it == sim->cpit[ic]*sim->dr) {//it is a checkpoint, store wavefield
      //printf("cp[%d] = %d\n",ic,it);
      checkpoint_transfer(sim, 0, ic); //c2w = false
      ic++;//update counter ic
    }
    steps++;
  }

  fcost_dat = fwi_adjoint_source(acq, sim);
  MPI_Allreduce(&fcost_dat,&fcost,1,MPI_FLOAT,MPI_SUM,MPI_COMM_WORLD);//sum over all shots
    
  //Part II: Adjoint simulation + gradient integration
  for(it = sim->nt-2; it >= 0; it--){
    if(iproc == 0 && it%50 == 0) printf("it-----%d\n", it);

    //---------------1. adjoint simulation----------------------
    adj = 1;
    timestepping_prediction(sim, it, adj);
    timestepping_resolution(sim, it, adj);
    add_adjoint_source(acq, sim, it);
    apply_abc(sim, adj);
    timestepping_correction(sim, it, adj);

    if(it%sim->dr == 0){
      //------------------------------------------------------------
      //2. reconstruct forward wavefield using binomial checkpointing
      //first, find the closest checkpoint prior to current time step it
      ic = sim->nc-1;
      while(ic >= 0 && it<sim->cpit[ic]*sim->dr) ic--;//then it >= cpit[ic]*dr

      checkpoint_transfer(sim, 1, ic);//c2w = true
      if(it>sim->cpit[ic]*sim->dr){//step it is not checkpoint
  	//redistribute idle checkpoint between cpit[ic] and it
  	l = it/sim->dr-sim->cpit[ic]+1;
  	c = sim->nc-ic;
  	if(l>2 && c>1){
  	  offset = sim->cpit[ic];
  	  cp_binomial_redistribute(sim->cpit+ic,l,c);
  	  for(i = 0; i<c; i++) sim->cpit[i+ic] += offset; //printf("cp[%d] = %d\n",i+ic,cpit[i+ic]);
  	}
  	for(i = 1,itt = sim->cpit[ic]*sim->dr+1; itt <= it; itt++){
  	  //forward modeling
	  adj = 0;
	  timestepping_prediction(sim, it, adj);
	  timestepping_resolution(sim, it, adj);
	  add_source(acq, sim, it);
	  apply_abc(sim, adj);
	  timestepping_correction(sim, it, adj);

  	  //store (nc-ic) snapshots into the idle checkpoints on the fly, may be used later
  	  while(ic+i<sim->nc &&itt == sim->cpit[ic+i]*sim->dr){//store wavefield into checkpoint
  	    checkpoint_transfer(sim, 0, ic+i);//c2w = false
  	    i++;
  	  }
  	  steps++;
  	}//forward wavefield at step it is available now

  	//---------------------------------------------------------------
  	//3. build gradient w.r.t. rho and cij at Nyquist step
  	build_gradient_rho(acq, sim, grho, it);
  	build_gradient_cij(acq, sim, gc11, gc13, gc33, gc55,it);
      }
    }
  }
  //printf("steps to recompute incident field = %d\n",steps);
  checkpoint_close(sim);
  adj = 0;
  timestepping_close(sim, adj);
  computing_box_close(sim, adj);
  adj = 1;
  timestepping_close(sim, adj);
  computing_box_close(sim, adj);
  
  //multiply the scaling with dr, dt and valence at each SEM grid point
  scale_gradient(sim, sim->valence, grho, gc11, gc13, gc33, gc55);
  //convert gradient w.r.t. rho + cij to other parameterization using chain rule
  convert_gradient(sim, grho, gc11, gc13, gc33, gc55, gvp, gvs);

  MPI_Allreduce(grho[0], gc11[0], sim->ng12, MPI_FLOAT, MPI_SUM, MPI_COMM_WORLD);
  memcpy(grho[0], gc11[0], sim->ng12*sizeof(float));
  MPI_Allreduce(gvp[0], gc33[0], sim->ng12, MPI_FLOAT, MPI_SUM, MPI_COMM_WORLD);
  memcpy(gvp[0], gc33[0], sim->ng12*sizeof(float));
  MPI_Allreduce(gvs[0], gc55[0], sim->ng12, MPI_FLOAT, MPI_SUM, MPI_COMM_WORLD);
  memcpy(gvs[0], gc55[0], sim->ng12*sizeof(float));
  ierr = MPI_Barrier(MPI_COMM_WORLD);

  if(iproc==0){
    fp = fopen("grho.bin","wb");
    fwrite(grho[0],sim->ng12*sizeof(float),1,fp);
    fclose(fp);
    fp = fopen("gvp.bin","wb");
    fwrite(gvp[0],sim->ng12*sizeof(float),1,fp);
    fclose(fp);
    fp = fopen("gvs.bin","wb");
    fwrite(gvs[0],sim->ng12*sizeof(float),1,fp);
    fclose(fp);
  }


  //scale to dimensionless parameters
  for(i2=0; i2<sim->ng2; i2++){
    for(i1=0; i1<sim->ng1; i1++){
      grho[i2][i1] *= sim->rho[i2][i1];
      gvp[i2][i1] *= sim->vp[i2][i1];
      gvs[i2][i1] *= sim->vs[i2][i1];
    }
  }
  //copy the estimated gradient into gradient vector for optimization
  for(i = 0,offset = 0; i<fwi->npar; i++){
    if(fwi->idxpar[i] == 0) {
      memcpy(g+offset, grho[0], sim->ng12*sizeof(float));
      offset += sim->ng12;
    } else if(fwi->idxpar[i] == 1) {
      memcpy(g+offset, gvp[0], sim->ng12*sizeof(float));
      offset += sim->ng12;
    } else if(fwi->idxpar[i] == 2) {
      memcpy(g+offset, gvs[0], sim->ng12*sizeof(float));
      offset += sim->ng12;
    }
  }

  if(sim->mode == 1 && !alphainit){
    //initialize a scaling factor to globally scale objective function
    for(i = 0,s1 = s2 = 0; i<fwi->n; i++){
      s1 += fabs(x[i]);
      s2 += fabs(g[i]);
    }
    alpha = 5e-4*s1/s2; alphainit = true;
    if(iproc == 0) printf("scaling = %e\n",alpha);
  }
  if(alphainit){
    fcost  *= alpha;
    for(i = 0; i<fwi->n; i++) g[i] *= alpha;
  }

  if(iproc == 0){
    printf("obj = %e \n", fcost);
    printf("-----------------------------------------------------\n");
  }

  free2float(grho);
  free2float(gc11);
  free2float(gc13);
  free2float(gc33);
  free2float(gc55);
  free2float(gvp);
  free2float(gvs);

  return fcost;
}


void precondition(float *x)
/*< precondition vector x of size n >*/
{
  int i1, i2, j, ipar;
  int ie2,igll2,ie1,igll1;
  float z0,z1,z2,z3,z,wz,wx;
  float s1, s2, scaling;

  for(s1=0.0,j=0; j<fwi->n; ++j) s1 += x[j]*x[j];
  s1 = sqrt(s1);/* norm of vector x */
  
  j = 0;
  for(ipar=0; ipar<fwi->npar; ++ipar){
    for(i2=0; i2<sim->ng2; i2++){
      ie2 = i2/sim->N;
      igll2 = i2%sim->N;
      if(i2 == sim->ng2-1){ ie2 = sim->ne2-1; igll2 = sim->N; }
      wx = 0.5*(sim->xi[igll2]+1.);

      for(i1=0; i1<sim->ng1; i1++){
	ie1 = i1/sim->N;
	igll1 = i1%sim->N;
	if(i1 == sim->ng1-1){ ie1 = sim->ne1-1; igll1 = sim->N; }
	wz = 0.5*(sim->xi[igll1]+1.);

	z0 = sim->coord[ie2][ie1][0][0]; 
	z1 = sim->coord[ie2][ie1][1][0]; 
	z2 = sim->coord[ie2][ie1][2][0]; 
	z3 = sim->coord[ie2][ie1][3][0]; 
	/* x0 = sim->coord[ie2][ie1][0][1];  */
	/* x1 = sim->coord[ie2][ie1][1][1];  */
	/* x2 = sim->coord[ie2][ie1][2][1];  */
	/* x3 = sim->coord[ie2][ie1][3][1];  */

	z = z0*(1.-wz)*(1.-wx)+z1*wz*(1.-wx)+z2*wz*wx+z3*(1.-wz)*wx;
	//x = x0*(1.-wz)*(1.-wx)+x1*wz*(1.-wx)+x2*wz*wx+x3*(1.-wz)*wx;

	x[j++] *= z;
      }
    }
  }/* end for ipar */

  /* final norm of the vector */
  for(s2=0.0,j=0; j<fwi->n; ++j) s2 += x[j]*x[j];
  s2 = sqrt(s2);/* norm of vector x */

  scaling = s1/s2;
  for(j=0; j<fwi->n; ++j) x[j] *= scaling;

  /* only print out when checking gradient and its precondition */
  if(iproc==0 && sim->mode!=1){
    FILE *fp=fopen("gradient_rho_preco","wb");
    fwrite(x, sim->ng12*sizeof(float), 1, fp);
    fclose(fp);

    fp=fopen("gradient_vp_preco","wb");
    fwrite(x+sim->ng12, sim->ng12*sizeof(float), 1, fp);
    fclose(fp);

    fp=fopen("gradient_vs_preco","wb");
    fwrite(x+2*sim->ng12, sim->ng12*sizeof(float), 1, fp);
    fclose(fp);

  }
}
